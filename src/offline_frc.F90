module offline_frc

  ! Offline-tracer physics forcing.
  !
  ! Reads a previously-completed run's SAVED PHYSICS from netCDF and installs it
  ! into the ocean state, so that only the tracer equation need be integrated.
  ! This is the offline analogue of the online dynamical core: instead of solving
  ! for zeta/u/v we read them.
  !
  ! Usage
  ! -----
  ! Add the file holding the saved physics to the standard `frcfiles` list in the
  ! FORCING_FILES namelist -- it is treated as an ordinary forcing file, so the
  ! usual multi-file / record-search logic applies.  The variables looked for are
  ! the STANDARD EXPORTED history names: zeta, ubar, vbar, u, v, AKs (+ temp
  ! for the SST when needed, salt if offline_read_ts).  Set the time coordinate name with
  ! offline_time_name (OFFLINE_SETTINGS) if it is not 'ocean_time'.
  !
  ! The time coordinate may be in seconds (ROMS history/average/restart files
  ! write ocean_time in seconds) or in days (the forcing-file convention): the
  ! 'units' attribute of the time variable decides, per file.
  !
  ! With offline_read_swflx the saved P - E (swflx, m/s, positive for rain; the online
  ! run's wrt_swflx, in its own file with the same time variable) is read too, linear in
  ! time at the caller's frc_time, in place of the bulk recomputation or zero.  Its files
  ! must cover the run as those of zeta do.  A flux correction (offline_flux_cor) made
  ! with a saved swflx is consistent only with this read; one made without is consistent
  ! only with swflx = 0 (init_offline_flux_cor checks the file's swflx_source,
  ! 'saved:NAME' or 'none').
  !
  ! The physics must cover the whole run: the first record must be at or before
  ! the start time and at least one record must lie strictly after
  ! start_time + ntimes*dt (the last step reads the physics at its end, n+1).
  ! init_offline_frc checks this at startup and stops with a clear message.
  !
  ! Design notes
  ! ------------
  ! * Only standard exported fields are read -- deliberately NOT internal working
  !   arrays (FlxU/FlxV/We).  Those are not written by any ROMS output path, and
  !   depending on them would tie the offline tool to a bespoke output format.
  !   Reading exported fields only keeps it usable on output from other models.
  !   The exception is offline_read_step_fields: the online run's per-step FlxU, FlxV and
  !   AKs and P - E of both stages (wrt_offline_step, offline_step_output.F90), read by the time of the
  !   step's start with no interpolation (set_frc_step_record), for an exact replay.
  ! * Mass fluxes and Hz are therefore RECONSTRUCTED in-model by the offline
  !   driver (set_depth -> set_HUV -> omega), using the same discretisation the
  !   online run used.  Do NOT read a saved omega: an omega from a different
  !   discrete budget will not match the divergence of the fluxes the tracer
  !   solver uses, which destroys constancy preservation.
  ! * AKs is the only diffusivity required.  step3d_t applies Akt(:,:,:,iTandS) to
  !   every tracer beyond temp/salt (iAkt = min(itrc,iTandS)), so the saved AKs
  !   is written into that slot, the only one Akt has offline (mixing.F90).
  !   Akt(temp) and Akv are not needed: temperature is not stepped and
  !   momentum is not solved.
  ! * set_frc_data handles time interpolation and keys off the global `frc_time`
  !   flag ('current' / '1/2 fwd' / 'forward') -- the same substages the
  !   baroclinic stepper uses.  The CALLER therefore selects which time level is
  !   returned by setting frc_time before calling set_offline_frc.
  ! * set_frc_data_surf performs its own MPI exchange; set_frc_data_3d does not,
  !   so the 3D fields are exchanged explicitly here.
  ! * The exported zeta and ubar are BOTH fast-time averages, and they are
  !   mutually consistent -- which is what makes an exact offline mode possible.
  !     - step2d_mod.F90 overwrites zeta(knew) with Zt_avg1 on the last
  !       barotropic substep, so the saved zeta is the fast-time-averaged free
  !       surface, i.e. the same one the online tracer geometry used.
  !     - step3d_uv_mod.F90 overwrites ubar(knew) with DU_avg1/sum_k(Hz*dn_u),
  !       so the saved ubar is the fast-time-averaged barotropic mass flux divided
  !       by that same discrete depth -- not an instantaneous snapshot.
  !   Both carry weight(1,:), so the saved pair satisfies step2d's barotropic
  !   continuity equation exactly.  offline_step_mod inverts the ubar relation to
  !   recover DU_avg1 and drives the tracer mass budget with it; see the proof
  !   there.

#include "set_global_definitions.h"

  use param, only: nz, isalt, lm, mm, cdr_lite_on   ! lm,mm: GLOBAL_2D_ARRAY bounds
  use roms_read_write, only: ncforce, ncforce3d, set_frc_data, set_frc_step_record, set_frc_step_record_2d
  use ocean_vars, only: zeta, ubar, vbar, u, v, FlxU, FlxV
  use surf_flux, only: swflx
  use mixing, only: akt
  use tracers, only: t, iTandS
  use offline_settings_mod, only: offline_read_ts, offline_time_name, offline_ubar_from_u,&
  &                               offline_read_swflx
  use roms_mpi, only: exchange_xxx
  use error_handling_mod, only: error_log
  use pio_roms, only: pio_gtype
#ifdef PARALLEL_IO
  use pio_roms, only: pio_file_is_open, pio_FileDesc
  use pio, only: PIO_closefile
#endif

  implicit none
  private

  public :: init_offline_frc, set_offline_frc, set_offline_swflx, read_temp, sst_frc
  public :: init_offline_flux_cor, set_offline_flux_cor
  public :: init_offline_step_fields, set_offline_step_pred, set_offline_step_corr

  ! ---- settings (offline_settings_mod) --------------------------------------
  ! offline_read_ts   : also read the saved 3-D salt each step, into t, so the
  !                     output carries it.  Not needed for a passive tracer.
  !                     The surface temperature is read (into sst_frc) with
  !                     CDR-LiTE tracers (the piston velocity needs it) or with
  !                     offline_bulk_frc (evaporation).
  ! offline_time_name : time coordinate in the forcing file.
  ! offline_ubar_from_u : the files hold no ubar/vbar (a history file written
  !                     with wrt_ub = wrt_vb = .false.): do not read them; the
  !                     driver takes the barotropic flux as the vertical integral
  !                     of the saved u, v on the saved geometry instead
  !                     (offline_step_mod, offline_bar_flux).

  ! the surface temperature is read (CDR-LiTE tracers, or offline_bulk_frc)
  logical :: read_temp = .false.

  ! the read surface temperature (the two read levels, in the slots of the
  ! state arrays they belong to): kept out of t's time slots, so that the
  ! output and restart files carry the start-up temperature, not a read one
  real(kind=8), allocatable :: sst_frc(:,:,:,:)   ! (GLOBAL_2D_ARRAY,1,2)

  ! ---- forcing handles ----------------------------------------------------
  ! vname must match the exported history variable names.  tname is set in
  ! init_offline_frc from offline_time_name.  convert_time_units: the 'units'
  ! attribute of the time variable decides seconds or days.
  type (ncforce)   :: nc_zeta = ncforce(  vname='zeta', tname='ocean_time', convert_time_units=.true.)
  type (ncforce)   :: nc_ubar = ncforce(  vname='ubar', tname='ocean_time', convert_time_units=.true.)
  type (ncforce)   :: nc_vbar = ncforce(  vname='vbar', tname='ocean_time', convert_time_units=.true.)
  type (ncforce3d) :: nc_u    = ncforce3d(vname='u',    tname='ocean_time', convert_time_units=.true.)
  type (ncforce3d) :: nc_v    = ncforce3d(vname='v',    tname='ocean_time', convert_time_units=.true.)
  type (ncforce3d) :: nc_aks  = ncforce3d(vname='AKs',  tname='ocean_time', convert_time_units=.true.)
  type (ncforce3d) :: nc_temp = ncforce3d(vname='temp', tname='ocean_time', convert_time_units=.true.)
  type (ncforce3d) :: nc_salt = ncforce3d(vname='salt', tname='ocean_time', convert_time_units=.true.)
  ! the saved P - E (offline_read_swflx), m/s, positive for rain: the online run's swflx
  type (ncforce)   :: nc_swflx = ncforce( vname='swflx', tname='ocean_time', convert_time_units=.true.)

  ! ---- barotropic flux correction (offline_step_mod, offline_flux_cor) ------
  ! Per correction interval [t_k, t_k+1) the file holds the coefficients of a
  ! quadratic in the interval's normalized time s, du_cor = du_cor0 + s*du_cor1
  ! + s**2*du_cor2 (m3/s, u faces; dv_cor* on v faces).  The record at t_k holds
  ! the interval that starts there, so the records are read WITHOUT time
  ! interpolation (time_interpolation=.false. returns the record at or before
  ! the model time); the last record only closes the last interval.
  type (ncforce) :: nc_cu0 = ncforce(vname='du_cor0', tname='cor_time',&
  &                 time_interpolation=.false., convert_time_units=.true.)
  type (ncforce) :: nc_cu1 = ncforce(vname='du_cor1', tname='cor_time',&
  &                 time_interpolation=.false., convert_time_units=.true.)
  type (ncforce) :: nc_cu2 = ncforce(vname='du_cor2', tname='cor_time',&
  &                 time_interpolation=.false., convert_time_units=.true.)
  type (ncforce) :: nc_cv0 = ncforce(vname='dv_cor0', tname='cor_time',&
  &                 time_interpolation=.false., convert_time_units=.true.)
  type (ncforce) :: nc_cv1 = ncforce(vname='dv_cor1', tname='cor_time',&
  &                 time_interpolation=.false., convert_time_units=.true.)
  type (ncforce) :: nc_cv2 = ncforce(vname='dv_cor2', tname='cor_time',&
  &                 time_interpolation=.false., convert_time_units=.true.)
  real(kind=8), allocatable :: cu0(:,:), cu1(:,:), cu2(:,:)
  real(kind=8), allocatable :: cv0(:,:), cv1(:,:), cv2(:,:)

  ! ---- the online run's per-step fields (offline_read_step_fields) -----------
  ! The predictor's and the corrector's layer fluxes and AKs, written by the online
  ! run (offline_step_output.F90) with the time of the step's start. One record per step,
  ! read by its time with no interpolation (set_frc_step_record), so vdata has one slot.
  character(len=12), parameter :: step_tname = 'offstep_time'
  type (ncforce3d) :: nc_fu_p = ncforce3d(vname='FlxU_pred', tname=step_tname,&
  &                  time_interpolation=.false., convert_time_units=.true.)
  type (ncforce3d) :: nc_fv_p = ncforce3d(vname='FlxV_pred', tname=step_tname,&
  &                  time_interpolation=.false., convert_time_units=.true.)
  type (ncforce3d) :: nc_ak_p = ncforce3d(vname='AKs_pred',  tname=step_tname,&
  &                  time_interpolation=.false., convert_time_units=.true.)
  type (ncforce3d) :: nc_fu_c = ncforce3d(vname='FlxU_corr', tname=step_tname,&
  &                  time_interpolation=.false., convert_time_units=.true.)
  type (ncforce3d) :: nc_fv_c = ncforce3d(vname='FlxV_corr', tname=step_tname,&
  &                  time_interpolation=.false., convert_time_units=.true.)
  type (ncforce3d) :: nc_ak_c = ncforce3d(vname='AKs_corr',  tname=step_tname,&
  &                  time_interpolation=.false., convert_time_units=.true.)
  ! P - E of the two stages (surf_flux's swflx at n and at n+1/2), set into swflx after the driver's own
  type (ncforce)   :: nc_sw_p = ncforce(vname='swflx_pred', tname=step_tname,&
  &                  time_interpolation=.false., convert_time_units=.true.)
  type (ncforce)   :: nc_sw_c = ncforce(vname='swflx_corr', tname=step_tname,&
  &                  time_interpolation=.false., convert_time_units=.true.)

contains

!----------------------------------------------------------------------
  subroutine init_offline_frc( need_temp )  ![

    ! Allocate the two-record time buffers each handle needs.  vdata must be the
    ! exact sub-domain size (no buffer): 2D -> (GLOBAL_2D_ARRAY,2),
    ! 3D -> (GLOBAL_2D_ARRAY,levels,2).
    ! need_temp: the driver needs the temperature (the evaporation of
    ! offline_bulk_frc); it is read anyway with CDR-LiTE tracers.

    implicit none
    logical, intent(in) :: need_temp

    ! offline_read_ts needs salinity (check_offline_settings): salt goes to t(:,:,:,:,isalt)

    read_temp = cdr_lite_on .or. need_temp

    nc_zeta%tname = offline_time_name
    nc_ubar%tname = offline_time_name
    nc_vbar%tname = offline_time_name
    nc_u%tname    = offline_time_name
    nc_v%tname    = offline_time_name
    nc_aks%tname  = offline_time_name
    nc_temp%tname = offline_time_name
    nc_salt%tname = offline_time_name
    nc_swflx%tname = offline_time_name

    call check_offline_time_coverage
    if (offline_read_swflx) call check_swflx_units

    allocate( nc_zeta%vdata(GLOBAL_2D_ARRAY,2) )
    if (.not. offline_ubar_from_u) then
      allocate( nc_ubar%vdata(GLOBAL_2D_ARRAY,2) )
      allocate( nc_vbar%vdata(GLOBAL_2D_ARRAY,2) )
    endif

    allocate( nc_u%vdata(GLOBAL_2D_ARRAY,nz,2) )
    allocate( nc_v%vdata(GLOBAL_2D_ARRAY,nz,2) )
    ! AKs is a w-point field -> nz+1 levels
    allocate( nc_aks%vdata(GLOBAL_2D_ARRAY,nz+1,2) )
    if (read_temp) then
      ! only the surface level of the saved temp is used: read just that level
      ! (see ncforce3d%klev; with PARALLEL_IO the decomposition '3Dtr').
      nc_temp%klev = nz
      allocate( nc_temp%vdata(GLOBAL_2D_ARRAY,1,2) )
    endif
    if (read_temp)       allocate( sst_frc(GLOBAL_2D_ARRAY,1,2) )
    if (offline_read_ts) allocate( nc_salt%vdata(GLOBAL_2D_ARRAY,nz,2) )
    if (offline_read_swflx) allocate( nc_swflx%vdata(GLOBAL_2D_ARRAY,2) )

    ! The reader fills each record's domain; set_frc_data assigns the whole
    ! array, so the points beyond the physical boundary would carry whatever
    ! the allocation held.  Online the boundary conditions set them; offline
    ! nothing does, and set_bulk_frc's surface-current term (and any 1-point
    ! stencil past the last face) reads them.
    nc_zeta%vdata = 0._8 ; nc_u%vdata = 0._8 ; nc_v%vdata = 0._8 ; nc_aks%vdata = 0._8
    if (.not. offline_ubar_from_u) then
      nc_ubar%vdata = 0._8 ; nc_vbar%vdata = 0._8
    endif
    if (read_temp)       nc_temp%vdata = 0._8
    if (read_temp)       sst_frc = 0._8
    if (offline_read_ts) nc_salt%vdata = 0._8
    if (offline_read_swflx) nc_swflx%vdata = 0._8

  end subroutine init_offline_frc  !]

!----------------------------------------------------------------------
  subroutine check_offline_time_coverage  ![

    ! Stop at startup, with a clear message, unless the saved physics covers the
    ! run, and with offline_read_swflx the saved swflx too: each of the two
    ! variables must be held by files in frcfiles that together cover it (the
    ! rule is in check_var_time_coverage).

    implicit none

    call check_var_time_coverage( trim(nc_zeta%vname), 'the saved physics' )
    if (offline_read_swflx) call check_var_time_coverage( trim(nc_swflx%vname), 'the saved '//trim(nc_swflx%vname) )

  end subroutine check_offline_time_coverage  !]

!----------------------------------------------------------------------
  subroutine check_var_time_coverage( vname, what )  ![

    ! The forcing reader needs, for variable vname, a record at or before the
    ! start time and a record strictly after the end of the last step,
    ! start_time + ntimes*dt: with no record after it the reader can run out of
    ! records and abort at the very last step, after hours of work. (A record
    ! exactly at the end would do, but rounding of times in days can go either
    ! way, so strictly after.)
    !
    ! Looks at every file in frcfiles that holds vname (the time range of the
    ! files is their union) and reads only the time variable, on rank 0.
    ! what names the variable's data in the messages.

    use netcdf, only: nf90_noerr, nf90_nowrite, nf90_open, nf90_close,&
    &nf90_inq_varid, nf90_inquire_variable, nf90_inquire_dimension,&
    &nf90_get_var
    use roms_read_write, only: frcfiles, max_frc, time_scale_to_days
    use scalars, only: start_time, dt, ntimes
    use param, only: mynode, ocean_grid_comm
    use mpi_f08, only: mpi_bcast, mpi_double_precision, mpi_integer
    implicit none
    character(len=*), intent(in) :: vname, what
    character(len=23) :: sr_name = "check_var_time_coverage"
    integer(kind=4)    :: ifile, ncid, vid, tid, ierr, nrec, nfound
    integer(kind=4), dimension(1) :: dimids
    real(kind=8), allocatable :: tvals(:)
    real(kind=8)       :: tfirst, tlast, tscale, start_s, end_s
    real(kind=8)       :: tmin, tmax                   ! seconds
    integer(kind=4)    :: nmax
    character(len=1024) :: msg

    tmin = huge(1._8) ; tmax = -huge(1._8) ; nfound = 0

    if (mynode == 0) then
      do ifile=1,max_frc
        ierr = nf90_open(frcfiles(ifile), nf90_nowrite, ncid)
        if (ierr /= nf90_noerr) cycle                  ! find_new_record reports unreadable files
        ierr = nf90_inq_varid(ncid, vname, vid)
        if (ierr == nf90_noerr) then
          ierr = nf90_inq_varid(ncid, trim(offline_time_name), tid)
          if (ierr == nf90_noerr) then
            ierr = nf90_inquire_variable(ncid, tid, dimids=dimids)
            ierr = nf90_inquire_dimension(ncid, dimids(1), len=nrec)
            if (nrec > 0) then
              allocate(tvals(nrec))
              ierr = nf90_get_var(ncid, tid, tvals)
              tscale = time_scale_to_days(ncid, tid, trim(offline_time_name))
              tfirst = minval(tvals)*tscale*86400._8
              tlast  = maxval(tvals)*tscale*86400._8
              tmin = min(tmin, tfirst) ; tmax = max(tmax, tlast)
              nfound = nfound + 1
              deallocate(tvals)
            endif
          endif
        endif
        ierr = nf90_close(ncid)
      enddo
    endif
    call MPI_Bcast(nfound,1,MPI_INTEGER,0,ocean_grid_comm,ierr)
    call MPI_Bcast(tmin,1,MPI_DOUBLE_PRECISION,0,ocean_grid_comm,ierr)
    call MPI_Bcast(tmax,1,MPI_DOUBLE_PRECISION,0,ocean_grid_comm,ierr)

    start_s = start_time
    end_s   = start_time + dble(ntimes)*dt

    if (nfound == 0) then
      write(msg,'(A)') 'no file in frcfiles holds '//what//': need variable '''//vname//&
      &''' with time variable '''//trim(offline_time_name)//''' (OFFLINE_SETTINGS offline_time_name)'
      call error_log%raise_global(context='offline_frc/'//sr_name, info=trim(msg))
    elseif (tmin > start_s + 1.e-6_8) then
      write(msg,'(A,F14.1,A,F14.1,A)') what//' starts at t =', tmin,&
      &' s but the run starts at t =', start_s,&
      &' s (seconds from the reference date): the first '//vname//' record must be at or before the start'
      call error_log%raise_global(context='offline_frc/'//sr_name, info=trim(msg))
    elseif (tmax <= end_s + 1.e-6_8) then
      nmax = max(0, ceiling((tmax-start_s)/dt) - 1)
      write(msg,'(A,F14.1,A,F14.1,A,I0,A)') what//' ends at t =', tmax,&
      &' s but the run ends at t = start_time + ntimes*dt =', end_s,&
      &' s: the last step reads '//vname//' at the end of the run and needs one record strictly after it.'&
      &//' Set ntimes <= ', nmax, ' or extend the files holding '//vname
      call error_log%raise_global(context='offline_frc/'//sr_name, info=trim(msg))
    endif
    call error_log%abort_check()

    if (mynode == 0) then
      write(*,'(/7x,A,2F15.1,A,2F15.1,A)') 'offline_frc: '//vname//' covers t =', tmin, tmax,&
      &' s; the run needs', start_s, end_s, ' s'
    endif

  end subroutine check_var_time_coverage  !]

!----------------------------------------------------------------------
  subroutine check_swflx_units  ![

    ! Stop unless every file in frcfiles that holds swflx gives it in m/s: the
    ! online writers use 'm/s' (surf_flux) and 'm s-1' (frc_output); a file
    ! with other units, or none, would be read as m/s all the same.  Rank 0
    ! reads the attribute.

    use netcdf, only: nf90_noerr, nf90_nowrite, nf90_open, nf90_close,&
    &nf90_inq_varid, nf90_get_att
    use roms_read_write, only: frcfiles, max_frc
    use param, only: mynode, ocean_grid_comm
    use mpi_f08, only: mpi_bcast, mpi_integer
    implicit none
    character(len=17)  :: sr_name = "check_swflx_units"
    integer(kind=4)    :: ifile, ncid, vid, ierr, nbad
    character(len=64)  :: units
    character(len=1024) :: msg, fname

    nbad = 0 ; fname = ''
    if (mynode == 0) then
      do ifile=1,max_frc
        ierr = nf90_open(frcfiles(ifile), nf90_nowrite, ncid)
        if (ierr /= nf90_noerr) cycle
        ierr = nf90_inq_varid(ncid, nc_swflx%vname, vid)
        if (ierr == nf90_noerr) then
          units = ''
          ierr = nf90_get_att(ncid, vid, 'units', units)
          if (ierr /= nf90_noerr) units = '(none)'
          if (trim(adjustl(units)) /= 'm/s' .and. trim(adjustl(units)) /= 'm s-1') then
            if (nbad == 0) then
              fname = frcfiles(ifile)
              write(msg,'(A)') 'the variable '//trim(nc_swflx%vname)//' of '//trim(fname)//' has units "'//&
              &trim(units)//'": offline_read_swflx needs m/s (or m s-1), positive for rain'
            endif
            nbad = nbad + 1
          endif
        endif
        ierr = nf90_close(ncid)
      enddo
    endif
    call MPI_Bcast(nbad,1,MPI_INTEGER,0,ocean_grid_comm,ierr)
    if (nbad > 0) then
      if (mynode /= 0) msg = 'a file in frcfiles holds '//trim(nc_swflx%vname)//' in units other than m/s (see rank 0)'
      call error_log%raise_global(context='offline_frc/'//sr_name, info=trim(msg))
    endif
    call error_log%abort_check()

  end subroutine check_swflx_units  !]

!----------------------------------------------------------------------
  subroutine set_offline_frc( itime, with_aks )  ![

    ! Read the saved physics at the time level implied by the global `frc_time`
    ! flag and install it into the ocean state.
    !
    ! itime : which slot of the state arrays to fill.  The tracer step needs
    !         the saved physics at n and n+1 (the corrector uses their mean),
    !         so the driver calls this for n and for n+1 each step, with the
    !         read time and itime set consistently.
    ! with_aks : also set AKs.  AKs has one slot (Akt(:,:,:,iTandS)), and the
    !         driver's second call (n+1) overwrites what the first (n) put there
    !         before anything reads it, so the driver asks for it at n on the
    !         first step only.
    !
    ! Temperature: only the surface level is interpolated in time and
    ! exchanged, into sst_frc(:,:,1,itime) and not into t: offline only the SST
    ! is used (piston velocity, evaporation), and temperature is not stepped
    ! (offline_step_mod).  Only that level of the record is read (nc_temp%klev;
    ! with PARALLEL_IO through the read decomposition '3Dtr', see init_offline_frc).

    implicit none
    integer(kind=4), intent(in) :: itime
    logical,         intent(in) :: with_aks

#ifdef PARALLEL_IO
    pio_file_is_open = 0
#endif

    ! --- free surface ------------------------------------------------------
    pio_gtype = '2Drr'
    call set_frc_data( nc_zeta, zeta(:,:,itime), 'r' )

    ! --- barotropic velocity ----------------------------------------------
    if (.not. offline_ubar_from_u) then
      pio_gtype = '2Dur'
      call set_frc_data( nc_ubar, ubar(:,:,itime), 'u' )
      pio_gtype = '2Dvr'
      call set_frc_data( nc_vbar, vbar(:,:,itime), 'v' )
    endif

    ! --- baroclinic velocity ----------------------------------------------
    ! gtype is required for the staggered fields: xi_u = xi_rho-1, so a u-grid
    ! variable read into a rho-width slice is silently misaligned.
    pio_gtype = '3Dur'
    call set_frc_data( nc_u, var3d=u(:,:,:,itime), gtype='u' )
    pio_gtype = '3Dvr'
    call set_frc_data( nc_v, var3d=v(:,:,:,itime), gtype='v' )

    ! --- vertical mixing for tracers --------------------------------------
    ! into the iTandS slot (the only one Akt has offline): the diffusivity
    ! step3d_t applies to all tracers beyond temp/salt
    if (with_aks) then
      pio_gtype = '3Dwr'              ! w-level read decomposition (nz+1 levels)
      call set_frc_data( nc_aks, var3d=akt(:,:,:,iTandS) )
    endif

    ! --- temperature (SST for the piston velocity) and optional salinity ---
    if (read_temp) then
      pio_gtype = '3Drr'              ! the reader switches to '3Dtr' for the one-level read
      call set_frc_data( nc_temp, var3d=sst_frc(:,:,:,itime) )
    endif
    if (offline_read_ts) then
      pio_gtype = '3Drr'
      call set_frc_data( nc_salt, var3d=t(:,:,:,itime,isalt) )
    endif

    ! --- halo exchange -----------------------------------------------------
    ! set_frc_data_surf exchanges internally; set_frc_data_3d does not.
    call exchange_xxx( u(:,:,:,itime), v(:,:,:,itime) )
    if (with_aks)        call exchange_xxx( akt(:,:,:,iTandS) )
    if (read_temp)       call exchange_xxx( sst_frc(:,:,1,itime) )
    if (offline_read_ts) call exchange_xxx( t(:,:,:,itime,isalt) )

#ifdef PARALLEL_IO
    if (pio_file_is_open == 1) then
      call PIO_closefile(pio_FileDesc)
    endif
    pio_file_is_open = 0
#endif

  end subroutine set_offline_frc  !]

!----------------------------------------------------------------------
  subroutine set_offline_swflx  ![

    ! The saved P - E (swflx, m/s, positive for rain) at the time level of the
    ! global `frc_time` flag, into surf_flux's swflx: the driver calls this where
    ! online set_forces would set it (at n, and at n+1/2 with '1/2 fwd').  The
    ! file's units were checked once at start-up (check_swflx_units, from init_offline_frc).

    implicit none

#ifdef PARALLEL_IO
    pio_file_is_open = 0
#endif
    pio_gtype = '2Drr'
    call set_frc_data( nc_swflx, swflx, 'r' )
#ifdef PARALLEL_IO
    if (pio_file_is_open == 1) then
      call PIO_closefile(pio_FileDesc)
    endif
    pio_file_is_open = 0
#endif

  end subroutine set_offline_swflx  !]

!----------------------------------------------------------------------
  subroutine init_offline_flux_cor  ![

    ! Allocate the correction buffers and check the correction file against
    ! the run: it must have been made for this dt (the per-step flux it
    ! replicates depends on dt), and its intervals are checked against the
    ! steps every step in set_offline_flux_cor.  Looks at every file in
    ! frcfiles holding du_cor0 and reads the global attribute dt, on rank 0.

    use netcdf, only: nf90_noerr, nf90_nowrite, nf90_open, nf90_close,&
    &nf90_inq_varid, nf90_get_att, nf90_global, nf90_inquire_attribute
    use roms_read_write, only: frcfiles, max_frc
    use scalars, only: dt
    use param, only: mynode, ocean_grid_comm
    use mpi_f08, only: mpi_bcast, mpi_double_precision, mpi_integer, mpi_character
    implicit none
    character(len=21)  :: sr_name = "init_offline_flux_cor"
    integer(kind=4)    :: ifile, ncid, vid, ierr, nfound, alen, src_state
    real(kind=8)       :: dt_file
    character(len=1024) :: msg, fname
    character(len=1024) :: swflx_source

    ! src_state: the file's global attribute swflx_source, 0 absent, 1 'none' (no
    ! saved swflx was subtracted: made for P - E = 0), 2 'saved:NAME' (the saved
    ! source subtracted), 3 any other value (make_flux_cor.py writes only the two)
    nfound = 0 ; dt_file = -1._8 ; fname = '' ; src_state = 0 ; swflx_source = ''
    if (mynode == 0) then
      do ifile=1,max_frc
        ierr = nf90_open(frcfiles(ifile), nf90_nowrite, ncid)
        if (ierr /= nf90_noerr) cycle
        ierr = nf90_inq_varid(ncid, nc_cu0%vname, vid)
        if (ierr == nf90_noerr) then
          nfound = nfound + 1
          fname = frcfiles(ifile)
          ierr = nf90_get_att(ncid, nf90_global, 'dt', dt_file)
          if (ierr /= nf90_noerr) dt_file = -1._8
          ierr = nf90_inquire_attribute(ncid, nf90_global, 'swflx_source', len=alen)
          if (ierr == nf90_noerr) then
            src_state = 3
            if (alen > len(swflx_source)) then
              swflx_source = '(longer than 1024 characters)'
            elseif (alen > 0) then
              ierr = nf90_get_att(ncid, nf90_global, 'swflx_source', swflx_source)
              if (ierr /= nf90_noerr) then
                swflx_source = '(unreadable)'
              elseif (swflx_source == 'none') then
                src_state = 1
              elseif (swflx_source(1:6) == 'saved:') then
                src_state = 2
              endif
            endif
          endif
        endif
        ierr = nf90_close(ncid)
      enddo
    endif
    call MPI_Bcast(nfound,1,MPI_INTEGER,0,ocean_grid_comm,ierr)
    call MPI_Bcast(dt_file,1,MPI_DOUBLE_PRECISION,0,ocean_grid_comm,ierr)
    call MPI_Bcast(src_state,1,MPI_INTEGER,0,ocean_grid_comm,ierr)
    call MPI_Bcast(swflx_source,len(swflx_source),MPI_CHARACTER,0,ocean_grid_comm,ierr)
    call MPI_Bcast(fname,len(fname),MPI_CHARACTER,0,ocean_grid_comm,ierr)

    if (nfound /= 1) then
      write(msg,'(A,I0,A)') 'offline_flux_cor needs exactly one file in frcfiles with '//&
      &trim(nc_cu0%vname)//', found ', nfound, ' (make it with make_flux_cor.py)'
      call error_log%raise_global(context='offline_frc/'//sr_name, info=trim(msg))
    elseif (abs(dt_file - dt) > 1.e-6_8) then
      write(msg,'(A,F12.3,A,F12.3,A)') 'the flux correction file was made for dt =', dt_file,&
      &' s (global attribute dt) but the run has dt =', dt, ' s'
      call error_log%raise_global(context='offline_frc/'//sr_name, info=trim(msg))
    endif
    if (nfound == 1) then
      ! the correction is consistent only with the P - E it was made for (saved swflx, or none)
      if (src_state == 3) then
        write(msg,'(A)') 'the flux correction file '//trim(fname)//' has swflx_source = '''//trim(swflx_source)//&
        &''': the attribute must be ''none'' or ''saved:NAME'' (as make_flux_cor.py writes it)'
        call error_log%raise_global(context='offline_frc/'//sr_name, info=trim(msg))
      elseif (src_state == 1 .and. offline_read_swflx) then
        write(msg,'(A)') 'the flux correction file '//trim(fname)//' states swflx_source = ''none'' (made for P - E = 0)'//&
        &' but offline_read_swflx = .true.: set offline_read_swflx = .false., or remake the correction with the saved swflx'
        call error_log%raise_global(context='offline_frc/'//sr_name, info=trim(msg))
      elseif (src_state == 2 .and. .not. offline_read_swflx) then
        write(msg,'(A)') 'the flux correction file '//trim(fname)//' states swflx_source = '''//trim(swflx_source)//&
        &''' (made with a saved swflx subtracted) but offline_read_swflx = .false.: set offline_read_swflx = .true.'//&
        &' (with offline_bulk_frc = .false.), or remake the correction without a saved swflx'
        call error_log%raise_global(context='offline_frc/'//sr_name, info=trim(msg))
      endif
    endif
    call error_log%abort_check()
    if (mynode == 0) write(*,'(/7x,A,F10.3,A)') 'offline_flux_cor: '//trim(fname)//', dt =', dt_file, ' s'
    if (mynode == 0) then
      if (src_state == 0) then
        write(*,'(7x,A)') 'offline_flux_cor: note: the file does not state the P - E it was made for '//&
        &'(global attribute swflx_source), so it is not checked against offline_read_swflx'
      else
        write(*,'(7x,A)') 'offline_flux_cor: swflx_source = '//trim(swflx_source)
      endif
    endif

    allocate( nc_cu0%vdata(GLOBAL_2D_ARRAY,2), nc_cu1%vdata(GLOBAL_2D_ARRAY,2),&
    &         nc_cu2%vdata(GLOBAL_2D_ARRAY,2) )
    allocate( nc_cv0%vdata(GLOBAL_2D_ARRAY,2), nc_cv1%vdata(GLOBAL_2D_ARRAY,2),&
    &         nc_cv2%vdata(GLOBAL_2D_ARRAY,2) )
    allocate( cu0(GLOBAL_2D_ARRAY), cu1(GLOBAL_2D_ARRAY), cu2(GLOBAL_2D_ARRAY) )
    allocate( cv0(GLOBAL_2D_ARRAY), cv1(GLOBAL_2D_ARRAY), cv2(GLOBAL_2D_ARRAY) )
    cu0 = 0._8 ; cu1 = 0._8 ; cu2 = 0._8 ; cv0 = 0._8 ; cv1 = 0._8 ; cv2 = 0._8

  end subroutine init_offline_flux_cor  !]

!----------------------------------------------------------------------
  subroutine set_offline_flux_cor( du_cor, dv_cor )  ![

    ! The barotropic flux correction of the step that starts at tdays:
    ! du_cor = du_cor0 + s*(du_cor1 + s*du_cor2) with s the step's midpoint in
    ! its correction interval, (m + 1/2)/M for the m-th of the interval's M
    ! steps.  s is computed from step counts, not from the model time, so it is
    ! exactly the s the correction was made with.  Stops unless the step lies
    ! inside one interval and the interval holds a whole number of steps.

    use roms_read_write, only: frc_time
    use scalars, only: dt, tdays, sec2day
    implicit none
    real(kind=8), intent(out) :: du_cor(GLOBAL_2D_ARRAY), dv_cor(GLOBAL_2D_ARRAY)
    character(len=20)  :: sr_name = "set_offline_flux_cor"
    real(kind=8)       :: t1, t2, xm, xmm, s
    integer(kind=4)    :: m, mm_steps
    character(len=512) :: msg
    character(len=16)  :: frc_time_saved

    frc_time_saved = frc_time
    frc_time = '1/2 fwd'           ! the record holding the step's midpoint

#ifdef PARALLEL_IO
    pio_file_is_open = 0
#endif
    call set_frc_data( nc_cu0, cu0, 'u' )
    call set_frc_data( nc_cu1, cu1, 'u' )
    call set_frc_data( nc_cu2, cu2, 'u' )
    call set_frc_data( nc_cv0, cv0, 'v' )
    call set_frc_data( nc_cv1, cv1, 'v' )
    call set_frc_data( nc_cv2, cv2, 'v' )
#ifdef PARALLEL_IO
    if (pio_file_is_open == 1) then
      call PIO_closefile(pio_FileDesc)
    endif
    pio_file_is_open = 0
#endif
    frc_time = frc_time_saved

    ! step index within the interval, and the interval length, in steps
    t1 = nc_cu0%times(nc_cu0%it1) ; t2 = nc_cu0%times(nc_cu0%it2)   ! days
    xm  = (tdays - t1)/(dt*sec2day)
    xmm = (t2 - t1)/(dt*sec2day)
    m = nint(xm) ; mm_steps = nint(xmm)
    if (abs(xm - m) > 1.e-6_8 .or. abs(xmm - mm_steps) > 1.e-6_8 .or.&
    &   m < 0 .or. m >= mm_steps) then
      write(msg,'(A,F16.6,A,2F16.6,A)') 'the step starting at tdays =', tdays,&
      &' is not a whole step inside the correction interval [', t1, t2,&
      &'] (days): the correction file does not match this run''s start time or dt'
      call error_log%raise_global(context='offline_frc/'//sr_name, info=trim(msg))
    endif
    call error_log%abort_check()

    s = (dble(m) + 0.5_8)/dble(mm_steps)
    du_cor = cu0 + s*(cu1 + s*cu2)
    dv_cor = cv0 + s*(cv1 + s*cv2)

  end subroutine set_offline_flux_cor  !]

!----------------------------------------------------------------------
  subroutine init_offline_step_fields  ![

    ! Allocate the one-record buffers of the per-step fields and check the files
    ! against the run, so that it does not fail hours in: the eight variables and their
    ! time variable must be in frcfiles, the file written with the run's dt (global
    ! attribute dt), the files in time order, and records at the start of the first and of the last step.
    ! Looks at every file in frcfiles holding FlxU_pred; reads on rank 0.

    use netcdf, only: nf90_noerr, nf90_nowrite, nf90_open, nf90_close,&
    &nf90_inq_varid, nf90_inquire_variable, nf90_inquire_dimension, nf90_get_var,&
    &nf90_get_att, nf90_global
    use roms_read_write, only: frcfiles, max_frc, time_scale_to_days
    use scalars, only: start_time, dt, ntimes
    use param, only: mynode, ocean_grid_comm
    use mpi_f08, only: mpi_bcast, mpi_double_precision, mpi_integer, mpi_character
    implicit none
    character(len=24)  :: sr_name = "init_offline_step_fields"
    character(len=10)  :: vn(8) = [character(len=10) :: 'FlxU_pred','FlxV_pred','AKs_pred','FlxU_corr','FlxV_corr','AKs_corr',&
    &                                                  'swflx_pred','swflx_corr']
    integer(kind=4)    :: ifile, ncid, vid, tid, ierr, k, nrec
    integer(kind=4)    :: nvar(8)              ! files holding each variable
    integer(kind=4)    :: flag(3)              ! files without the time variable, with another dt, out of time order
    integer(kind=4)    :: found(2)             ! a record at the first, at the last step's start
    integer(kind=4), dimension(1) :: dimids
    real(kind=8), allocatable :: tvals(:)
    real(kind=8)       :: tscale, dt_file, t_first, t_last, tol, prev_first
    character(len=1024) :: msg, fname

    nvar = 0 ; flag = 0 ; found = 0 ; dt_file = -1._8 ; fname = '' ; prev_first = -huge(1._8)
    t_first = start_time
    t_last  = start_time + dt*dble(ntimes-1)
    tol = 0.25_8*dt

    if (mynode == 0) then
      do ifile=1,max_frc
        ierr = nf90_open(frcfiles(ifile), nf90_nowrite, ncid)
        if (ierr /= nf90_noerr) cycle
        do k=1,8
          if (nf90_inq_varid(ncid, trim(vn(k)), vid) == nf90_noerr) nvar(k) = nvar(k) + 1
        enddo
        if (nf90_inq_varid(ncid, trim(vn(1)), vid) == nf90_noerr) then
          if (fname == '') fname = frcfiles(ifile)
          if (nf90_get_att(ncid, nf90_global, 'dt', dt_file) /= nf90_noerr) dt_file = -1._8
          if (abs(dt_file - dt) > 1.e-6_8) flag(2) = flag(2) + 1
          if (nf90_inq_varid(ncid, step_tname, tid) /= nf90_noerr) then
            flag(1) = flag(1) + 1
          else
            ierr = nf90_inquire_variable(ncid, tid, dimids=dimids)
            ierr = nf90_inquire_dimension(ncid, dimids(1), len=nrec)
            if (nrec > 0) then
              allocate(tvals(nrec))
              ierr = nf90_get_var(ncid, tid, tvals)
              tscale = time_scale_to_days(ncid, tid, step_tname, frcfiles(ifile))*86400._8
              tvals = tvals*tscale
              if (any(abs(tvals - t_first) <= tol)) found(1) = 1
              if (any(abs(tvals - t_last)  <= tol)) found(2) = 1
              ! the reader scans the files in frcfiles order: each must start later than the one before
              ! (records repeated at a boundary, as after a restart, are fine: the earlier file's are used)
              if (minval(tvals) <= prev_first) flag(3) = flag(3) + 1
              prev_first = minval(tvals)
              deallocate(tvals)
            endif
          endif
        endif
        ierr = nf90_close(ncid)
      enddo
    endif
    call MPI_Bcast(nvar,8,MPI_INTEGER,0,ocean_grid_comm,ierr)
    call MPI_Bcast(flag,3,MPI_INTEGER,0,ocean_grid_comm,ierr)
    call MPI_Bcast(found,2,MPI_INTEGER,0,ocean_grid_comm,ierr)
    call MPI_Bcast(dt_file,1,MPI_DOUBLE_PRECISION,0,ocean_grid_comm,ierr)
    call MPI_Bcast(fname,len(fname),MPI_CHARACTER,0,ocean_grid_comm,ierr)

    do k=1,8
      if (nvar(k) == 0) then
        write(msg,'(A)') 'no file in frcfiles holds '''//trim(vn(k))//''': offline_read_step_fields needs the eight '//&
        &'fields of the online run''s wrt_offline_step (OFFLINE_STEP_OUTPUT_SETTINGS)'
        call error_log%raise_global(context='offline_frc/'//sr_name, info=trim(msg))
      endif
    enddo
    if (nvar(1) > 0) then
      if (flag(1) > 0) then
        write(msg,'(A)') 'a file in frcfiles holding FlxU_pred has no time variable '''//step_tname//''''
        call error_log%raise_global(context='offline_frc/'//sr_name, info=trim(msg))
      elseif (flag(3) > 0) then
        write(msg,'(A)') 'the per-step files in frcfiles (holding FlxU_pred) are not in time order: '//&
        &'list them in time order, earliest first'
        call error_log%raise_global(context='offline_frc/'//sr_name, info=trim(msg))
      elseif (flag(2) > 0) then
        write(msg,'(A,F12.3,A,F12.3,A)') 'a per-step file in frcfiles was written with dt =', dt_file,&
        &' s (global attribute dt, -1 if absent) but the run has dt =', dt, ' s'
        call error_log%raise_global(context='offline_frc/'//sr_name, info=trim(msg))
      else
        if (found(1) == 0) then
          write(msg,'(A,F14.1,A)') 'no per-step record at the start of the first step, t =', t_first,&
          &' s (offstep_time): the files must hold a record for every step start of the run'
          call error_log%raise_global(context='offline_frc/'//sr_name, info=trim(msg))
        endif
        if (found(2) == 0) then
          write(msg,'(A,F14.1,A)') 'no per-step record at the start of the last step, t =', t_last,&
          &' s (offstep_time): the files must hold a record for every step start of the run'
          call error_log%raise_global(context='offline_frc/'//sr_name, info=trim(msg))
        endif
      endif
    endif
    call error_log%abort_check()
    if (mynode == 0) write(*,'(/7x,A,F10.3,A)') 'offline_read_step_fields: '//trim(fname)//', dt =', dt_file, ' s'

    allocate( nc_fu_p%vdata(GLOBAL_2D_ARRAY,nz,1),   nc_fu_c%vdata(GLOBAL_2D_ARRAY,nz,1) )
    allocate( nc_fv_p%vdata(GLOBAL_2D_ARRAY,nz,1),   nc_fv_c%vdata(GLOBAL_2D_ARRAY,nz,1) )
    allocate( nc_ak_p%vdata(GLOBAL_2D_ARRAY,nz+1,1), nc_ak_c%vdata(GLOBAL_2D_ARRAY,nz+1,1) )
    nc_fu_p%vdata = 0._8 ; nc_fu_c%vdata = 0._8
    nc_fv_p%vdata = 0._8 ; nc_fv_c%vdata = 0._8
    nc_ak_p%vdata = 0._8 ; nc_ak_c%vdata = 0._8
    allocate( nc_sw_p%vdata(GLOBAL_2D_ARRAY,1), nc_sw_c%vdata(GLOBAL_2D_ARRAY,1) )
    nc_sw_p%vdata = 0._8 ; nc_sw_c%vdata = 0._8

  end subroutine init_offline_step_fields  !]

!----------------------------------------------------------------------
  subroutine set_offline_step_pred  ![

    ! The predictor's FlxU, FlxV and AKs (Akt(:,:,:,iTandS)) and P - E (swflx) of the step that
    ! starts at tdays, in place of offline_flx, the read AKs and the driver's P - E for omega and
    ! pre_step3d. Called before omega.

    implicit none

    call read_step_fields( nc_fu_p, nc_fv_p, nc_ak_p, nc_sw_p )

  end subroutine set_offline_step_pred  !]

!----------------------------------------------------------------------
  subroutine set_offline_step_corr  ![

    ! The corrector's FlxU, FlxV, AKs and P - E of the step that starts at tdays, in place of
    ! offline_flx (at the half-step velocity), the read AKs and the driver's P - E at n+1/2. Called
    ! after the corrector's forcing reads, which recompute swflx, and before offline_zeta_new.

    implicit none

    call read_step_fields( nc_fu_c, nc_fv_c, nc_ak_c, nc_sw_c )

  end subroutine set_offline_step_corr  !]

!----------------------------------------------------------------------
  subroutine read_step_fields( nc_fu, nc_fv, nc_ak, nc_sw )  ![

    ! Read the step's record of three fields into FlxU, FlxV and Akt(:,:,:,iTandS), then exchange
    ! the halos (set_frc_step_record does not), and its P - E into swflx (exchanged by its reader).

    implicit none
    type (ncforce3d), intent(inout) :: nc_fu, nc_fv, nc_ak
    type (ncforce),   intent(inout) :: nc_sw

#ifdef PARALLEL_IO
    pio_file_is_open = 0
#endif
    pio_gtype = '3Dur'
    call set_frc_step_record( nc_fu, FlxU, 'u' )
    pio_gtype = '3Dvr'
    call set_frc_step_record( nc_fv, FlxV, 'v' )
    pio_gtype = '3Dwr'
    call set_frc_step_record( nc_ak, akt(:,:,:,iTandS) )

    call exchange_xxx( FlxU, FlxV )
    call exchange_xxx( akt(:,:,:,iTandS) )
    call set_frc_step_record_2d( nc_sw, swflx, 'r' )

#ifdef PARALLEL_IO
    if (pio_file_is_open == 1) then
      call PIO_closefile(pio_FileDesc)
    endif
    pio_file_is_open = 0
#endif

  end subroutine read_step_fields  !]

end module offline_frc
