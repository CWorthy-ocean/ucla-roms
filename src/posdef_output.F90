module posdef_output
  ! 3-D output of the positivity-only limiter's activity (posdef_output_3d
  ! in TRACER_ADVECTION_SETTINGS; see tracer_adv_mod): file <root>_posdef,
  ! one record per output_period_posdef, nrpf_posdef records per file. Each
  ! record holds, per output tracer and cell, over the steps of its period:
  !   <tracer>_limfrac    fraction of the advection steps with R < 1
  !   <tracer>_lim1mR     mean of 1-R (0: never limited, 1: always emptied)
  !   <tracer>_limempty   fraction of the steps the cell entered with
  !                       content <= 0
  ! With wimp_output_3d, at the interior w-points (k = 1..nz-1; k = 0 and nz
  ! are 0), over the corrector steps (We, Wi of omega as used by step3d_t):
  !   wimp_frac           mean of |Wi|/(|We|+|Wi|), 0 where both are 0
  !   wimp_on             fraction of the steps with Wi /= 0 (beyond the
  !                       rounding residue of the split, 1e-10 of the flux)
  ! ocean_time is the middle of the period, avg_begin_time/avg_end_time its
  ! ends. The sums are reset after each write. File handling as in
  ! random_output (PARALLEL_IO: one file written by PIO; otherwise one file
  ! per rank, for ncjoin).

#include "set_global_definitions.h"

  use param, only: max_name_size, mynode, ocean_grid_comm
  use dimensions, only: i0, i1, j0, j1, nx, ny, nz, ds_xr, ds_yr, ds_zr, ds_zw
  use roms_read_write, only: dn_tm, dn_xr, dn_yr, dn_zr, dn_zw, create_file, def_avg_window_times
  use ocean_vars, only: We, Wi
  use nc_read_write, only: nccreate, ncwrite, nc_set_record_nofill
  use netcdf, only: nf90_noerr, nf90_write, nf90_open, nf90_put_att, nf90_close,&
  &nf90_double, nf90_def_var_fill, nf90_redef
  use scalars, only: dt, iic, tdays, time
  use tracers, only: t_vname
  use error_handling_mod, only: error_log
  use pio_roms, only: pio_gtype
  use tracer_adv_mod, only: posdef_output_3d, output_period_posdef, nrpf_posdef, wimp_output_3d,&
  &npd, pd_trc, pd_nstep, pd_frac, pd_1mr, pd_empty
#ifdef PARALLEL_IO
  use pio_roms, only: pio_FileDesc, pio_open_or_abort
  use pio, only : PIO_closefile, PIO_write
#endif
#ifdef MPI
  use mpi_f08, only: MPI_CHARACTER, mpi_bcast, mpi_barrier
#endif
  implicit none
  private

  public :: wrt_posdef, accum_wimp

  character(len=13) :: module_name = "posdef_output"
  real(kind=8)    :: output_time = 0
  integer(kind=4) :: record = -1           ! < 0: no file yet
  ! wimp_output_3d: corrector steps since the last write and, per w-point,
  ! the sums of |Wi|/(|We|+|Wi|) and of (Wi /= 0)
  integer(kind=8) :: wimp_nstep = 0
  real(kind=8), allocatable :: wimp_fsum(:,:,:), wimp_osum(:,:,:)

contains

!----------------------------------------------------------------------
  subroutine def_vars_posdef(ncid)
    integer(kind=4), intent(in) :: ncid
    integer(kind=4) :: ierr, varid, n
    character(len=64) :: vn
    character(len=11), parameter :: sfx(3) = [character(len=11) :: '_limfrac', '_lim1mR', '_limempty']
    character(len=80), parameter :: lname(3) = [character(len=80) ::&
    &'fraction of advection steps with positivity limiter factor R < 1',&
    &'mean of 1-R, positivity limiter factor R (advection)',&
    &'fraction of advection steps entered with content <= 0']
    integer(kind=4) :: m

    call def_avg_window_times(ncid)
    if (wimp_output_3d) then
      varid = nccreate(ncid, 'wimp_frac', (/dn_xr,dn_yr,dn_zw,dn_tm/), (/ds_xr,ds_yr,ds_zw,0/), nf90_double)
      ierr = nf90_put_att(ncid, varid, 'long_name', 'mean implicit share of the vertical transport, |Wi|/(|We|+|Wi|)')
      ierr = nf90_put_att(ncid, varid, 'units', '1')
      ierr = nf90_def_var_fill(ncid, varid, 1, 0._8)
      varid = nccreate(ncid, 'wimp_on', (/dn_xr,dn_yr,dn_zw,dn_tm/), (/ds_xr,ds_yr,ds_zw,0/), nf90_double)
      ierr = nf90_put_att(ncid, varid, 'long_name', 'fraction of steps with implicit vertical transport (Wi /= 0)')
      ierr = nf90_put_att(ncid, varid, 'units', '1')
      ierr = nf90_def_var_fill(ncid, varid, 1, 0._8)
    endif
    do n = 1, npd
      do m = 1, 3
        vn = trim(t_vname(pd_trc(n)))//trim(sfx(m))
        varid = nccreate(ncid, trim(vn), (/dn_xr,dn_yr,dn_zr,dn_tm/), (/ds_xr,ds_yr,ds_zr,0/), nf90_double)
        ierr = nf90_put_att(ncid, varid, 'long_name', trim(t_vname(pd_trc(n)))//': '//trim(lname(m)))
        ierr = nf90_put_att(ncid, varid, 'units', '1')
        ierr = nf90_def_var_fill(ncid, varid, 1, 0._8)   ! no fill: 0 is a valid value
      enddo
    enddo

  end subroutine def_vars_posdef

!----------------------------------------------------------------------
  subroutine accum_wimp
    ! wimp_output_3d: add this step's We, Wi (from omega, before step3d_t)
    integer(kind=4) :: i, j, k
    real(kind=8) :: a
    ! In the explicit range omega computes We = Wi*c/c, which leaves a
    ! rounding residue in Wi (~1e-16 of the flux): that is not implicit
    real(kind=8), parameter :: wimp_tiny = 1.e-10_8

    if (.not. wimp_output_3d) return
    if (.not. allocated(wimp_fsum)) then
      allocate(wimp_fsum(0:nx+1,0:ny+1,0:nz), wimp_osum(0:nx+1,0:ny+1,0:nz))
      wimp_fsum = 0._8; wimp_osum = 0._8
    endif
    wimp_nstep = wimp_nstep + 1
    do k = 1, nz-1
      do j = 1, ny
        do i = 1, nx
          a = abs(We(i,j,k)) + abs(Wi(i,j,k))
          if (abs(Wi(i,j,k)) > wimp_tiny*a) then
            wimp_fsum(i,j,k) = wimp_fsum(i,j,k) + abs(Wi(i,j,k))/a
            wimp_osum(i,j,k) = wimp_osum(i,j,k) + 1._8
          endif
        enddo
      enddo
    enddo

  end subroutine accum_wimp

!----------------------------------------------------------------------
  subroutine wrt_posdef
    ! Call once per step, after the step. Writes a record at the end of
    ! each output period and resets the sums.
    character(len=10) :: sr_name = "wrt_posdef"
    character(len=max_name_size), save :: fname
    integer(kind=4) :: ncid, ierr, n
    real(kind=8) :: tbeg
    real(kind=8), allocatable :: w(:,:,:)

    if (.not. (posdef_output_3d .or. wimp_output_3d)) return
    output_time = output_time + dt
    if (output_time < output_period_posdef) return
    tbeg = time - output_time

    if (record < 0 .or. record == nrpf_posdef) then
#ifdef PARALLEL_IO
      if (mynode == 0) then
        call create_file('_posdef', fname, nonode=.true.)
        ierr = nf90_open(fname, nf90_write, ncid)
        ierr = nf90_redef(ncid)
        call def_vars_posdef(ncid)
        ierr = nf90_close(ncid)
      endif
      call mpi_bcast(fname, max_name_size, MPI_CHARACTER, 0, ocean_grid_comm, ierr)
      call mpi_barrier(ocean_grid_comm, ierr)
#else
      call create_file('_posdef', fname)
      ierr = nf90_open(fname, nf90_write, ncid)
      ierr = nf90_redef(ncid)
      call def_vars_posdef(ncid)
      ierr = nf90_close(ncid)
#endif
      record = 0
    endif
    record = record + 1

#ifdef PARALLEL_IO
    if (mynode == 0) then
#endif
      ierr = nf90_open(fname, nf90_write, ncid)
      if (ierr /= nf90_noerr) then
        call error_log%check_netcdf_status(netcdf_status=ierr,&
        &info="error opening "//fname, context=module_name//"/"//sr_name)
      end if
      call nc_set_record_nofill(ncid)
      call ncwrite(ncid, 'ocean_time', (/0.5_8*(tbeg + time)/), (/record/))
      call ncwrite(ncid, 'avg_begin_time', (/tbeg/), (/record/))
      call ncwrite(ncid, 'avg_end_time', (/time/), (/record/))
#ifdef PARALLEL_IO
      ierr = nf90_close(ncid)
    endif
    call mpi_barrier(ocean_grid_comm, ierr)
    call pio_open_or_abort(trim(fname), module_name//"/"//sr_name, PIO_write)
#endif

    if (wimp_output_3d .and. wimp_nstep > 0) then
      allocate(w(i0:i1,j0:j1,0:nz))
      pio_gtype = '3Dww'
      w = wimp_fsum(i0:i1,j0:j1,:)/real(wimp_nstep, 8)
      call ncwrite(ncid, 'wimp_frac', w, (/1,1,1,record/), .true.)
      w = wimp_osum(i0:i1,j0:j1,:)/real(wimp_nstep, 8)
      call ncwrite(ncid, 'wimp_on', w, (/1,1,1,record/), .true.)
      deallocate(w)
      wimp_fsum = 0._8; wimp_osum = 0._8; wimp_nstep = 0
    endif

    allocate(w(i0:i1,j0:j1,nz))
    pio_gtype = '3Drw'
    do n = 1, npd
      if (pd_nstep(n) == 0) cycle
      w = pd_frac(i0:i1,j0:j1,:,n)/real(pd_nstep(n), 8)
      call ncwrite(ncid, trim(t_vname(pd_trc(n)))//'_limfrac', w, (/1,1,1,record/), .true.)
      w = pd_1mr(i0:i1,j0:j1,:,n)/real(pd_nstep(n), 8)
      call ncwrite(ncid, trim(t_vname(pd_trc(n)))//'_lim1mR', w, (/1,1,1,record/), .true.)
      w = pd_empty(i0:i1,j0:j1,:,n)/real(pd_nstep(n), 8)
      call ncwrite(ncid, trim(t_vname(pd_trc(n)))//'_limempty', w, (/1,1,1,record/), .true.)
    enddo

#ifdef PARALLEL_IO
    call PIO_closefile(pio_FileDesc)
#else
    ierr = nf90_close(ncid)
#endif

    if (npd > 0) then
      pd_frac = 0._8; pd_1mr = 0._8; pd_empty = 0._8; pd_nstep = 0
    endif
    output_time = 0
    if (mynode == 0) then
      write(*,'(7x,A,1x,F11.4,2x,A,I7,1x,A,I4)') 'wrt_posdef :: wrote posdef limiter, tdays =',&
      &tdays, 'step =', iic, 'rec =', record
    endif
    call error_log%abort_check()

  end subroutine wrt_posdef

end module posdef_output
