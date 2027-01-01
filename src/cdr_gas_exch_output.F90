module cdr_gas_exch_output
  ! Output module for surface carbonate sensitivities used in CDR gas exchange:
  !   ddic_dco2 (beta = dDIC/dCO2) and ddic_dalk (eta = dDIC/dALK).
  ! Analogous to cdr_lite_output.F90, but focused only on beta/eta.

#include "set_global_definitions.h"

#ifdef MARBL
  use namelist_open_mod, only: open_namelist_file, check_nml_needs_marbl
  use tracers, only: t_vname
  use param, only: itemp, isalt, nt, max_name_size, use_marbl
  use marbl_driver, only: iALK_alt, iDIC_alt
  use bgc_shared_vars, only: t, mynode, lm, mm
  use dimensions, only: i0, i1, j0, j1, nz, eta_rho, xi_rho
  use roms_read_write, only:&
 &     dn_tm, dn_xr, dn_yr,&
 &     create_file, sec2date
  use nc_read_write, only: nccreate, ncwrite, nc_set_record_nofill, nc_fill_record
  use netcdf, only:&
 &     nf90_noerr, nf90_write, nf90_double, nf90_open,&
 &     nf90_put_att, nf90_close, nf90_redef, nf90_enddef
  use scalars, only: iic, nnew, tdays, time, dt, sec2day
  use grid, only: rmask
  use error_handling_mod, only: error_log
  use carbonate_sensitivity, only: compute_surface_beta_eta
#ifdef PARALLEL_IO
  use pio_roms, only: pio_FileDesc, pio_IoSystem, pio_type, pio_gtype
  use pio_roms, only: pio_out_nc4, pio_out_open, pio_out_close, pio_nc4_def_chunking
  use pio, only: PIO_openfile, PIO_closefile, PIO_write
  use param, only: ocean_grid_comm
  use mpi_f08, only: MPI_Bcast, MPI_Barrier, MPI_CHARACTER
#endif
  implicit none

  private

  real(kind=8), public    :: output_period_cdr_gas = 3600
  integer(kind=4), public :: nrpf_cdr_gas = 4
  logical, public :: wrt_cdr_gas_avg = .false., cdr_gas_monthly_averages = .false.,&
  &do_cdr_gas_exch_output = .false.
  namelist /CDR_GAS_EXCH_OUTPUT_SETTINGS/ output_period_cdr_gas, nrpf_cdr_gas,&
  &wrt_cdr_gas_avg, cdr_gas_monthly_averages, do_cdr_gas_exch_output

  character(len=20) :: module_name = "cdr_gas_exch_output"
  real(kind=8)    :: output_time = 0
  integer(kind=4) :: record = 0           ! netCDF record in the current file (0: no file yet)
  integer(kind=4) :: periodic_in_file = 0  ! periodic (non-bracket) records in the current file
  real(kind=8) :: last_record_days = -huge(1._8)  ! forcing time of the last record written
  integer(kind=4),dimension(6) :: date
  integer(kind=4) :: month_at_prev_timestep
  real(kind=8) :: avg_begin_time
  integer(kind=4) :: navg = 0

  integer(kind=4) :: iPO4, iSiO3

  ! Interior (i0:i1,j0:j1) only: these are never exchanged.
  real(kind=8), allocatable :: ddic_dco2_tmp(:,:)   ! beta to write
  real(kind=8), allocatable :: ddic_dalk_tmp(:,:)   ! eta to write
  ! Averaging state, accumulated over the steps where the solve succeeded:
  real(kind=8), allocatable :: sum_inv_beta(:,:)    ! sum of 1/beta
  real(kind=8), allocatable :: sum_eta_inv_beta(:,:)! sum of eta/beta
  integer(kind=4), allocatable :: navg_ok(:,:)      ! number of valid steps

  type CdrGasOutputVariable
    character(len=32)              :: name
    character(len=32), dimension(4) :: dimnames = ''
    integer(kind=4), dimension(4)   :: dimsizes = 0
    character(len=128)             :: long_name
    character(len=32)              :: units
  end type CdrGasOutputVariable

  type(CdrGasOutputVariable), allocatable, save :: cdr_gas_varlist(:)

  public :: wrt_cdr_gas, wrt_cdr_gas_final, init_cdr_gas_exch_output
  public :: read_cdr_gas_exch_output_nml

contains

  subroutine read_cdr_gas_exch_output_nml
    use, intrinsic :: iso_fortran_env, only: iostat_end
    integer(kind=4) :: namelist_unit, ios
    character(len=512) :: msg = ""
    character(len=28) :: sr_name = "read_cdr_gas_exch_output_nml"
    call open_namelist_file(namelist_unit)
    rewind(namelist_unit)
    read (unit=namelist_unit, nml=CDR_GAS_EXCH_OUTPUT_SETTINGS, iostat=ios, iomsg=msg)
    if (ios /= 0 .and. ios /= iostat_end) then
      call error_log%raise_global(&
      &context=module_name//'/'//sr_name, info=&
      &'could not read CDR_GAS_EXCH_OUTPUT_SETTINGS section of namelist file: '//trim(msg))
    end if
    close(namelist_unit)
    call check_nml_needs_marbl('CDR_GAS_EXCH_OUTPUT_SETTINGS', 'do_cdr_gas_exch_output',&
    &do_cdr_gas_exch_output, use_marbl, module_name//'/'//sr_name)
    if (.not. use_marbl) do_cdr_gas_exch_output = .false.
  end subroutine read_cdr_gas_exch_output_nml

  subroutine add_cdr_gas_output_variable(list, name, dimnames, dims,&
  &long_name, units)
    type(CdrGasOutputVariable), allocatable, intent(inout) :: list(:)
    character(len=*), intent(in) :: name, long_name, units
    character(len=*), dimension(:), intent(in) :: dimnames
    integer(kind=4), dimension(:), intent(in) :: dims
    type(CdrGasOutputVariable), allocatable :: tmp(:)
    integer(kind=4) :: n, nd
    n = size(list)
    allocate(tmp(n+1))
    if (n .gt. 0) tmp(1:n) = list
    tmp(n+1)%name = name
    tmp(n+1)%long_name = long_name
    tmp(n+1)%units = units
    tmp(n+1)%dimnames = ''
    tmp(n+1)%dimsizes = 0
    nd = size(dimnames)
    tmp(n+1)%dimnames(1:nd) = dimnames
    nd = size(dims)
    tmp(n+1)%dimsizes(1:nd) = dims
    call move_alloc(tmp, list)
  end subroutine add_cdr_gas_output_variable

  subroutine define_cdr_gas_output_variables
    if (.not. allocated(cdr_gas_varlist)) allocate(cdr_gas_varlist(0))

    call add_cdr_gas_output_variable(cdr_gas_varlist, 'avg_begin_time',&
    &(/dn_tm/), (/0/),&
    &'Time at beginning of averaging period','seconds')
    call add_cdr_gas_output_variable(cdr_gas_varlist, 'avg_end_time',&
    &(/dn_tm/), (/0/),&
    &'Time at end of averaging period','seconds')

    if (wrt_cdr_gas_avg) then
      ! Averaged records reproduce the window-mean gas exchange coefficients
      ! 1/beta and eta/beta (see calc_average); bracket records are
      ! instantaneous.
      call add_cdr_gas_output_variable(cdr_gas_varlist, 'ddic_dco2',&
      &(/dn_xr,dn_yr,dn_tm/), (/xi_rho,eta_rho,0/),&
      &'surface carbonate sensitivity beta = dDIC/dCO2 (ALT_CO2); '//&
      &'averaged records: 1/<1/beta> over the window',&
      &'nondimensional')
      call add_cdr_gas_output_variable(cdr_gas_varlist, 'ddic_dalk',&
      &(/dn_xr,dn_yr,dn_tm/), (/xi_rho,eta_rho,0/),&
      &'surface carbonate sensitivity eta = dDIC/dALK (ALT_CO2); '//&
      &'averaged records: <eta/beta>/<1/beta> over the window',&
      &'nondimensional')
    else
      call add_cdr_gas_output_variable(cdr_gas_varlist, 'ddic_dco2',&
      &(/dn_xr,dn_yr,dn_tm/), (/xi_rho,eta_rho,0/),&
      &'surface carbonate sensitivity beta = dDIC/dCO2 (ALT_CO2)',&
      &'nondimensional')
      call add_cdr_gas_output_variable(cdr_gas_varlist, 'ddic_dalk',&
      &(/dn_xr,dn_yr,dn_tm/), (/xi_rho,eta_rho,0/),&
      &'surface carbonate sensitivity eta = dDIC/dALK (ALT_CO2)',&
      &'nondimensional')
    endif

    ! Record times read by CDR_LITE forcing (see surf_flux.F90).
    call add_cdr_gas_output_variable(cdr_gas_varlist, 'ddic_dco2_time',&
    &(/dn_tm/), (/0/),&
    &'time of ddic_dco2 record, days since reference date','days')
    call add_cdr_gas_output_variable(cdr_gas_varlist, 'ddic_dalk_time',&
    &(/dn_tm/), (/0/),&
    &'time of ddic_dalk record, days since reference date','days')
  end subroutine define_cdr_gas_output_variables

  function record_forcing_time(bracket) result(days)
    ! Time of the record being written, in days since the reference date.
    ! An averaged record is stamped at the midpoint of its averaging window,
    ! the time the average is representative of, since ROMS interpolates
    ! forcing linearly in time. Instantaneous and bracket records sit at `tdays`.
    implicit none
    logical, intent(in) :: bracket
    real(kind=8) :: days
    if (bracket .or. .not. wrt_cdr_gas_avg) then
      days = tdays
    else
      days = 0.5_8*(avg_begin_time + time)*sec2day
    endif
  end function record_forcing_time

  subroutine init_cdr_gas_exch_output
    implicit none
    character(len=25) :: sr_name = "init_cdr_gas_exch_output"
    logical, save :: done = .false.
    integer :: idx

    if (done) return
    done = .true.

    if (cdr_gas_monthly_averages .and. .not. wrt_cdr_gas_avg) then
      call error_log%raise_global(&
     &  context=module_name//'/'//sr_name,&
     &  info='`cdr_gas_monthly_averages` is .true., but `wrt_cdr_gas_avg` is .false.')
    endif

    ! The month of the first step's end (time is the start time here): a run
    ! that starts one step before a month start adds that step to the new
    ! month instead of writing a one-step window.
    if (cdr_gas_monthly_averages) then
      call sec2date(time+dt, date)
      month_at_prev_timestep = date(2)
    endif

    if (mynode==0) print *,'init cdr gas exchange output'

    iPO4 = 0
    iSiO3 = 0
    do idx=1,nt
      if (t_vname(idx)=='PO4') iPO4 = idx
      if (t_vname(idx)=='SiO3') iSiO3 = idx
    enddo
    if (iPO4<=0 .or. iSiO3<=0 .or. iALK_alt<=0 .or. iDIC_alt<=0) then
      call error_log%raise_global(&
     &  context=module_name//'/'//sr_name,&
     &  info='cdr_gas_exch_output requires tracers PO4, SiO3, '//&
     &  'ALK_ALT_CO2, and DIC_ALT_CO2 for ddic_dco2/ddic_dalk')
    endif
    call error_log%abort_check()

    allocate(ddic_dco2_tmp(i0:i1,j0:j1))
    ddic_dco2_tmp(:,:)=0
    allocate(ddic_dalk_tmp(i0:i1,j0:j1))
    ddic_dalk_tmp(:,:)=0

    if (wrt_cdr_gas_avg) then
      allocate(sum_inv_beta(i0:i1,j0:j1))
      sum_inv_beta(:,:)=0
      allocate(sum_eta_inv_beta(i0:i1,j0:j1))
      sum_eta_inv_beta(:,:)=0
      allocate(navg_ok(i0:i1,j0:j1))
      navg_ok(:,:)=0
    endif

    call define_cdr_gas_output_variables
    call display_cdr_gas_output_settings

    ! An instantaneous record at the start time, so the files can force a run
    ! over the same window (ROMS needs a first record at or before the start).
    ! Written by every run, restarted ones included, so each chunk of a
    ! time-chunked chain is self-contained; a consumer listing consecutive
    ! chunks sees one repeated stamp at each boundary (identical values from
    ! the same state), which the forcing reader tolerates.
    call wrt_cdr_gas_output(bracket=.true.)
  end subroutine init_cdr_gas_exch_output

  subroutine calc_average
    ! Diagnoses beta/eta from the instantaneous surface tracers every step and
    ! accumulates 1/beta and eta/beta, the coefficients of the CDR_LITE gas
    ! exchange flux -(k/beta)*(DIC' - eta*ALK') (tracers.F90). The written
    ! record (finish_average) then reproduces the window-mean flux
    ! coefficients exactly: beta = 1/<1/beta>, eta = <eta/beta>/<1/beta>.
    ! Steps where the solve fails at a cell (land, below the salinity/ALK/DIC
    ! floors, no convergence: beta = 0) are left out of that cell's average
    ! rather than pulling it toward zero.
    implicit none
    integer(kind=4) :: i, j
    if (navg == 0) avg_begin_time = time - dt
    navg = navg+1
    if (navg==1 .and. mynode==0) then
      if (cdr_gas_monthly_averages) then
        print *, 'cdr_gas :: started monthly averaging.'
      else
        print *, 'cdr_gas :: started averaging. output_period (s) =',&
     &    output_period_cdr_gas
      endif
    endif

    call calc_carbonate_sensitivity
    do j=j0,j1
      do i=i0,i1
        if (ddic_dco2_tmp(i,j) > 0) then
          sum_inv_beta(i,j) = sum_inv_beta(i,j) + 1/ddic_dco2_tmp(i,j)
          sum_eta_inv_beta(i,j) = sum_eta_inv_beta(i,j)&
     &      + ddic_dalk_tmp(i,j)/ddic_dco2_tmp(i,j)
          navg_ok(i,j) = navg_ok(i,j) + 1
        endif
      enddo
    enddo
  end subroutine calc_average

  subroutine finish_average
    ! Window-mean beta/eta into ddic_dco2_tmp/ddic_dalk_tmp (see calc_average;
    ! 0 where no step of the window had a valid solve), then the averaging
    ! state is reset for the next window.
    implicit none
    integer(kind=4) :: i, j
    do j=j0,j1
      do i=i0,i1
        if (navg_ok(i,j) > 0) then
          ddic_dco2_tmp(i,j) = navg_ok(i,j)/sum_inv_beta(i,j)
          ddic_dalk_tmp(i,j) = sum_eta_inv_beta(i,j)/sum_inv_beta(i,j)
        else
          ddic_dco2_tmp(i,j) = 0
          ddic_dalk_tmp(i,j) = 0
        endif
      enddo
    enddo
    sum_inv_beta(:,:) = 0
    sum_eta_inv_beta(:,:) = 0
    navg_ok(:,:) = 0
  end subroutine finish_average

  subroutine calc_carbonate_sensitivity
    ! Instantaneous surface beta/eta into ddic_dco2_tmp/ddic_dalk_tmp. Called
    ! every step when averaging (calc_average), else once per write.
    implicit none
    call compute_surface_beta_eta(&
   &  t(i0:i1,j0:j1,nz,nnew,itemp),&
   &  t(i0:i1,j0:j1,nz,nnew,isalt),&
   &  t(i0:i1,j0:j1,nz,nnew,iALK_alt),&
   &  t(i0:i1,j0:j1,nz,nnew,iDIC_alt),&
   &  t(i0:i1,j0:j1,nz,nnew,iPO4),&
   &  t(i0:i1,j0:j1,nz,nnew,iSiO3),&
   &  rmask(i0:i1,j0:j1),&
   &  ddic_dco2_tmp, ddic_dalk_tmp)
  end subroutine calc_carbonate_sensitivity

  subroutine create_cdr_gas_output_variables(ncid)
    implicit none
    integer, intent(in) :: ncid
    integer :: varid, ierr, idx, nd
    do idx=1,size(cdr_gas_varlist)
      nd = count(cdr_gas_varlist(idx)%dimnames /= '')
      varid = nccreate(ncid,&
     &                 trim(cdr_gas_varlist(idx)%name),&
     &                 cdr_gas_varlist(idx)%dimnames(1:nd),&
     &                 cdr_gas_varlist(idx)%dimsizes(1:nd),&
     &                 nf90_double)
      ierr = nf90_put_att(ncid,varid,'long_name',&
     &                    trim(cdr_gas_varlist(idx)%long_name))
      ierr = nf90_put_att(ncid,varid,'units',&
     &                    trim(cdr_gas_varlist(idx)%units))
    end do
  end subroutine create_cdr_gas_output_variables

  subroutine wrt_cdr_gas
    implicit none
    if (wrt_cdr_gas_avg) call calc_average
    if (cdr_gas_monthly_averages) then
      ! A window is a calendar month: it closes at the step that ends at the
      ! month start ("time" is the step's end, n+1), the last record of a
      ! monthly restart, so a run continued from that restart starts the next
      ! window.
      call sec2date(time, date)
      if ((date(2) - month_at_prev_timestep) /= 0) call wrt_cdr_gas_output(bracket=.false.)
      month_at_prev_timestep = date(2)
    else
      output_time = output_time + dt
      if (output_time >= output_period_cdr_gas) then
        call wrt_cdr_gas_output(bracket=.false.)
        output_time = 0
      endif
    endif
  end subroutine wrt_cdr_gas

  subroutine wrt_cdr_gas_final
    ! Bracketing record at the end time, so the files can force a run over the
    ! same window (an averaged record sits half a window before the end).
    ! Skipped if the last record already sits at the end time (the tolerance is
    ! below half a step: a one-step averaging window ends half a step earlier).
    implicit none
    if (abs(tdays - last_record_days) < 0.25_8*dt*sec2day) return
    call wrt_cdr_gas_output(bracket=.true.)
  end subroutine wrt_cdr_gas_final

  subroutine wrt_cdr_gas_output(bracket)
    ! If bracket, write an instantaneous record at the current time (start or
    ! end of the run): a zero-length averaging window, the averaging state left
    ! untouched, and no count toward the nrpf_cdr_gas rotation. A file rotates
    ! once it holds nrpf_cdr_gas periodic records; bracket records are appended
    ! to the current file, which they open only if there is none yet.
    implicit none
    logical, intent(in) :: bracket
    character(len=18) :: sr_name = "wrt_cdr_gas_output"
    character(len=max_name_size), save :: fname
    character(len=56) :: wrote_msg
    integer(kind=4) :: ncid, ierr
    real(kind=8) :: forcing_time, begin_time
    logical :: use_avg, start_new_file

    use_avg = wrt_cdr_gas_avg .and. .not. bracket
    forcing_time = record_forcing_time(bracket)
    begin_time = time
    if (use_avg) begin_time = avg_begin_time
    if (bracket) then
      wrote_msg = 'wrt_cdr_gas :: wrote bracketing gas exch, tdays ='
    else
      wrote_msg = 'wrt_cdr_gas :: wrote gas exch, tdays ='
    endif
    start_new_file = record == 0
    if (.not. bracket) start_new_file = start_new_file .or.&
   &  periodic_in_file >= nrpf_cdr_gas

#ifdef PARALLEL_IO
    if (start_new_file) then
      if (mynode == 0) then
        call create_file('_cdrgas',fname, nonode=.true., nc4=pio_out_nc4)
        ierr=nf90_open(fname,nf90_write,ncid)
        ierr=nf90_redef(ncid)
        call create_cdr_gas_output_variables(ncid)
        if (pio_out_nc4) call pio_nc4_def_chunking(ncid)
        ierr=nf90_enddef(ncid)
        ierr = nf90_close(ncid)
      endif
      call MPI_Bcast(fname,max_name_size,MPI_CHARACTER,0,ocean_grid_comm,ierr)
      record = 0
      periodic_in_file = 0
    endif
    record = record+1
    if (.not. bracket) periodic_in_file = periodic_in_file+1
    if (mynode == 0) then
      ierr=nf90_open(fname,nf90_write,ncid)
      call nc_set_record_nofill(ncid)
      call ncwrite(ncid,'ocean_time',(/time/),(/record/))
      call ncwrite(ncid,'ddic_dco2_time',(/forcing_time/),(/record/))
      call ncwrite(ncid,'ddic_dalk_time',(/forcing_time/),(/record/))
      if (wrt_cdr_gas_avg) then
        call ncwrite(ncid,'avg_begin_time',(/begin_time/),(/record/))
        call ncwrite(ncid,'avg_end_time',(/time/),(/record/))
      else                                   ! defined, but no averaging period
        call nc_fill_record(ncid,'avg_begin_time',record)
        call nc_fill_record(ncid,'avg_end_time',record)
      endif
      ierr=nf90_close(ncid)
    endif
    call MPI_Barrier(ocean_grid_comm, ierr)
    call pio_out_open(trim(fname), module_name//"/"//sr_name, pio_out_nc4)
    pio_gtype = '2Drw'
    if (use_avg) then
      call finish_average
    else
      call calc_carbonate_sensitivity
    endif
    call ncwrite(ncid,'ddic_dco2',ddic_dco2_tmp,(/1,1,record/),.true.)
    call ncwrite(ncid,'ddic_dalk',ddic_dalk_tmp,(/1,1,record/),.true.)
    call pio_out_close(pio_out_nc4)
    if (mynode == 0) then
      write(*,'(7x,A,1x,F11.4,2x,A,I7,1x,A,I4)')&
     &trim(wrote_msg), tdays,&
     &'step =', iic-1, 'rec =', record
    endif
#else
    if (start_new_file) then
      call create_file('_cdrgas',fname)
      ierr=nf90_open(fname,nf90_write,ncid)
      ierr=nf90_redef(ncid)
      call create_cdr_gas_output_variables(ncid)
      ierr=nf90_enddef(ncid)
      ierr = nf90_close(ncid)
      record = 0
      periodic_in_file = 0
    endif
    record = record+1
    if (.not. bracket) periodic_in_file = periodic_in_file+1
    ierr=nf90_open(fname,nf90_write,ncid)
    call error_log%check_netcdf_status(netcdf_status=ierr,&
    &info='error opening '//fname,&
    &context=module_name//'/'//sr_name)
    call error_log%abort_check()
    call ncwrite(ncid,'ocean_time',(/time/),(/record/))
    call ncwrite(ncid,'ddic_dco2_time',(/forcing_time/),(/record/))
    call ncwrite(ncid,'ddic_dalk_time',(/forcing_time/),(/record/))
    if (wrt_cdr_gas_avg) then
      call ncwrite(ncid,'avg_begin_time',(/begin_time/),(/record/))
      call ncwrite(ncid,'avg_end_time',(/time/),(/record/))
    endif
    if (use_avg) then
      call finish_average
    else
      call calc_carbonate_sensitivity
    endif
    call ncwrite(ncid,'ddic_dco2',ddic_dco2_tmp,(/1,1,record/))
    call ncwrite(ncid,'ddic_dalk',ddic_dalk_tmp,(/1,1,record/))
    ierr=nf90_close(ncid)
    if (mynode == 0) then
      write(*,'(7x,A,1x,F11.4,2x,A,I7,1x,A,I4)')&
     &trim(wrote_msg), tdays,&
     &'step =', iic-1, 'rec =', record
    endif
#endif
    if (.not. bracket) navg = 0
    last_record_days = forcing_time
  end subroutine wrt_cdr_gas_output

  subroutine display_cdr_gas_output_settings
    character(len=120) :: stdout_str
    integer :: idx
    if (mynode==0) then
      if (.not. wrt_cdr_gas_avg) then
        write(stdout_str,'(7x,A)') 'cdr_gas_exch_output :: history file'
      else
        write(stdout_str,'(7x,A)') 'cdr_gas_exch_output :: average file'
      end if
      write(stdout_str,'(2(A,2x),I4)')&
     &  trim(stdout_str), 'recs/file =', nrpf_cdr_gas
      if (cdr_gas_monthly_averages) then
        write(stdout_str,'(2(A,2x),1L)')&
     &    trim(stdout_str), 'monthly_averages=', cdr_gas_monthly_averages
      else
        write(stdout_str,'(2(A,2x),F6.1)')&
     &    trim(stdout_str), 'output_period =', output_period_cdr_gas
      end if
      write(*, '(7x,A)') trim(stdout_str)
      write(*,'(9x,A)') repeat('-',62)
      write(*, '(11x,A,T20,A,T36,A)') 'Name','Write (T/F)','Long name'
      write(*,'(9x,A)') repeat('-',62)
      do idx=1,size(cdr_gas_varlist)
        write(*,'(11x,A,T30,L1,T36,A)')&
     &    trim(cdr_gas_varlist(idx)%name), .true.,&
     &    trim(cdr_gas_varlist(idx)%long_name)
      end do
      write(*,'(9x,A)') repeat('-',62)
    end if
  end subroutine display_cdr_gas_output_settings

#else
  use error_handling_mod, only: error_log
  implicit none
  character(len=20) :: module_name = "cdr_gas_exch_output"
  private
  logical, public :: do_cdr_gas_exch_output = .false.
  real(kind=8), public :: output_period_cdr_gas = 3600
  integer(kind=4), public :: nrpf_cdr_gas = 4
  public :: init_cdr_gas_exch_output, wrt_cdr_gas, read_cdr_gas_exch_output_nml
contains
  subroutine read_cdr_gas_exch_output_nml
    ! Without MARBL, CDR_GAS_EXCH_OUTPUT_SETTINGS is read only
    ! to stop when do_cdr_gas_exch_output = .true.; a missing group is fine.
    ! Its keys and types are those of the group with the keys, read into
    ! local variables (the module's keep their defaults).
    use namelist_open_mod, only: open_namelist_file, gated_nml_found,&
    &check_nml_needs_marbl
    use param, only: use_marbl
    implicit none
    real(kind=8)    :: output_period_cdr_gas
    integer(kind=4) :: nrpf_cdr_gas
    logical :: wrt_cdr_gas_avg, cdr_gas_monthly_averages, do_cdr_gas_exch_output
    namelist /CDR_GAS_EXCH_OUTPUT_SETTINGS/ output_period_cdr_gas, nrpf_cdr_gas,&
    &wrt_cdr_gas_avg, cdr_gas_monthly_averages, do_cdr_gas_exch_output
    integer(kind=4) :: namelist_unit, ios
    character(len=28) :: sr_name = "read_cdr_gas_exch_output_nml"
    character(len=512) :: msg

    do_cdr_gas_exch_output = .false.
    msg = ''
    call open_namelist_file(namelist_unit)
    rewind(namelist_unit)
    read (unit=namelist_unit, nml=CDR_GAS_EXCH_OUTPUT_SETTINGS, iostat=ios, iomsg=msg)
    close(namelist_unit)
    if (gated_nml_found(ios, msg, 'CDR_GAS_EXCH_OUTPUT_SETTINGS',&
    &trim(module_name)//'/'//sr_name)) then
      call check_nml_needs_marbl('CDR_GAS_EXCH_OUTPUT_SETTINGS',&
      &'do_cdr_gas_exch_output', do_cdr_gas_exch_output, use_marbl,&
      &trim(module_name)//'/'//sr_name)
    end if
  end subroutine read_cdr_gas_exch_output_nml
  subroutine init_cdr_gas_exch_output
    implicit none
    character(len=25) :: sr_name = "init_cdr_gas_exch_output"
    call error_log%raise_global(&
   &  context=module_name//'/'//sr_name,&
   &  info='cdr_gas_exch_output must have MARBL enabled.')
  end subroutine init_cdr_gas_exch_output
  subroutine wrt_cdr_gas
  end subroutine wrt_cdr_gas
#endif

end module cdr_gas_exch_output
