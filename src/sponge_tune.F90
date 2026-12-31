module sponge_tune

  ! Tunes the sponge values near the boundaries to attempt
  ! to match the incoming baroclinic wave flux from the parent

#include "set_global_definitions.h"

  use calc_pflx_mod, only: calc_pflx
  use namelist_open_mod, only: open_namelist_file
  use netcdf, only:&
  &nf90_noerr, nf90_write, nf90_inq_varid,&
  &nf90_open, nf90_put_att, nf90_close,&
  &nf90_redef, nf90_enddef
  use nc_read_write, only: nccreate, ncread, ncwrite, nc_fill_record
  use scalars, only: period_reached
  use scalars, only: iic, tdays, time, dt
  use dimensions, only: nx, ny, npx, npy
  use calc_pflx_mod, only: up, vp
  use roms_read_write, only:&
  &ncforce, dn_tm, dn_xr,&
  &dn_yr, bc_options, create_file, set_frc_data,&
  &store_string_att
  use dimensions, only: inode, jnode
  use dimensions, only: i0, i1, j0, j1
  use param, only: max_name_size
  use param, only:&
  &mynode, np_eta, np_xi, ocean_grid_comm
  use error_handling_mod, only: error_log
  use pio_roms, only: pio_gtype
#ifdef PARALLEL_IO
  use pio_roms, only: pio_FileDesc, pio_IoSystem, pio_type, pio_file_is_open, pio_open_or_abort
  use pio, only : PIO_closefile, PIO_write
#endif
  use mpi_f08, only: MPI_CHARACTER, MPI_Barrier, mpi_bcast

  use open_boundary_mod, only: obc_west, obc_east, obc_south, obc_north
  implicit none
  private
  character(len=11) :: module_name = "sponge_tune"
  type (ncforce) :: nc_pflx_w = ncforce(&
  &vname='up_west', tname='bry_time')
  type (ncforce) :: nc_pflx_e = ncforce(&
  &vname='up_east', tname='bry_time')
  type (ncforce) :: nc_pflx_s = ncforce(&
  &vname='vp_south',tname='bry_time')
  type (ncforce) :: nc_pflx_n = ncforce(&
  &vname='vp_north',tname='bry_time')


  real(kind=8)    :: sponge_timescale = 24*3600 ! filtering time scale

  integer(kind=4), public :: nrpf_sponge = 7              ! Number of records per file
  real(kind=8), public    :: output_period_sponge = 24*3600 ! time between outputs in seconds
  logical, public :: apply_sponge_tune    = .false. ! tune the boundary coefficients ub
  logical, public :: wrt_sponge = .false. ! write the _spn file
  logical, public :: sponge_avg = .true.  ! _spn holds averages (else instantaneous values)
  namelist /SPONGE_TUNE_SETTINGS/ sponge_timescale, nrpf_sponge, output_period_sponge,&
  &apply_sponge_tune, wrt_sponge, sponge_avg

  logical   :: tune_init = .true.

  real(kind=8)      :: output_time = 0
  real(kind=8)      :: navg = 0
  integer(kind=4)   :: record=0     ! triggers creation of initial file


  real(kind=8),allocatable,dimension(:) :: pflx_west,pflx_east,pflx_north,pflx_south
  real(kind=8),allocatable,dimension(:) :: cflx_west,cflx_east,cflx_north,cflx_south
  real(kind=8),allocatable,public,dimension(:) :: ub_west,ub_east,ub_north,ub_south

  real(kind=8),allocatable,dimension(:) :: cflx_south_avg
  real(kind=8),allocatable,dimension(:) :: pflx_south_avg
  real(kind=8),allocatable,dimension(:) ::   ub_south_avg

  real(kind=8),allocatable,dimension(:) :: cflx_west_avg
  real(kind=8),allocatable,dimension(:) :: pflx_west_avg
  real(kind=8),allocatable,dimension(:) ::   ub_west_avg

  real(kind=8),allocatable,dimension(:) :: cflx_east_avg
  real(kind=8),allocatable,dimension(:) :: pflx_east_avg
  real(kind=8),allocatable,dimension(:) ::   ub_east_avg

  real(kind=8),allocatable,dimension(:) :: cflx_north_avg
  real(kind=8),allocatable,dimension(:) :: pflx_north_avg
  real(kind=8),allocatable,dimension(:) ::   ub_north_avg


  public adjust_orlanski
  public init_orlanski_tune
  public wrt_rst_ub
  public get_init_ub
  public read_nml_sponge_tune

contains

!     ----------------------------------------------------------------------
  subroutine read_nml_sponge_tune

    use, intrinsic :: iso_fortran_env, only: iostat_end
!     Read the "SPONGE_TUNE_SETTINGS" section of the namelist file
    integer(kind=4) ::  namelist_unit, ios
    character(len=20) :: sr_name = "read_nml_sponge_tun"
    character(len=512) :: msg = ""
    ! Read namelist
    call open_namelist_file(namelist_unit)
    rewind(namelist_unit)

    read (unit=namelist_unit, nml=SPONGE_TUNE_SETTINGS, iostat=ios, iomsg=msg)

    if (ios /= 0 .and. ios /= iostat_end) then   ! optional group: without it, no tuning
      call error_log%raise_global(&
      &context = module_name//'/'//sr_name,&
      &info='could not read SPONGE_TUNE_SETTINGS'&
      &//' section of namelist file: '&
      &//trim(msg)&
      &)
    end if
    close(namelist_unit)

    record = nrpf_sponge

    if (apply_sponge_tune .and. .not.calc_pflx) then   ! CALC_PFLX_SETTINGS is read before
      call error_log%raise_global(context=module_name//'/'//sr_name,&
      &info='SPONGE_TUNE_SETTINGS apply_sponge_tune = .true. needs calc_pflx = .true. (CALC_PFLX_SETTINGS)')
    endif
    if (apply_sponge_tune .and. sponge_timescale <= 0._8) then
      call error_log%raise_global(context=module_name//'/'//sr_name,&
      &info='SPONGE_TUNE_SETTINGS sponge_timescale must be > 0 with apply_sponge_tune = .true.')
    endif

  end subroutine read_nml_sponge_tune

  subroutine init_orlanski_tune ![
    ! Initialize sponge tuning
    implicit none

    ! local
    integer(kind=4) :: i


    call store_string_att(bc_options,'UB_TUNING, ')


    !! max value based of cfl condition
!     sp_mx = 0.06_8/(maxval(pm)*maxval(pn)*dt)

    ! Allocate on all ranks, not just boundary-adjacent ones: under
    ! PARALLEL_IO every rank participates in the collective boundary
    ! reads/writes (with zero-count contributions away from the edge).
    ! The arrays span the tile's rho points, j0:j1 (west/east) and i0:i1
    ! (south/north), as the boundary data in the files do: on the first
    ! and last tile of an edge they include the corner point, which the
    ! tuning does not use and keeps at 0. PIO's boundary decompositions
    ! (w1rr, s1rw, ...) and the per-rank files have this extent.
    if (obc_west) then
      allocate(nc_pflx_w%vdata(j0:j1,1,2))
      nc_pflx_w%vdata = 0
      allocate(pflx_west(j0:j1))
      pflx_west = 0
      allocate(pflx_west_avg(j0:j1))
      pflx_west_avg = 0
      allocate(cflx_west(j0:j1))
      cflx_west = 0
      allocate(cflx_west_avg(j0:j1))
      cflx_west_avg = 0
      if (.not.allocated(ub_west)) then
        allocate(ub_west(j0:j1))
        ub_west = 0._8
      endif
      allocate(ub_west_avg(j0:j1))
      ub_west_avg = 0._8
    endif
    if (obc_east) then
      allocate(nc_pflx_e%vdata(j0:j1,1,2))
      nc_pflx_e%vdata = 0
      allocate(pflx_east(j0:j1))
      pflx_east = 0
      allocate(pflx_east_avg(j0:j1))
      pflx_east_avg = 0
      allocate(cflx_east(j0:j1))
      cflx_east = 0
      allocate(cflx_east_avg(j0:j1))
      cflx_east_avg = 0
      if (.not.allocated(ub_east)) then
        allocate(ub_east(j0:j1))
        ub_east = 0._8
      endif
      allocate(ub_east_avg(j0:j1))
      ub_east_avg = 0._8
    endif
    if (obc_north) then
      allocate(nc_pflx_n%vdata(i0:i1,1,2))
      nc_pflx_n%vdata = 0
      allocate(pflx_north(i0:i1))
      pflx_north = 0
      allocate(pflx_north_avg(i0:i1))
      pflx_north_avg = 0
      allocate(cflx_north(i0:i1))
      cflx_north = 0
      allocate(cflx_north_avg(i0:i1))
      cflx_north_avg = 0
      if (.not.allocated(ub_north)) then
        allocate(ub_north(i0:i1))
        ub_north = 0._8
      endif
      allocate(ub_north_avg(i0:i1))
      ub_north_avg = 0._8
    endif
    if (obc_south) then
      allocate(nc_pflx_s%vdata(i0:i1,1,2))
      nc_pflx_s%vdata = 0
      allocate(pflx_south(i0:i1))
      pflx_south = 0
      allocate(pflx_south_avg(i0:i1))
      pflx_south_avg = 0
      allocate(cflx_south(i0:i1))
      cflx_south = 0
      allocate(cflx_south_avg(i0:i1))
      cflx_south_avg = 0
      if (.not.allocated(ub_south)) then
        allocate(ub_south(i0:i1))
        ub_south = 0._8
      endif
      allocate(ub_south_avg(i0:i1))
      ub_south_avg = 0
    endif

    tune_init = .false.

  end subroutine init_orlanski_tune !]
! ----------------------------------------------------------------------
  subroutine set_pflx ![
    ! Read parent grid baroclinic pressure fluxes from bry file
    ! and interpolate to the correct time
    use error_handling_mod, only: error_log
    use grid, only: rmask

    !local
    integer:: i,j,ierr

#ifdef PARALLEL_IO
    pio_file_is_open = 0
#endif
    ! Under PARALLEL_IO all ranks must call set_frc_data (collective
    ! PIO read; off-edge ranks contribute zero-count decompositions)
    if (obc_west&
#ifndef PARALLEL_IO
    &.and.inode.eq.0&
#endif
    &) then
      pio_gtype = 'w1rr'
      call set_frc_data(nc_pflx_w,pflx_west)
      call zero_corners_eta(pflx_west)
      do j=1,ny
        if (abs(pflx_west(j))>100) pflx_west(j) = 0._8
      enddo
    endif
    if (obc_east&
#ifndef PARALLEL_IO
    &.and.inode.eq.np_xi-1&
#endif
    &) then
      pio_gtype = 'e1rr'
      call set_frc_data(nc_pflx_e,pflx_east)
      call zero_corners_eta(pflx_east)
      do j=1,ny
        if (abs(pflx_east(j))>100) pflx_east(j) = 0._8
      enddo
    endif
    if (obc_south&
#ifndef PARALLEL_IO
    &.and.jnode.eq.0&
#endif
    &) then
      pio_gtype = 's1rr'
      call set_frc_data(nc_pflx_s,pflx_south)
      call zero_corners_xi(pflx_south)
      do i=1,nx
        if (abs(pflx_south(i))>100) pflx_south(i) = 0._8
      enddo
    endif
    if (obc_north&
#ifndef PARALLEL_IO
    &.and.jnode.eq.np_eta-1&
#endif
    &) then
      pio_gtype = 'n1rr'
      call set_frc_data(nc_pflx_n,pflx_north)
      call zero_corners_xi(pflx_north)
      do i=1,nx
        if (rmask(i,ny+1)<1) pflx_north(i) = 0._8
        if (abs(pflx_north(i))>100) pflx_north(i) = 0._8
      enddo
    endif
#ifdef PARALLEL_IO
    if (pio_file_is_open == 1) then
      call PIO_closefile(pio_FileDesc)
    endif
    pio_file_is_open = 0
#endif
    call error_log%abort_check()
  end subroutine set_pflx !]
! ----------------------------------------------------------------------
  subroutine comp_cflx ![
    ! Compute  baroclinic pressure fluxes
    ! up/vp fluxes are positive to the east/north
    ! Instead of taking the mean flux over the sponge region, we're
    ! taking the flux on the 'inside' boundary of the sponge region.

    ! local
    integer(kind=4) :: pos

    pos = 2
    if (obc_west.and.inode.eq.0) then
      cflx_west(1:ny) = up(pos,1:ny)
    endif
    if (obc_east.and.inode.eq.npx-1) then
      cflx_east(1:ny) = up(nx-pos+1,1:ny)
    endif
    if (obc_south.and.jnode.eq.0) then
      cflx_south(1:nx) = vp(1:nx,pos)
    endif
    if (obc_north.and.jnode.eq.npy-1) then
      cflx_north(1:nx) = vp(1:nx,ny-pos+1)
    endif

  end subroutine comp_cflx !]
! ----------------------------------------------------------------------
  subroutine adjust_orlanski ![
    ! Adjust the restoring rate at the boundary
    ! by modifying ubind based on the difference
    ! between parent and child pressure flux
    implicit none

    ! local
    real(kind=8)    :: alpha,beta,eps
    real(kind=8)    :: ub_mn,ub_mx

    eps = 1e-6
    ub_mx = 2.0_8
    ub_mn =-1.0_8

    alpha = 0.5_8*ub_mx*dt/sponge_timescale

    if (tune_init) call init_orlanski_tune

    call set_pflx
    call comp_cflx

    if (obc_south.and.jnode.eq.0) then
      ub_south = ub_south+alpha*(pflx_south-cflx_south)
      ub_south = max(ub_mn,ub_south)
      ub_south = min(ub_mx,ub_south)
!       if (mynode==6) write(10,*),pflx_south(50),cflx_south(50),ub_south(50)
    endif

    if (obc_north.and.jnode.eq.npy-1) then
      ub_north = ub_north-alpha*(pflx_north-cflx_north)
      ub_north = max(ub_mn,ub_north)
      ub_north = min(ub_mx,ub_north)
    endif

    if (obc_west.and.inode.eq.0) then
      ub_west = ub_west+alpha*(pflx_west-cflx_west)
      ub_west = max(ub_mn,ub_west)
      ub_west = min(ub_mx,ub_west)
    endif

    if (obc_east.and.inode.eq.npx-1) then
      ub_east = ub_east-alpha*(pflx_east-cflx_east)
      ub_east = max(ub_mn,ub_east)
      ub_east = min(ub_mx,ub_east)
    endif

    output_time = output_time + dt
    call calc_spn_avg
    if (period_reached(output_time, output_period_sponge) .and. wrt_sponge) then
      call write_sp_tune
      output_time = 0
    endif

  end subroutine adjust_orlanski !]
! ----------------------------------------------------------------------
  subroutine calc_spn_avg ![
    ! Update diagnostics averages
    ! The average is always scaled properly throughout
    ! reset navg_diag=0 after an output of the average
    implicit none

    ! local
    real(kind=8) :: coef

    navg = navg +1

    coef = 1._8/navg
    ! without sponge_avg the output holds the values of the output step
    if (.not.sponge_avg) coef = 1._8

    if (wrt_sponge) then
      if (obc_south.and.jnode.eq.0) then
        cflx_south_avg = cflx_south_avg*(1-coef) + cflx_south*coef
        pflx_south_avg = pflx_south_avg*(1-coef) + pflx_south*coef
        ub_south_avg   =   ub_south_avg*(1-coef) +   ub_south*coef
      endif

      if (obc_west.and.inode.eq.0) then
        cflx_west_avg = cflx_west_avg*(1-coef) + cflx_west*coef
        pflx_west_avg = pflx_west_avg*(1-coef) + pflx_west*coef
        ub_west_avg   =   ub_west_avg*(1-coef) +   ub_west*coef
      endif

      if (obc_north.and.jnode.eq.npy-1) then
        cflx_north_avg = cflx_north_avg*(1-coef) + cflx_north*coef
        pflx_north_avg = pflx_north_avg*(1-coef) + pflx_north*coef
        ub_north_avg   =   ub_north_avg*(1-coef) +   ub_north*coef
      endif

      if (obc_east.and.inode.eq.npx-1) then
        cflx_east_avg = cflx_east_avg*(1-coef) + cflx_east*coef
        pflx_east_avg = pflx_east_avg*(1-coef) + pflx_east*coef
        ub_east_avg   =   ub_east_avg*(1-coef) +   ub_east*coef
      endif
    endif

  end subroutine calc_spn_avg !]
! ----------------------------------------------------------------------
  subroutine write_sp_tune ![
    implicit none

    character(len=13) :: sr_name = "write_sponge_tune"
    !local
    integer(kind=4)            :: ncid,ierr
    character(len=max_name_size)  :: fname
    save fname

#ifdef PARALLEL_IO
    if (record==nrpf_sponge) then
      call create_sp_tune_file(fname)
      record = 0
    endif
    call MPI_Bcast(fname,max_name_size,MPI_CHARACTER,0,ocean_grid_comm,ierr)
    call MPI_Barrier(ocean_grid_comm, ierr)
    record = record + 1

    if (mynode == 0) then
    ierr=nf90_open(fname, nf90_write, ncid)
!    if (ierr/=nf90_noerr) then
!      call error_log%check_netcdf_status(netcdf_status=ierr,&
!      &info="error opening "//fname,&
!      &context=module_name//"/"//sr_name)
!    end if
!    call error_log%abort_check()
    call ncwrite(ncid,'ocean_time',(/time/),(/record/))
    ierr=nf90_close(ncid)
    endif
    ! abort_check uses MPI collectives; must not run only on rank 0
    call error_log%abort_check()

    call pio_open_or_abort(trim(fname), module_name//"/"//sr_name, PIO_write)

    ! the arrays span the tile's rho points (i0:i1 / j0:j1), as the file's
    ! xi_rho / eta_rho do, so they are written from the tile's first point
    ! All ranks must call ncwrite: PIO_write_darray is collective and
    ! off-edge ranks participate with zero-count decompositions
    pio_gtype = 's1rw'
    if (obc_south) call wrt_spn_side(ncid,'south',cflx_south_avg,&
    &pflx_south_avg,ub_south_avg)
    pio_gtype = 'n1rw'
    if (obc_north) call wrt_spn_side(ncid,'north',cflx_north_avg,&
    &pflx_north_avg,ub_north_avg)
    pio_gtype = 'e1rw'
    if (obc_east) call wrt_spn_side(ncid,'east',cflx_east_avg,&
    &pflx_east_avg,ub_east_avg)
    pio_gtype = 'w1rw'
    if (obc_west) call wrt_spn_side(ncid,'west',cflx_west_avg,&
    &pflx_west_avg,ub_west_avg)

    call PIO_closefile(pio_FileDesc)

#else ! PARALLEL_IO

    if (record==nrpf_sponge) then
      call create_sp_tune_file(fname)
      record = 0
    endif
    record = record + 1

    ierr=nf90_open(fname, nf90_write, ncid)
    if (ierr/=nf90_noerr) then
      call error_log%check_netcdf_status(netcdf_status=ierr,&
      &info="error opening "//fname,&
      &context=module_name//"/"//sr_name)
    end if
    call error_log%abort_check()
    call ncwrite(ncid,'ocean_time',(/time/),(/record/))

    ! the arrays span the tile's rho points (i0:i1 / j0:j1), as the file's
    ! xi_rho / eta_rho do, so they are written from the tile's first point
    if (obc_south.and.(jnode==0)) call wrt_spn_side(ncid,'south',&
    &cflx_south_avg,pflx_south_avg,ub_south_avg)
    if (obc_north.and.(jnode==np_eta-1)) call wrt_spn_side(ncid,'north',&
    &cflx_north_avg,pflx_north_avg,ub_north_avg)
    if (obc_east.and.(inode==np_xi-1)) call wrt_spn_side(ncid,'east',&
    &cflx_east_avg,pflx_east_avg,ub_east_avg)
    if (obc_west.and.(inode==0)) call wrt_spn_side(ncid,'west',&
    &cflx_west_avg,pflx_west_avg,ub_west_avg)

    ierr=nf90_close(ncid)
#endif

    navg = 0

    if (mynode == 0) then
      write(*,'(7x,A,1x,F11.4,2x,A,I7,1x,A,I4,A,I4,1x,A,I3)')&      ! confirm work completed
      &'orlanski_tune :: wrote output, tdays =', tdays,&
      &'step =', iic-1, 'rec =', record
    endif

  end subroutine write_sp_tune !]
! ----------------------------------------------------------------------
  subroutine wrt_spn_side(ncid,side,cf,pf,ub)  ![
    ! Write one side's fluxes and coefficients to record 'record' of the
    ! _spn file (under PARALLEL_IO with the pio_gtype set by the caller)
    implicit none
    integer(kind=4),intent(in) :: ncid
    character(len=*),intent(in) :: side
    real(kind=8),dimension(:),intent(inout) :: cf,pf,ub

    call ncwrite(ncid,'cf_'//side,cf,(/1,record/),.true.)
    call ncwrite(ncid,'pf_'//side,pf,(/1,record/),.true.)
    call ncwrite(ncid,'ub_'//side,ub,(/1,record/),.true.)
  end subroutine wrt_spn_side  !]
! ----------------------------------------------------------------------
  subroutine create_sp_tune_file(fname) ![
    implicit none

    !input/output
    character(len=*),intent(out) :: fname

    !local
    integer(kind=4) :: ncid,ierr

#ifdef PARALLEL_IO
    if (mynode == 0) then
    call create_file('_spn',fname,nonode=.true.)
#else
    call create_file('_spn',fname)
#endif

    ierr=nf90_open(fname,nf90_write,ncid)
    ! classic CDF-5 under PARALLEL_IO enforces define mode (netCDF-4 would
    ! switch on its own)
    ierr=nf90_redef(ncid)

    ! create_file has defined xi_rho and eta_rho
    if (obc_south) call def_spn_side(ncid,'south','South',dn_xr)
    if (obc_north) call def_spn_side(ncid,'north','North',dn_xr)
    if (obc_east)  call def_spn_side(ncid,'east','East',dn_yr)
    if (obc_west)  call def_spn_side(ncid,'west','West',dn_yr)

    ierr = nf90_enddef(ncid)
    ierr = nf90_close(ncid)
#ifdef PARALLEL_IO
    endif
#endif

  end subroutine create_sp_tune_file !]
! ----------------------------------------------------------------------
  subroutine def_spn_side(ncid,side,label,dname)  ![
    ! Define one side's fluxes and coefficients in the _spn file
    implicit none
    integer(kind=4),intent(in) :: ncid
    character(len=*),intent(in) :: side,label,dname
    integer(kind=4) :: varid,ierr

    varid = nccreate(ncid,'cf_'//side,(/dname,dn_tm/))
    ierr = nf90_put_att(ncid,varid,'long_name'&
    &,label//' boundary child flux')
    ierr = nf90_put_att(ncid,varid,'units','W/m' )

    varid = nccreate(ncid,'pf_'//side,(/dname,dn_tm/))
    ierr = nf90_put_att(ncid,varid,'long_name'&
    &,label//' boundary parent flux')
    ierr = nf90_put_att(ncid,varid,'units','W/m' )

    varid = nccreate(ncid,'ub_'//side,(/dname,dn_tm/))
    ierr = nf90_put_att(ncid,varid,'long_name'&
    &,label//' boundary binding velocity')
    ierr = nf90_put_att(ncid,varid,'units','m/s' )
  end subroutine def_spn_side  !]
! ----------------------------------------------------------------------
  subroutine wrt_rst_ub(ncid,record)  ![
    ! Write the bc tuning coefficients to the restart file

    implicit none
    ! import/export
    integer(kind=4),intent(in) :: ncid
    integer(kind=4),intent(in) :: record

    if (mynode==0) print *,'writing ub in restart file'
    if (tune_init) call init_orlanski_tune

#ifdef PARALLEL_IO
    ! All ranks must call ncwrite: PIO_write_darray is collective and
    ! off-edge ranks participate with zero-count decompositions
    pio_gtype = 's1rw'
    if (obc_south) then
      call ncwrite(ncid,'ub_south',ub_south,(/1,record/),.true.)
    endif
    pio_gtype = 'n1rw'
    if (obc_north) then
      call ncwrite(ncid,'ub_north',ub_north,(/1,record/),.true.)
    endif
    pio_gtype = 'e1rw'
    if (obc_east) then
      call ncwrite(ncid,'ub_east' ,ub_east ,(/1,record/),.true.)
    endif
    pio_gtype = 'w1rw'
    if (obc_west) then
      call ncwrite(ncid,'ub_west' ,ub_west ,(/1,record/),.true.)
    endif
#else
    ! The restart file is written without fill (wrt_rst): a side this rank
    ! does not write gets the fill value, as the netCDF-4 files had.
    if (obc_south.and.(jnode==0)) then
      call ncwrite(ncid,'ub_south',ub_south,(/1,record/))
    else
      call nc_fill_record(ncid,'ub_south',record)
    endif
    if (obc_north.and.(jnode==np_eta-1)) then
      call ncwrite(ncid,'ub_north',ub_north,(/1,record/))
    else
      call nc_fill_record(ncid,'ub_north',record)
    endif
    if (obc_east.and.(inode==np_xi-1)) then
      call ncwrite(ncid,'ub_east' ,ub_east ,(/1,record/))
    else
      call nc_fill_record(ncid,'ub_east',record)
    endif
    if (obc_west.and.(inode==0)) then
      call ncwrite(ncid,'ub_west' ,ub_west ,(/1,record/))
    else
      call nc_fill_record(ncid,'ub_west',record)
    endif
#endif

  end subroutine wrt_rst_ub !]
! ----------------------------------------------------------------------
  subroutine get_init_ub(ncid,record)  ![
    ! get initial ub bry coupling coefficients
    implicit none

    ! input
    integer(kind=4),intent(in) :: ncid,record

    ! local
    integer(kind=4) :: i,j
    integer(kind=4) :: ierr, varid

    if (mynode==0) print *,'getting ub coefficients'
    ! Under PARALLEL_IO all ranks must call ncread (collective PIO read;
    ! off-edge ranks contribute zero-count decompositions)
    if (obc_south&
#ifndef PARALLEL_IO
    &.and.(jnode==0)&
#endif
    &) then
      if (.not. allocated(ub_south)) allocate(ub_south(i0:i1))
      ub_south = 0._8
      ierr=nf90_inq_varid (ncid, 'ub_south', varid)
      if (ierr == nf90_noerr) then
        pio_gtype = 's1rr'
        call ncread(ncid,'ub_south', ub_south,(/1,record/))
        call zero_corners_xi(ub_south)   ! unused; not written by older versions
      else
        if (mynode==0) print *,'--WARNING: ub_south'&
        &,' not in initial file, setting to zero.'
        ub_south = 0
      endif
    endif
    if (obc_north&
#ifndef PARALLEL_IO
    &.and.(jnode==np_eta-1)&
#endif
    &) then
      if (.not. allocated(ub_north)) allocate(ub_north(i0:i1))
      ub_north = 0._8
      ierr=nf90_inq_varid (ncid, 'ub_north', varid)
      if (ierr == nf90_noerr) then
        pio_gtype = 'n1rr'
        call ncread(ncid,'ub_north', ub_north,(/1,record/))
        call zero_corners_xi(ub_north)   ! unused; not written by older versions
      else
        if (mynode==0) print *,'--WARNING: ub_north'&
        &,' not in initial file, setting to zero.'
        ub_north = 0
      endif
    endif

    if (obc_east&
#ifndef PARALLEL_IO
    &.and.(inode==np_xi-1)&
#endif
    &) then
      if (.not. allocated(ub_east)) allocate(ub_east(j0:j1))
      ub_east = 0._8
      ierr=nf90_inq_varid (ncid, 'ub_east', varid)
      if (ierr == nf90_noerr) then
        pio_gtype = 'e1rr'
        call ncread(ncid,'ub_east', ub_east,(/1,record/))
        call zero_corners_eta(ub_east)   ! unused; not written by older versions
      else
        if (mynode==0) print *,'--WARNING: ub_east'&
        &,' not in initial file, setting to zero.'
        ub_east = 0
      endif
    endif

    if (obc_west&
#ifndef PARALLEL_IO
    &.and.(inode==0)&
#endif
    &) then
      if (.not. allocated(ub_west)) allocate(ub_west(j0:j1))
      ub_west = 0._8
      ierr=nf90_inq_varid (ncid, 'ub_west', varid)
      if (ierr == nf90_noerr) then
        pio_gtype = 'w1rr'
        call ncread(ncid,'ub_west', ub_west,(/1,record/))
        call zero_corners_eta(ub_west)   ! unused; not written by older versions
      else
        if (mynode==0) print *,'--WARNING: ub_west'&
        &,' not in initial file, setting to zero.'
        ub_west = 0
      endif

    endif

  end subroutine get_init_ub  !]

! ----------------------------------------------------------------------
  subroutine zero_corners_xi(a)  ![
    ! Zero the corner points (i = 0, nx+1) of a south/north boundary array:
    ! the tuning only uses i = 1:nx
    implicit none
    real(kind=8),intent(inout) :: a(i0:i1)
    a(i0:0) = 0._8
    a(nx+1:i1) = 0._8
  end subroutine zero_corners_xi  !]
! ----------------------------------------------------------------------
  subroutine zero_corners_eta(a)  ![
    ! Zero the corner points (j = 0, ny+1) of a west/east boundary array:
    ! the tuning only uses j = 1:ny
    implicit none
    real(kind=8),intent(inout) :: a(j0:j1)
    a(j0:0) = 0._8
    a(ny+1:j1) = 0._8
  end subroutine zero_corners_eta  !]

end module sponge_tune
