module upscale_output

! Upscaling module. This module will write out transects along any open boundaries, which
! are meant to be used to create input files for the CDR forcing module in the parent domain.
! ALK/DIC additionality is the difference versus ALT_CO2 analogues. CDR_LITE tracers
! (CDR_OAE_ALK<n>, CDR_OAE_DIC<n>, CDR_DOR_DIC<n>) have no ALT_CO2 analogue, so their
! boundary fluxes are saved and time-averaged directly, one slot per tracer, and written
! as <t_vname>_add_<side>: the name the parent's cdr_frc looks up in cdr_trc_name.
! ALK/DIC additionality needs the MARBL tracers, the CDR_LITE fluxes do not: a run
! without MARBL writes the CDR_LITE tracers only.

#include "set_global_definitions.h"

  use dimensions, only: i0, i1, j0, j1, inode, jnode, npx, npy, ds_xr, ds_yr, ds_zr, spherical
  use param, only: max_name_size, use_marbl
  use param, only: jnorth, jsouth, ieast, iwest, nsub_e, nsub_x, np_xi, np_eta&
  &,mynode, ocean_grid_comm, nt_passive, nt_bgc, nt_cdr_oae, nt_cdr_dor, lm, mm
  use namelist_open_mod, only: open_namelist_file
  use error_handling_mod, only: error_log
  use tracers, only: t_units, t_vname, iTandS
  use grid, only: latr, lonr
  use nc_read_write, only: nccreate, ncwrite, nc_set_record_nofill
  use roms_read_write, only: create_file, dn_tm, dn_xr, dn_yr, dn_zr
  use netcdf, only:&
  &nf90_double, nf90_noerr, nf90_write, nf90_put_att,&
  &nf90_open, nf90_close, nf90_redef, nf90_enddef
#ifdef MARBL
  use marbl_driver, only: iALK, iDIC, iALK_alt, iDIC_alt
#endif
  use ocean_vars, only: hz
  use basic_output, only: vn=>vname
  use scalars, only: period_reached
  use scalars, only: nz, dt, time
  use pio_roms, only: pio_gtype
#ifdef PARALLEL_IO
  use pio_roms, only: pio_FileDesc, pio_IoSystem, pio_type, pio_open_or_abort
  use pio, only : PIO_closefile, PIO_write
#endif
  use mpi_f08, only: MPI_CHARACTER, MPI_Barrier, mpi_bcast

  use open_boundary_mod, only: obc_west, obc_east, obc_south, obc_north,&
  &  ew_periodic, ns_periodic
  implicit none
  private

#ifndef MARBL
  ! No MARBL tracers in this build: no tracer has index 0
  integer(kind=4), parameter :: iALK = 0, iDIC = 0, iALK_alt = 0, iDIC_alt = 0
#endif
  logical :: marbl_add = .false.   ! write ALK/DIC additionality (the run has the MARBL tracers)

  integer(kind=4), public :: nrpf_upscale = 48                  ! number of records per output file
  real(kind=8), public    :: output_period_upscale = 100         ! output period in seconds

  logical, public :: do_upscale = .false.
  namelist /UPSCALE_SETTINGS/ nrpf_upscale, output_period_upscale, do_upscale
  integer(kind=4) :: uscl_prec = nf90_double  ! Precision of output variables (nf90_float/nf90_double)
  character(len=15) :: module_name = "upscale_output"
  integer(kind=4)                        :: record_uscl=0   ! record number in file
  real(kind=8)                           :: otime=0   ! time since the current window began
  ! Each record averages the steps of one window [avg_begin_time, avg_end_time]:
  ! windows are contiguous from the run start, and the last one may be partial.
  real(kind=8) :: avg_begin_time = 0
  integer(kind=4) :: navg = 0
  character(len=max_name_size) :: fname_uscl                ! current output file
  logical :: coords_written = .false.             ! lat/lon written to fname_uscl

  ! CDR_LITE tracers occupy one contiguous index range right after the passive
  ! tracers (tracers.F90): icdr0+1 .. icdr0+ncdr_lite. Slot n of the cdr_*
  ! arrays below is tracer icdr0+n. With no CDR_LITE tracers the arrays are
  ! allocated with a zero-length third dimension and every loop below is empty.
  integer(kind=4) :: icdr0 = 0        ! last tracer index before the CDR_LITE range
  integer(kind=4) :: ncdr_lite = 0    ! number of CDR_LITE tracers

  real(kind=8),allocatable,dimension(:,:) :: ALK_add_north_avg
  real(kind=8),allocatable,dimension(:,:) :: DIC_add_north_avg

  real(kind=8),allocatable,dimension(:,:) :: ALK_rate_north
  real(kind=8),allocatable,dimension(:,:) :: DIC_rate_north
  real(kind=8),allocatable,dimension(:,:) :: ALK_alt_rate_north
  real(kind=8),allocatable,dimension(:,:) :: DIC_alt_rate_north

  real(kind=8),allocatable,dimension(:,:,:) :: cdr_add_north_avg   ! (along-boundary, z, CDR_LITE slot)
  real(kind=8),allocatable,dimension(:,:,:) :: cdr_rate_north

  real(kind=8),allocatable,dimension(:,:) :: h_north_avg

  real(kind=8),allocatable,dimension(:)   :: lat_north
  real(kind=8),allocatable,dimension(:)   :: lon_north

  real(kind=8),allocatable,dimension(:,:) :: ALK_add_south_avg
  real(kind=8),allocatable,dimension(:,:) :: DIC_add_south_avg

  real(kind=8),allocatable,dimension(:,:) :: ALK_rate_south
  real(kind=8),allocatable,dimension(:,:) :: DIC_rate_south
  real(kind=8),allocatable,dimension(:,:) :: ALK_alt_rate_south
  real(kind=8),allocatable,dimension(:,:) :: DIC_alt_rate_south

  real(kind=8),allocatable,dimension(:,:,:) :: cdr_add_south_avg   ! (along-boundary, z, CDR_LITE slot)
  real(kind=8),allocatable,dimension(:,:,:) :: cdr_rate_south

  real(kind=8),allocatable,dimension(:,:) :: h_south_avg

  real(kind=8),allocatable,dimension(:)   :: lat_south
  real(kind=8),allocatable,dimension(:)   :: lon_south

  real(kind=8),allocatable,dimension(:,:) :: ALK_add_east_avg
  real(kind=8),allocatable,dimension(:,:) :: DIC_add_east_avg

  real(kind=8),allocatable,dimension(:,:) :: ALK_rate_east
  real(kind=8),allocatable,dimension(:,:) :: DIC_rate_east
  real(kind=8),allocatable,dimension(:,:) :: ALK_alt_rate_east
  real(kind=8),allocatable,dimension(:,:) :: DIC_alt_rate_east

  real(kind=8),allocatable,dimension(:,:,:) :: cdr_add_east_avg   ! (along-boundary, z, CDR_LITE slot)
  real(kind=8),allocatable,dimension(:,:,:) :: cdr_rate_east

  real(kind=8),allocatable,dimension(:,:) :: h_east_avg

  real(kind=8),allocatable,dimension(:)   :: lat_east
  real(kind=8),allocatable,dimension(:)   :: lon_east

  real(kind=8),allocatable,dimension(:,:) :: ALK_add_west_avg
  real(kind=8),allocatable,dimension(:,:) :: DIC_add_west_avg

  real(kind=8),allocatable,dimension(:,:) :: ALK_rate_west
  real(kind=8),allocatable,dimension(:,:) :: DIC_rate_west
  real(kind=8),allocatable,dimension(:,:) :: ALK_alt_rate_west
  real(kind=8),allocatable,dimension(:,:) :: DIC_alt_rate_west

  real(kind=8),allocatable,dimension(:,:,:) :: cdr_add_west_avg   ! (along-boundary, z, CDR_LITE slot)
  real(kind=8),allocatable,dimension(:,:,:) :: cdr_rate_west

  real(kind=8),allocatable,dimension(:,:) :: h_west_avg

  real(kind=8),allocatable,dimension(:)   :: lat_west
  real(kind=8),allocatable,dimension(:)   :: lon_west

  public init_upscale, wrt_upscale, wrt_upscale_final, calc_forcing_rates, add_mixing_rates, read_nml_upscale

contains
!     ----------------------------------------------------------------------
  subroutine read_nml_upscale

    use, intrinsic :: iso_fortran_env, only: iostat_end
!     Read the "UPSCALE_SETTINGS" section of the namelist file
    integer(kind=4) ::  namelist_unit, ios
    character(len=20) :: sr_name = "read_nml_upscale"
    character(len=512) :: msg = ""
    logical :: marbl_run
    ! Read namelist (optional group: without it, no upscaling output)
    call open_namelist_file(namelist_unit)
    rewind(namelist_unit)

    read (unit=namelist_unit, nml=UPSCALE_SETTINGS, iostat=ios, iomsg=msg)

    if (ios /= 0 .and. ios /= iostat_end) then
      call error_log%raise_global(&
      &context = module_name//'/'//sr_name,&
      &info='could not read UPSCALE_SETTINGS'&
      &//' section of namelist file: '&
      &//trim(msg)&
      &)
    end if
    close(namelist_unit)
    record_uscl = nrpf_upscale  ! the first window opens a new file
    if (.not. do_upscale) return

    marbl_run = use_marbl
    if (.not. marbl_run .and. nt_cdr_oae + nt_cdr_dor == 0) then
      call error_log%raise_global(&
      &context = module_name//'/'//sr_name,&
      &info='UPSCALE_SETTINGS do_upscale = .true. needs MARBL tracers (use_marbl = .true.)'&
      &//' or CDR_LITE tracers (nt_cdr_oae or nt_cdr_dor > 0)')
    end if
    if (.not. spherical) then
      call error_log%raise_global(&
      &context = module_name//'/'//sr_name,&
      &info='UPSCALE_SETTINGS do_upscale = .true. needs GRID_SETTINGS spherical = .true.'&
      &//' (the output holds the longitudes and latitudes of the boundaries)')
    endif
  end subroutine read_nml_upscale

  subroutine init_upscale ![
    ! Allocate and initialize arrays.

    use param, only: lm, mm, mynode

    implicit none

    ! local
    logical,save :: done=.false.
    integer(kind=4) :: itot=0
    integer(kind=4) :: idx,k

    if (done) then
      return
    else
      done = .true.
    endif

    if (mynode==0) print *,'init upscale'

    icdr0 = iTandS + nt_passive
    ncdr_lite = 2*nt_cdr_oae + nt_cdr_dor
    marbl_add = min(iALK, iDIC, iALK_alt, iDIC_alt) > 0

    if (obc_north) then
#ifdef PARALLEL_IO
      allocate(ALK_add_north_avg(GLOBAL_1DX_ARRAY,1:nz) )
      allocate(DIC_add_north_avg(GLOBAL_1DX_ARRAY,1:nz) )
      allocate(ALK_rate_north(GLOBAL_1DX_ARRAY,1:nz) )
      allocate(DIC_rate_north(GLOBAL_1DX_ARRAY,1:nz) )
      allocate(ALK_alt_rate_north(GLOBAL_1DX_ARRAY,1:nz) )
      allocate(DIC_alt_rate_north(GLOBAL_1DX_ARRAY,1:nz) )
      allocate(h_north_avg(GLOBAL_1DX_ARRAY,1:nz) )
      allocate(lat_north(GLOBAL_1DX_ARRAY))
      allocate(lon_north(GLOBAL_1DX_ARRAY))
      ALK_add_north_avg(:,:) = 0
      DIC_add_north_avg(:,:) = 0
      ALK_rate_north(:,:) = 0
      DIC_rate_north(:,:) = 0
      ALK_alt_rate_north(:,:) = 0
      DIC_alt_rate_north(:,:) = 0
      h_north_avg(:,:) = 0
      lat_north(:) = 0
      lon_north(:) = 0
      allocate(cdr_add_north_avg(GLOBAL_1DX_ARRAY,1:nz,ncdr_lite)); cdr_add_north_avg(:,:,:) = 0
      allocate(cdr_rate_north(GLOBAL_1DX_ARRAY,1:nz,ncdr_lite));    cdr_rate_north(:,:,:) = 0
#else
      if (jnode==npy-1) then ! .not. north_exchng
        allocate(ALK_add_north_avg(GLOBAL_1DX_ARRAY,1:nz) )
        allocate(DIC_add_north_avg(GLOBAL_1DX_ARRAY,1:nz) )
        allocate(ALK_rate_north(GLOBAL_1DX_ARRAY,1:nz) )
        allocate(DIC_rate_north(GLOBAL_1DX_ARRAY,1:nz) )
        allocate(ALK_alt_rate_north(GLOBAL_1DX_ARRAY,1:nz) )
        allocate(DIC_alt_rate_north(GLOBAL_1DX_ARRAY,1:nz) )
        allocate(h_north_avg(GLOBAL_1DX_ARRAY,1:nz) )
        allocate(lat_north(GLOBAL_1DX_ARRAY))
        allocate(lon_north(GLOBAL_1DX_ARRAY))
        ALK_add_north_avg(:,:) = 0
        DIC_add_north_avg(:,:) = 0
        ALK_rate_north(:,:) = 0
        DIC_rate_north(:,:) = 0
        ALK_alt_rate_north(:,:) = 0
        DIC_alt_rate_north(:,:) = 0
        h_north_avg(:,:) = 0
        lat_north(:) = 0
        lon_north(:) = 0
        allocate(cdr_add_north_avg(GLOBAL_1DX_ARRAY,1:nz,ncdr_lite)); cdr_add_north_avg(:,:,:) = 0
        allocate(cdr_rate_north(GLOBAL_1DX_ARRAY,1:nz,ncdr_lite));    cdr_rate_north(:,:,:) = 0
      endif
#endif
    endif

    if (obc_south) then
#ifdef PARALLEL_IO
      allocate(ALK_add_south_avg(GLOBAL_1DX_ARRAY,1:nz) )
      allocate(DIC_add_south_avg(GLOBAL_1DX_ARRAY,1:nz) )
      allocate(ALK_rate_south(GLOBAL_1DX_ARRAY,1:nz) )
      allocate(DIC_rate_south(GLOBAL_1DX_ARRAY,1:nz) )
      allocate(ALK_alt_rate_south(GLOBAL_1DX_ARRAY,1:nz) )
      allocate(DIC_alt_rate_south(GLOBAL_1DX_ARRAY,1:nz) )
      allocate(h_south_avg(GLOBAL_1DX_ARRAY,1:nz) )
      allocate(lat_south(GLOBAL_1DX_ARRAY))
      allocate(lon_south(GLOBAL_1DX_ARRAY))
      ALK_add_south_avg(:,:) = 0
      DIC_add_south_avg(:,:) = 0
      ALK_rate_south(:,:) = 0
      DIC_rate_south(:,:) = 0
      ALK_alt_rate_south(:,:) = 0
      DIC_alt_rate_south(:,:) = 0
      h_south_avg(:,:) = 0
      lat_south(:) = 0
      lon_south(:) = 0
      allocate(cdr_add_south_avg(GLOBAL_1DX_ARRAY,1:nz,ncdr_lite)); cdr_add_south_avg(:,:,:) = 0
      allocate(cdr_rate_south(GLOBAL_1DX_ARRAY,1:nz,ncdr_lite));    cdr_rate_south(:,:,:) = 0
#else
      if (jnode==0) then ! .not. south_exchange
        allocate(ALK_add_south_avg(GLOBAL_1DX_ARRAY,1:nz) )
        allocate(DIC_add_south_avg(GLOBAL_1DX_ARRAY,1:nz) )
        allocate(ALK_rate_south(GLOBAL_1DX_ARRAY,1:nz) )
        allocate(DIC_rate_south(GLOBAL_1DX_ARRAY,1:nz) )
        allocate(ALK_alt_rate_south(GLOBAL_1DX_ARRAY,1:nz) )
        allocate(DIC_alt_rate_south(GLOBAL_1DX_ARRAY,1:nz) )
        allocate(h_south_avg(GLOBAL_1DX_ARRAY,1:nz) )
        allocate(lat_south(GLOBAL_1DX_ARRAY))
        allocate(lon_south(GLOBAL_1DX_ARRAY))
        ALK_add_south_avg(:,:) = 0
        DIC_add_south_avg(:,:) = 0
        ALK_rate_south(:,:) = 0
        DIC_rate_south(:,:) = 0
        ALK_alt_rate_south(:,:) = 0
        DIC_alt_rate_south(:,:) = 0
        h_south_avg(:,:) = 0
        lat_south(:) = 0
        lon_south(:) = 0
        allocate(cdr_add_south_avg(GLOBAL_1DX_ARRAY,1:nz,ncdr_lite)); cdr_add_south_avg(:,:,:) = 0
        allocate(cdr_rate_south(GLOBAL_1DX_ARRAY,1:nz,ncdr_lite));    cdr_rate_south(:,:,:) = 0
      endif
#endif
    endif

    if (obc_east) then
#ifdef PARALLEL_IO
      allocate(ALK_add_east_avg(GLOBAL_1DY_ARRAY,1:nz) )
      allocate(DIC_add_east_avg(GLOBAL_1DY_ARRAY,1:nz) )
      allocate(ALK_rate_east(GLOBAL_1DY_ARRAY,1:nz) )
      allocate(DIC_rate_east(GLOBAL_1DY_ARRAY,1:nz) )
      allocate(ALK_alt_rate_east(GLOBAL_1DY_ARRAY,1:nz) )
      allocate(DIC_alt_rate_east(GLOBAL_1DY_ARRAY,1:nz) )
      allocate(h_east_avg(GLOBAL_1DY_ARRAY,1:nz) )
      allocate(lat_east(GLOBAL_1DY_ARRAY))
      allocate(lon_east(GLOBAL_1DY_ARRAY))
      ALK_add_east_avg(:,:) = 0
      DIC_add_east_avg(:,:) = 0
      ALK_rate_east(:,:) = 0
      DIC_rate_east(:,:) = 0
      ALK_alt_rate_east(:,:) = 0
      DIC_alt_rate_east(:,:) = 0
      h_east_avg(:,:) = 0
      lat_east(:) = 0
      lon_east(:) = 0
      allocate(cdr_add_east_avg(GLOBAL_1DY_ARRAY,1:nz,ncdr_lite)); cdr_add_east_avg(:,:,:) = 0
      allocate(cdr_rate_east(GLOBAL_1DY_ARRAY,1:nz,ncdr_lite));    cdr_rate_east(:,:,:) = 0
#else
      if (inode==npx-1) then ! .not. east_exchng
        allocate(ALK_add_east_avg(GLOBAL_1DY_ARRAY,1:nz) )
        allocate(DIC_add_east_avg(GLOBAL_1DY_ARRAY,1:nz) )
        allocate(ALK_rate_east(GLOBAL_1DY_ARRAY,1:nz) )
        allocate(DIC_rate_east(GLOBAL_1DY_ARRAY,1:nz) )
        allocate(ALK_alt_rate_east(GLOBAL_1DY_ARRAY,1:nz) )
        allocate(DIC_alt_rate_east(GLOBAL_1DY_ARRAY,1:nz) )
        allocate(h_east_avg(GLOBAL_1DY_ARRAY,1:nz) )
        allocate(lat_east(GLOBAL_1DY_ARRAY))
        allocate(lon_east(GLOBAL_1DY_ARRAY))
        ALK_add_east_avg(:,:) = 0
        DIC_add_east_avg(:,:) = 0
        ALK_rate_east(:,:) = 0
        DIC_rate_east(:,:) = 0
        ALK_alt_rate_east(:,:) = 0
        DIC_alt_rate_east(:,:) = 0
        h_east_avg(:,:) = 0
        lat_east(:) = 0
        lon_east(:) = 0
        allocate(cdr_add_east_avg(GLOBAL_1DY_ARRAY,1:nz,ncdr_lite)); cdr_add_east_avg(:,:,:) = 0
        allocate(cdr_rate_east(GLOBAL_1DY_ARRAY,1:nz,ncdr_lite));    cdr_rate_east(:,:,:) = 0
      endif
#endif
    endif

    if (obc_west) then
#ifdef PARALLEL_IO
      allocate(ALK_add_west_avg(GLOBAL_1DY_ARRAY,1:nz) )
      allocate(DIC_add_west_avg(GLOBAL_1DY_ARRAY,1:nz) )
      allocate(ALK_rate_west(GLOBAL_1DY_ARRAY,1:nz) )
      allocate(DIC_rate_west(GLOBAL_1DY_ARRAY,1:nz) )
      allocate(ALK_alt_rate_west(GLOBAL_1DY_ARRAY,1:nz) )
      allocate(DIC_alt_rate_west(GLOBAL_1DY_ARRAY,1:nz) )
      allocate(h_west_avg(GLOBAL_1DY_ARRAY,1:nz) )
      allocate(lat_west(GLOBAL_1DY_ARRAY))
      allocate(lon_west(GLOBAL_1DY_ARRAY))
      ALK_add_west_avg(:,:) = 0
      DIC_add_west_avg(:,:) = 0
      ALK_rate_west(:,:) = 0
      DIC_rate_west(:,:) = 0
      ALK_alt_rate_west(:,:) = 0
      DIC_alt_rate_west(:,:) = 0
      h_west_avg(:,:) = 0
      lat_west(:) = 0
      lon_west(:) = 0
      allocate(cdr_add_west_avg(GLOBAL_1DY_ARRAY,1:nz,ncdr_lite)); cdr_add_west_avg(:,:,:) = 0
      allocate(cdr_rate_west(GLOBAL_1DY_ARRAY,1:nz,ncdr_lite));    cdr_rate_west(:,:,:) = 0
#else
      if (inode==0) then ! .not. west_exchng
        allocate(ALK_add_west_avg(GLOBAL_1DY_ARRAY,1:nz) )
        allocate(DIC_add_west_avg(GLOBAL_1DY_ARRAY,1:nz) )
        allocate(ALK_rate_west(GLOBAL_1DY_ARRAY,1:nz) )
        allocate(DIC_rate_west(GLOBAL_1DY_ARRAY,1:nz) )
        allocate(ALK_alt_rate_west(GLOBAL_1DY_ARRAY,1:nz) )
        allocate(DIC_alt_rate_west(GLOBAL_1DY_ARRAY,1:nz) )
        allocate(h_west_avg(GLOBAL_1DY_ARRAY,1:nz) )
        allocate(lat_west(GLOBAL_1DY_ARRAY))
        allocate(lon_west(GLOBAL_1DY_ARRAY))
        ALK_add_west_avg(:,:) = 0
        DIC_add_west_avg(:,:) = 0
        ALK_rate_west(:,:) = 0
        DIC_rate_west(:,:) = 0
        ALK_alt_rate_west(:,:) = 0
        DIC_alt_rate_west(:,:) = 0
        h_west_avg(:,:) = 0
        lat_west(:) = 0
        lon_west(:) = 0
        allocate(cdr_add_west_avg(GLOBAL_1DY_ARRAY,1:nz,ncdr_lite)); cdr_add_west_avg(:,:,:) = 0
        allocate(cdr_rate_west(GLOBAL_1DY_ARRAY,1:nz,ncdr_lite));    cdr_rate_west(:,:,:) = 0
      endif
#endif
    endif

  end subroutine init_upscale  !]
!----------------------------------------------------------------------
  subroutine calc_forcing_rates(itrc,k,FX,FE,istr,iend,jstr,jend) ![
    ! Start this step's boundary rates with the advective tracer flux
    ! (step3d_t, FX/FE positive in the +xi/+eta direction). Horizontal
    ! mixing adds its share later in the step (add_mixing_rates).
    implicit none
    integer(kind=4), intent(in) :: itrc,k
    real(kind=8), dimension(PRIVATE_2D_SCRATCH_ARRAY), intent(in) :: FX,FE
    integer(kind=4), intent(in) :: istr, iend, jstr, jend

    call store_boundary_rates(itrc,k,FX,FE,istr,iend,jstr,jend,1._8,.false.)
  end subroutine calc_forcing_rates  !]
!----------------------------------------------------------------------
  subroutine add_mixing_rates(itrc,k,FX,FE,istr,iend,jstr,jend,sgn) ![
    ! Add the horizontal mixing flux across the open-boundary faces to this
    ! step's boundary rates. sgn is +1 if FX/FE are positive in the +xi/+eta
    ! direction, -1 if the mixing code stores them with the opposite sign.
    implicit none
    integer(kind=4), intent(in) :: itrc,k
    real(kind=8), dimension(PRIVATE_2D_SCRATCH_ARRAY), intent(in) :: FX,FE
    integer(kind=4), intent(in) :: istr, iend, jstr, jend
    real(kind=8), intent(in) :: sgn

    call store_boundary_rates(itrc,k,FX,FE,istr,iend,jstr,jend,sgn,.true.)
  end subroutine add_mixing_rates  !]
!----------------------------------------------------------------------
  subroutine store_boundary_rates(itrc,k,FX,FE,istr,iend,jstr,jend,sgn,accumulate) ![
    ! Outward tracer flux [tracer m^3/s] through the open-boundary faces of
    ! level k: sgn*FE(:,jend+1) north, -sgn*FE(:,jstr) south, sgn*FX(iend+1,:)
    ! east, -sgn*FX(istr,:) west. Stored into the rate arrays of itrc, or
    ! added to them if accumulate.
    implicit none
    integer(kind=4), intent(in) :: itrc,k
    real(kind=8), dimension(PRIVATE_2D_SCRATCH_ARRAY), intent(in) :: FX,FE
    integer(kind=4), intent(in) :: istr, iend, jstr, jend
    real(kind=8), intent(in) :: sgn
    logical, intent(in) :: accumulate

    integer(kind=4) :: islot

    islot = cdr_uscl_slot(itrc)

    if (obc_north) then
      if (NORTHERN_EDGE) then
        if (itrc == iALK)     call store(ALK_rate_north(istr:iend,k),     sgn*FE(istr:iend,jend+1))
        if (itrc == iALK_alt) call store(ALK_alt_rate_north(istr:iend,k), sgn*FE(istr:iend,jend+1))
        if (itrc == iDIC)     call store(DIC_rate_north(istr:iend,k),     sgn*FE(istr:iend,jend+1))
        if (itrc == iDIC_alt) call store(DIC_alt_rate_north(istr:iend,k), sgn*FE(istr:iend,jend+1))
        if (islot > 0)        call store(cdr_rate_north(istr:iend,k,islot), sgn*FE(istr:iend,jend+1))
      endif
    endif

    if (obc_south) then
      if (SOUTHERN_EDGE) then
        if (itrc == iALK)     call store(ALK_rate_south(istr:iend,k),     -sgn*FE(istr:iend,jstr))
        if (itrc == iALK_alt) call store(ALK_alt_rate_south(istr:iend,k), -sgn*FE(istr:iend,jstr))
        if (itrc == iDIC)     call store(DIC_rate_south(istr:iend,k),     -sgn*FE(istr:iend,jstr))
        if (itrc == iDIC_alt) call store(DIC_alt_rate_south(istr:iend,k), -sgn*FE(istr:iend,jstr))
        if (islot > 0)        call store(cdr_rate_south(istr:iend,k,islot), -sgn*FE(istr:iend,jstr))
      endif
    endif

    if (obc_east) then
      if (EASTERN_EDGE) then
        if (itrc == iALK)     call store(ALK_rate_east(jstr:jend,k),     sgn*FX(iend+1,jstr:jend))
        if (itrc == iALK_alt) call store(ALK_alt_rate_east(jstr:jend,k), sgn*FX(iend+1,jstr:jend))
        if (itrc == iDIC)     call store(DIC_rate_east(jstr:jend,k),     sgn*FX(iend+1,jstr:jend))
        if (itrc == iDIC_alt) call store(DIC_alt_rate_east(jstr:jend,k), sgn*FX(iend+1,jstr:jend))
        if (islot > 0)        call store(cdr_rate_east(jstr:jend,k,islot), sgn*FX(iend+1,jstr:jend))
      endif
    endif

    if (obc_west) then
      if (WESTERN_EDGE) then
        if (itrc == iALK)     call store(ALK_rate_west(jstr:jend,k),     -sgn*FX(istr,jstr:jend))
        if (itrc == iALK_alt) call store(ALK_alt_rate_west(jstr:jend,k), -sgn*FX(istr,jstr:jend))
        if (itrc == iDIC)     call store(DIC_rate_west(jstr:jend,k),     -sgn*FX(istr,jstr:jend))
        if (itrc == iDIC_alt) call store(DIC_alt_rate_west(jstr:jend,k), -sgn*FX(istr,jstr:jend))
        if (islot > 0)        call store(cdr_rate_west(jstr:jend,k,islot), -sgn*FX(istr,jstr:jend))
      endif
    endif

  contains

    subroutine store(rate, flx)
      real(kind=8), intent(inout) :: rate(:)
      real(kind=8), intent(in)    :: flx(:)
      if (accumulate) then
        rate = rate + flx
      else
        rate = flx
      endif
    end subroutine store

  end subroutine store_boundary_rates  !]
!----------------------------------------------------------------------
  subroutine calc_average ![
    ! Update averages
    ! The average is always scaled properly throughout
    ! reset navg_rnd=0 after an output of the average
    use dimensions, only: i0, i1, j0, j1, inode, jnode
    use param, only: mynode
    implicit none

    ! local
    real(kind=8) :: coef

    navg = navg+1

    coef = 1._8/navg

    if (coef==1) then                                    ! this refreshes average (1-coef)=0
      if (mynode==0) write(*,'(7x,2A,F9.1)')&
      &'upscale :: started averaging.'
    endif

    if (obc_north) then
      if (jnode==npy-1) then
        ALK_add_north_avg(:,:) = ALK_add_north_avg(:,:)*(1-coef) +&
        &(ALK_rate_north(:,:) - ALK_alt_rate_north(:,:))*coef
        DIC_add_north_avg(:,:) = DIC_add_north_avg(:,:)*(1-coef) +&
        &(DIC_rate_north(:,:) - DIC_alt_rate_north(:,:))*coef
        cdr_add_north_avg(:,:,:) = cdr_add_north_avg(:,:,:)*(1-coef) +&
        &cdr_rate_north(:,:,:)*coef
        h_north_avg(:,:) = h_north_avg(:,:)*(1-coef) + Hz(:,j1,:)*coef
      endif
    endif

    if (obc_south) then
      if (jnode==0) then
        ALK_add_south_avg(:,:) = ALK_add_south_avg(:,:)*(1-coef) +&
        &(ALK_rate_south(:,:) - ALK_alt_rate_south(:,:))*coef
        DIC_add_south_avg(:,:) = DIC_add_south_avg(:,:)*(1-coef) +&
        &(DIC_rate_south(:,:) - DIC_alt_rate_south(:,:))*coef
        cdr_add_south_avg(:,:,:) = cdr_add_south_avg(:,:,:)*(1-coef) +&
        &cdr_rate_south(:,:,:)*coef
        h_south_avg(:,:) = h_south_avg(:,:)*(1-coef) + Hz(:,j0,:)*coef
      endif
    endif

    if (obc_east) then
      if (inode==npx-1) then
        ALK_add_east_avg(:,:) = ALK_add_east_avg(:,:)*(1-coef) +&
        &(ALK_rate_east(:,:) - ALK_alt_rate_east(:,:))*coef
        DIC_add_east_avg(:,:) = DIC_add_east_avg(:,:)*(1-coef) +&
        &(DIC_rate_east(:,:) - DIC_alt_rate_east(:,:))*coef
        cdr_add_east_avg(:,:,:) = cdr_add_east_avg(:,:,:)*(1-coef) +&
        &cdr_rate_east(:,:,:)*coef
        h_east_avg(:,:) = h_east_avg(:,:)*(1-coef) + Hz(i1,:,:)*coef
      endif
    endif

    if (obc_west) then
      if (inode==0) then
        ALK_add_west_avg(:,:) = ALK_add_west_avg(:,:)*(1-coef) +&
        &(ALK_rate_west(:,:) - ALK_alt_rate_west(:,:))*coef
        DIC_add_west_avg(:,:) = DIC_add_west_avg(:,:)*(1-coef) +&
        &(DIC_rate_west(:,:) - DIC_alt_rate_west(:,:))*coef
        cdr_add_west_avg(:,:,:) = cdr_add_west_avg(:,:,:)*(1-coef) +&
        &cdr_rate_west(:,:,:)*coef
        h_west_avg(:,:) = h_west_avg(:,:)*(1-coef) + Hz(i0,:,:)*coef
      endif
    endif

  end subroutine calc_average  !]
!----------------------------------------------------------------------
  subroutine wrt_upscale ![
    ! Called once per step from step3d_t, where time is the start of the step:
    ! add the step's boundary fluxes to the current window, and write the
    ! window once it spans output_period_upscale.
    implicit none

    if (navg == 0) then
      avg_begin_time = time
      ! A file is opened at the start of its first window, so its name is the
      ! start of the period it covers
      if (record_uscl == nrpf_upscale) then
        call create_upscale_file(fname_uscl)
        record_uscl = 0
        coords_written = .false.
      endif
    endif

    call calc_average
    otime = otime + dt

    if (period_reached(otime, output_period_upscale)) call wrt_upscale_record(time+dt)

  end subroutine wrt_upscale  !]
!----------------------------------------------------------------------
  subroutine wrt_upscale_final ![
    ! Called after the time loop, where time is the end of the run: write the
    ! last window if it is partial. Its steps are already in the average.
    implicit none
    if (navg > 0) call wrt_upscale_record(time)
  end subroutine wrt_upscale_final  !]
!----------------------------------------------------------------------
  subroutine wrt_upscale_record(end_time) ![
    ! Write the average over the window [avg_begin_time, end_time] and start a
    ! new window. ocean_time is the end of the window.
    implicit none
    real(kind=8), intent(in) :: end_time

! local
    character(len=18) :: sr_name = "wrt_upscale_record"
    integer(kind=4) :: ierr,ncid
    integer(kind=4),dimension(3) :: start2D

#ifdef PARALLEL_IO
      record_uscl = record_uscl+1

      start2D = (/1,1,record_uscl/)

      if (mynode == 0) then
        ierr=nf90_open(fname_uscl,nf90_write,ncid)
        if (ierr/=nf90_noerr) then
          call error_log%check_netcdf_status(netcdf_status=ierr, &
            info="error opening "//trim(fname_uscl), &
            context=module_name//"/"//sr_name)
        end if
        call nc_set_record_nofill(ncid)
        call ncwrite(ncid,'ocean_time',(/end_time/),(/record_uscl/))
        call ncwrite(ncid,'avg_begin_time',(/avg_begin_time/),(/record_uscl/))
        call ncwrite(ncid,'avg_end_time',(/end_time/),(/record_uscl/))
        ierr=nf90_close(ncid)
      endif
      call error_log%abort_check()
      call MPI_Barrier(ocean_grid_comm, ierr)

      call pio_open_or_abort(trim(fname_uscl), module_name//"/"//sr_name, PIO_write)
      ncid = 0  ! unused when PP=.true.; required by ncwrite interface

      if (.not. coords_written) then
        call wrt_upscale_coords(.true., ncid)
        coords_written = .true.
      endif

      if (obc_north) then
        pio_gtype = 'n2rw'
        if (marbl_add) call ncwrite(ncid,'ALK_add_north',ALK_add_north_avg(i0:i1,:),(/1,1,record_uscl/),.true.)
        if (marbl_add) call ncwrite(ncid,'DIC_add_north',DIC_add_north_avg(i0:i1,:),(/1,1,record_uscl/),.true.)
        call wrt_cdr_uscl(ncid,'north',cdr_add_north_avg(i0:i1,:,:),.true.)
        call ncwrite(ncid,'h_north',h_north_avg(i0:i1,:),(/1,1,record_uscl/),.true.)
        if (jnode==npy-1) then
          ALK_add_north_avg(:,:) = 0
          DIC_add_north_avg(:,:) = 0
          cdr_add_north_avg(:,:,:) = 0
          h_north_avg(:,:) = 0
        endif
      endif

      if (obc_south) then
        pio_gtype = 's2rw'
        if (marbl_add) call ncwrite(ncid,'ALK_add_south',ALK_add_south_avg(i0:i1,:),(/1,1,record_uscl/),.true.)
        if (marbl_add) call ncwrite(ncid,'DIC_add_south',DIC_add_south_avg(i0:i1,:),(/1,1,record_uscl/),.true.)
        call wrt_cdr_uscl(ncid,'south',cdr_add_south_avg(i0:i1,:,:),.true.)
        call ncwrite(ncid,'h_south',h_south_avg(i0:i1,:),(/1,1,record_uscl/),.true.)
        if (jnode==0) then
          ALK_add_south_avg(:,:) = 0
          DIC_add_south_avg(:,:) = 0
          cdr_add_south_avg(:,:,:) = 0
          h_south_avg(:,:) = 0
        endif
      endif

      if (obc_east) then
        pio_gtype = 'e2rw'
        if (marbl_add) call ncwrite(ncid,'ALK_add_east',ALK_add_east_avg(j0:j1,:),(/1,1,record_uscl/),.true.)
        if (marbl_add) call ncwrite(ncid,'DIC_add_east',DIC_add_east_avg(j0:j1,:),(/1,1,record_uscl/),.true.)
        call wrt_cdr_uscl(ncid,'east',cdr_add_east_avg(j0:j1,:,:),.true.)
        call ncwrite(ncid,'h_east',h_east_avg(j0:j1,:),(/1,1,record_uscl/),.true.)
        if (inode==npx-1) then
          ALK_add_east_avg(:,:) = 0
          DIC_add_east_avg(:,:) = 0
          cdr_add_east_avg(:,:,:) = 0
          h_east_avg(:,:) = 0
        endif
      endif

      if (obc_west) then
        pio_gtype = 'w2rw'
        if (marbl_add) call ncwrite(ncid,'ALK_add_west',ALK_add_west_avg(j0:j1,:),(/1,1,record_uscl/),.true.)
        if (marbl_add) call ncwrite(ncid,'DIC_add_west',DIC_add_west_avg(j0:j1,:),(/1,1,record_uscl/),.true.)
        call wrt_cdr_uscl(ncid,'west',cdr_add_west_avg(j0:j1,:,:),.true.)
        call ncwrite(ncid,'h_west',h_west_avg(j0:j1,:),(/1,1,record_uscl/),.true.)
        if (inode==0) then
          ALK_add_west_avg(:,:) = 0
          DIC_add_west_avg(:,:) = 0
          cdr_add_west_avg(:,:,:) = 0
          h_west_avg(:,:) = 0
        endif
      endif

      call error_log%abort_check()
      call MPI_Barrier(ocean_grid_comm, ierr)
      call PIO_closefile(pio_FileDesc)

#else
      ierr=nf90_open(fname_uscl,nf90_write,ncid)
      record_uscl = record_uscl+1

      start2D = (/1,1,record_uscl/)

      call ncwrite(ncid,'ocean_time',(/end_time/),(/record_uscl/))
      call ncwrite(ncid,'avg_begin_time',(/avg_begin_time/),(/record_uscl/))
      call ncwrite(ncid,'avg_end_time',(/end_time/),(/record_uscl/))

      if (obc_north) then
        if (jnode==npy-1) then
          if (marbl_add) call ncwrite(ncid,'ALK_add_north',ALK_add_north_avg(i0:i1,:),(/1,1,record_uscl/))
          if (marbl_add) call ncwrite(ncid,'DIC_add_north',DIC_add_north_avg(i0:i1,:),(/1,1,record_uscl/))
          call wrt_cdr_uscl(ncid,'north',cdr_add_north_avg(i0:i1,:,:),.false.)
          call ncwrite(ncid,'h_north',h_north_avg(i0:i1,:),(/1,1,record_uscl/))
          ALK_add_north_avg(:,:) = 0
          DIC_add_north_avg(:,:) = 0
          cdr_add_north_avg(:,:,:) = 0
          h_north_avg(:,:) = 0
        endif
      endif

      if (obc_south) then
        if (jnode==0) then
          if (marbl_add) call ncwrite(ncid,'ALK_add_south',ALK_add_south_avg(i0:i1,:),(/1,1,record_uscl/))
          if (marbl_add) call ncwrite(ncid,'DIC_add_south',DIC_add_south_avg(i0:i1,:),(/1,1,record_uscl/))
          call wrt_cdr_uscl(ncid,'south',cdr_add_south_avg(i0:i1,:,:),.false.)
          call ncwrite(ncid,'h_south',h_south_avg(i0:i1,:),(/1,1,record_uscl/))
          ALK_add_south_avg(:,:) = 0
          DIC_add_south_avg(:,:) = 0
          cdr_add_south_avg(:,:,:) = 0
          h_south_avg(:,:) = 0
        endif
      endif

      if (obc_east) then
        if (inode==npx-1) then
          if (marbl_add) call ncwrite(ncid,'ALK_add_east',ALK_add_east_avg(j0:j1,:),(/1,1,record_uscl/))
          if (marbl_add) call ncwrite(ncid,'DIC_add_east',DIC_add_east_avg(j0:j1,:),(/1,1,record_uscl/))
          call wrt_cdr_uscl(ncid,'east',cdr_add_east_avg(j0:j1,:,:),.false.)
          call ncwrite(ncid,'h_east',h_east_avg(j0:j1,:),(/1,1,record_uscl/))
          ALK_add_east_avg(:,:) = 0
          DIC_add_east_avg(:,:) = 0
          cdr_add_east_avg(:,:,:) = 0
          h_east_avg(:,:) = 0
        endif
      endif

      if (obc_west) then
        if (inode==0) then
          if (marbl_add) call ncwrite(ncid,'ALK_add_west',ALK_add_west_avg(j0:j1,:),(/1,1,record_uscl/))
          if (marbl_add) call ncwrite(ncid,'DIC_add_west',DIC_add_west_avg(j0:j1,:),(/1,1,record_uscl/))
          call wrt_cdr_uscl(ncid,'west',cdr_add_west_avg(j0:j1,:,:),.false.)
          call ncwrite(ncid,'h_west',h_west_avg(j0:j1,:),(/1,1,record_uscl/))
          ALK_add_west_avg(:,:) = 0
          DIC_add_west_avg(:,:) = 0
          cdr_add_west_avg(:,:,:) = 0
          h_west_avg(:,:) = 0
        endif
      endif

      ierr=nf90_close(ncid)
#endif

      otime = 0
      navg=0

  end subroutine wrt_upscale_record  !]
! ----------------------------------------------------------------------
  subroutine create_upscale_file(fname) ![
    implicit none

    !input/output
    character(len=max_name_size),intent(out) :: fname

    !local
    integer(kind=4) :: ncid,ierr

#ifdef PARALLEL_IO
    if (mynode == 0) then
      call create_file('_uscl',fname,nonode=.true.)

      ierr=nf90_open(fname,nf90_write,ncid)
      ierr=nf90_redef(ncid)
      if (ierr/=nf90_noerr) then
        call error_log%check_netcdf_status(netcdf_status=ierr, &
          context=module_name//"/create_upscale_file", &
          info="nf90_redef for file "//trim(fname))
      end if

      ! Make sure all necessary dimensions are in all files
      ierr=nccreate(ncid,'',(/dn_xr,dn_yr,dn_zr,dn_tm/),(/ds_xr,ds_yr,ds_zr,0/))
      call def_upscale_vars(ncid, .true.)

      ierr = nf90_enddef(ncid)
      if (ierr/=nf90_noerr) then
        call error_log%check_netcdf_status(netcdf_status=ierr, &
          context=module_name//"/create_upscale_file", &
          info="nf90_enddef for file "//trim(fname))
      end if
      ierr = nf90_close(ncid)
    endif
    call error_log%abort_check()
    call MPI_Bcast(fname,max_name_size,MPI_CHARACTER,0,ocean_grid_comm,ierr)
    call MPI_Barrier(ocean_grid_comm, ierr)
#else ! PARALLEL_IO
    call create_file('_uscl',fname)

    ierr=nf90_open(fname,nf90_write,ncid)
    ierr=nf90_redef(ncid)

    ! Make sure all necessary dimensions are in all files
    ierr=nccreate(ncid,'',(/dn_xr,dn_yr,dn_zr,dn_tm/),(/ds_xr,ds_yr,ds_zr,0/))
    call def_upscale_vars(ncid, .false.)

    ierr = nf90_enddef(ncid)
    call wrt_upscale_coords(.false., ncid)
    ierr = nf90_close(ncid)
#endif ! PARALLEL_IO
  end subroutine create_upscale_file !]
! ----------------------------------------------------------------------
  subroutine def_upscale_vars(ncid, all_boundaries)  ![
    ! Define upscale variables on rank 0 (all_boundaries=.true.) or
    ! only for open boundaries on the local tile (serial I/O).

    implicit none

    integer(kind=4), intent(in) :: ncid
    logical, intent(in) :: all_boundaries
    integer(kind=4)             :: ierr, varid

    ! Same units as ocean_time
    varid = nccreate(ncid,'avg_begin_time',(/dn_tm/),(/0/),nf90_double)
    ierr = nf90_put_att(ncid,varid,'long_name','Time at beginning of averaging period')
    ierr = nf90_put_att(ncid,varid,'units','second')

    varid = nccreate(ncid,'avg_end_time',(/dn_tm/),(/0/),nf90_double)
    ierr = nf90_put_att(ncid,varid,'long_name','Time at end of averaging period')
    ierr = nf90_put_att(ncid,varid,'units','second')

    if (obc_north) then
      if (all_boundaries .or. jnode==npy-1) then
      if (marbl_add) then
        varid = nccreate(ncid,'ALK_add_north',(/dn_xr,dn_zr,dn_tm/),(/ds_xr,ds_zr,0/),uscl_prec)
        ierr = nf90_put_att(ncid,varid,'long_name',&
        &'ALK additionality on northern boundary')
        ierr = nf90_put_att(ncid,varid,'units',flux_units(iALK))

        varid = nccreate(ncid,'DIC_add_north',(/dn_xr,dn_zr,dn_tm/),(/ds_xr,ds_zr,0/),uscl_prec)
        ierr = nf90_put_att(ncid,varid,'long_name',&
        &'DIC additionality on northern boundary')
        ierr = nf90_put_att(ncid,varid,'units',flux_units(iDIC))
      endif

      call def_cdr_uscl_vars(ncid,'north','northern',dn_xr,ds_xr)

      varid = nccreate(ncid,'h_north',(/dn_xr,dn_zr,dn_tm/),(/ds_xr,ds_zr,0/),uscl_prec)
      ierr = nf90_put_att(ncid,varid,'long_name',&
      &'Layer thickness on northern boundary')
      ierr = nf90_put_att(ncid,varid,'units','meters')

      varid = nccreate(ncid,'lat_north',(/dn_xr/),(/ds_xr/),uscl_prec)
      ierr = nf90_put_att(ncid,varid,'long_name',&
      &'Latitudes of tracer points on northern boundary')
      ierr = nf90_put_att(ncid,varid,'units','degrees')

      varid = nccreate(ncid,'lon_north',(/dn_xr/),(/ds_xr/),uscl_prec)
      ierr = nf90_put_att(ncid,varid,'long_name',&
      &'Longitudes of tracer points on northern boundary')
      ierr = nf90_put_att(ncid,varid,'units','degrees')
      endif
    endif

    if (obc_south) then
      if (all_boundaries .or. jnode==0) then
      if (marbl_add) then
        varid = nccreate(ncid,'ALK_add_south',(/dn_xr,dn_zr,dn_tm/),(/ds_xr,ds_zr,0/),uscl_prec)
        ierr = nf90_put_att(ncid,varid,'long_name',&
        &'ALK additionality on southern boundary')
        ierr = nf90_put_att(ncid,varid,'units',flux_units(iALK))

        varid = nccreate(ncid,'DIC_add_south',(/dn_xr,dn_zr,dn_tm/),(/ds_xr,ds_zr,0/),uscl_prec)
        ierr = nf90_put_att(ncid,varid,'long_name',&
        &'DIC additionality on southern boundary')
        ierr = nf90_put_att(ncid,varid,'units',flux_units(iDIC))
      endif

      call def_cdr_uscl_vars(ncid,'south','southern',dn_xr,ds_xr)

      varid = nccreate(ncid,'h_south',(/dn_xr,dn_zr,dn_tm/),(/ds_xr,ds_zr,0/),uscl_prec)
      ierr = nf90_put_att(ncid,varid,'long_name',&
      &'Layer thickness on southern boundary')
      ierr = nf90_put_att(ncid,varid,'units','meters')

      varid = nccreate(ncid,'lat_south',(/dn_xr/),(/ds_xr/),uscl_prec)
      ierr = nf90_put_att(ncid,varid,'long_name',&
      &'Latitudes of tracer points on southern boundary')
      ierr = nf90_put_att(ncid,varid,'units','degrees')

      varid = nccreate(ncid,'lon_south',(/dn_xr/),(/ds_xr/),uscl_prec)
      ierr = nf90_put_att(ncid,varid,'long_name',&
      &'Longitudes of tracer points on southern boundary')
      ierr = nf90_put_att(ncid,varid,'units','degrees')
      endif
    endif

    if (obc_east) then
      if (all_boundaries .or. inode==npx-1) then
      if (marbl_add) then
        varid = nccreate(ncid,'ALK_add_east',(/dn_yr,dn_zr,dn_tm/),(/ds_yr,ds_zr,0/),uscl_prec)
        ierr = nf90_put_att(ncid,varid,'long_name',&
        &'ALK additionality on eastern boundary')
        ierr = nf90_put_att(ncid,varid,'units',flux_units(iALK))

        varid = nccreate(ncid,'DIC_add_east',(/dn_yr,dn_zr,dn_tm/),(/ds_yr,ds_zr,0/),uscl_prec)
        ierr = nf90_put_att(ncid,varid,'long_name',&
        &'DIC additionality on eastern boundary')
        ierr = nf90_put_att(ncid,varid,'units',flux_units(iDIC))
      endif

      call def_cdr_uscl_vars(ncid,'east','eastern',dn_yr,ds_yr)

      varid = nccreate(ncid,'h_east',(/dn_yr,dn_zr,dn_tm/),(/ds_yr,ds_zr,0/),uscl_prec)
      ierr = nf90_put_att(ncid,varid,'long_name',&
      &'Layer thickness on eastern boundary')
      ierr = nf90_put_att(ncid,varid,'units','meters')

      varid = nccreate(ncid,'lat_east',(/dn_yr/),(/ds_yr/),uscl_prec)
      ierr = nf90_put_att(ncid,varid,'long_name',&
      &'Latitudes of tracer points on eastern boundary')
      ierr = nf90_put_att(ncid,varid,'units','degrees')

      varid = nccreate(ncid,'lon_east',(/dn_yr/),(/ds_yr/),uscl_prec)
      ierr = nf90_put_att(ncid,varid,'long_name',&
      &'Longitudes of tracer points on eastern boundary')
      ierr = nf90_put_att(ncid,varid,'units','degrees')
      endif
    endif

    if (obc_west) then
      if (all_boundaries .or. inode==0) then
      if (marbl_add) then
        varid = nccreate(ncid,'ALK_add_west',(/dn_yr,dn_zr,dn_tm/),(/ds_yr,ds_zr,0/),uscl_prec)
        ierr = nf90_put_att(ncid,varid,'long_name',&
        &'ALK additionality on western boundary')
        ierr = nf90_put_att(ncid,varid,'units',flux_units(iALK))

        varid = nccreate(ncid,'DIC_add_west',(/dn_yr,dn_zr,dn_tm/),(/ds_yr,ds_zr,0/),uscl_prec)
        ierr = nf90_put_att(ncid,varid,'long_name',&
        &'DIC additionality on western boundary')
        ierr = nf90_put_att(ncid,varid,'units',flux_units(iDIC))
      endif

      call def_cdr_uscl_vars(ncid,'west','western',dn_yr,ds_yr)

      varid = nccreate(ncid,'h_west',(/dn_yr,dn_zr,dn_tm/),(/ds_yr,ds_zr,0/),uscl_prec)
      ierr = nf90_put_att(ncid,varid,'long_name',&
      &'Layer thickness on western boundary')
      ierr = nf90_put_att(ncid,varid,'units','meters')

      varid = nccreate(ncid,'lat_west',(/dn_yr/),(/ds_yr/),uscl_prec)
      ierr = nf90_put_att(ncid,varid,'long_name',&
      &'Latitudes of tracer points on western boundary')
      ierr = nf90_put_att(ncid,varid,'units','degrees')

      varid = nccreate(ncid,'lon_west',(/dn_yr/),(/ds_yr/),uscl_prec)
      ierr = nf90_put_att(ncid,varid,'long_name',&
      &'Longitudes of tracer points on western boundary')
      ierr = nf90_put_att(ncid,varid,'units','degrees')
      endif
    endif

  end subroutine def_upscale_vars  !]
! ----------------------------------------------------------------------
  subroutine wrt_upscale_coords(use_pio, ncid)  ![
    ! Write static boundary lat/lon coordinates from boundary tiles.

    implicit none

    logical, intent(in) :: use_pio
    integer(kind=4), intent(in) :: ncid

    if (obc_north) then
      if (use_pio) then
        pio_gtype = 'n1rw'
        call ncwrite(ncid,'lat_north',latr(i0:i1,j1), PP=.true.)
        call ncwrite(ncid,'lon_north',lonr(i0:i1,j1), PP=.true.)
      elseif (jnode==npy-1) then
        call ncwrite(ncid,'lat_north',latr(i0:i1,j1),(/1/))
        call ncwrite(ncid,'lon_north',lonr(i0:i1,j1),(/1/))
      endif
    endif

    if (obc_south) then
      if (use_pio) then
        pio_gtype = 's1rw'
        call ncwrite(ncid,'lat_south',latr(i0:i1,j0), PP=.true.)
        call ncwrite(ncid,'lon_south',lonr(i0:i1,j0), PP=.true.)
      elseif (jnode==0) then
        call ncwrite(ncid,'lat_south',latr(i0:i1,j0),(/1/))
        call ncwrite(ncid,'lon_south',lonr(i0:i1,j0),(/1/))
      endif
    endif

    if (obc_east) then
      if (use_pio) then
        pio_gtype = 'e1rw'
        call ncwrite(ncid,'lat_east',latr(i1,j0:j1), PP=.true.)
        call ncwrite(ncid,'lon_east',lonr(i1,j0:j1), PP=.true.)
      elseif (inode==npx-1) then
        call ncwrite(ncid,'lat_east',latr(i1,j0:j1),(/1/))
        call ncwrite(ncid,'lon_east',lonr(i1,j0:j1),(/1/))
      endif
    endif

    if (obc_west) then
      if (use_pio) then
        pio_gtype = 'w1rw'
        call ncwrite(ncid,'lat_west',latr(i0,j0:j1), PP=.true.)
        call ncwrite(ncid,'lon_west',lonr(i0,j0:j1), PP=.true.)
      elseif (inode==0) then
        call ncwrite(ncid,'lat_west',latr(i0,j0:j1),(/1/))
        call ncwrite(ncid,'lon_west',lonr(i0,j0:j1),(/1/))
      endif
    endif

  end subroutine wrt_upscale_coords  !]
! ----------------------------------------------------------------------
  integer(kind=4) function cdr_uscl_slot(itrc) ![
    ! Slot of tracer itrc in the cdr_* arrays, or 0 if it is not a CDR_LITE tracer.
    implicit none
    integer(kind=4), intent(in) :: itrc
    if (itrc > icdr0 .and. itrc <= icdr0 + ncdr_lite) then
      cdr_uscl_slot = itrc - icdr0
    else
      cdr_uscl_slot = 0
    endif
  end function cdr_uscl_slot  !]
! ----------------------------------------------------------------------
  function flux_units(itrc) ![
    ! Units of a boundary rate: the flux through one cell face, tracer x m^3/s
    ! (e.g. "meq/m^3 * m3/s" = meq/s).
    implicit none
    integer(kind=4), intent(in) :: itrc
    character(len=len_trim(t_units(itrc))+7) :: flux_units
    flux_units = trim(t_units(itrc))//' * m3/s'
  end function flux_units  !]
! ----------------------------------------------------------------------
  subroutine wrt_cdr_uscl(ncid, side, add, use_pio) ![
    ! Write the time-averaged boundary flux of every CDR_LITE tracer on one side.
    implicit none
    integer(kind=4), intent(in) :: ncid
    character(len=*), intent(in) :: side
    real(kind=8), intent(in) :: add(:,:,:)   ! (along-boundary, z, slot), already sliced to the tile
    logical, intent(in) :: use_pio
    integer(kind=4) :: islot

    do islot=1,ncdr_lite
      if (use_pio) then
        call ncwrite(ncid,trim(t_vname(icdr0+islot))//'_add_'//trim(side),&
        &add(:,:,islot),(/1,1,record_uscl/),.true.)
      else
        call ncwrite(ncid,trim(t_vname(icdr0+islot))//'_add_'//trim(side),&
        &add(:,:,islot),(/1,1,record_uscl/))
      endif
    enddo
  end subroutine wrt_cdr_uscl  !]
! ----------------------------------------------------------------------
  subroutine def_cdr_uscl_vars(ncid, side, side_adj, dimn1, dims1) ![
    ! Define <t_vname>_add_<side> for every CDR_LITE tracer.
    implicit none
    integer(kind=4), intent(in) :: ncid, dims1
    character(len=*), intent(in) :: side, side_adj
    character(len=7), intent(in) :: dimn1
    integer(kind=4) :: ierr, varid, islot, itrc

    do islot=1,ncdr_lite
      itrc = icdr0 + islot
      varid = nccreate(ncid,trim(t_vname(itrc))//'_add_'//trim(side),&
      &(/dimn1,dn_zr,dn_tm/),(/dims1,ds_zr,0/),uscl_prec)
      ierr = nf90_put_att(ncid,varid,'long_name',&
      &trim(t_vname(itrc))//' additionality on '//trim(side_adj)//' boundary')
      ierr = nf90_put_att(ncid,varid,'units',flux_units(itrc))
    enddo
  end subroutine def_cdr_uscl_vars  !]
! ----------------------------------------------------------------------

end module upscale_output
