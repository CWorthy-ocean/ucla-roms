module surf_flux
  ! Declaration of surface flux variables
  ! Output of surface fluxes
  ! Sets fields for flux correction

  ! Devin Dollery & Jeroen Molemaker (2020-2022)

#include "set_global_definitions.h"
  use namelist_open_mod, only: open_namelist_file
  use param, only: max_name_size
  use param, only: mynode, lm, mm, ocean_grid_comm, nt, cdr_lite_on, salinity, use_marbl
  use dimensions, only: i0, i1, j0, j1, eta_rho, eta_v, xi_rho, xi_u&
  &, ds_xr, ds_yr, ds_xu, ds_yv
  use roms_read_write, only:&
  &ncforce, dn_tm, dn_xr, dn_xu, dn_yr&
  &, dn_yv, create_file, store_string_att
  use nc_read_write, only: nccreate, ncwrite, nc_set_record_nofill
  use netcdf, only:&
  &nf90_global, nf90_write, nf90_nofill,&
  &nf90_open, nf90_put_att, nf90_close, nf90_set_fill, nf90_redef
  use scalars, only: dt, iic, nt, tdays, time, day2sec
  use pio_roms, only: pio_gtype
#ifdef PARALLEL_IO
  use pio_roms, only: pio_FileDesc, pio_IoSystem, pio_type, pio_file_is_open, pio_open_or_abort
  use pio_roms, only: pio_out_nc4, pio_out_open, pio_out_close, pio_nc4_def_chunking
  use pio, only : PIO_closefile, PIO_write
#endif
  use mpi_f08, only: MPI_CHARACTER, mpi_bcast

  use error_handling_mod, only: error_log
  implicit none

  private
  character(len=9) :: module_name = "surf_flx"
  ! Surface restoring switches (namelist keys of SURFACE_RESTORING_SETTINGS, read by
  ! read_nml_surf_flx, which comes after SURF_FRC_SETTINGS in bulk_frc.F90)
  logical, public :: restore_sss = .false., restore_sst = .false., restore_dic_alk = .false.
  ! "not set" marker of the restoring rates, which have no default
  real, parameter :: rate_unset = -9.99e30
  ! SURF_FRC_SETTINGS surf_frc_type (read by bulk_frc read_nml_surf_frc): 'bulk' (bulk formulae, the
  ! default), 'flux' (the fluxes read from the forcing files) or 'none' (all surface fluxes zero)
  character(len=8), public :: surf_frc_type = 'bulk'
  logical, public :: bulk_frc_on = .true., flux_frc_on = .false.

  ! edit variable name and time name to match input netcdf file if necessary:
  type (ncforce) :: nc_sst  = ncforce(vname='sst',tname='sst_time' )       ! sea-surface temperature (SST) data
  ! Restoring time-scale. coefficient expressed kinematically as piston velocity (m/s):
  real,public :: dSSTdt = rate_unset  ! SST restoring rate [cm/day]     (needs restore_sst)

  real,public :: dSSSdt = rate_unset  ! SSS restoring rate [cm/day]     (needs restore_sss)
  type (ncforce) :: nc_sss  = ncforce(vname='sss' ,tname='sss_time'  ) ! sea-surface salinity (SSS) data
  type (ncforce) :: nc_sdic = ncforce(vname='sDIC',tname='sDIC_time' )     ! sea-surface DIC data
  type (ncforce) :: nc_salk = ncforce(vname='sALK',tname='sALK_time' ) ! sea-surface ALK data
  real,public :: dCdt   = rate_unset  ! DIC/Alk restoring rate [cm/day] (needs restore_dic_alk)

  real(kind=8), public    :: output_period_sflx = 120       ! output averaging period in seconds
  integer(kind=4), public :: nrpf_sflx          = 10 ! total recs per file
  logical, public ::&
  &wrt_smflx = .false., wrt_stflx = .false., wrt_swflx = .false., sflx_avg = .false.
  ! Output the surface restoring fluxes of the restoring terms that are on
  logical, public :: wrt_rstflx = .false.
  ! Any surface-flux output requested (set by read_nml_surf_flx)
  logical, public, protected :: do_sflx = .false.
  namelist /SURF_FLX_OUTPUT_SETTINGS/ output_period_sflx, nrpf_sflx,&
  &wrt_smflx, wrt_stflx, wrt_swflx, sflx_avg, wrt_rstflx
  namelist /SURFACE_RESTORING_SETTINGS/ restore_sss, dSSSdt, restore_sst, dSSTdt, restore_dic_alk, dCdt

  logical :: init_done=.false.        ! flag to init surf_flux
  integer(kind=4) :: navg_sflx = 0            ! number of samples in average

  ! Surface momemtum flux [m^2/s^2] units as per Eq.Sys. m^2/s^2 not N/m^2
  ! possibly make sustr_r,svstr_r private to bulk_frc, and add here ustar instead
  real(kind=8),public,allocatable,dimension(:,:)   :: sustr    ! stress u-point: used in Eq.System
  real(kind=8),public,allocatable,dimension(:,:)   :: sustr_r  ! rho-point, only used in lmd_kpp to get ustar
  real(kind=8),public,allocatable,dimension(:,:)   :: svstr    ! v-point: used in Eq.System
  real(kind=8),public,allocatable,dimension(:,:)   :: svstr_r  ! rho-point, only used in lmd_kpp to get ustar
  real(kind=8),public,allocatable,dimension(:,:,:) :: stflx    ! Surface fluxes of tracer type variables (rho-points
  real(kind=8),public,allocatable,dimension(:,:)   :: srflx    ! Short-wave radiation surface flux
  real(kind=8),public,allocatable,dimension(:,:)   :: swflx ! Precip minus evaporation flux (surface water flux)

  ! Restoring fluxes, included in stflx (allocated if wrt_rstflx and the term is on)
  real(kind=8),public,allocatable,dimension(:,:)   :: shflx_rst   ! heat (SST restoring)
  real(kind=8),public,allocatable,dimension(:,:)   :: ssflx_rst   ! salinity (SSS restoring)
  real(kind=8),public,allocatable,dimension(:,:)   :: dicflx_rst  ! DIC (sDIC restoring)
  real(kind=8),public,allocatable,dimension(:,:)   :: alkflx_rst  ! alkalinity (sALK restoring)

  real(kind=8),public,allocatable,dimension(:,:) ::  uwnd             ! time interpolated u-wind
  real(kind=8),public,allocatable,dimension(:,:) ::  vwnd             ! time interpolated v-wind

  character(len=5) :: sustr_name = 'sustr'
  character(len=5) :: svstr_name = 'svstr'
  character(len=5) :: shflx_name = 'shflx'
  character(len=5) :: ssflx_name = 'ssflx'

  ! averages of surface fluxes
  real(kind=8),allocatable,dimension(:,:)  :: sustr_avg     ! surf stress u-point average
  real(kind=8),allocatable,dimension(:,:)  :: svstr_avg     ! surf stress v-point average
  real(kind=8),allocatable,dimension(:,:,:):: stflx_avg     ! surf tracer flux average
  real(kind=8),allocatable,dimension(:,:)  :: swflx_avg ! surf srw flux average
  real(kind=8),allocatable,dimension(:,:)  :: shflx_rst_avg   ! restoring flux averages
  real(kind=8),allocatable,dimension(:,:)  :: ssflx_rst_avg
  real(kind=8),allocatable,dimension(:,:)  :: dicflx_rst_avg
  real(kind=8),allocatable,dimension(:,:)  :: alkflx_rst_avg

  ! Sea-surface temperature (SST) and salinity (SSS) data for restoring
  real(kind=8),public,allocatable,dimension(:,:) :: sst
  ! real(kind=8),public :: dSSTdt = 0._8
  real(kind=8),public,allocatable,dimension(:,:) :: sss
  ! real(kind=8),public :: dSSSdt = 0._8                           ! input units (cm/day)

      real(kind=8),public,allocatable,dimension(:,:) :: ddic_dco2  ! carbonate sensitivity at the forcing time
      real(kind=8),public,allocatable,dimension(:,:) :: ddic_dalk  ! carbonate sensitivity at the forcing time
      real(kind=8),public,allocatable,dimension(:,:) :: k_gas      ! time interpolated gas transfer velocity

      type (ncforce) :: nc_ddic_dco2 = ncforce(vname='ddic_dco2',tname='ddic_dco2_time' )  ! carbonate sensitivity
      type (ncforce) :: nc_ddic_dalk = ncforce(vname='ddic_dalk',tname='ddic_dalk_time' )  ! carbonate sensitivity

      ! If true, ddic_dco2/ddic_dalk are computed each step from the model's
      ! ALT_CO2 (no-CDR) surface state in tracers.F90 instead of read from the
      ! forcing files. Optional namelist group; defaults to reading from file.
      ! Online mode assumes xco2_air_alt == xco2_air (see namelist.nml).
      logical, public :: cdr_online_carbonate_sensitivity = .false.

      ! If true (default), ddic_dco2/ddic_dalk read from the forcing files are
      ! interpolated linearly in time between the two bracketing records. If
      ! false, each record is held until the next one starts. Ignored when
      ! cdr_online_carbonate_sensitivity is set.
      logical, public :: cdr_carbonate_sensitivity_time_interpolation = .true.
      namelist /CDR_LITE_SETTINGS/ cdr_online_carbonate_sensitivity,&
      &                            cdr_carbonate_sensitivity_time_interpolation

  ! Sea-surface DIC (sDIC) and ALK (sALK) data for restoring
  real(kind=8),public,allocatable,dimension(:,:) :: sDIC
  real(kind=8),public,allocatable,dimension(:,:) :: sALK
! real(kind=8),public :: dCdt                                  ! input units (cm/day)

  ! Netcdf outputting:
  real(kind=8)    :: output_time = 0
  integer(kind=4) :: record = 0     ! to trigger the first file creation
  integer(kind=4) :: ncid = -1, prev_fill_mode

  ! Public functions
  public init_arrays_surf_flx
  public set_surf_field_corr
  public wrt_sflux
!  public apply_surf_field_corr
  public read_nml_surf_flx
  public set_carbonate_sensitivity

contains

!     ----------------------------------------------------------------------
  subroutine read_nml_surf_flx
    use, intrinsic :: iso_fortran_env, only: iostat_end

!     Read the "SURF_FLX_OUTPUT_SETTINGS" section of the namelist file
    integer(kind=4) ::  namelist_unit, ios
    character(len=20) :: sr_name = "read_nml_surf_flx"
    character(len=512) :: msg = ""
    ! Read namelist
    call open_namelist_file(namelist_unit)
    rewind(namelist_unit)

    read (unit=namelist_unit, nml=SURF_FLX_OUTPUT_SETTINGS, iostat=ios, iomsg=msg)

    if (ios /= 0 .and. ios /= iostat_end) then   ! optional group: absent, the defaults apply
      call error_log%raise_global(&
      &context = module_name//'/'//sr_name,&
      &info='could not read SURF_FLX_OUTPUT_SETTINGS'&
      &//' section of namelist file: '&
      &//trim(msg)&
      &)
    end if
    do_sflx = wrt_smflx .or. wrt_stflx .or. wrt_swflx .or. wrt_rstflx

    ! Optional group: absent, no restoring term is on. The group is read whenever present (a
    ! misspelled key is caught with the terms off); a rate is required, and converted, only
    ! when its switch is on
    rewind(namelist_unit)
    read (unit=namelist_unit, nml=SURFACE_RESTORING_SETTINGS, iostat=ios, iomsg=msg)
    if (ios /= 0 .and. ios /= iostat_end) then
      call error_log%raise_global(&
      &context = module_name//'/'//sr_name,&
      &info='could not read SURFACE_RESTORING_SETTINGS'&
      &//' section of namelist file: '&
      &//trim(msg)&
      &)
    end if
    call check_restoring_rate(restore_sss, 'restore_sss', 'dSSSdt', dSSSdt)
    call check_restoring_rate(restore_sst, 'restore_sst', 'dSSTdt', dSSTdt)
    call check_restoring_rate(restore_dic_alk, 'restore_dic_alk', 'dCdt', dCdt)
    call check_restoring_switches
    if (wrt_rstflx .and. .not.(restore_sst .or. restore_sss .or. restore_dic_alk)) then
      call error_log%raise_global(&
      &context = module_name//'/'//sr_name,&
      &info='SURF_FLX_OUTPUT_SETTINGS wrt_rstflx = .true. needs at least one'&
      &//' restoring term switched on (restore_sst, restore_sss or restore_dic_alk in'&
      &//' SURFACE_RESTORING_SETTINGS). Set it to .false. otherwise.'&
      &)
    end if

    ! Optional group: if it is absent (ios < 0, end of file) keep the default.
    rewind(namelist_unit)
    read (unit=namelist_unit, nml=CDR_LITE_SETTINGS, iostat=ios, iomsg=msg)
    if (ios > 0) then
      call error_log%raise_global(&
      &context = module_name//'/'//sr_name,&
      &info='could not read CDR_LITE_SETTINGS'&
      &//' section of namelist file: '&
      &//trim(msg)&
      &)
    end if
    nc_ddic_dco2%time_interpolation = cdr_carbonate_sensitivity_time_interpolation
    nc_ddic_dalk%time_interpolation = cdr_carbonate_sensitivity_time_interpolation

  close(namelist_unit)
  record = nrpf_sflx
end subroutine read_nml_surf_flx

subroutine check_restoring_rate(on, switch, rate_name, rate)  ![
  ! A restoring rate is required when its switch is on: stop if it was not set,
  ! otherwise convert it from cm/day to m/s.
  implicit none
  logical, intent(in) :: on
  character(len=*), intent(in) :: switch, rate_name
  real, intent(inout) :: rate
  character(len=*), parameter :: sr_name = "read_nml_surf_flx"

  if (.not. on) return
  if (rate == rate_unset) then
    call error_log%raise_global(context=module_name//'/'//sr_name,&
    &info='SURFACE_RESTORING_SETTINGS '//switch//' = .true. needs '//rate_name//&
    &', the restoring rate in cm/day, which is not set')
    return
  end if
  rate = rate / (100.*86400.)
end subroutine check_restoring_rate  !]

subroutine check_restoring_switches ![
  ! Stop on a restoring switch this build would ignore: only bulk_frc computes
  ! the restoring terms, the salinity one needs a salinity tracer whose flux is
  ! read from the files, and the DIC/ALK one needs MARBL's tracers.
  implicit none
  character(len=*), parameter :: sr_name = "check_restoring_switches"

  if (.not. bulk_frc_on) then
    if (restore_sss) call raise_switch('restore_sss', "surf_frc_type = 'bulk'")
    if (restore_sst) call raise_switch('restore_sst', "surf_frc_type = 'bulk'")
    if (restore_dic_alk) call raise_switch('restore_dic_alk', "surf_frc_type = 'bulk'")
  endif
  if (restore_sss .and. .not. salinity) call raise_switch('restore_sss', 'salinity = .true. (PARAM_SETTINGS)')
  if (restore_dic_alk .and. .not. use_marbl) call raise_switch('restore_dic_alk', &
  &'MARBL (use_marbl = .true. in MARBL_BIOGEOCHEMISTRY_SETTINGS, in a build made with make MARBL=yes)')

contains

  subroutine raise_switch(switch, needs)
    character(len=*), intent(in) :: switch, needs
    call error_log%raise_global(context=module_name//'/'//sr_name,&
    &info='SURFACE_RESTORING_SETTINGS '//switch//' = .true. needs '//needs//&
    &'. Set '//switch//' = .false., or change surf_frc_type or the build.')
  end subroutine raise_switch

end subroutine check_restoring_switches  !]

subroutine init_arrays_surf_flx ![
  use scalars, only: init
  implicit none

  ! local
  character(len=30) :: string
  character(len=512) :: surf_forcing_strings

  surf_forcing_strings = ''   ! must be blank before store_string_att (len_trim) is used
  allocate( uwnd  (GLOBAL_2D_ARRAY)     ); uwnd = 0
  allocate( vwnd  (GLOBAL_2D_ARRAY)     ); vwnd = 0
  allocate( sustr  (GLOBAL_2D_ARRAY)    ); sustr=init
  allocate( sustr_r(GLOBAL_2D_ARRAY)    ); sustr_r=init
  allocate( svstr  (GLOBAL_2D_ARRAY)    ); svstr=init
  allocate( svstr_r(GLOBAL_2D_ARRAY)    ); svstr_r=init
  allocate( stflx  (GLOBAL_2D_ARRAY,nt) ); stflx=init
  allocate( srflx  (GLOBAL_2D_ARRAY)    ); srflx=init
  allocate( swflx  (GLOBAL_2D_ARRAY)    ); swflx = 0
  if (restore_sst) then
    allocate( sst(GLOBAL_2D_ARRAY)        ); sst=init
    allocate(nc_sst%vdata(GLOBAL_2D_ARRAY,2) )
  endif

  if (restore_sss) then
    allocate( sss(GLOBAL_2D_ARRAY)        ); sss=init
    allocate(nc_sss%vdata(GLOBAL_2D_ARRAY,2) )

    call store_string_att(surf_forcing_strings,'<surf_flux.F>')
    call store_string_att(surf_forcing_strings,'dSSSdt=')
    write (string, "(F9.6)") dSSSdt*(100.*day2sec)                 ! convert number to string...
    call store_string_att(surf_forcing_strings,string)
    call store_string_att(surf_forcing_strings,'dSSSdt_units')
    call store_string_att(surf_forcing_strings,'cm/day')
  endif

  if (cdr_lite_on) then
    allocate( nc_ddic_dco2%vdata( GLOBAL_2D_ARRAY,2) )
    allocate( ddic_dco2(GLOBAL_2D_ARRAY)  )
    allocate( nc_ddic_dalk%vdata( GLOBAL_2D_ARRAY,2) )
    allocate( ddic_dalk(GLOBAL_2D_ARRAY)  )
    allocate( k_gas(GLOBAL_2D_ARRAY)      ); k_gas=0.
    ! the winds come with the bulk forcing only
    if (.not. bulk_frc_on .and. mynode == 0) write(*,'(/1x,A)') 'cdr_lite: no bulk winds, k_gas = 0 (no air-sea CO2 exchange)'
  endif

  if (restore_dic_alk) then
    allocate( sDIC(GLOBAL_2D_ARRAY)        ); sDIC=init
    allocate(nc_sDIC%vdata(GLOBAL_2D_ARRAY,2) )
    allocate( sALK(GLOBAL_2D_ARRAY)        ); sALK=init
    allocate(nc_sALK%vdata(GLOBAL_2D_ARRAY,2) )

    call store_string_att(surf_forcing_strings,'<surf_flux.F>')
    call store_string_att(surf_forcing_strings,'dCdt=')
    write (string, "(F9.6)") dCdt*(100.*day2sec)                 ! convert number to string...
    call store_string_att(surf_forcing_strings,string)
    call store_string_att(surf_forcing_strings,'dCdt_units')
    call store_string_att(surf_forcing_strings,'cm/day')
  endif

  if (wrt_rstflx) then
    if (restore_sst)   then; allocate( shflx_rst  (GLOBAL_2D_ARRAY) ); shflx_rst  =0._8; endif
    if (restore_sss)   then; allocate( ssflx_rst  (GLOBAL_2D_ARRAY) ); ssflx_rst  =0._8; endif
    if (restore_dic_alk) then
      allocate( dicflx_rst(GLOBAL_2D_ARRAY) ); dicflx_rst=0._8
      allocate( alkflx_rst(GLOBAL_2D_ARRAY) ); alkflx_rst=0._8
    endif
  endif

  if (sflx_avg) then
    ! zeroed because the first running-mean update multiplies the old
    ! contents by 0, and NaN x 0 = NaN
    allocate(sustr_avg(1:i1,j0:j1)); sustr_avg=0._8
    allocate(svstr_avg(i0:i1,1:j1)); svstr_avg=0._8
    allocate(stflx_avg(i0:i1,j0:j1,nt)); stflx_avg=0._8
    allocate(swflx_avg(i0:i1,j0:j1)); swflx_avg=0._8
    if (wrt_rstflx) then
      if (restore_sst)   then; allocate(shflx_rst_avg(i0:i1,j0:j1)); shflx_rst_avg=0._8; endif
      if (restore_sss)   then; allocate(ssflx_rst_avg(i0:i1,j0:j1)); ssflx_rst_avg=0._8; endif
      if (restore_dic_alk) then
        allocate(dicflx_rst_avg(i0:i1,j0:j1)); dicflx_rst_avg=0._8
        allocate(alkflx_rst_avg(i0:i1,j0:j1)); alkflx_rst_avg=0._8
      endif
    endif
  endif

end subroutine init_arrays_surf_flx  !]
! ----------------------------------------------------------------------
subroutine set_surf_field_corr ![
  ! Set surface fields that will be restored towards
  use roms_read_write, only: set_frc_data

  implicit none

#ifdef PARALLEL_IO
  pio_file_is_open = 0
#endif

  if (restore_sst) then
    ! Sea-surface temperature (SST) data
    call set_frc_data(nc_sst,sst,'r')
    call error_log%abort_check()
  endif

  if (restore_sss) then
    ! Sea-surface salinity (SSS) data
    call set_frc_data(nc_sss,sss,'r')
    call error_log%abort_check()
  endif

  if (restore_dic_alk) then
    ! Sea-surface DIC
    call set_frc_data(nc_sDIC,sDIC,'r')
    ! Sea-surface ALK
    call set_frc_data(nc_sALK,sALK,'r')
  endif

#ifdef PARALLEL_IO
  if (pio_file_is_open == 1) then
    call PIO_closefile(pio_FileDesc)
  endif
  pio_file_is_open = 0
#endif

end subroutine set_surf_field_corr  !]
! ----------------------------------------------------------------------
subroutine set_carbonate_sensitivity ![
  ! Set surface fields that will be restored towards
  use roms_read_write, only: set_frc_data
      implicit none

      ! Online values are set in tracers%set_surf_tracer_flx instead
      if (.not. cdr_online_carbonate_sensitivity) then
#ifdef PARALLEL_IO
        pio_file_is_open = 0
#endif
        call set_frc_data(nc_ddic_dco2, ddic_dco2, 'r')
        call set_frc_data(nc_ddic_dalk, ddic_dalk, 'r')
#ifdef PARALLEL_IO
        if (pio_file_is_open == 1) then
          call PIO_closefile(pio_FileDesc)
        endif
        pio_file_is_open = 0
#endif
        if (nc_ddic_dco2%time_interpolation .and. .not. nc_ddic_dco2%missing)&
        & call interp_missing_sensitivity
      endif

end subroutine set_carbonate_sensitivity  !]
! ----------------------------------------------------------------------
subroutine interp_missing_sensitivity ![
  ! Time interpolation of beta (ddic_dco2) and eta (ddic_dalk) at cells where
  ! exactly one of the two bracketing records is missing (beta <= 0 or NaN:
  ! cdr_gas_exch_output writes 0 where the carbonate solve failed, e.g.
  ! S < 0.1 PSU or no pH convergence, and tracers.F90 treats beta <= 0 as no
  ! gas exchange).
  !
  ! The CDR_LITE gas flux -(k/beta)*(DIC' - eta*ALK') (tracers.F90) is linear
  ! in 1/beta and eta/beta, the coefficients cdr_gas_exch_output averages.
  ! set_frc_data interpolates beta and eta themselves, which next to a missing
  ! record (0) shrinks beta to w*beta_valid (w = the valid record's weight),
  ! so k/beta grows up to 1/w times too large, and shrinks eta. Here 1/beta
  ! and eta/beta are interpolated instead, with 0 for the missing record:
  ! beta = beta_valid/w, eta = eta_valid, so the flux ramps linearly to zero
  ! toward the missing record. Where both records are valid (or both missing)
  ! the values of set_frc_data stand, bit for bit.
  use roms_read_write, only: frc_time
  use scalars, only: sec2day
  implicit none

  character(len=26) :: sr_name = "interp_missing_sensitivity"

  ! local
  integer(kind=4) :: i, j, m
  integer(kind=4),dimension(2) :: kb, ke  ! slots it1, it2 of beta and eta
  real(kind=8),dimension(2) :: wgt        ! their time-interpolation weights
  real(kind=8) :: modtime
  logical :: valid1, valid2, eta_slots
  logical :: eta_mismatch  ! a cell needs eta's valid record, which eta_slots lacks

  kb = [nc_ddic_dco2%it1, nc_ddic_dco2%it2]
  ! The weights of set_frc_data_surf's interpolation (same model time and
  ! formula; computed here so that routine, used by every surface field, is
  ! left as it is)
  if (frc_time == 'current') then
    modtime = tdays
  elseif (frc_time == '1/2 fwd') then
    modtime = tdays + 0.5_8*dt*sec2day
  else  ! 'forward'
    modtime = tdays + dt*sec2day
  endif
  wgt(1) = (nc_ddic_dco2%times(kb(2))-modtime)&
  &       /(nc_ddic_dco2%times(kb(2))-nc_ddic_dco2%times(kb(1)))
  wgt(2) = (modtime-nc_ddic_dco2%times(kb(1)))&
  &       /(nc_ddic_dco2%times(kb(2))-nc_ddic_dco2%times(kb(1)))
  ke = [nc_ddic_dalk%it1, nc_ddic_dalk%it2]
  ! eta's records are taken by time; cdr_gas_exch_output writes both fields at
  ! the same times. If they differ next to a missing record, ROMS stops below:
  ! eta's interpolated value would shrink toward the missing record's 0.
  eta_slots = nc_ddic_dalk%times(ke(1)) == nc_ddic_dco2%times(kb(1)) .and.&
  &           nc_ddic_dalk%times(ke(2)) == nc_ddic_dco2%times(kb(2))
  eta_mismatch = .false.

  do j=lbound(ddic_dco2,2),ubound(ddic_dco2,2)   ! halos too: vdata is exchanged
    do i=lbound(ddic_dco2,1),ubound(ddic_dco2,1)
      valid1 = nc_ddic_dco2%vdata(i,j,kb(1)) > 0
      valid2 = nc_ddic_dco2%vdata(i,j,kb(2)) > 0
      if (valid1 .eqv. valid2) cycle
      m = merge(1, 2, valid1)
      if (wgt(m) > 0) then
        ddic_dco2(i,j) = nc_ddic_dco2%vdata(i,j,kb(m))/wgt(m)
        if (eta_slots) then
          ddic_dalk(i,j) = nc_ddic_dalk%vdata(i,j,ke(m))
        elseif (i >= i0 .and. i <= i1 .and. j >= j0 .and. j <= j1) then
          ! only cells this rank read: the outer halo at a physical boundary
          ! is never filled
          eta_mismatch = .true.
        endif
      else
        ddic_dco2(i,j) = 0   ! at the missing record itself: no gas exchange
      endif
    enddo
  enddo

  ! eta_slots is the same on every rank (PARALLEL_IO broadcasts the record
  ! times; without it every rank's forcing piece carries the same times), so
  ! all ranks take this branch together and reach the collective abort_check
  if (.not. eta_slots) then
    if (eta_mismatch) call error_log%raise_from_rank(&
    &context=module_name//'/'//sr_name,&
    &info='ddic_dalk and ddic_dco2 records have different times next to '//&
    &'a missing ddic_dco2 record (<= 0); write both at the same times, as '//&
    &'the _cdrgas output does')
    call error_log%abort_check()
  endif
end subroutine interp_missing_sensitivity  !]
! ----------------------------------------------------------------------
subroutine calc_sflx_avg  ![
  implicit none

  ! local
  real(kind=8) :: coef

  navg_sflx = navg_sflx +1
  coef = 1._8/navg_sflx

  if (wrt_smflx) then  ! surface momentum fluxes
    sustr_avg = sustr_avg*(1-coef)+sustr( 1:i1,j0:j1)*coef
    svstr_avg = svstr_avg*(1-coef)+svstr(i0:i1, 1:j1)*coef
  endif
  if (wrt_stflx) then  ! surface tracer fluxes: only heat and salt are written
    if (salinity) then
      stflx_avg(:,:,1:2) = stflx_avg(:,:,1:2)*(1-coef)+stflx(i0:i1,j0:j1,1:2)*coef
    else
      stflx_avg(:,:,1:1) = stflx_avg(:,:,1:1)*(1-coef)+stflx(i0:i1,j0:j1,1:1)*coef
    endif
  endif
  if (wrt_swflx) then  ! surface water flux
    swflx_avg = swflx_avg*(1-coef)+swflx(i0:i1,j0:j1)*coef
  end if
  if (wrt_rstflx) then  ! surface restoring fluxes
    if (restore_sst) shflx_rst_avg = shflx_rst_avg*(1-coef)+shflx_rst(i0:i1,j0:j1)*coef
    if (restore_sss) ssflx_rst_avg = ssflx_rst_avg*(1-coef)+ssflx_rst(i0:i1,j0:j1)*coef
    if (restore_dic_alk) then
      dicflx_rst_avg = dicflx_rst_avg*(1-coef)+dicflx_rst(i0:i1,j0:j1)*coef
      alkflx_rst_avg = alkflx_rst_avg*(1-coef)+alkflx_rst(i0:i1,j0:j1)*coef
    endif
  endif

end subroutine calc_sflx_avg !]
!----------------------------------------------------------------------
subroutine create_sflx_vars(ncid)  ![
  ! Add sflux  variables to an opened netcdf file
  implicit none

  ! input
  integer(kind=4),intent(in) :: ncid
  ! local
  integer(kind=4)           :: ierr, varid

  ! output surface flux as per Eq.Sys. units m^2/s^2 not N/m^2
  if (wrt_smflx) then
    varid = nccreate(ncid,'sustr',(/dn_xu,dn_yr,dn_tm/),&
    &(/ds_xu,ds_yr,0/))
    ierr = nf90_put_att(ncid,varid,'long_name',&
    &'wind stress in x-direction')
    ierr = nf90_put_att(ncid,varid,'units','m^2/s^2')
    varid = nccreate(ncid,'svstr',(/dn_xr,dn_yv,dn_tm/),&
    &(/ds_xr,ds_yv,0/))
    ierr = nf90_put_att(ncid,varid,'long_name',&
    &'wind stress in y-direction')
    ierr = nf90_put_att(ncid,varid,'units','m^2/s^2')
  endif

  if (wrt_stflx) then
    varid = nccreate(ncid,shflx_name,(/dn_xr,dn_yr,dn_tm/),&
    &(/ds_xr,ds_yr,0/))
    ierr = nf90_put_att(ncid,varid,'long_name',&
    &'Surface heat flux')
    ierr = nf90_put_att(ncid,varid,'units','degC m/s')
    if (salinity) then
      varid = nccreate(ncid,'ssflx',(/dn_xr,dn_yr,dn_tm/),&
      &(/ds_xr,ds_yr,0/))
      ierr = nf90_put_att(ncid,varid,'long_name',&
      &'Surface Salinity flux')
      ierr = nf90_put_att(ncid,varid,'units','PSU m/s')
    endif
  endif
  if (wrt_swflx) then
    varid = nccreate(ncid,'swflx',(/dn_xr,dn_yr,dn_tm/),&
    &(/ds_xr,ds_yr,0/))
    ierr = nf90_put_att(ncid,varid,'long_name',&
    &'Fresh water flux (P-E)')
    ierr = nf90_put_att(ncid,varid,'units','m/s')
  endif
  if (wrt_rstflx) then
    if (restore_sst) then
      varid = nccreate(ncid,'shflx_rst',(/dn_xr,dn_yr,dn_tm/),&
      &(/ds_xr,ds_yr,0/))
      ierr = nf90_put_att(ncid,varid,'long_name',&
      &'Surface heat flux from SST restoring (included in shflx)')
      ierr = nf90_put_att(ncid,varid,'units','degC m/s')
    endif
    if (restore_sss) then
      varid = nccreate(ncid,'ssflx_rst',(/dn_xr,dn_yr,dn_tm/),&
      &(/ds_xr,ds_yr,0/))
      ierr = nf90_put_att(ncid,varid,'long_name',&
      &'Surface salinity flux from SSS restoring (equal to ssflx: SSS restoring replaces the salt flux)')
      ierr = nf90_put_att(ncid,varid,'units','PSU m/s')
    endif
    if (restore_dic_alk) then
      varid = nccreate(ncid,'dicflx_rst',(/dn_xr,dn_yr,dn_tm/),&
      &(/ds_xr,ds_yr,0/))
      ierr = nf90_put_att(ncid,varid,'long_name',&
      &'Surface DIC flux from sDIC restoring (applied to DIC and DIC_ALT_CO2)')
      ierr = nf90_put_att(ncid,varid,'units','mmol/m^2/s')
      varid = nccreate(ncid,'alkflx_rst',(/dn_xr,dn_yr,dn_tm/),&
      &(/ds_xr,ds_yr,0/))
      ierr = nf90_put_att(ncid,varid,'long_name',&
      &'Surface alkalinity flux from sALK restoring (applied to ALK and ALK_ALT_CO2)')
      ierr = nf90_put_att(ncid,varid,'units','mmol/m^2/s')
    endif
  endif

end subroutine create_sflx_vars  !]
! ----------------------------------------------------------------------
subroutine wrt_sflux  ![
  ! write surface flux variables to netcdf file
  ! don't include t=0 in averaging. This create 0.5dt error in averaging,
  ! but this 0.5dt error has always been in ROMS.
  ! for 2 steps. True avg would be 0.5*t0 + t1 + 0.5_8*t2, but we've never done that.
  implicit none

  ! local
  integer(kind=4),dimension(4)   :: start
  character(len=max_name_size),save :: fname
  integer(kind=4)                :: ierr

  output_time = output_time + dt

  if (sflx_avg) call calc_sflx_avg

  if (output_time>=output_period_sflx) then  ! time for an output
    output_time = 0
    navg_sflx   = 0

#ifdef PARALLEL_IO

    if (record==nrpf_sflx) then
      call create_sflx_file(fname)
      record = 0
    endif
    record = record + 1

    if (mynode == 0) then
    ierr=nf90_open(fname,nf90_write,ncid)
    call nc_set_record_nofill(ncid)

    call ncwrite(ncid,'ocean_time',(/time/),(/record/))
    ierr=nf90_close(ncid)
    endif
    ! abort_check uses MPI collectives; must not run only on rank 0
    call error_log%abort_check()

    call pio_out_open(trim(fname), module_name//"/wrt_sflux", pio_out_nc4)

    ! each write needs the PIO decomposition of its grid (u, v or rho points)
    start=1; start(3)=record
    if (sflx_avg) then
      if (wrt_smflx) then
        pio_gtype = '2Duw'
        call ncwrite(ncid,'sustr',sustr_avg(1:i1,j0:j1),start,.true.)
        pio_gtype = '2Dvw'
        call ncwrite(ncid,'svstr',svstr_avg(i0:i1,1:j1),start,.true.)
      endif
      if (wrt_stflx) then
        pio_gtype = '2Drw'
        call ncwrite(ncid,'shflx',stflx_avg(i0:i1,j0:j1,1),start,.true.)
        if (salinity) then
          call ncwrite(ncid,'ssflx',stflx_avg(i0:i1,j0:j1,2),start,.true.)
        endif
      endif
      if (wrt_swflx) then
        pio_gtype = '2Drw'
        call ncwrite(ncid,'swflx',swflx_avg(i0:i1,j0:j1),start,.true.)
      endif
      if (wrt_rstflx) then
        pio_gtype = '2Drw'
        if (restore_sst) call ncwrite(ncid,'shflx_rst',shflx_rst_avg(i0:i1,j0:j1),start,.true.)
        if (restore_sss) call ncwrite(ncid,'ssflx_rst',ssflx_rst_avg(i0:i1,j0:j1),start,.true.)
        if (restore_dic_alk) then
          call ncwrite(ncid,'dicflx_rst',dicflx_rst_avg(i0:i1,j0:j1),start,.true.)
          call ncwrite(ncid,'alkflx_rst',alkflx_rst_avg(i0:i1,j0:j1),start,.true.)
        endif
      endif
    else  ! snapshots
      if (wrt_smflx) then
        pio_gtype = '2Duw'
        call ncwrite(ncid,'sustr',sustr(1:i1,j0:j1),start,.true.)
        pio_gtype = '2Dvw'
        call ncwrite(ncid,'svstr',svstr(i0:i1,1:j1),start,.true.)
      endif
      if (wrt_stflx) then
        pio_gtype = '2Drw'
        call ncwrite(ncid,'shflx',stflx(i0:i1,j0:j1,1),start,.true.)
        if (salinity) then
          call ncwrite(ncid,'ssflx',stflx(i0:i1,j0:j1,2),start,.true.)
        endif
      endif
      if (wrt_swflx) then
        pio_gtype = '2Drw'
        call ncwrite(ncid,'swflx',swflx(i0:i1,j0:j1),start,.true.)
      endif
      if (wrt_rstflx) then
        pio_gtype = '2Drw'
        if (restore_sst) call ncwrite(ncid,'shflx_rst',shflx_rst(i0:i1,j0:j1),start,.true.)
        if (restore_sss) call ncwrite(ncid,'ssflx_rst',ssflx_rst(i0:i1,j0:j1),start,.true.)
        if (restore_dic_alk) then
          call ncwrite(ncid,'dicflx_rst',dicflx_rst(i0:i1,j0:j1),start,.true.)
          call ncwrite(ncid,'alkflx_rst',alkflx_rst(i0:i1,j0:j1),start,.true.)
        endif
      endif
    endif

    call pio_out_close(pio_out_nc4)

    if (mynode == 0) then
      write(*,'(7x,A,1x,F11.4,2x,A,I7,1x,A,I4,A,I4,1x,A,I3)')&  ! confirm work completed
      &'surf_flux :: wrote surface flux, tdays =', tdays,&
      &'step =', iic, 'rec =', record
    endif
  endif  ! time for an output

#else

    if (record==nrpf_sflx) then
      call create_sflx_file(fname)
      record = 0
    endif
    record = record + 1

    ierr=nf90_open(fname,nf90_write,ncid)
    ierr=nf90_set_fill(ncid, nf90_nofill, prev_fill_mode)

    call ncwrite(ncid,'ocean_time',(/time/),(/record/))

    start=1; start(3)=record
    if (sflx_avg) then
      if (wrt_smflx) then
        call ncwrite(ncid,'sustr',sustr_avg,start)
        call ncwrite(ncid,'svstr',svstr_avg,start)
      endif
      if (wrt_stflx) then
        call ncwrite(ncid,'shflx',stflx_avg(:,:,1),start)
        if (salinity) then
          call ncwrite(ncid,'ssflx',stflx_avg(:,:,2),start)
        endif
      endif
      if (wrt_swflx) then
        call ncwrite(ncid,'swflx',swflx_avg(i0:i1,j0:j1),start)
      endif
      if (wrt_rstflx) then
        if (restore_sst) call ncwrite(ncid,'shflx_rst',shflx_rst_avg,start)
        if (restore_sss) call ncwrite(ncid,'ssflx_rst',ssflx_rst_avg,start)
        if (restore_dic_alk) then
          call ncwrite(ncid,'dicflx_rst',dicflx_rst_avg,start)
          call ncwrite(ncid,'alkflx_rst',alkflx_rst_avg,start)
        endif
      endif
    else  ! snapshots
      if (wrt_smflx) then
        call ncwrite(ncid,'sustr',sustr(1:i1,j0:j1),start)
        call ncwrite(ncid,'svstr',svstr(i0:i1,1:j1),start)
      endif
      if (wrt_stflx) then
        call ncwrite(ncid,'shflx',stflx(i0:i1,j0:j1,1),start)
        if (salinity) then
          call ncwrite(ncid,'ssflx',stflx(i0:i1,j0:j1,2),start)
        endif
      endif
      if (wrt_swflx) then
        call ncwrite(ncid,'swflx',swflx(i0:i1,j0:j1),start)
      endif
      if (wrt_rstflx) then
        if (restore_sst) call ncwrite(ncid,'shflx_rst',shflx_rst(i0:i1,j0:j1),start)
        if (restore_sss) call ncwrite(ncid,'ssflx_rst',ssflx_rst(i0:i1,j0:j1),start)
        if (restore_dic_alk) then
          call ncwrite(ncid,'dicflx_rst',dicflx_rst(i0:i1,j0:j1),start)
          call ncwrite(ncid,'alkflx_rst',alkflx_rst(i0:i1,j0:j1),start)
        endif
      endif
    endif
    ierr=nf90_close(ncid)

    if (mynode == 0) then
      write(*,'(7x,A,1x,F11.4,2x,A,I7,1x,A,I4,A,I4,1x,A,I3)')&  ! confirm work completed
      &'surf_flux :: wrote surface flux, tdays =', tdays,&
      &'step =', iic, 'rec =', record
    endif
  endif  ! time for an output

#endif ! PARALLEL_IO

end subroutine wrt_sflux  !]
!----------------------------------------------------------------------
subroutine create_sflx_file(fname)  ![
  implicit none

  !input/output
  character(len=max_name_size),intent(out) :: fname

  ! local
  integer(kind=4) :: ierr,varid
  character(len=10),dimension(4) :: dimnames           ! dimension names
  integer(kind=4),          dimension(4) :: dimsizes

#ifdef PARALLEL_IO
  if (mynode == 0) then
  if (sflx_avg) then
    call create_file('_flx_avg',fname,nonode=.true.,nc4=pio_out_nc4)
  else
    call create_file('_flx_his',fname,nonode=.true.,nc4=pio_out_nc4)
  endif

  ierr=nf90_open(fname,nf90_write,ncid)
  ierr=nf90_redef(ncid)               ! define mode: create_sflx_vars adds variables

  call create_sflx_vars(ncid)
  if (pio_out_nc4) call pio_nc4_def_chunking(ncid)

  if (sflx_avg) then
    ierr=nf90_put_att(ncid,nf90_global,'type','surface flux average')
  else
    ierr=nf90_put_att(ncid,nf90_global,'type','surface flux history')
  endif

  ierr = nf90_close(ncid)
  endif
  call MPI_Bcast(fname,max_name_size,MPI_CHARACTER,0,ocean_grid_comm,ierr)
  call MPI_Barrier(ocean_grid_comm, ierr)
#else

  if (sflx_avg) then
    call create_file('_flx_avg',fname)
  else
    call create_file('_flx_his',fname)
  endif

  ierr=nf90_open(fname,nf90_write,ncid)
  ierr=nf90_redef(ncid)               ! define mode: create_sflx_vars adds variables

  call create_sflx_vars(ncid)

  if (sflx_avg) then
    ierr=nf90_put_att(ncid,nf90_global,'type','surface flux average')
  else
    ierr=nf90_put_att(ncid,nf90_global,'type','surface flux history')
  endif

  ierr = nf90_close(ncid)
#endif

end subroutine create_sflx_file !]
!-----------------------------------------------------------------------

end module surf_flux
