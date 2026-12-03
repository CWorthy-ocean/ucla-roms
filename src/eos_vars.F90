module eos_vars

  ! Move to rho_eos when complete?

#include "set_global_definitions.h"

  use param, only: lm, mm
  use scalars, only: rho0
  use numerics_settings_mod, only: eos, nonlin_eos
  implicit none

! Tcoef, T0   Coefficients for linear Equation of State (eos = 'linear')
! Scoef, S0     rho = Tcoef*(T-T0) + Scoef*(S-S0)
!
  real(kind=8) Tcoef, T0
  real(kind=8) Scoef, S0     ! used only with salinity (PARAM_SETTINGS)

  ! "not set" marker of the EOS_SETTINGS keys that have no default
  real(kind=8), parameter :: unset = -9.99e33_8

  ! EOS_SETTINGS (required): eos and nonlin_eos are declared in numerics_settings_mod,
  ! rho0 in scalars
  namelist /EOS_SETTINGS/ eos, rho0, Tcoef, T0, Scoef, S0

  ! Secant bulk modulus of pure water at 0 C and the surface [bar] (K00 in
  ! rho_eos). With eos = 'nonlinear', rho_eos stores density minus the depth-only
  ! profile rho0/(1 - 0.1|z|/K00), so code that moves a density in depth needs it.
  real(kind=8), parameter :: K00=19092.56_8

  ! eos = 'nonlinear': rho(T,S,z) = rho1(T,S) + qp1(T,S)*|z|*(1 - qp2*|z|) (rho_eos)
  real(kind=8),allocatable,dimension(:,:,:) :: rho1
  real(kind=8),allocatable,dimension(:,:,:) :: qp1
  real(kind=8), parameter :: qp2=0.0000172_8
  ! eos = 'linear': the density anomaly
  real(kind=8),allocatable,dimension(:,:,:) :: rho
  ! adv_isoneutral only (NUMERICS_SETTINGS)
  real(kind=8),allocatable,dimension(:,:,:) :: dRdx
  real(kind=8),allocatable,dimension(:,:,:) :: dRde
  real(kind=8),allocatable,dimension(:,:,:) :: idRz
  character(len=8) :: module_name = "eos_vars"

  public :: read_nml_eos

contains

!----------------------------------------------------------------------
  subroutine read_nml_eos
    ! Read the required EOS_SETTINGS section of the namelist file: eos, the Boussinesq
    ! reference density rho0 (no default) and, with eos = 'linear', the coefficients
    ! Tcoef and T0 and, with salinity (PARAM_SETTINGS), Scoef and S0 (no defaults).
    use, intrinsic :: iso_fortran_env, only: iostat_end
    use error_handling_mod, only: error_log
    use namelist_open_mod, only: open_namelist_file, check_required_nml
    use param, only: mynode, salinity
    integer(kind=4) ::  namelist_unit, ios
    character(len=*), parameter :: sr_name = "read_nml_eos"
    character(len=512) :: msg = ""

    rho0 = unset
    Tcoef = unset; T0 = unset; Scoef = unset; S0 = unset
    call open_namelist_file(namelist_unit)
    rewind(namelist_unit)
    read (unit=namelist_unit, nml=EOS_SETTINGS, iostat=ios, iomsg=msg)
    close(namelist_unit)
    call check_required_nml(ios, msg, 'EOS_SETTINGS', module_name//'/'//sr_name)
    if (ios /= 0) return

    if (rho0 == unset) call missing('rho0', 'the Boussinesq reference density [kg/m^3]')
    select case (trim(eos))
    case ('nonlinear')
      nonlin_eos = .true.
    case ('linear')
      nonlin_eos = .false.
      if (Tcoef == unset) call missing('Tcoef', "needed with eos = 'linear'")
      if (T0 == unset) call missing('T0', "needed with eos = 'linear'")
      if (salinity) then
        if (Scoef == unset) call missing('Scoef', "needed with eos = 'linear' and salinity = .true.")
        if (S0 == unset) call missing('S0', "needed with eos = 'linear' and salinity = .true.")
      end if
    case default
      call error_log%raise_global(context=module_name//'/'//sr_name,&
      &info="EOS_SETTINGS eos = '"//trim(eos)//"' is not a choice: use 'nonlinear' or 'linear'")
      return
    end select
    ! the coefficients are not used with the nonlinear equation of state (or without salinity)
    if (Tcoef == unset) Tcoef = 0._8
    if (T0 == unset) T0 = 0._8
    if (Scoef == unset) Scoef = 0._8
    if (S0 == unset) S0 = 0._8

    if (mynode == 0) then
      write(*,'(/1x,3A)') "EOS_SETTINGS: eos = '", trim(eos), "'"
      write(*,'(7x,A,F10.4,2x,A)') 'rho0 =', rho0, 'Boussinesq reference density [kg/m^3].'
    end if

  contains

    subroutine missing(key, what)
      character(len=*), intent(in) :: key, what
      call error_log%raise_global(context=module_name//'/'//sr_name,&
      &info='EOS_SETTINGS '//key//' is not set ('//what//'). Add it to the EOS_SETTINGS section.')
    end subroutine missing

  end subroutine read_nml_eos

  subroutine init_arrays_eos_vars  ![
    use scalars, only: nz, init
    use numerics_settings_mod, only: adv_isoneutral, nonlin_eos
    implicit none

    if (nonlin_eos) then
      allocate(  rho1(GLOBAL_2D_ARRAY,nz) ); rho1=0._8
      allocate( qp1(GLOBAL_2D_ARRAY,nz) ); qp1=0._8
    else
      allocate( rho(GLOBAL_2D_ARRAY,nz) ); rho=0._8
    endif
    if (adv_isoneutral) then
      allocate( dRdx(GLOBAL_2D_ARRAY,nz) ); dRdx=init
      allocate( dRde(GLOBAL_2D_ARRAY,nz) ); dRde=init
      allocate( idRz(GLOBAL_2D_ARRAY,0:nz) ); idRz=0._8       ! -> loop ranges need fixing before init will work
    endif

  ! averaging variables allocated in ocean_vars to prevent circular reference from wrt_* logicals

  end subroutine init_arrays_eos_vars  !]

!----------------------------------------------------------------------

end module eos_vars

