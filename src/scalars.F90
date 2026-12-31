module scalars

#include "set_global_definitions.h"

  use param, only: nt, nz, mynode, nml_unset, nml_unset_int
  use open_boundary_mod, only: ew_periodic, ns_periodic
  implicit none
  character(len=7) :: module_name = "scalars"
! This is include file "scalars"
!----- -- ------- ---- -----------
! The following common block contains time variables and indices for
! 2D (k-indices) and 3D (n-indices) computational engines.  Since they
! are changed together, it is advantageous to place them into the same
! cache line despite their mixed type, so that only one cache line is
! being invalidated and has to be propagated accross the multi-CPU
! machine.
! Array "proc" holds thread number and process IDs for individual
! threads; "cpu_init", "cpu_end" to measure CPU time consumed by each
! thread during the whole model run (these are for purely diagnostic
! and performance measurements and do not affect the model results.)
!
! Note that real values are placed first into the common block before
! integers. This is done to prevent misallignment of the 8-byte
! objects in the case when an uneven number of 4-byte integers is
! placed before a 8-byte real (in the case when default real size is
! set to 8 Bytes). Although misallignment is not formally a violation
! of fortran standard, it may cause performance degradation and/or
! make compiler issue a warning message (Sun, DEC Alpha) or even
! crash (Alpha).

  real(kind=4) cpu_init, cpu_net
  real(kind=8) WallClock, time, tdays
  integer(kind=4) proc(2), numthreads, iic, kstp, knew, priv_count(16)
  integer(kind=4) iif, nstp, nnew, nrhs
  logical synchro_flag, diag_sync
!$OMP THREADPRIVATE( WallClock, cpu_init, cpu_net )
!$OMP THREADPRIVATE( proc, time, tdays, numthreads, iic,  kstp, knew )
!$OMP THREADPRIVATE( priv_count, synchro_flag, diag_sync )
!$OMP THREADPRIVATE( iif, nstp, nnew, nrhs )
! Slowly changing variables: these are typically set in the beginning
! of the run and either remain unchanged, or are changing only in
! association with the I/0._8

! dt       Time step for 3D primitive equations [seconds];
! dtfast   Time step for 2D (barotropic) mode [seconds];

! gamma2   Slipperiness parameter, either 1. (free-slip)

! ntstart  Starting timestep in evolving the 3D primitive equations;
!                              usually 1, if not a restart run.
! ntimes   Number of timesteps for the 3D primitive equations in
!                                                    the current run.
! ndtfast  Number of timesteps for 2-D equations between each "dt".

! nrst     Number of timesteps between storage of restart fields.
! nwrt     Number of timesteps between writing of fields into
!                                                     history file.
! ninfo    Number of timesteps between print of single line
!                                   information to standard output.
! nsta     Number of timesteps between storage of station data.
! navg     Number of timesteps between storage of time-averaged
!                                                           fields.
! ntsavg   Starting timestep for accumulation of output time-
!                                                 averaged fields.
! nrrec    Counter of restart time records to read from disk,
!                   the last is used as the initial conditions.
! ldefhis  Logical switch to create a new history file: if .true.
!              create a new file, otherwise append an existing one.
! levsfrc  Deepest and shallowest level to apply surface momentum
! levbfrc                                stress as as bodyforce.

  real(kind=8) start_time, dtfast, time_avg
  real(kind=8) :: dt = nml_unset                          ! TIME_STEPPING (required)
  real(kind=8) :: rdrg = nml_unset, rdrg2 = nml_unset, Zob = nml_unset   ! BOTTOM_DRAG_SETTINGS (required)
  ! Wall slipperiness (HORIZONTAL_MIXING_SETTINGS): +1 free slip, -1 no slip. Used
  ! unless both directions are periodic; the default applies without the group.
  real(kind=8) :: gamma2 = 1._8
  real(kind=8) :: visc2 = 0._8   ! HORIZONTAL_MIXING_SETTINGS
!     real :: xl,el

  real(kind=8) rho0   ! Boussinesq reference density [kg/m^3]; EOS_SETTINGS, read in eos_vars
  real(kind=8), allocatable :: tnu2(:)

! AM3_crv  Curvature of the LF-AM3 predictor: pre_step3d advances the
!          predictor by (1-AM3_crv)*dt, and omega sizes the predictor's
!          explicit/implicit split of W for that step. 1/6 unless
!          IMEX_IGW sets it from imex_am3_crv at start-up.
  real(kind=8) :: AM3_crv = 1._8/6._8

  real(kind=8) :: Akv_bak = 0._8
  real(kind=8), allocatable :: Akt_bak(:)
  ! VERTICAL_MIXING_SETTINGS vmix_scheme: 'lmd' (Large et al. 1994), 'background' (Akv, Akt =
  ! Akv_bak, Akt_bak) or 'analytical' (Akv, Akt from the case's ana_vmix.h, once at start-up).
  ! read_vertical_mixing derives the two logicals the code tests from it.
  character(len=16) :: vmix_scheme = 'lmd'
  logical :: ana_vmix_on = .false.
  ! VERTICAL_MIXING_SETTINGS: the vertical mixing of Large, McWilliams and Doney
  ! (1994) (were the cpp keys LMD_MIXING, LMD_KPP, LMD_BKPP, LMD_NONLOCAL, LMD_RIMIX
  ! and LMD_CONVEC). lmd_mixing (vmix_scheme = 'lmd') switches the scheme on (lmd_vmix); within it, lmd_kpp
  ! and lmd_bkpp add the KPP surface and bottom boundary layers, lmd_nonlocal the
  ! nonlocal flux of the surface layer, lmd_rimix the interior mixing by shear
  ! instability (gradient Richardson number) and lmd_convec a convective adjustment
  ! (needs lmd_rimix). lmd_vsmooth applies a vertical 1-2-1 filter to the interior
  ! viscosity and diffusivities (not a former cpp key: always on before it). Without
  ! lmd_mixing, Akv and Akt are Akv_bak and Akt_bak, or come from ana_vmix.h. After
  ! read_nml_scalars these hold the settings in effect: the other six are .false.
  ! without lmd_mixing, and lmd_nonlocal is .false. without lmd_kpp.
  logical :: lmd_mixing = .true., lmd_kpp = .true., lmd_bkpp = .true.
  logical :: lmd_nonlocal = .true., lmd_rimix = .true., lmd_convec = .false.
  logical :: lmd_vsmooth = .true.

  ! BOTTOM_DRAG_SETTINGS linear_drag: the linear drag rdrg only (no
  ! quadratic or log-layer drag; compute_rd_bott_drag.h)
  logical :: linear_drag = .false.

  ! sponge along the open boundaries (V_SPONGE_SETTINGS): on when v_sponge or v_sponge_trc is not 0
  logical :: sponge_on = .false.
  ! the sponge's profile across its width (set_nudgcof): 'linear' or 'cosine'
  character(len=8) :: sponge_profile = 'linear'
  real(kind=8) :: v_sponge = 0._8, v_sponge_trc = -1._8

  ! Horizontal mixing is done only where the namelist asks for some (read_nml_scalars):
  ! viscosity from visc2 or the sponge, tracer diffusion from tnu2 or the sponge
  logical, protected :: visc_on = .false., diff_on = .false.




  integer(kind=4) ntstart, nfast, barr_count(16)
  ! TIME_STEPPING: ntimes (required), ndtfast (required with the split free surface; see
  ! read_namelists) and ninfo (default 1)
  integer(kind=4) :: ntimes = nml_unset_int, ndtfast = nml_unset_int, ninfo = 1
  integer(kind=4) forw_start
  ! TIME_STEPPING: year, month, day that time (in seconds) counts from
  integer(kind=4), dimension(3) :: reference_date = (/2000,1,1/)
  ! TIME_STEPPING: format the stdout diagnostics for code testing
  logical :: code_check_mode = .false.

! Physical constants:  Earth radius [m]; Aceleration of gravity
!--------- ----------  duration of the day in seconds; Specific
! heat [Joules/kg/degC] for seawater (it is approximately 4000,
! and varies only slightly, see Gill, 1982, Appendix 3);  von
! Karman constant.

  real(kind=8), parameter :: pi=3.14159265358979323_8, Eradius=6371315._8, &
  &              deg2rad=pi/180._8, rad2deg=180._8/pi, day2sec=86400._8, &
  &                   sec2day=1._8/86400._8, Cp=3985._8, vonKar=0.41_8, &
  &                   cmday2ms = 0.01_8/day2sec, &
  &                   g=9.81_8 ! m/s^2
#ifdef MARBL
  real(kind=8) nmol_cm2_to_mmol_m2
  parameter (nmol_cm2_to_mmol_m2 = 0.01_8)
#endif

  real(kind=8) :: init = 0. !=1.0D+33          ! initialize all arrays. set to huge number to check for bugs.
  namelist /BOTTOM_DRAG_SETTINGS/ &
  &     zob, &
  & rdrg, rdrg2, linear_drag
  namelist /TIME_STEPPING/ dt, ndtfast, ntimes, ninfo, reference_date, code_check_mode
  namelist /V_SPONGE_SETTINGS/ v_sponge, v_sponge_trc, sponge_profile
  ! tnu2 and akt_bak lists may hold values for this many tracers, as in the GPU code
  integer(kind=4), parameter :: max_nml_tracers = 512
  public read_nml_scalars, check_ndtfast
  real(kind=8), parameter :: period_tol = 1.e-9_8   ! relative tolerance of period_is_whole and period_reached
  interface period_reached
    module procedure period_reached_r, period_reached_i
  end interface period_reached
contains

  subroutine read_nml_scalars
    use param, only: itemp, salinity, use_marbl
    use error_handling_mod, only: error_log
    use namelist_open_mod, only: open_namelist_file, check_required_nml
    use, intrinsic :: iso_fortran_env, only: iostat_end
    implicit none
!     Read the "FRC_OUTPUT_SETTINGS" section of the namelist file
    integer(kind=4) ::  namelist_unit, ios, itrc
    character(len=10) :: mixing_type
    character(len=20) :: sr_name = "read_nml_scalars"
    character(len=512) :: msg = ""
    ! Read namelist
    call open_namelist_file(namelist_unit)

!================================================================================
! set `visc2`, `tnu2` and `gamma2` (optional group HORIZONTAL_MIXING_SETTINGS; gamma2 is used
! unless the grid is doubly periodic)
    allocate(tnu2(NT))
    call read_horizontal_mixing(namelist_unit, tnu2, ios, msg)
    if (ios /= 0 .and. ios /= iostat_end) then
      call error_log%raise_global( &
      &   context = module_name//'/'//sr_name, &
      &   info='could not read HORIZONTAL_MIXING_SETTINGS' &
      &        //' section of namelist file: ' &
      &        //trim(msg) &
      &      )
    end if
    mpi_master_only write(*,'(6x,A,ES10.3,2x,A)') &
    &    'visc2 =', visc2, &
    &    'horizontal Laplacian kinematic viscosity [m^2/s]'
    do itrc = 1, NT
      if (itrc == itemp) then
        mpi_master_only write(*, &
        & '(3x,A,I2,A,ES10.3,2x,2A,I2,A)') &
        &    'tnu2(',itrc,') =', tnu2(itrc), &
        &    'horizontal Laplacian ', &
        &    'kinematic heat conductivity [m^2/s]'
      else
        mpi_master_only write(*, &
        & '(3x,A,I2,A,ES10.3,2x,2A,I2,A)') &
        &    'tnu2(',itrc,') =', tnu2(itrc), &
        &    'horizontal Laplacian ', &
        &    'diffusion for tracer ', itrc, ', [m^2/s]'
      end if
    end do
    if (.not. (ew_periodic .and. ns_periodic)) then
      mpi_master_only write(*,'(5x,A,ES10.3,2x,2A)') &
      &    'gamma2 =', gamma2, &
      &    'slipperiness parameter: ',&
      &    'free-slip = +1, or no-slip = -1.'
    end if
!================================================================================
! set rdrg, rdrg2
    rewind(namelist_unit)
    read (unit=namelist_unit, nml=BOTTOM_DRAG_SETTINGS, iostat=ios, iomsg=msg)
    call check_required_nml(ios, msg, 'BOTTOM_DRAG_SETTINGS', module_name//'/'//sr_name)
    if (ios == 0) then
      call require_real('BOTTOM_DRAG_SETTINGS', 'rdrg', rdrg, module_name//'/'//sr_name)
      call require_real('BOTTOM_DRAG_SETTINGS', 'rdrg2', rdrg2, module_name//'/'//sr_name)
      call require_real('BOTTOM_DRAG_SETTINGS', 'zob', Zob, module_name//'/'//sr_name)
    end if

    mpi_master_only write(*,'(7x,A,ES10.3,2x,A)') &
    &    'rdrg =', rdrg, &
    &    'linear bottom drag coefficient [m/s]'

    mpi_master_only write(*,'(6x,A,ES10.3,2x,A)') &
    &    'rdrg2 =', rdrg2, &
    &    'quadratic bottom drag coefficient, nondim'
    mpi_master_only write(*,'(8x,A,ES10.3,2x,A)') &
    &    'Zob =', Zob, &
    &    'bottom roughness height [m]'
    if (linear_drag) then
      mpi_master_only write(*,'(3x,A)') 'linear_drag = T  linear bottom drag (rdrg) only'
    end if


!================================================================================
!Akv_bak, Akt_bak
    allocate(Akt_bak(NT))
    call read_vertical_mixing(namelist_unit, Akv_bak, Akt_bak, ios, msg)

    if (ios /= 0 .and. ios /= iostat_end) then   ! optional group: absent, the defaults apply
      call error_log%raise_global( &
      &   context = module_name//'/'//sr_name, &
      &   info='could not read VERTICAL_MIXING_SETTINGS' &
      &        //' section of namelist file: ' &
      &        //trim(msg) &
      &      )
    end if
    if (vmix_scheme /= 'lmd' .and. vmix_scheme /= 'background' .and. vmix_scheme /= 'analytical') then
      call error_log%raise_global( &
      &   context = module_name//'/'//sr_name, &
      &   info="VERTICAL_MIXING_SETTINGS vmix_scheme = '"//trim(vmix_scheme)//"' is not a choice:"&
      &        //" use 'lmd', 'background' or 'analytical'")
    end if
    if (lmd_convec .and. .not. (lmd_mixing .and. lmd_rimix)) then
      call error_log%raise_global( &
      &   context = module_name//'/'//sr_name, &
      &   info="VERTICAL_MIXING_SETTINGS lmd_convec = .true. needs vmix_scheme = 'lmd' and"&
      &        //" lmd_rimix = .true.: the convective adjustment acts where the gradient Richardson"&
      &        //" number of lmd_rimix is negative")
    end if
    mpi_master_only write(*,'(1x,A,2A,6(A,L1))') 'VERTICAL_MIXING_SETTINGS:', &
    &    ' vmix_scheme = ', trim(vmix_scheme), ', lmd_kpp = ', lmd_kpp, ', lmd_bkpp = ', lmd_bkpp, &
    &    ', lmd_nonlocal = ', lmd_nonlocal, ', lmd_rimix = ', lmd_rimix, ', lmd_convec = ', lmd_convec, &
    &    ', lmd_vsmooth = ', lmd_vsmooth
    if (.not. lmd_mixing) then
      if (lmd_kpp .or. lmd_bkpp .or. lmd_nonlocal .or. lmd_rimix .or. lmd_vsmooth) then
        mpi_master_only write(*,'(3x,A)') "vmix_scheme /= 'lmd': lmd_kpp, lmd_bkpp, lmd_nonlocal, lmd_rimix"&
        &  //" and lmd_vsmooth are not used"
      end if
      lmd_kpp = .false.; lmd_bkpp = .false.; lmd_nonlocal = .false.; lmd_rimix = .false.
      lmd_vsmooth = .false.
    else if (lmd_nonlocal .and. .not. lmd_kpp) then
      mpi_master_only write(*,'(3x,A)') 'lmd_kpp = F: lmd_nonlocal (the nonlocal flux of the KPP surface layer) is not used'
      lmd_nonlocal = .false.
    end if
    if (ana_vmix_on) then
      mpi_master_only write(*,'(3x,A)') "vmix_scheme = 'analytical'  vertical mixing from ana_vmix.h"
    end if
    ! MARBL, the CDR output and the CDR gas exchange output read salinity
    if (use_marbl .and. .not. salinity) then
      call error_log%raise_global( &
      &   context = module_name//'/'//sr_name, &
      &   info='use_marbl = .true. (MARBL and its CDR outputs) needs salinity = .true. (PARAM_SETTINGS)')
    end if
    if (lmd_mixing) then
      mixing_type = "additional"
    else
      mixing_type = "background"
    end if

    mpi_master_only write(*,'(4x,A,ES10.3,2x,2A)') &
    &    'Akv_bak =', Akv_bak, &
    &    mixing_type, ' vertical viscosity [m^2/s]'

    do itrc = 1, NT
      mpi_master_only write(*,'(1x,A,I1,A,ES10.3,2x,2A,I0)') &
      &       'Akt_bak(', itrc, ') =', Akt_bak(itrc), &
      &       mixing_type,' vertical mixing [m^2/s] for tracer #', &
      &       itrc
    end do
!===============================================================================
!dt, dtfast, ndtfast, ntimes ninfo
    rewind(namelist_unit)
    read (unit=namelist_unit, nml=TIME_STEPPING, iostat=ios, iomsg=msg)

    call check_required_nml(ios, msg, 'TIME_STEPPING', module_name//'/'//sr_name)
    if (ios == 0) then
      call require_real('TIME_STEPPING', 'dt', dt, module_name//'/'//sr_name)
      if (ntimes == nml_unset_int) call error_log%raise_global( &
      &   context = module_name//'/'//sr_name, info='TIME_STEPPING ntimes is required (no default)')
      ! ndtfast is required with the split free surface only: read_namelists checks it, and
      ! sets dtfast, once IMPLICIT_FS has been read
    end if
    mpi_master_only write(*, &
    &  '(5x,A,I10,3x,A/9x,A,F11.4,2x,A/4x,A,I10,3x,A/6x,A,I10,3x,2A)' &
    &    ) 'ntimes =',  ntimes, 'total number of 3D timesteps', &
    &          'dt =',     dt,  'time step [sec] for 3D equations', &
    &     'ndtfast =', ndtfast, 'mode-splitting ratio', &
    &       'ninfo =',   ninfo, 'number of steps between runtime ', &
    &                                              'diagnostics'

    if (ndtfast /= nml_unset_int .and. dt /= nml_unset) dtfast = dt/dble(ndtfast)
!===============================================================================
!v_sponge (optional group: v_sponge = 0, no sponge)
    v_sponge_trc = -1._8   ! negative (or absent): tracers get the same sponge as momentum
    rewind(namelist_unit)
    read (unit=namelist_unit, nml=V_SPONGE_SETTINGS, iostat=ios, iomsg=msg)

    if (ios /= 0 .and. ios /= iostat_end) then
      call error_log%raise_global(&
      &   context = module_name//'/'//sr_name,&
      &   info='could not read V_SPONGE_SETTINGS'&
      &        //' section of namelist file: '&
      &        //trim(msg)&
      &      )
    end if
    if (v_sponge < 0._8) then
      call error_log%raise_global(&
      &   context = module_name//'/'//sr_name,&
      &   info='V_SPONGE_SETTINGS v_sponge must not be negative'&
      &      )
    end if
    mpi_master_only write(*,'(3x,A,F10.2,2x,A)')&
    &      'v_sponge =', v_sponge,&
    &      'maximum viscosity in sponge layer [m^2/s]'

    if (sponge_profile /= 'linear' .and. sponge_profile /= 'cosine') then
      call error_log%raise_global(&
      &   context = module_name//'/'//sr_name,&
      &   info="V_SPONGE_SETTINGS sponge_profile = '"//trim(sponge_profile)//"' is not a choice:"&
      &        //" use 'linear' or 'cosine'"&
      &      )
    end if
    if (v_sponge_trc < 0._8) v_sponge_trc = v_sponge
    mpi_master_only write(*,'(3x,A,F10.2,2x,A)')&
    &      'v_sponge_trc =', v_sponge_trc,&
    &      'maximum tracer diffusivity in sponge layer [m^2/s]'

    sponge_on = v_sponge /= 0._8 .or. v_sponge_trc /= 0._8
    visc_on = visc2 /= 0._8 .or. v_sponge /= 0._8
    diff_on = any(tnu2 /= 0._8) .or. v_sponge_trc /= 0._8
!===============================================================================
    close(namelist_unit)
  end subroutine read_nml_scalars

  subroutine check_ndtfast(implicit_fs)
!     TIME_STEPPING ndtfast has no default and the split free surface needs it. The implicit
!     free surface does not use it (only set_weights and the output attributes read it), so
!     there it falls back to a harmless 30. Called once IMPLICIT_FS is read; sets dtfast.
    use error_handling_mod, only: error_log
    logical, intent(in) :: implicit_fs
    if (ndtfast == nml_unset_int) then
      if (implicit_fs) then
        ndtfast = 30
      else
        call error_log%raise_global(context=module_name//'/check_ndtfast', &
        &   info="TIME_STEPPING ndtfast is required (no default) unless fs_mode = 'implicit' (IMPLICIT_FS)")
      end if
    end if
    if (ndtfast /= nml_unset_int .and. dt /= nml_unset) dtfast = dt/dble(ndtfast)
  end subroutine check_ndtfast

  subroutine require_real(group, key, value, context)
!     Stop if a required key is still the "not set" marker after its group was read
    use error_handling_mod, only: error_log
    character(len=*), intent(in) :: group, key, context
    real(kind=8), intent(in) :: value
    if (value == nml_unset) call error_log%raise_global( &
    &   context = context, info=group//' '//key//' is required (no default)')
  end subroutine require_real

  subroutine read_horizontal_mixing(namelist_unit, tnu2_nt, ios, msg)
!     Read visc2, tnu2 and gamma2 from the optional HORIZONTAL_MIXING_SETTINGS group
!     (absent: visc2 = 0, tnu2 = 0, gamma2 = 1). The tnu2 list may be longer than
!     the run's number of tracers (up to max_nml_tracers); the extra values are
!     ignored, as in the GPU code.
    implicit none
    integer(kind=4), intent(in) :: namelist_unit
    real(kind=8), intent(out) :: tnu2_nt(:)
    integer(kind=4), intent(out) :: ios
    character(len=*), intent(inout) :: msg
    real(kind=8), allocatable :: tnu2(:)
    namelist /HORIZONTAL_MIXING_SETTINGS/ visc2, tnu2, gamma2

    allocate(tnu2(max(max_nml_tracers, size(tnu2_nt))))
    tnu2 = 0._8
    rewind(namelist_unit)
    read (unit=namelist_unit, nml=HORIZONTAL_MIXING_SETTINGS, iostat=ios, iomsg=msg)
    tnu2_nt = tnu2(1:size(tnu2_nt))
  end subroutine read_horizontal_mixing

  subroutine read_vertical_mixing(namelist_unit, akv, akt, ios, msg)
!     Read akv_bak, akt_bak, vmix_scheme and the module's lmd_* settings from
!     VERTICAL_MIXING_SETTINGS, and set lmd_mixing and ana_vmix_on from vmix_scheme.
!     As for tnu2, akt_bak values beyond the run's number of tracers are ignored.
    implicit none
    integer(kind=4), intent(in) :: namelist_unit
    real(kind=8), intent(inout) :: akv
    real(kind=8), intent(out) :: akt(:)
    integer(kind=4), intent(out) :: ios
    character(len=*), intent(inout) :: msg
    real(kind=8) :: akv_bak
    real(kind=8), allocatable :: akt_bak(:)
    namelist /VERTICAL_MIXING_SETTINGS/ akv_bak, akt_bak, vmix_scheme,&
    &  lmd_kpp, lmd_bkpp, lmd_nonlocal, lmd_rimix, lmd_convec, lmd_vsmooth

    akv_bak = akv
    allocate(akt_bak(max(max_nml_tracers, size(akt))))
    akt_bak = 0._8
    rewind(namelist_unit)
    read (unit=namelist_unit, nml=VERTICAL_MIXING_SETTINGS, iostat=ios, iomsg=msg)
    akv = akv_bak
    akt = akt_bak(1:size(akt))
    lmd_mixing = vmix_scheme == 'lmd'
    ana_vmix_on = vmix_scheme == 'analytical'
  end subroutine read_vertical_mixing

  logical function period_is_whole(period, step)  ![
    ! the period is a whole number of steps of length step, to a relative 1e-9: a dt that is not exact in
    ! binary (7.2) has no exact whole multiples, so mod(period, dt) is not 0 for a period of 100 steps
    implicit none
    real(kind=8), intent(in) :: period, step
    real(kind=8) :: r
    r = period/step
    period_is_whole = abs(r - anint(r)) <= period_tol*max(1._8, r)   ! anint: no integer overflow for long periods
  end function period_is_whole  !]

  logical function period_reached_r(otime, period)  ![
    ! an output timer (otime accumulates dt every step, and is reset after each output) has reached its
    ! period. With a dt not exact in binary the sum of a whole number of steps can fall a rounding error
    ! short of the period, so the test allows 1e-9 of the period or of a step: a period that is not a
    ! whole number of steps is reached at the first step past it, as before.
    implicit none
    real(kind=8), intent(in) :: otime, period
    period_reached_r = otime >= period - period_tol*max(abs(period), dt)
  end function period_reached_r  !]

  logical function period_reached_i(otime, period)  ![
    ! as period_reached_r, for a period read as an integer (output_period_diag)
    implicit none
    real(kind=8), intent(in) :: otime
    integer(kind=4), intent(in) :: period
    period_reached_i = period_reached_r(otime, dble(period))
  end function period_reached_i  !]

end module scalars
