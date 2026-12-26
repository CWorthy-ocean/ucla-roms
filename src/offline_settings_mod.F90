module offline_settings_mod
  ! Run-time switch and settings of the offline tracer mode (offline_step_mod).
  !
  ! Optional namelist group OFFLINE_SETTINGS, key offline (default .false.;
  ! an absent group is .false.). With offline = .true. ROMS advances only the
  ! passive and CDR-LiTE tracers, reading the physics (zeta, ubar, vbar, u,
  ! v, AKs, and temp for the surface temperature) of a completed run from
  ! files in frcfiles; see OFFLINE_SETTINGS in docs/model_settings/runtime_settings.md
  ! and the header of offline_step_mod.F90.
  !
  ! The group is read in read_namelists, before any allocation, so that the
  ! allocations and the tracer loops can depend on offline_on. The settings
  ! that offline mode cannot serve, and invalid values of its own keys, stop
  ! the run in check_offline_settings (namelist_read_mod.F90). This module
  ! depends on nothing but the namelist reader, so that the hot modules can
  ! use it.

#include "set_global_definitions.h"

  implicit none
  private

  logical, public, protected :: offline_on = .false.   ! namelist key offline

  ! offline_zeta_mode  : which zeta(n) the tracers are carried on:
  !                      'diagnose' (the saved one), 'carry' (the one the
  !                      previous step diagnosed) or 'read' (the saved one,
  !                      without the budget; for comparison only).
  ! offline_relax_zeta : relaxation of the diagnosed free surface toward the
  !                      saved one, 1/s. Nonzero trades exact constancy for
  !                      bounded drift.
  ! offline_bulk_frc   : recompute rain and evaporation (swflx) with the bulk
  !                      formulas every half step (needs surf_frc_type =
  !                      'bulk'); .false.: swflx = 0 (or the saved one, with
  !                      offline_read_swflx).
  ! offline_read_swflx : read the saved P - E (swflx, m/s, positive for rain) from
  !                      frcfiles, linear in time, instead of recomputing it or
  !                      setting it to zero; not with offline_bulk_frc.
  ! offline_diagnostics: print the OFF-VOL and OFF-INV budgets every ninfo
  !                      steps.
  ! offline_flux_cor   : add the barotropic flux correction read from the file
  !                      in frcfiles holding du_cor0 (needs 'carry'). It is made
  !                      for the P - E the driver uses: the saved one
  !                      (offline_read_swflx) or none, never offline_bulk_frc.
  ! offline_read_step_fields: replay the online run's per-step fluxes and vertical
  !                      diffusivities and P - E (OFFLINE_STEP_OUTPUT_SETTINGS, offline_step_output.F90)
  !                      in place of those rebuilt from the saved physics; exact at
  !                      any physics cadence for passive tracers (not with obc_t = 'orlanski',
  !                      nor the CDR_LITE gas exchange). Needs 'carry'; not with offline_flux_cor,
  !                      offline_read_swflx (the record supplies P - E) or offline_relax_zeta > 0.
  ! offline_reuse_physics: take the physics at n of a step from the previous
  !                      step's n+1 instead of reading it again (the same
  !                      result, bit for bit).
  ! offline_read_ts    : also read the saved 3-D salt each step, which the output
  !                      then carries (the surface temperature is read anyway
  !                      when offline_bulk_frc or CDR-LiTE tracers need it).
  ! offline_skip_zero_tracers: leave out of the step a passive, CDR_OAE or CDR_DOR
  !                      tracer that is zero in every time slot on every rank and has no input yet
  !                      (no release, flux, river values or boundary files): it
  !                      stays exactly zero, so the results do not change.
  !                      A tracer is stepped from the first step an input is
  !                      nonzero, and the two tracers of a CDR_OAE pair together.
  ! offline_time_name  : time variable of the saved physics (seconds or days,
  !                      from its units attribute).
  ! offline_ubar_from_u: the physics files hold no ubar/vbar; the barotropic
  !                      flux is the vertical integral of the saved u, v.
  ! offline_substeps   : prototype: in a zone of fast columns (horizontal outflow Courant
  !                      number above offline_substep_courant) advance the tracers N times with
  !                      dt/N while the cells outside hold (offline_substep_mod).
  ! offline_substep_courant: a column is fast, and its zone sub-stepped, above this horizontal
  !                      outflow Courant number (default 0.3; must be above 0). A lower value
  !                      sub-steps more columns: closer to a plain dt/N run, more cost.
  ! offline_substep_n  : testing: N of the sub-steps; 0 = from the Courant number, or 2 to
  !                      offline_substep_nmax.
  ! offline_substep_box: testing: ROMS interior indices i0 i1 j0 j1 (the 0-based index of the
  !                      grid file's rho points; 1..nx, 1..ny) forced into the zone; all 0 = none.
  character(len=16), public, protected :: offline_zeta_mode     = 'diagnose'
  real(kind=8),      public, protected :: offline_relax_zeta    = 0._8
  logical,           public, protected :: offline_bulk_frc      = .true.
  logical,           public, protected :: offline_read_swflx    = .false.
  logical,           public, protected :: offline_diagnostics   = .true.
  logical,           public, protected :: offline_flux_cor      = .false.
  logical,           public, protected :: offline_reuse_physics = .true.
  logical,           public, protected :: offline_read_step_fields = .false.
  logical,           public, protected :: offline_read_ts       = .false.
  logical,           public, protected :: offline_skip_zero_tracers = .true.
  character(len=64), public, protected :: offline_time_name     = 'ocean_time'
  logical,           public, protected :: offline_ubar_from_u   = .false.
  integer(kind=4),   public, parameter :: offline_substep_nmax = 16   ! the most sub-steps of a step
  logical,           public, protected :: offline_substeps      = .false.
  real(kind=8),      public, protected :: offline_substep_courant = 0.3_8
  integer(kind=4),   public, protected :: offline_substep_n     = 0
  integer(kind=4),   public, protected :: offline_substep_box(4) = 0

  public :: read_nml_offline

  character(len=20) :: module_name = "offline_settings_mod"

contains

  !----------------------------------------------------------------------
  subroutine read_nml_offline
    ! Read the OFFLINE_SETTINGS group; absent group = offline off.
    use, intrinsic :: iso_fortran_env, only: iostat_end
    use namelist_open_mod, only: open_namelist_file
    use error_handling_mod, only: error_log
    use param, only: mynode
    implicit none
    logical :: offline
    integer(kind=4) :: namelist_unit, ios
    character(len=16) :: sr_name = "read_nml_offline"
    character(len=256) :: msg
    namelist /OFFLINE_SETTINGS/ offline, offline_zeta_mode, offline_relax_zeta,&
    &                           offline_bulk_frc, offline_read_swflx, offline_diagnostics,&
    &                           offline_flux_cor, offline_reuse_physics,&
    &                           offline_read_step_fields, offline_read_ts, offline_time_name,&
    &                           offline_ubar_from_u, offline_skip_zero_tracers,&
    &                           offline_substeps, offline_substep_courant, offline_substep_n,&
    &                           offline_substep_box

    offline = .false.
    call open_namelist_file(namelist_unit)
    rewind(namelist_unit)
    msg = ''
    read (unit=namelist_unit, nml=OFFLINE_SETTINGS, iostat=ios, iomsg=msg)
    close(namelist_unit)
    if (ios == iostat_end) then
      offline = .false.
    else if (ios /= 0) then
      call error_log%raise_global(context=trim(module_name)//"/"//sr_name,&
      &info="could not read the OFFLINE_SETTINGS section of the namelist file ("//trim(msg)//")")
      return
    end if
    offline_on = offline

    if (.not. offline_on) then
      if (offline_substeps) call error_log%raise_global(context=trim(module_name)//"/"//sr_name,&
      &info="OFFLINE_SETTINGS: offline_substeps = .true. needs offline = .true.")
      return
    endif

    if (mynode == 0) write(*,'(/1x,A)') 'OFFLINE_SETTINGS: offline = .true. '//&
    &'(tracer-only run on saved physics, offline_zeta_mode = '''//trim(offline_zeta_mode)//''')'

  end subroutine read_nml_offline

end module offline_settings_mod
