module namelist_read_mod
#include "set_global_definitions.h"
  !-----------------------------------------------------------------------
  !     MODULE: namelist_read_mod
  !
  !     DESCRIPTION:
  !     This module centralizes namelist read calls from various modules
  !     so they can be called in line with model initialization
  !
  !     AUTHOR: Dafydd Stephenson
  !     DATE: 2026-04-13
  !-----------------------------------------------------------------------

  implicit none
  private

  public :: read_namelists

  character(len=18) :: module_name = "namelist_read_mod"
contains

  subroutine read_namelists

    use error_handling_mod, only: error_log
    use param, only: read_nml_param, use_marbl
    use namelist_scan_mod, only: scan_namelist
    use dimensions, only: read_nml_grid           !GRID_SETTINGS
#ifdef MARBL
    use bgc_shared_vars, only: read_nml_bgc       !BGC_SETTINGS
#else
    use marbl_driver, only: read_nml_bgc          !BGC_SETTINGS (only to catch a misspelled key)
#endif
    ! CDR_OUTPUT and CDR_GAS_EXCH_OUTPUT settings are read whatever their cpp
    ! keys: with a key off, the reader only stops if the group switches the
    ! feature on (gated_nml_found in namelist_open_mod).
    use cdr_frc, only: read_nml_cdr_frc           !CDR_FRC_SETTINGS
    use cdr_output, only: read_cdr_output_nml     !CDR_OUTPUT_SETTINGS
    use cdr_lite_output, only: read_cdr_lite_output_nml  !CDR_LITE_OUTPUT_SETTINGS
    use cdr_gas_exch_output, only: read_cdr_gas_exch_output_nml  !CDR_GAS_EXCH_OUTPUT_SETTINGS
    use diagnostics, only: read_nml_diagnostics   !DIAGNOSTICS_SETTINGS
    use basic_output, only: read_nml_basic_output !BASIC_OUTPUT_SETTINGS
    use calc_pflx_mod, only: read_nml_pflx        !CALC_PFLX_SETTINGS
    use extract_data, only: read_nml_extract      !EXTRACT_DATA_SETTINGS
    use frc_output, only: read_nml_frc_output     !FRC_OUTPUT_SETTINGS
    use offline_step_output, only: read_nml_offline_step_output  !OFFLINE_STEP_OUTPUT_SETTINGS
    use particles, only: read_nml_particles       !PARTICLES_SETTINGS
    use pipe_frc, only: read_nml_pipe             !PIPE_FRC_SETTINGS
    use random_output, only: read_nml_random      !RANDOM_OUTPUT_SETTINGS
    use river_frc, only: read_nml_river           !RIVER_FRC_SETTINGS
    use sponge_tune, only: read_nml_sponge_tune   !SPONGE_TUNE_SETTINGS
    use surf_flux, only: read_nml_surf_flx        !SURF_FLX_OUTPUT_SETTINGS
    use tides, only: read_nml_tides               !TIDAL_FRC_SETTINGS
    use bulk_frc, only: read_nml_surf_frc         !SURF_FRC_SETTINGS
    use tracers, only: read_nml_tracers           !TS_SETTINGS
    use tracer_adv_mod, only: read_nml_tracer_adv !TRACER_ADVECTION_SETTINGS
    use upscale_output, only: read_nml_upscale    !UPSCALE_SETTINGS
    use zslice_output, only: read_nml_zslice      !ZSLICE_SETTINGS
    use eos_vars, only: read_nml_eos              !EOS_SETTINGS (required)
    use roms_read_write, only: read_nml_roms_read_write  ! SIMULATION_NAME_SETTINGS,
                                                         ! INITIAL_CONDITIONS, FORCING_FILES
    use marbl_driver, only: read_nml_marbl         !MARBL_BIOGEOCHEMISTRY_SETTINGS (use_marbl)
    use scalars, only: read_nml_scalars, check_ndtfast !HORIZONTAL_MIXING_SETTINGS, BOTTOM_DRAG_SETTINGS,
    !                                                  VERTICAL_MIXING_SETTINGS, TIME_STEPPING,
    !                                                  V_SPONGE_SETTINGS
    use scoord, only: read_nml_scoord !SCOORD_SETTINGS
    use pio_roms, only: read_nml_pio              !PIO_SETTINGS (pio_stride, pio_direct_read)
    use open_boundary_mod, only: read_nml_boundary  !BOUNDARY_SETTINGS (optional)
    use numerics_settings_mod, only: read_nml_numerics  !NUMERICS_SETTINGS (optional)
    use implicit_fs_mod, only: read_nml_implicit_fs, fs_on !IMPLICIT_FS (optional)
    use nhmg_settings_mod, only: read_nml_nhmg, nhmg_on  !NHMG_SETTINGS (optional)
    use offline_settings_mod, only: read_nml_offline, offline_on  !OFFLINE_SETTINGS (optional)
#ifdef MARBL
    use bgc_shared_vars, only: wrt_bgc_dia_his, wrt_bgc_dia_avg
    use cdr_output, only: do_cdr_output
    use marbl_driver, only: marbl_diag_on
#endif
    implicit none
    call read_nml_param
    call scan_namelist       ! retired and unknown groups, before any group is read
    call read_nml_pio        ! mpi_masking against the build, before any file is looked for
    call read_nml_marbl      ! use_marbl, which the readers and checks below use
    call read_nml_offline    ! offline_on, before any allocation or check that depends on it
    call read_nml_boundary
    call read_nml_numerics
    call read_nml_grid
    call read_nml_bgc        ! read whenever present; used with use_marbl
    call read_nml_cdr_frc
    call read_nml_diagnostics
    call read_nml_basic_output
    call read_nml_pflx
    call read_cdr_output_nml
    call read_cdr_lite_output_nml
    call read_cdr_gas_exch_output_nml
    call read_nml_extract
    call read_nml_frc_output
    call read_nml_offline_step_output
    call read_nml_particles
    call read_nml_pipe
    call read_nml_random
    call read_nml_river
    call read_nml_sponge_tune
    call read_nml_surf_frc   ! before surf_flx, which needs the restoring switches
    call read_nml_surf_flx
    call read_nml_tides
    call read_nml_upscale
    call read_nml_zslice
    call read_nml_eos
    call read_nml_roms_read_write
    call read_nml_scalars
   call read_nml_scoord
   call read_nml_tracers
   call read_nml_implicit_fs
   call read_nml_tracer_adv
   ! TIME_STEPPING ndtfast: required with the split free surface. The barotropic mode is not
   ! stepped offline, so there it falls back as with the implicit free surface.
   call check_ndtfast(fs_on .or. offline_on)
   call read_nml_nhmg
   if (nhmg_on .and. fs_on) call error_log%raise_global(context=trim(module_name)//"/read_namelists",&
   &info="nhmg = .true. (NHMG_SETTINGS) does not work with fs_mode = 'implicit' (IMPLICIT_FS)")
   if (offline_on) call check_offline_settings

#ifdef MARBL
   ! MARBL's diagnostics are kept only for an output that uses them
   marbl_diag_on = use_marbl .and. (wrt_bgc_dia_his .or. wrt_bgc_dia_avg .or. do_cdr_output)
#endif

   ! Stop on any namelist error before the values are used (a path cut off
   ! by the read, a missing input file, ...)
   call error_log%abort_check()
  end subroutine read_namelists

  subroutine check_offline_settings ![
    ! Offline mode (OFFLINE_SETTINGS offline = .true.) advances only the passive and CDR-LiTE
    ! tracers on saved physics. Stop, one message per cause, on every setting it cannot serve.
    use error_handling_mod, only: error_log
    use param, only: nt_passive, nt_cdr_oae, nt_cdr_dor, salinity
#ifdef MARBL
    use param, only: use_marbl
#endif
    use implicit_fs_mod, only: fs_on
    use nhmg_settings_mod, only: nhmg_on
    use extract_data, only: do_extract
    use pipe_frc, only: pipe_source
    use cdr_frc, only: cdr_volume
    use basic_output, only: wrt_Akt, wrt_avg_Akt
    use scalars, only: ana_vmix_on, dt
    use surf_flux, only: bulk_frc_on
    use offline_settings_mod, only: offline_bulk_frc, offline_read_ts, offline_zeta_mode,&
    &                               offline_flux_cor, offline_relax_zeta, offline_read_swflx,&
    &                               offline_read_step_fields, offline_substeps, offline_substep_n,&
    &                               offline_substep_box, offline_substep_nmax, offline_substep_courant
    use tracer_adv_mod, only: passive_horizontal_is_u3
    use upscale_output, only: do_upscale
    use sponge_tune, only: apply_sponge_tune
    use diagnostics, only: diag_uv, diag_trc
    use numerics_settings_mod, only: adv_isoneutral
    use offline_step_output, only: wrt_offline_step
    implicit none
    character(len=:), allocatable :: ctx
    character(len=96) :: rbuf
    character(len=8) :: nmax_text

    ctx = trim(module_name)//"/check_offline_settings"
#ifdef MARBL
    if (use_marbl) call error_log%raise_global(context=ctx,&
    &info="OFFLINE_SETTINGS: offline = .true. advances only passive and CDR_LITE tracers: "//&
    &"set use_marbl = .false. in MARBL_BIOGEOCHEMISTRY_SETTINGS, or offline = .false.")
#endif
    if (fs_on) call error_log%raise_global(context=ctx,&
    &info="OFFLINE_SETTINGS: offline = .true. does not work with fs_mode = 'implicit' (IMPLICIT_FS): "//&
    &"offline runs do not step the free surface, and the implicit solver's restart state would not be kept; "//&
    &"set fs_mode = 'split' (the default) or offline = .false.")
    if (nhmg_on) call error_log%raise_global(context=ctx,&
    &info="OFFLINE_SETTINGS: offline = .true. does not work with nhmg = .true. (NHMG_SETTINGS): "//&
    &"the saved physics is not solved again; set nhmg = .false. or offline = .false.")
    if (do_extract) call error_log%raise_global(context=ctx,&
    &info="OFFLINE_SETTINGS: offline = .true. does not write nesting data: "//&
    &"set do_extract = .false. in EXTRACT_DATA_SETTINGS or offline = .false.")
    if (pipe_source) call error_log%raise_global(context=ctx,&
    &info="OFFLINE_SETTINGS: offline = .true. does not work with pipe_source = .true. (PIPE_FRC_SETTINGS): "//&
    &"set pipe_source = .false. or offline = .false.")
    if (cdr_volume) call error_log%raise_global(context=ctx,&
    &info="OFFLINE_SETTINGS: offline = .true. does not work with cdr_volume = .true. (CDR_FRC_SETTINGS): "//&
    &"offline zeta is diagnosed from the saved barotropic flux, which has no source volume; "//&
    &"set cdr_volume = .false. (release with cdr_trcflx) or offline = .false.")
    if (wrt_Akt .or. wrt_avg_Akt) call error_log%raise_global(context=ctx,&
    &info="OFFLINE_SETTINGS: offline = .true. keeps one Akt slot, so Akt is not written: "//&
    &"set wrt_Akt = .false. and wrt_avg_Akt = .false. in BASIC_OUTPUT_SETTINGS")
    if (ana_vmix_on) call error_log%raise_global(context=ctx,&
    &info="OFFLINE_SETTINGS: offline = .true. does not work with vmix_scheme = 'analytical' "//&
    &"(VERTICAL_MIXING_SETTINGS): ana_vmix would overwrite the saved Akt; use 'lmd' or 'background'")
    if (offline_bulk_frc .and. .not. bulk_frc_on) call error_log%raise_global(context=ctx,&
    &info="OFFLINE_SETTINGS: offline = .true. with offline_bulk_frc = .true. needs surf_frc_type = 'bulk' "//&
    &"(SURF_FRC_SETTINGS): set offline_bulk_frc = .false. or surf_frc_type = 'bulk'")
    if (apply_sponge_tune) call error_log%raise_global(context=ctx,&
    &info="OFFLINE_SETTINGS: offline = .true. does not work with apply_sponge_tune = .true. "//&
    &"(SPONGE_TUNE_SETTINGS): set apply_sponge_tune = .false. or offline = .false.")
    if (diag_uv) call error_log%raise_global(context=ctx,&
    &info="OFFLINE_SETTINGS: offline = .true. does not work with diag_uv = .true. (DIAGNOSTICS_SETTINGS): "//&
    &"set diag_uv = .false. or offline = .false.")
    if (diag_trc) call error_log%raise_global(context=ctx,&
    &info="OFFLINE_SETTINGS: offline = .true. does not work with diag_trc = .true. (DIAGNOSTICS_SETTINGS): "//&
    &"set diag_trc = .false. or offline = .false.")
    ! passive_posdef_limit and passive MPDATA stop in init_tracer_adv (tracer_adv_mod), which resolves the schemes
    if (offline_read_ts .and. .not. salinity) call error_log%raise_global(context=ctx,&
    &info="OFFLINE_SETTINGS: offline = .true. with offline_read_ts = .true. reads salt, which needs "//&
    &"salinity = .true. (PARAM_SETTINGS): set offline_read_ts = .false. or salinity = .true.")
    if (offline_zeta_mode /= 'diagnose' .and. offline_zeta_mode /= 'carry' .and. offline_zeta_mode /= 'read')&
    &  call error_log%raise_global(context=ctx,&
    &info="OFFLINE_SETTINGS: offline = .true. needs offline_zeta_mode = 'diagnose', 'carry' or 'read', not '"//&
    &trim(offline_zeta_mode)//"'")
    if (offline_flux_cor .and. offline_zeta_mode /= 'carry') call error_log%raise_global(context=ctx,&
    &info="OFFLINE_SETTINGS: offline = .true. with offline_flux_cor = .true. needs offline_zeta_mode = 'carry'")
    if (wrt_offline_step) call error_log%raise_global(context=ctx,&
    &info="OFFLINE_SETTINGS: offline = .true. does not work with wrt_offline_step = .true. "//&
    &"(OFFLINE_STEP_OUTPUT_SETTINGS): an offline run has no online fluxes to save; "//&
    &"set wrt_offline_step = .false. or offline = .false.")
    if (offline_read_step_fields .and. offline_zeta_mode /= 'carry') call error_log%raise_global(context=ctx,&
    &info="OFFLINE_SETTINGS: offline = .true. with offline_read_step_fields = .true. needs offline_zeta_mode = 'carry': "//&
    &"the saved fluxes belong to the free surface the online run stepped, which only 'carry' follows")
    if (offline_read_step_fields .and. offline_flux_cor) call error_log%raise_global(context=ctx,&
    &info="OFFLINE_SETTINGS: offline = .true. with offline_read_step_fields = .true. does not work with "//&
    &"offline_flux_cor = .true.: the saved fluxes already close the budget; set offline_flux_cor = .false.")
    if (offline_read_step_fields .and. offline_read_swflx) call error_log%raise_global(context=ctx,&
    &info="OFFLINE_SETTINGS: offline = .true. with offline_read_step_fields = .true. does not work with "//&
    &"offline_read_swflx = .true.: the per-step record supplies P - E; set offline_read_swflx = .false.")
    if (offline_read_step_fields .and. offline_relax_zeta > 0._8) call error_log%raise_global(context=ctx,&
    &info="OFFLINE_SETTINGS: offline = .true. with offline_read_step_fields = .true. does not work with "//&
    &"offline_relax_zeta > 0: it pulls the carried surface off the online one; set offline_relax_zeta = 0")
    if (offline_read_swflx .and. offline_bulk_frc) call error_log%raise_global(context=ctx,&
    &info="OFFLINE_SETTINGS: offline = .true. with offline_read_swflx = .true. needs offline_bulk_frc = .false.: "//&
    &"both would set rain and evaporation (P - E); set offline_bulk_frc = .false. or offline_read_swflx = .false.")
    if (offline_flux_cor .and. offline_bulk_frc) call error_log%raise_global(context=ctx,&
    &info="OFFLINE_SETTINGS: offline = .true. with offline_flux_cor = .true. needs offline_bulk_frc = .false.: "//&
    &"the correction is made for the P - E the driver uses, the saved one (offline_read_swflx = .true.) or none, "//&
    &"never the bulk recomputation")
    if (offline_relax_zeta < 0._8) call error_log%raise_global(context=ctx,&
    &info="OFFLINE_SETTINGS: offline = .true. needs offline_relax_zeta >= 0")
    ! the relaxation step dt*rate pulls zeta toward the saved one by that fraction: at 1 or more it overshoots
    ! every step (a rate in 1/day or 1/h instead of 1/s)
    if (offline_relax_zeta >= 0._8 .and. dt*offline_relax_zeta >= 1._8) then
      write(rbuf,'(3(A,ES10.3))') "offline_relax_zeta = ", offline_relax_zeta, " 1/s, dt = ", dt,&
      &" s, dt*offline_relax_zeta = ", dt*offline_relax_zeta
      call error_log%raise_global(context=ctx,&
      &info="OFFLINE_SETTINGS: offline = .true. needs dt*offline_relax_zeta < 1 (the rate is in 1/s): "//trim(rbuf))
    endif
    if (adv_isoneutral) call error_log%raise_global(context=ctx,&
    &info="OFFLINE_SETTINGS: offline = .true. does not work with adv_isoneutral = .true. (NUMERICS_SETTINGS): "//&
    &"the density gradients it needs are not computed offline; set adv_isoneutral = .false.")
    if (offline_substeps) then
      if (.not. passive_horizontal_is_u3()) call error_log%raise_global(context=ctx,&
      &info="OFFLINE_SETTINGS: offline = .true. with offline_substeps = .true. needs passive_horizontal = 'u3' "//&
      &"(TRACER_ADVECTION_SETTINGS): the sub-steps are made for the third-order scheme; "//&
      &"set passive_horizontal = 'u3' or offline_substeps = .false.")
      if (do_upscale) call error_log%raise_global(context=ctx,&
      &info="OFFLINE_SETTINGS: offline = .true. with offline_substeps = .true. does not work with do_upscale = .true. "//&
      &"(UPSCALE_SETTINGS): the edge export would count the sub-steps; set do_upscale = .false. or offline_substeps = .false.")
      if (offline_read_step_fields) call error_log%raise_global(context=ctx,&
      &info="OFFLINE_SETTINGS: offline = .true. with offline_substeps = .true. does not work with "//&
      &"offline_read_step_fields = .true.: that replay is exact at the online dt it must run at, and sub-steps "//&
      &"would make it inexact; set offline_substeps = .false.")
    endif
    write(nmax_text,'(I0)') offline_substep_nmax
    if (offline_substep_n < 0 .or. offline_substep_n == 1 .or. offline_substep_n > offline_substep_nmax) &
    &  call error_log%raise_global(context=ctx,&
    &info="OFFLINE_SETTINGS: offline = .true. needs offline_substep_n = 0 (from the Courant number) or 2 to "//&
    &trim(nmax_text)//" (OFFLINE_SETTINGS)")
    if (.not. offline_substep_courant > 0._8) then     ! also a NaN
      write(rbuf,'(ES10.3)') offline_substep_courant
      call error_log%raise_global(context=ctx,&
      &info="OFFLINE_SETTINGS: offline = .true. needs offline_substep_courant above 0 (the Courant number above "//&
      &"which a column is sub-stepped), not "//trim(adjustl(rbuf)))
    endif
    if (any(offline_substep_box /= 0)) then
      if (offline_substep_box(1) > offline_substep_box(2) .or. offline_substep_box(3) > offline_substep_box(4)) &
      &  call error_log%raise_global(context=ctx,&
      &info="OFFLINE_SETTINGS: offline = .true. needs offline_substep_box = i0 i1 j0 j1 with i0 <= i1 and j0 <= j1")
    endif
    ! iTandS is set after the namelists are read, so count the tracers to step directly
    if (nt_passive + 2*nt_cdr_oae + nt_cdr_dor <= 0) call error_log%raise_global(context=ctx,&
    &info="OFFLINE_SETTINGS: offline = .true. has no tracer to step: set nt_passive, nt_cdr_oae or "//&
    &"nt_cdr_dor in PARAM_SETTINGS")
  end subroutine check_offline_settings !]

  end module namelist_read_mod
