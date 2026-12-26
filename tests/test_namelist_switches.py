"""Namelist settings that the build cannot honour stop ROMS at start-up.

A group whose cpp key is off is still read, only to stop when it switches its
feature on (gated_nml_found and check_nml_needs_marbl in
namelist_open_mod). Every case runs one physics-only build, without MARBL (no
make MARBL=yes), with flux forcing, against a mutated test namelist.

A stop is an MPI_Abort after read_namelists collects the errors: mpirun exits
non-zero and the message goes to stderr, so it never reaches "Git hash:",
which main.F90 prints once every group has been read. A no-stop case runs two
steps and must exit 0, printing that line and the final "MPI_run_time =".

Every group that is present is read, so a misspelled key stops the run even
in a group whose feature is off (BGC_SETTINGS without MARBL,
HORIZONTAL_MIXING_SETTINGS ...). A scan of the namelist file (namelist_scan_mod) stops on an unknown group
name and on a retired group or key. These runs write no hashed output and need
no reference results. One case runs bulk forcing twice and compares the fluxes.
"""
from pathlib import Path

import numpy as np
import pytest
import xarray as xr

from ._helpers import (
    CLOSED_BOX,
    ROMSConfiguration,
    assert_run_rejected,
    create_test_namelist_dict,
    join_output,
    squeezed,
)

# printed by main.F90 after read_namelists, so only by a run that read every group
AFTER_NAMELISTS = "Git hash:"
# printed by main.F90 after the last step
RUN_END = "MPI_run_time ="

OPTIONAL_GROUPS = [
    "CDR_FRC_SETTINGS", "CDR_OUTPUT_SETTINGS", "CDR_GAS_EXCH_OUTPUT_SETTINGS",
    "CDR_LITE_SETTINGS", "CDR_LITE_OUTPUT_SETTINGS", "UPSCALE_SETTINGS",
    "DIAGNOSTICS_SETTINGS", "SPONGE_TUNE_SETTINGS",
]


@pytest.fixture(scope="module")
def physics_conf(tmp_path_factory) -> ROMSConfiguration:
    """The realistic physics build, compiled once for this module."""
    conf = ROMSConfiguration(
        location=tmp_path_factory.mktemp("namelist_switch_build"),
    )
    conf.compile()
    return conf


def _namelist(input_dir) -> dict:
    nml = create_test_namelist_dict(input_dir)
    nml["TIME_STEPPING"]["ntimes"] = 2
    return nml


# case: (group, keys set in it, stable substrings of the message)
STOPS = {
    "do_cdr_output": ("CDR_OUTPUT_SETTINGS", {"do_cdr_output": True},
                      ["CDR_OUTPUT_SETTINGS do_cdr_output = .true. needs MARBL: set use_marbl = .true.",
                       "in a build made with make MARBL=yes"]),
    "do_cdr_gas_exch_output": ("CDR_GAS_EXCH_OUTPUT_SETTINGS", {"do_cdr_gas_exch_output": True},
                               ["CDR_GAS_EXCH_OUTPUT_SETTINGS do_cdr_gas_exch_output = .true. needs MARBL"]),
    "do_upscale": ("UPSCALE_SETTINGS", {"do_upscale": True},
                   ["UPSCALE_SETTINGS do_upscale = .true. needs MARBL tracers",
                    "or CDR_LITE tracers"]),
    "apply_sponge_tune_without_pflx": ("SPONGE_TUNE_SETTINGS", {"apply_sponge_tune": True},
                                       ["apply_sponge_tune = .true. needs calc_pflx = .true."]),
    "ub_tune_old_name": ("SPONGE_TUNE_SETTINGS", {"ub_tune": True},
                         ["ub_tune is now named apply_sponge_tune",
                          "Tools-Roms/convert_cppdefs.py converts old namelists"]),
    # the scan of the namelist file, before any group is read
    "unknown_group": ("ZSLCE_SETTINGS", {"do_zslice": True},
                      ["unknown namelist section &", "(misspelled?)"]),
    "retired_tides_group": ("TIDES_SETTINGS", {"ntides": 1},
                            ["has moved to TIDAL_FRC_SETTINGS",
                             "Tools-Roms/convert_cppdefs.py converts old namelists"]),
    # groups whose feature is off in this run are read all the same
    "bgc_misspelled_without_marbl": ("BGC_SETTINGS", {"wrt_bgc_hiss": True},
                                     ["could not read BGC_SETTINGS"]),
    "gamma2_misspelled": ("HORIZONTAL_MIXING_SETTINGS", {"gama2": -1.0},
                          ["could not read HORIZONTAL_MIXING_SETTINGS"]),
    "boundary_misspelled": ("BOUNDARY_SETTINGS", {"ubnd": 1.0},
                            ["could not read the BOUNDARY_SETTINGS section"]),
    "restoring_group_misspelled_switch_off": ("SURFACE_RESTORING_SETTINGS", {"dSSSdtt": 1.0},
                                              ["could not read SURFACE_RESTORING_SETTINGS"]),
    "zslice_misspelled_switch_off": ("ZSLICE_SETTINGS", {"do_zslic": True},
                                     ["could not read ZSLICE_SETTINGS"]),
    "restoring_sst_rate_missing": ("SURFACE_RESTORING_SETTINGS", {"restore_sst": True},
                                    ["SURFACE_RESTORING_SETTINGS restore_sst = .true. needs dSSTdt"]),
    # old group and moved keys: the scan names the new place
    "retired_lin_rho_eos_group": ("LIN_RHO_EOS_SETTINGS", {"Tcoef": 0.2},
                                  ["has moved to EOS_SETTINGS (with the same keys)",
                                   "Tools-Roms/convert_cppdefs.py converts old namelists"]),
    "retired_rho0_group": ("RHO0_SETTINGS", {"rho0": 1027.5}, ["has moved to EOS_SETTINGS"]),
    "retired_periodic_group": ("PERIODIC_SETTINGS", {"ew_periodic": False},
                               ["has moved to BOUNDARY_SETTINGS"]),
    "retired_open_boundary_group": ("OPEN_BOUNDARY_SETTINGS", {"obc_west": True},
                                    ["has moved to BOUNDARY_SETTINGS"]),
    "retired_ubind_group": ("UBIND_SETTINGS", {"ubind": 0.1}, ["has moved to BOUNDARY_SETTINGS"]),
    "retired_sss_correction_group": ("SSS_CORRECTION", {"dSSSdt": 7.777},
                                     ["has moved to SURFACE_RESTORING_SETTINGS"]),
    "retired_sst_correction_group": ("SST_CORRECTION", {"dSSTdt": 7.777},
                                     ["has moved to SURFACE_RESTORING_SETTINGS"]),
    "retired_dic_alk_correction_group": ("DIC_ALK_CORRECTION", {"dCdt": 7.777},
                                         ["has moved to SURFACE_RESTORING_SETTINGS"]),
    "retired_reference_date_group": ("REFERENCE_DATE_SETTINGS", {"reference_date": [2000, 1, 1]},
                                     ["has moved to TIME_STEPPING"]),
    "retired_stdout_diag_group": ("STDOUT_DIAG_SETTINGS", {"code_check_mode": True},
                                  ["has moved to TIME_STEPPING"]),
    "retired_lateral_visc_group": ("LATERAL_VISC_SETTINGS", {"visc2": 0.0},
                                   ["has moved to HORIZONTAL_MIXING_SETTINGS"]),
    "retired_tracer_diff2_group": ("TRACER_DIFF2", {"tnu2": [0.0, 0.0]},
                                   ["has moved to HORIZONTAL_MIXING_SETTINGS"]),
    "retired_gamma2_group": ("GAMMA2_SETTINGS", {"gamma2": 1.0},
                             ["has moved to HORIZONTAL_MIXING_SETTINGS"]),
    "moved_sflx_corr": ("SURF_FRC_SETTINGS", {"sflx_corr": True},
                        ["sflx_corr is now named restore_sss in SURFACE_RESTORING_SETTINGS"]),
    "moved_qcorrection": ("SURF_FRC_SETTINGS", {"qcorrection": True},
                          ["qcorrection is now named restore_sst in SURFACE_RESTORING_SETTINGS"]),
    "moved_cflx_corr": ("SURF_FRC_SETTINGS", {"cflx_corr": True},
                        ["cflx_corr is now named restore_dic_alk in SURFACE_RESTORING_SETTINGS"]),
    "moved_eos": ("NUMERICS_SETTINGS", {"eos": "linear"}, ["eos has moved to EOS_SETTINGS"]),
    "moved_interp_bgc_frc": ("BGC_SETTINGS", {"interp_bgc_frc": True},
                             ["interp_bgc_frc has moved to MARBL_BIOGEOCHEMISTRY_SETTINGS"]),
    "moved_use_xco2air_forcing": ("BGC_SETTINGS", {"use_xco2air_forcing": False},
                                  ["use_xco2air_forcing has moved to MARBL_BIOGEOCHEMISTRY_SETTINGS"]),
    "moved_xco2air_default": ("BGC_SETTINGS", {"xco2air_default": 300.0},
                              ["xco2air_default has moved to MARBL_BIOGEOCHEMISTRY_SETTINGS"]),
    "restoring_dic_alk_rate_missing": ("SURFACE_RESTORING_SETTINGS", {"restore_dic_alk": True},
                                       ["SURFACE_RESTORING_SETTINGS restore_dic_alk = .true. needs dCdt"]),
    "restoring_sss_rate_missing": ("SURFACE_RESTORING_SETTINGS", {"restore_sss": True},
                                   ["SURFACE_RESTORING_SETTINGS restore_sss = .true. needs dSSSdt"]),
    "eos_rho0_missing": ("EOS_SETTINGS", None, ["EOS_SETTINGS rho0 is not set"]),
    "eos_linear_tcoef_missing": ("EOS_SETTINGS", {"eos": "linear"},
                                 ["EOS_SETTINGS Tcoef is not set", "needed with eos = 'linear'"]),
    "eos_linear_scoef_missing": ("EOS_SETTINGS", {"eos": "linear"},
                                 ["EOS_SETTINGS Scoef is not set", "salinity = .true."]),
    "eos_group_missing": ("EOS_SETTINGS", None,
                          ["the EOS_SETTINGS section is required in the namelist file"]),
    "required_dt_missing": ("TIME_STEPPING", None, ["TIME_STEPPING dt is required (no default)"]),
    "required_ndtfast_missing": ("TIME_STEPPING", None,
                                 ["TIME_STEPPING ndtfast is required (no default)"]),
    "required_rdrg_missing": ("BOTTOM_DRAG_SETTINGS", None,
                              ["BOTTOM_DRAG_SETTINGS rdrg is required (no default)"]),
    "required_theta_b_missing": ("S_COORD", None, ["S_COORD theta_b is required (no default)"]),
    "required_llm_missing": ("PARAM_SETTINGS", None,
                             ["PARAM_SETTINGS LLm is required (no default)"]),
    "required_group_missing": ("BOTTOM_DRAG_SETTINGS", None,
                               ["the BOTTOM_DRAG_SETTINGS section is required in the namelist file"]),
    "restore_sss": ("SURFACE_RESTORING_SETTINGS", {"restore_sss": True},
                    ["SURFACE_RESTORING_SETTINGS restore_sss = .true. needs surf_frc_type = 'bulk'"]),
    "restore_sst": ("SURFACE_RESTORING_SETTINGS", {"restore_sst": True},
                    ["SURFACE_RESTORING_SETTINGS restore_sst = .true. needs surf_frc_type = 'bulk'"]),
    "restore_dic_alk": ("SURFACE_RESTORING_SETTINGS", {"restore_dic_alk": True},
                        ["SURFACE_RESTORING_SETTINGS restore_dic_alk = .true. needs surf_frc_type = 'bulk'",
                         "SURFACE_RESTORING_SETTINGS restore_dic_alk = .true. needs MARBL (use_marbl = .true."]),
    "use_marbl_without_marbl_build": ("MARBL_BIOGEOCHEMISTRY_SETTINGS", {"use_marbl": True},
                                      ["MARBL_BIOGEOCHEMISTRY_SETTINGS use_marbl = .true. needs a MARBL build",
                                       "rebuild with make MARBL=yes"]),
    "bad_surf_frc_type": ("SURF_FRC_SETTINGS", {"surf_frc_type": "bulkk"},
                          ["SURF_FRC_SETTINGS surf_frc_type = 'bulkk' is not a choice",
                           "use 'bulk', 'flux' or 'none'"]),
    "low_bulk_tair_height": ("SURF_FRC_SETTINGS", {"bulk_tair_height": 0.0},
                             ["SURF_FRC_SETTINGS bulk_tair_height = 0.00 is not between 0.5 and 100 (m)"]),
    "high_bulk_qair_height": ("SURF_FRC_SETTINGS", {"bulk_qair_height": 200.0},
                              ["SURF_FRC_SETTINGS bulk_qair_height = 200.00 is not between 0.5 and 100 (m)"]),
    "negative_v_sponge": ("V_SPONGE_SETTINGS", {"v_sponge": -1.0},
                          ["V_SPONGE_SETTINGS v_sponge must not be negative"]),
    "v_sponge_misspelled": ("V_SPONGE_SETTINGS", {"use_boundary_spong": True},
                            ["could not read V_SPONGE_SETTINGS"]),
    "bad_sponge_profile": ("V_SPONGE_SETTINGS", {"sponge_profile": "cosin"},
                           ["V_SPONGE_SETTINGS sponge_profile = 'cosin' is not a choice",
                            "use 'linear' or 'cosine'"]),
    "bad_vmix_scheme": ("VERTICAL_MIXING_SETTINGS", {"vmix_scheme": "kpp"},
                        ["VERTICAL_MIXING_SETTINGS vmix_scheme = 'kpp' is not a choice",
                         "use 'lmd', 'background' or 'analytical'"]),
    "bad_cdr_forcing_type": ("CDR_FRC_SETTINGS", {"cdr_forcing_type": "gaussian"},
                             ["CDR_FRC_SETTINGS cdr_forcing_type = 'gaussian' is not a choice",
                              "use 'parameterized', 'depth_profiles' or '3d'"]),
    "retired_cdr_forcing_parameterized": ("CDR_FRC_SETTINGS", {"cdr_forcing_parameterized": True},
                                          ["cdr_forcing_parameterized is now named cdr_forcing_type in CDR_FRC_SETTINGS"]),
    "retired_cdr_forcing_depth_profiles": ("CDR_FRC_SETTINGS", {"cdr_forcing_depth_profiles": True},
                                           ["cdr_forcing_depth_profiles is now named cdr_forcing_type in CDR_FRC_SETTINGS"]),
    "retired_cdr_forcing_3d": ("CDR_FRC_SETTINGS", {"cdr_forcing_3d": True},
                               ["cdr_forcing_3d is now named cdr_forcing_type in CDR_FRC_SETTINGS"]),
    "retired_lmd_mixing": ("VERTICAL_MIXING_SETTINGS", {"lmd_mixing": False},
                           ["lmd_mixing is now named vmix_scheme in VERTICAL_MIXING_SETTINGS"]),
    "retired_ana_vmix": ("VERTICAL_MIXING_SETTINGS", {"ana_vmix": True},
                         ["ana_vmix is now named vmix_scheme in VERTICAL_MIXING_SETTINGS"]),
    "retired_parallel_io": ("PIO_SETTINGS", {"parallel_io": True},
                            ["parallel_io is gone: parallel I/O is decided by the build (make PIO=yes), "
                             "not the namelist"]),
    "retired_use_boundary_sponge": ("V_SPONGE_SETTINGS", {"use_boundary_sponge": False},
                                    ["use_boundary_sponge is gone: v_sponge = 0 (and v_sponge_trc = 0) means no sponge"]),
    "retired_output_period_bgc_his_dia": ("BGC_SETTINGS", {"output_period_bgc_his_dia": 100},
                                          ["output_period_bgc_his_dia is now named output_period_bgc_dia_his in BGC_SETTINGS"]),
    "retired_nrpf_bgc_his_dia": ("BGC_SETTINGS", {"nrpf_bgc_his_dia": 10},
                                 ["nrpf_bgc_his_dia is now named nrpf_bgc_dia_his in BGC_SETTINGS"]),
    "retired_output_period_bgc_avg_dia": ("BGC_SETTINGS", {"output_period_bgc_avg_dia": 100},
                                          ["output_period_bgc_avg_dia is now named output_period_bgc_dia_avg in BGC_SETTINGS"]),
    "retired_nrpf_bgc_avg_dia": ("BGC_SETTINGS", {"nrpf_bgc_avg_dia": 10},
                                 ["nrpf_bgc_avg_dia is now named nrpf_bgc_dia_avg in BGC_SETTINGS"]),
    "retired_output_period_uscl": ("UPSCALE_SETTINGS", {"output_period_uscl": 100},
                                   ["output_period_uscl is now named output_period_upscale in UPSCALE_SETTINGS"]),
    "retired_nrpf_uscl": ("UPSCALE_SETTINGS", {"nrpf_uscl": 10},
                          ["nrpf_uscl is now named nrpf_upscale in UPSCALE_SETTINGS"]),
    "lmd_convec_without_rimix": ("VERTICAL_MIXING_SETTINGS", {"lmd_convec": True, "lmd_rimix": False},
                                 ["VERTICAL_MIXING_SETTINGS lmd_convec = .true. needs vmix_scheme = 'lmd' and",
                                  "lmd_rimix = .true."]),
    "lmd_convec_without_lmd_mixing": ("VERTICAL_MIXING_SETTINGS", {"lmd_convec": True, "vmix_scheme": "background"},
                                      ["VERTICAL_MIXING_SETTINGS lmd_convec = .true. needs vmix_scheme = 'lmd'"]),
    "vertical_mixing_misspelled": ("VERTICAL_MIXING_SETTINGS", {"lmd_kp": False},
                                   ["could not read VERTICAL_MIXING_SETTINGS"]),
    "calc_pflx_without_timescale": ("CALC_PFLX_SETTINGS", {"calc_pflx": True, "pflx_timescale": 0},
                                    ["pflx_timescale must be > 0"]),
    "numerics_misspelled": ("NUMERICS_SETTINGS", {"adv_isoneutal": True},
                            ["could not read the NUMERICS_SETTINGS section"]),
    "bad_eos": ("EOS_SETTINGS", {"eos": "nonlinaer"},
                ["EOS_SETTINGS eos = 'nonlinaer' is not a choice",
                 "use 'nonlinear' or 'linear'"]),
    "grid_misspelled": ("GRID_SETTINGS", {"sphericl": True},
                        ["could not read GRID_SETTINGS"]),
    "reference_date_misspelled": ("TIME_STEPPING", {"referenc_date": [2000, 1, 1]},
                                  ["could not read TIME_STEPPING"]),
    # offline tracer mode (OFFLINE_SETTINGS); the other keys are set so that each case names one cause
    "offline_fs_implicit": ("IMPLICIT_FS", {"fs_mode": "implicit"},
                            ["OFFLINE_SETTINGS: offline = .true. does not work with fs_mode = 'implicit'"]),
    "offline_nhmg": ("NHMG_SETTINGS", {"nhmg": True},
                     ["OFFLINE_SETTINGS: offline = .true. does not work with nhmg = .true."]),
    "offline_extract": ("EXTRACT_DATA_SETTINGS", {"do_extract": True},
                        ["OFFLINE_SETTINGS: offline = .true. does not write nesting data"]),
    "offline_pipe": ("PIPE_FRC_SETTINGS", {"pipe_source": True},
                     ["OFFLINE_SETTINGS: offline = .true. does not work with pipe_source = .true."]),
    "offline_akt_output": ("BASIC_OUTPUT_SETTINGS", {"wrt_Akt": True},
                           ["OFFLINE_SETTINGS: offline = .true. keeps one Akt slot",
                            "set wrt_Akt = .false. and wrt_avg_Akt = .false."]),
    "offline_ana_vmix": ("VERTICAL_MIXING_SETTINGS", {"vmix_scheme": "analytical"},
                         ["OFFLINE_SETTINGS: offline = .true. does not work with vmix_scheme = 'analytical'"]),
    "offline_bulk_frc_without_bulk": ("OFFLINE_SETTINGS", {"offline_bulk_frc": True},
                                      ["OFFLINE_SETTINGS: offline = .true. with offline_bulk_frc = .true. needs "
                                       "surf_frc_type = 'bulk'", "set offline_bulk_frc = .false."]),
    "offline_sponge_tune": ("SPONGE_TUNE_SETTINGS", {"apply_sponge_tune": True},
                            ["OFFLINE_SETTINGS: offline = .true. does not work with apply_sponge_tune"]),
    "offline_diag_uv": ("DIAGNOSTICS_SETTINGS", {"diag_uv": True},
                        ["OFFLINE_SETTINGS: offline = .true. does not work with diag_uv = .true."]),
    "offline_diag_trc": ("DIAGNOSTICS_SETTINGS", {"diag_trc": True},
                         ["OFFLINE_SETTINGS: offline = .true. does not work with diag_trc = .true."]),
    "offline_isoneutral": ("NUMERICS_SETTINGS", {"adv_isoneutral": True},
                           ["OFFLINE_SETTINGS: offline = .true. does not work with adv_isoneutral = .true."]),
    "offline_cdr_volume": ("CDR_FRC_SETTINGS", {"cdr_volume": True},
                           ["OFFLINE_SETTINGS: offline = .true. does not work with cdr_volume = .true.",
                            "no source volume"]),
    "offline_no_tracer": ("PARAM_SETTINGS", {"nt_passive": 0},
                          ["OFFLINE_SETTINGS: offline = .true. has no tracer to step"]),
    "offline_bad_zeta_mode": ("OFFLINE_SETTINGS", {"offline_zeta_mode": "diagnos"},
                              ["OFFLINE_SETTINGS: offline = .true. needs offline_zeta_mode = 'diagnose', "
                               "'carry' or 'read', not 'diagnos'"]),
    "offline_flux_cor_without_carry": ("OFFLINE_SETTINGS", {"offline_flux_cor": True, "offline_bulk_frc": False},
                                       ["OFFLINE_SETTINGS: offline = .true. with offline_flux_cor = .true. "
                                        "needs offline_zeta_mode = 'carry'"]),
    "offline_flux_cor_with_bulk": ("OFFLINE_SETTINGS", {"offline_flux_cor": True, "offline_zeta_mode": "carry",
                                                        "offline_bulk_frc": True},
                                   ["OFFLINE_SETTINGS: offline = .true. with offline_flux_cor = .true. "
                                    "needs offline_bulk_frc = .false.: the correction is made for the P - E the "
                                    "driver uses, the saved one (offline_read_swflx = .true.) or none, never the "
                                    "bulk recomputation"]),
    "offline_read_swflx_with_bulk": ("OFFLINE_SETTINGS", {"offline_read_swflx": True, "offline_bulk_frc": True},
                                     ["OFFLINE_SETTINGS: offline = .true. with offline_read_swflx = .true. "
                                      "needs offline_bulk_frc = .false.: both would set rain and evaporation "
                                      "(P - E); set offline_bulk_frc = .false. or offline_read_swflx = .false."]),
    "offline_negative_relax_zeta": ("OFFLINE_SETTINGS", {"offline_relax_zeta": -1.0},
                                    ["OFFLINE_SETTINGS: offline = .true. needs offline_relax_zeta >= 0"]),
    # a rate in 1/day (or 1/h) instead of 1/s: dt*rate >= 1 overshoots every step
    "offline_relax_zeta_rate_too_large": ("OFFLINE_SETTINGS", {"offline_relax_zeta": 1.0},
                                          ["OFFLINE_SETTINGS: offline = .true. needs dt*offline_relax_zeta < 1 "
                                           "(the rate is in 1/s): offline_relax_zeta ="]),
    "offline_read_step_fields_without_carry": ("OFFLINE_SETTINGS", {"offline_read_step_fields": True},
                                               ["OFFLINE_SETTINGS: offline = .true. with offline_read_step_fields = "
                                                ".true. needs offline_zeta_mode = 'carry'"]),
    "offline_read_step_fields_with_flux_cor": ("OFFLINE_SETTINGS", {"offline_read_step_fields": True,
                                                                    "offline_zeta_mode": "carry",
                                                                    "offline_flux_cor": True},
                                               ["OFFLINE_SETTINGS: offline = .true. with offline_read_step_fields = "
                                                ".true. does not work with offline_flux_cor = .true."]),
    "offline_read_step_fields_with_read_swflx": ("OFFLINE_SETTINGS", {"offline_read_step_fields": True,
                                                                      "offline_zeta_mode": "carry",
                                                                      "offline_read_swflx": True},
                                                 ["OFFLINE_SETTINGS: offline = .true. with offline_read_step_fields = "
                                                  ".true. does not work with offline_read_swflx = .true.: the "
                                                  "per-step record supplies P - E"]),
    "offline_read_step_fields_with_relax_zeta": ("OFFLINE_SETTINGS", {"offline_read_step_fields": True,
                                                                      "offline_zeta_mode": "carry",
                                                                      "offline_relax_zeta": 1e-5},
                                                 ["OFFLINE_SETTINGS: offline = .true. with offline_read_step_fields = "
                                                  ".true. does not work with offline_relax_zeta > 0"]),
    "offline_with_wrt_offline_step": ("OFFLINE_STEP_OUTPUT_SETTINGS", {"wrt_offline_step": True},
                                      ["OFFLINE_SETTINGS: offline = .true. does not work with wrt_offline_step = "
                                       ".true. (OFFLINE_STEP_OUTPUT_SETTINGS): an offline run has no online fluxes "
                                       "to save"]),
    "step_output_nrpf_zero": ("OFFLINE_STEP_OUTPUT_SETTINGS", {"wrt_offline_step": True,
                                                                       "nrpf_offline_step": 0},
                                      ["OFFLINE_STEP_OUTPUT_SETTINGS: wrt_offline_step = .true. needs "
                                       "nrpf_offline_step >= 1"]),
}
# the switch in `keys` is on and its rate is left out
RATE_LEFT_OUT = {
    "restoring_sst_rate_missing", "restoring_dic_alk_rate_missing", "restoring_sss_rate_missing",
}
# a required key (no default) is left out
REQUIRED_KEY_LEFT_OUT = {
    "required_dt_missing": "dt", "required_ndtfast_missing": "ndtfast",
    "required_rdrg_missing": "rdrg", "required_theta_b_missing": "theta_b",
    "required_llm_missing": "LLm",
}
REPLACED_GROUPS = {
    "unknown_group", "retired_tides_group", "retired_lin_rho_eos_group",
    "retired_rho0_group", "retired_periodic_group", "retired_open_boundary_group",
    "retired_ubind_group", "retired_sss_correction_group", "retired_sst_correction_group",
    "retired_dic_alk_correction_group", "retired_reference_date_group", "retired_stdout_diag_group",
    "retired_lateral_visc_group", "retired_tracer_diff2_group", "retired_gamma2_group",
}


@pytest.mark.parametrize("case", STOPS)
def test_switch_stops(physics_conf, input_dir, tmp_path, case):
    """A switch this build cannot honour stops ROMS during the namelist read, naming it."""
    group, keys, messages = STOPS[case]
    nml = _namelist(input_dir)
    if case.startswith("offline_"):
        # offline on, with the settings it cannot serve off, so that the case names one cause
        nml.setdefault("BASIC_OUTPUT_SETTINGS", {}).update(wrt_Akt=False, wrt_avg_Akt=False)
        nml["OFFLINE_SETTINGS"] = {"offline": True, "offline_bulk_frc": False}
        nml["PARAM_SETTINGS"]["nt_passive"] = max(nml["PARAM_SETTINGS"].get("nt_passive", 0), 1)
        if case == "offline_sponge_tune":  # apply_sponge_tune stops on its own without calc_pflx
            nml.setdefault("CALC_PFLX_SETTINGS", {}).update(calc_pflx=True, pflx_timescale=3600)
    if case in RATE_LEFT_OUT:
        # a rate the switch needs is left out
        rate = {"restore_sst": "dSSTdt", "restore_sss": "dSSSdt", "restore_dic_alk": "dCdt"}[next(iter(keys))]
        del nml[group][rate]
        nml[group].update(keys)
    elif case in REQUIRED_KEY_LEFT_OUT:
        del nml[group][REQUIRED_KEY_LEFT_OUT[case]]
    elif case == "eos_rho0_missing":
        del nml[group]["rho0"]
    elif case == "eos_linear_tcoef_missing":
        del nml[group]["Tcoef"]
        nml[group].update(keys)
    elif case == "eos_linear_scoef_missing":
        del nml[group]["Scoef"]
        nml[group].update(keys)
    elif case in ("required_group_missing", "eos_group_missing"):
        del nml[group]
    elif case in REPLACED_GROUPS:
        nml[group] = keys
    else:
        nml.setdefault(group, {}).update(keys)
    assert_run_rejected(
        physics_conf, nml, tmp_path, messages, label=case, absent=[AFTER_NAMELISTS]
    )


@pytest.mark.parametrize("keys", [{"passive_horizontal": "mpdata"}, {"passive_posdef_limit": True}],
                         ids=["mpdata", "posdef_limit"])
def test_offline_stops_passive_limiter_and_mpdata(physics_conf, input_dir, tmp_path, keys):
    """Offline, the passive limiter and MPDATA stop at start-up (init_tracer_adv resolves the schemes).
    The run must get past the namelist read: check_offline_settings accepts an offline namelist
    that sets nothing it stops on."""
    nml = _namelist(input_dir)
    nml.setdefault("BASIC_OUTPUT_SETTINGS", {}).update(wrt_Akt=False, wrt_avg_Akt=False)
    nml["OFFLINE_SETTINGS"] = {"offline": True, "offline_bulk_frc": False}
    nml["PARAM_SETTINGS"]["nt_passive"] = max(nml["PARAM_SETTINGS"].get("nt_passive", 0), 1)
    nml.setdefault("TRACER_ADVECTION_SETTINGS", {}).update(keys)
    assert_run_rejected(
        physics_conf, nml, tmp_path,
        [AFTER_NAMELISTS,
         "OFFLINE_SETTINGS: offline = .true. does not work with passive_posdef_limit = .true. or",
         "passive_horizontal = 'mpdata'"],
        label=f"offline {keys}", absent=[RUN_END],
    )


def test_offline_read_ts_without_salinity(physics_conf, input_dir, tmp_path):
    """Offline, offline_read_ts = .true. with salinity = .false. stops during the namelist read
    (salt would go to a passive tracer slot)."""
    nml = _namelist(input_dir)
    nml.setdefault("BASIC_OUTPUT_SETTINGS", {}).update(wrt_Akt=False, wrt_avg_Akt=False)
    nml["OFFLINE_SETTINGS"] = {"offline": True, "offline_bulk_frc": False, "offline_read_ts": True}
    nml["PARAM_SETTINGS"]["nt_passive"] = max(nml["PARAM_SETTINGS"].get("nt_passive", 0), 1)
    nml["PARAM_SETTINGS"]["salinity"] = False
    assert_run_rejected(
        physics_conf, nml, tmp_path,
        ["OFFLINE_SETTINGS: offline = .true. with offline_read_ts = .true. reads salt, which needs "
         "salinity = .true. (PARAM_SETTINGS)"],
        label="offline_read_ts_without_salinity", absent=[AFTER_NAMELISTS],
    )


def test_retired_key_followed_by_tab_is_caught(physics_conf, input_dir, tmp_path):
    """The scan finds a retired key whose name is followed by a tab before the "=".
    f90nml writes "key = value", so the written namelist text is edited before the run."""
    nml = _namelist(input_dir)
    nml["SURF_FRC_SETTINGS"]["sflx_corr"] = True

    def tab_before_equals(text):
        assert "sflx_corr = " in text
        return text.replace("sflx_corr = ", "sflx_corr\t= ")

    assert_run_rejected(
        physics_conf, nml, tmp_path,
        ["sflx_corr is now named restore_sss in SURFACE_RESTORING_SETTINGS"],
        label="tab before =", absent=[AFTER_NAMELISTS], edit_text=tab_before_equals,
    )


def test_cdr_source_without_forcing_type(physics_conf, input_dir, tmp_path):
    """cdr_source = .true. with no cdr_forcing_type stops when the CDR forcing is initialized
    (after the namelists are read), naming the choices."""
    nml = _namelist(input_dir)
    nml["CDR_FRC_SETTINGS"] = {"cdr_source": True}
    assert_run_rejected(
        physics_conf, nml, tmp_path,
        ["CDR_FRC_SETTINGS cdr_source = .true. needs cdr_forcing_type: 'parameterized', 'depth_profiles' or '3d'"],
        label="cdr_source_without_type",
    )


def test_mpi_masking_without_pio_build(physics_conf, input_dir, tmp_path):
    """mpi_masking = .true. stops a run in a build without PIO
    while the namelists are read, naming the setting, before ROMS looks for the
    per-rank grid file."""
    nml = _namelist(input_dir)
    nml["PARAM_SETTINGS"]["mpi_masking"] = True
    assert_run_rejected(
        physics_conf, nml, tmp_path,
        ["PARAM_SETTINGS mpi_masking = .true. needs a build made with make PIO=yes"],
        label="mpi_masking", absent=[AFTER_NAMELISTS],
    )


def test_restore_sss_without_salinity(physics_conf, input_dir, tmp_path):
    """Salinity restoring with salinity = .false. stops during the namelist read."""
    nml = _namelist(input_dir)
    nml["PARAM_SETTINGS"]["salinity"] = False
    nml["SURFACE_RESTORING_SETTINGS"]["restore_sss"] = True
    assert_run_rejected(
        physics_conf, nml, tmp_path,
        ["SURFACE_RESTORING_SETTINGS restore_sss = .true. needs salinity = .true. (PARAM_SETTINGS)"],
        label="restore_sss_without_salinity", absent=[AFTER_NAMELISTS],
    )


def test_linear_eos_without_scoef_and_salinity(physics_conf, input_dir, tmp_path):
    """eos = 'linear' needs Scoef and S0 only with salinity: without salinity the run
    reads on (and is not stopped by the missing keys during the namelist read)."""
    nml = _namelist(input_dir)
    nml["PARAM_SETTINGS"]["salinity"] = False
    nml["EOS_SETTINGS"]["eos"] = "linear"
    del nml["EOS_SETTINGS"]["Scoef"], nml["EOS_SETTINGS"]["S0"]
    log = squeezed(physics_conf.run(nml, cwd=tmp_path, capture_output=True))
    assert squeezed("EOS_SETTINGS: eos = 'linear'") in log


def test_lmd_vsmooth_without_lmd_mixing(physics_conf, input_dir, tmp_path):
    """lmd_vsmooth, like lmd_rimix, is not used without vmix_scheme = 'lmd': the run goes
    on, prints the line naming the settings not used, and records lmd_vsmooth=.false., the
    setting in effect, in the "Settings:" line."""
    nml = _namelist(input_dir)
    nml["VERTICAL_MIXING_SETTINGS"].update(vmix_scheme="background", lmd_vsmooth=True)
    log = squeezed(physics_conf.run(nml, cwd=tmp_path, capture_output=True))
    assert squeezed("lmd_rimix and lmd_vsmooth are not used") in log
    assert squeezed("lmd_vsmooth=.false.") in log
    assert squeezed(RUN_END) in log


def test_cartesian_setting_with_spherical_grid(physics_conf, input_dir, tmp_path):
    """spherical = .false. with a spherical grid file stops when the grid is read,
    naming the setting (before, a build without the cpp key SPHERICAL stopped there)."""
    nml = _namelist(input_dir)
    nml["GRID_SETTINGS"]["spherical"] = False
    assert_run_rejected(
        physics_conf, nml, tmp_path,
        ["is spherical (spherical = 'T'), but GRID_SETTINGS spherical = .false.: set spherical = .true."],
        label="cartesian_setting_with_spherical_grid", absent=[RUN_END],
    )


def test_spherical_setting_with_cartesian_grid(physics_conf, input_dir, tmp_path):
    """spherical = .true., the default, with a Cartesian grid file (its variable spherical
    is 'F') stops when the grid is read, naming the setting: the run would otherwise read
    lon_rho and lat_rho and compute f from them. Here the per-rank grid files are copies
    of the suite's, marked Cartesian."""
    import numpy as np
    import xarray as xr
    grid = Path(_namelist(input_dir)["GRID_SETTINGS"]["grdname"])
    for rank_file in sorted(grid.parent.glob(grid.stem + ".*.nc")):
        with xr.open_dataset(rank_file, decode_cf=False) as ds:
            ds = ds.load()
        ds["spherical"] = xr.DataArray(np.array("F", dtype="S1"), attrs=ds["spherical"].attrs)
        ds.to_netcdf(tmp_path / rank_file.name)
    nml = _namelist(input_dir)
    nml["GRID_SETTINGS"]["grdname"] = str(tmp_path / grid.name)
    assert_run_rejected(
        physics_conf, nml, tmp_path,
        ["is Cartesian (spherical = 'F'), but GRID_SETTINGS spherical = .true. (the default):"
         " set spherical = .false."],
        label="spherical_setting_with_cartesian_grid", absent=[RUN_END],
    )


def test_cartesian_analytical_grid_with_spherical(physics_conf, input_dir, tmp_path):
    """An analytical grid whose ana_grid.h sets Cartesian coordinates (the default
    src/ana_grid.h: xr, yr and f), with spherical left at its default .true., stops when
    the grid is set up, naming the setting."""
    nml = _namelist(input_dir)
    nml["GRID_SETTINGS"].update({"grdname": "", "ana_grid": True})
    assert_run_rejected(
        physics_conf, nml, tmp_path,
        ["ana_grid.h did not set lon_rho/lat_rho (lonr, latr); set spherical = .false. in"
         " GRID_SETTINGS for a Cartesian analytical grid"],
        label="cartesian_analytical_grid_with_spherical", absent=[RUN_END],
    )


def test_upscale_without_spherical(physics_conf, input_dir, tmp_path):
    """Upscaling output (longitudes and latitudes of the boundaries) with
    spherical = .false. stops during the namelist read."""
    nml = _namelist(input_dir)
    nml["GRID_SETTINGS"]["spherical"] = False
    nml["UPSCALE_SETTINGS"]["do_upscale"] = True
    assert_run_rejected(
        physics_conf, nml, tmp_path,
        ["UPSCALE_SETTINGS do_upscale = .true. needs GRID_SETTINGS spherical = .true."],
        label="upscale_without_spherical", absent=[AFTER_NAMELISTS],
    )


def _drop_optional_groups(nml):
    for group in OPTIONAL_GROUPS:
        del nml[group]


def _unused_spn_period(nml):
    # no _spn file without apply_sponge_tune, so its period need not divide the restarts'
    nml["BASIC_OUTPUT_SETTINGS"].update(
        wrt_file_rst=True, output_period_rst=80, output_period_his=80, nrpf_his=1
    )
    nml["SPONGE_TUNE_SETTINGS"].update(wrt_sponge=True, output_period_sponge=86400, nrpf_sponge=7)


def _drop_reference_date(nml):
    del nml["TIME_STEPPING"]["reference_date"]


def _add_error_handling(nml):
    # the group's reader was removed; ROMS skips a group it does not read
    nml["ERROR_HANDLING_SETTINGS"] = {"gather_errors_on_main_rank": False}


def _drop_numerics(nml):
    # every scheme keeps its default
    del nml["NUMERICS_SETTINGS"]


def _drop_mixing_groups(nml):
    for group in ("HORIZONTAL_MIXING_SETTINGS", "V_SPONGE_SETTINGS"):
        del nml[group]


def _extra_tracer_values(nml):
    # two tracers in this build: the extra values are ignored
    nml["HORIZONTAL_MIXING_SETTINGS"]["tnu2"] = [1.0, 2.0, 3.0, 4.0]
    nml["VERTICAL_MIXING_SETTINGS"]["akt_bak"] = [1.0e-5, 1.0e-5, 1.0, 1.0]


def _required_groups_only(nml):
    # every group but the required ones is absent: no output, no forcing, no surface fluxes
    keep = ("PARAM_SETTINGS", "GRID_SETTINGS", "S_COORD", "TIME_STEPPING", "INITIAL_CONDITIONS",
            "SIMULATION_NAME_SETTINGS", "EOS_SETTINGS", "BOTTOM_DRAG_SETTINGS")
    for group in list(nml):
        if group.upper() not in keep:
            del nml[group]
    # with no forcing files there is no boundary data to read, so the box is closed
    nml["BOUNDARY_SETTINGS"] = dict(CLOSED_BOX)


def _ndtfast_with_implicit_fs(nml):
    # the implicit free surface does not use ndtfast
    del nml["TIME_STEPPING"]["ndtfast"]
    nml["IMPLICIT_FS"] = {"fs_mode": "implicit"}


def _defaulted_time_stepping_and_name(nml):
    # ninfo and output_root_name have defaults
    del nml["TIME_STEPPING"]["ninfo"]
    del nml["SIMULATION_NAME_SETTINGS"]["output_root_name"]


NO_STOPS = {
    "ndtfast_left_out_implicit_fs": _ndtfast_with_implicit_fs,
    "ninfo_and_output_root_name_left_out": _defaulted_time_stepping_and_name,
    "required_groups_only": _required_groups_only,
    "mixing_groups_missing": _drop_mixing_groups,
    "extra_tracer_values": _extra_tracer_values,
    "optional_groups_missing": _drop_optional_groups,
    "unused_spn_period": _unused_spn_period,
    "reference_date_missing": _drop_reference_date,
    "error_handling_leftover": _add_error_handling,
    "numerics_missing": _drop_numerics,
}


@pytest.mark.parametrize("case", NO_STOPS)
def test_no_stop(physics_conf, input_dir, tmp_path, case):
    """Missing optional groups and a group ROMS no longer reads still run to the end."""
    nml = _namelist(input_dir)
    NO_STOPS[case](nml)
    log = squeezed(physics_conf.run(nml, cwd=tmp_path, capture_output=True))  # raises on a non-zero exit
    assert squeezed(AFTER_NAMELISTS) in log
    assert squeezed(RUN_END) in log


def test_nt_bgc_without_use_marbl(physics_conf, input_dir, tmp_path):
    """nt_bgc > 0 with use_marbl = .false. stops when the tracers are set up.

    That is after the namelists are read, so this run prints the Git hash line
    first.
    """
    nml = _namelist(input_dir)
    nml["PARAM_SETTINGS"]["nt_bgc"] = 32
    assert_run_rejected(
        physics_conf, nml, tmp_path,
        ["in PARAM_SETTINGS, but use_marbl = .false. (MARBL_BIOGEOCHEMISTRY_SETTINGS)",
         "set nt_bgc = 0, or use_marbl = .true. in a build made with make MARBL=yes"],
        label="nt_bgc_without_use_marbl", absent=[RUN_END],
    )


def test_numerics_all_on(physics_conf, input_dir, tmp_path):
    """Every NUMERICS_SETTINGS scheme on runs to the end and is reported at start-up,
    with the momentum terms and the grid settings at their defaults;
    upstream_ts_land_curv is then ignored (no upstream tracer advection)."""
    nml = _namelist(input_dir)
    nml["NUMERICS_SETTINGS"] = {
        "adv_isoneutral": True, "upstream_ts_land_curv": True, "parabolic_splines": True,
    }
    log = squeezed(physics_conf.run(nml, cwd=tmp_path, capture_output=True))  # raises on a non-zero exit
    for line in [
        "NUMERICS_SETTINGS: adv_isoneutral = T, upstream_ts_land_curv = T, parabolic_splines = T",
        "EOS_SETTINGS: eos = 'nonlinear'",
        "NUMERICS_SETTINGS: uv_adv = T, uv_cor = T",
        "GRID_SETTINGS: spherical = T, curvgrid = T",
        "NUMERICS_SETTINGS: upstream_ts_land_curv ignored (adv_isoneutral uses no upstream tracer advection)",
        "Vertical tracer advection: parabolic splines (parabolic_splines)",
        "Horizontal tracer advection: C4, with isoneutral hyperdiffusion (adv_isoneutral)",
        RUN_END,
    ]:
        assert squeezed(line) in log


def _bulk_namelist(input_dir, height) -> dict:
    """Two steps of bulk forcing with Tair and qair at ``height``, forcing output at both steps."""
    nml = _namelist(input_dir)
    nml["FORCING_FILES"]["frcfiles"] = [
        str(input_dir / "example_input_boundary_forcing.nc"),
        str(input_dir / "example_input_surface_forcing.nc"),  # roms-tools ERA5: Tair, qair at 2 m
    ]
    nml["SURF_FRC_SETTINGS"].update(
        surf_frc_type="bulk", bulk_tair_height=height, bulk_qair_height=height
    )
    dt = nml["TIME_STEPPING"]["dt"]
    nml["FRC_OUTPUT_SETTINGS"].update(
        wrt_frc=True, wrt_frc_avg=False, output_period_frc=dt, nrpf_frc=2
    )
    return nml


def _first_frc_record(run_dir) -> xr.Dataset:
    """The joined forcing output of a run at its first record (the same initial state in every run)."""
    (stem,) = {p.name.rsplit(".", 2)[0] for p in run_dir.glob("roms_frc.*.0.nc")}
    with xr.open_dataset(join_output(run_dir, stem), decode_times=False) as ds:
        return ds.isel(time=0).load()


def test_bulk_heights_change_the_fluxes(physics_conf, input_dir, tmp_path):
    """Tair and qair taken at 2 m drive larger turbulent fluxes than the same values taken
    at 10 m: more evaporation wherever the ocean evaporates, and less net heat into the
    ocean. Rank 0 reports the heights."""
    out = {}
    for height in (10.0, 2.0):
        run_dir = tmp_path / f"h{height:g}"
        run_dir.mkdir()
        log = physics_conf.run(_bulk_namelist(input_dir, height), cwd=run_dir, capture_output=True)
        assert squeezed(f"bulk_tair_height, bulk_qair_height (m) = {height:.2f} {height:.2f}") in squeezed(log)
        out[height] = _first_frc_record(run_dir)
    ten, two = out[10.0], out[2.0]
    np.testing.assert_array_equal(ten["tair"].values, two["tair"].values)  # the same input
    wet = np.isfinite(ten["evap"].values) & (ten["evap"].values > 0)
    assert wet.sum() > 100
    assert (two["evap"].values[wet] > ten["evap"].values[wet]).all()
    assert np.nanmean(two["shflx"].values) < np.nanmean(ten["shflx"].values)
