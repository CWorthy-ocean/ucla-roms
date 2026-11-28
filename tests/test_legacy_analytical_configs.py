"""Analytical (i.e. inputs generated from code) test configurations inherited from UCLA"""
from ._assertions import assert_output_matches_reference
from ._helpers import (
    ADDITIONAL_FILES,
    CLOSED_BOX,
    UNIVERSAL_CPP_KEYS,
    ROMSConfiguration,
    create_test_namelist_dict,
    get_summary_value,
)

def test_pipes_ana(tmp_path, input_dir, reference_results):
    cpp_keys = UNIVERSAL_CPP_KEYS
    build_dir = tmp_path / "build"
    conf = ROMSConfiguration(cpp_keys=cpp_keys, location=build_dir)

    (build_dir / "ana_grid.h").symlink_to(ADDITIONAL_FILES / "pipes_ana_grid.h")
    (build_dir / "ana_init.h").symlink_to(ADDITIONAL_FILES / "pipes_ana_init.h")
    (build_dir / "ana_pipe_frc.h").symlink_to(ADDITIONAL_FILES / "pipes_ana_pipe_frc.h")

    conf.compile()

    nml = create_test_namelist_dict(input_dir)
    nml["VERTICAL_MIXING_SETTINGS"]["lmd_convec"] = True
    nml["TIME_STEPPING"]["dt"] = 60
    nml["BASIC_OUTPUT_SETTINGS"]["output_period_his"] = 1200
    nml["OPEN_BOUNDARY_SETTINGS"].update(CLOSED_BOX)
    nml["GRID_SETTINGS"] = {"grdname": "", "ana_grid": True, "spherical": False, "curvgrid": False}
    nml["SURF_FRC_SETTINGS"]["surf_frc_type"] = "none"
    nml["INITIAL_CONDITIONS"] = {"inifile": "", "ana_initial": True}
    nml["FORCING_FILES"] = {"frcfiles": ""}
    nml["PARAM_SETTINGS"].update({"NP_XI": 2, "NP_ETA": 2, "LLm": 100, "MMm": 100, "nz": 10})
    nml["PIPE_FRC_SETTINGS"] = {
        "pipe_source": True,
        "p_analytical": True,
        "npip": 1,
    }
    conf.run(nml)

    pv = get_summary_value(conf.location, prefix="roms_his.20000101000000")
    assert_output_matches_reference(reference_results, "pipes_ana", {"physics": pv})

def test_rivers_ana(tmp_path, input_dir, reference_results):
    cpp_keys = UNIVERSAL_CPP_KEYS
    build_dir = tmp_path / "build"
    conf = ROMSConfiguration(cpp_keys=cpp_keys, location=build_dir)

    # Analytical headers must be present before compilation.
    (build_dir / "ana_grid.h").symlink_to(ADDITIONAL_FILES / "rivers_ana_grid.h")
    (build_dir / "ana_init.h").symlink_to(ADDITIONAL_FILES / "rivers_ana_init.h")
    (build_dir / "ana_frc_river.h").symlink_to(ADDITIONAL_FILES / "rivers_ana_frc_river.h")

    conf.compile()

    nml = create_test_namelist_dict(input_dir)
    nml["VERTICAL_MIXING_SETTINGS"]["lmd_convec"] = True
    nml["TIME_STEPPING"]["dt"] = 20
    nml["BASIC_OUTPUT_SETTINGS"]["output_period_his"] = 400
    nml["OPEN_BOUNDARY_SETTINGS"].update(CLOSED_BOX)
    nml["GRID_SETTINGS"] = {"grdname": "", "ana_grid": True, "spherical": False, "curvgrid": False}
    nml["SURF_FRC_SETTINGS"]["surf_frc_type"] = "none"
    nml["INITIAL_CONDITIONS"] = {"inifile": "", "ana_initial": True}
    nml["FORCING_FILES"] = {"frcfiles": ""}
    nml["PARAM_SETTINGS"].update({"NP_XI": 2, "NP_ETA": 2, "LLm": 100, "MMm": 100, "nz": 10})
    nml["RIVER_FRC_SETTINGS"] = {
        "river_source": True,
        "river_analytical": True,
        "nriv": 1,
    }
    conf.run(nml)

    pv = get_summary_value(conf.location, prefix="roms_his.20000101000000")
    assert_output_matches_reference(reference_results, "rivers_ana", {"physics": pv})

def test_filament(tmp_path, input_dir, reference_results):
    cpp_keys = UNIVERSAL_CPP_KEYS
    build_dir = tmp_path / "build"
    conf = ROMSConfiguration(cpp_keys=cpp_keys, location=build_dir)

    (build_dir / "ana_grid.h").symlink_to(ADDITIONAL_FILES / "filament_grid.h")
    (build_dir / "ana_init.h").symlink_to(ADDITIONAL_FILES / "filament_init.h")
    (build_dir / "ana_vmix.h").symlink_to(ADDITIONAL_FILES / "filament_vmix.h")

    conf.compile()

    nml = create_test_namelist_dict(input_dir)
    nml["TIME_STEPPING"].update({"dt": 5, "ndtfast": 60})
    nml["BASIC_OUTPUT_SETTINGS"]["output_period_his"] = 50
    nml["PERIODIC_SETTINGS"].update({"ew_periodic": True, "ns_periodic": True})
    nml["GRID_SETTINGS"] = {"grdname": "", "ana_grid": True, "spherical": False, "curvgrid": False}
    nml["SURF_FRC_SETTINGS"]["surf_frc_type"] = "none"
    nml["INITIAL_CONDITIONS"] = {"inifile": "", "ana_initial": True}
    nml["FORCING_FILES"] = {"frcfiles": ""}
    # temperature only
    nml["PARAM_SETTINGS"].update(
        {"NP_XI": 2, "NP_ETA": 2, "LLm": 64, "MMm": 64, "nz": 32, "salinity": False}
    )
    # no LMD mixing: Akv and Akt from ana_vmix.h
    nml["VERTICAL_MIXING_SETTINGS"] = {"akv_bak": 0., "akt_bak": 0., "ana_vmix": True, "lmd_mixing": False}
    nml["TRACER_DIFF2"] = {"tnu2": 0.}  # one tracer (no salinity), like akt_bak
    nml["NUMERICS_SETTINGS"]["eos"] = "linear"
    nml["LIN_RHO_EOS_SETTINGS"] = {"Tcoef": 0.2, "T0": 1.0}
    nml["RHO0_SETTINGS"]["rho0"] = 1000
    nml["S_COORD"]["theta_b"] = 2.0

    # both directions are periodic, so the template's open sides are ignored
    log = conf.run(nml, capture_output=True)
    assert "obc_west and obc_east ignored" in log and "obc_south and obc_north ignored" in log

    pv = get_summary_value(conf.location, prefix="roms_his.20000101000000")
    assert_output_matches_reference(reference_results, "filament", {"physics": pv})

