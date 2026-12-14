"""Analytical (i.e. inputs generated from code) test configurations inherited from UCLA"""
import numpy as np
import pytest
import xarray as xr

from ._assertions import assert_output_matches_reference
from ._helpers import (
    ADDITIONAL_FILES,
    CLOSED_BOX,
    ROMSConfiguration,
    create_test_namelist_dict,
    get_summary_value,
    join_output,
)

def test_pipes_ana(tmp_path, input_dir, reference_results):
    build_dir = tmp_path / "build"
    conf = ROMSConfiguration(location=build_dir)

    (build_dir / "ana_grid.h").symlink_to(ADDITIONAL_FILES / "pipes_ana_grid.h")
    (build_dir / "ana_init.h").symlink_to(ADDITIONAL_FILES / "pipes_ana_init.h")
    (build_dir / "ana_pipe_frc.h").symlink_to(ADDITIONAL_FILES / "pipes_ana_pipe_frc.h")

    conf.compile()

    nml = create_test_namelist_dict(input_dir)
    nml["VERTICAL_MIXING_SETTINGS"]["lmd_convec"] = True
    nml["TIME_STEPPING"]["dt"] = 60
    nml["BASIC_OUTPUT_SETTINGS"]["output_period_his"] = 1200
    nml["BOUNDARY_SETTINGS"].update(CLOSED_BOX)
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

@pytest.fixture(scope="module")
def rivers_ana_conf(tmp_path_factory) -> ROMSConfiguration:
    """The rivers_ana build, shared by the tests that run it."""
    build_dir = tmp_path_factory.mktemp("rivers_ana_build")
    conf = ROMSConfiguration(location=build_dir)

    # Analytical headers must be present before compilation.
    (build_dir / "ana_grid.h").symlink_to(ADDITIONAL_FILES / "rivers_ana_grid.h")
    (build_dir / "ana_init.h").symlink_to(ADDITIONAL_FILES / "rivers_ana_init.h")
    (build_dir / "ana_frc_river.h").symlink_to(ADDITIONAL_FILES / "rivers_ana_frc_river.h")

    conf.compile()
    return conf

def rivers_ana_namelist(input_dir) -> dict:
    """The rivers_ana namelist: a closed box with an analytical grid, initial state and river."""
    nml = create_test_namelist_dict(input_dir)
    nml["VERTICAL_MIXING_SETTINGS"]["lmd_convec"] = True
    nml["TIME_STEPPING"]["dt"] = 20
    nml["BASIC_OUTPUT_SETTINGS"]["output_period_his"] = 400
    nml["BOUNDARY_SETTINGS"].update(CLOSED_BOX)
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
    return nml

def test_rivers_ana(rivers_ana_conf, input_dir, reference_results):
    conf = rivers_ana_conf
    conf.run(rivers_ana_namelist(input_dir))

    pv = get_summary_value(conf.location, prefix="roms_his.20000101000000")
    assert_output_matches_reference(reference_results, "rivers_ana", {"physics": pv})

def test_rivers_ana_no_slip(rivers_ana_conf, input_dir, tmp_path):
    """The namelist gamma2 reaches the model. At a closed wall, ROMS sets the
    along-wall velocity just outside the wall to gamma2 times the one just inside
    (+1 free slip, -1 no slip; v2dbc_mod, v3dbc_mod). Run the closed rivers_ana box
    with both values and check that relation and the gamma2 output attribute at the
    west and east walls. init_scalars used to reset gamma2 to 1 after the namelist
    was read, so a no-slip run had free-slip walls and wrote gamma2 = 1."""
    for gamma2 in (1.0, -1.0):
        run_dir = tmp_path / f"gamma2_{gamma2:+.0f}"
        run_dir.mkdir()
        nml = rivers_ana_namelist(input_dir)
        nml["HORIZONTAL_MIXING_SETTINGS"]["gamma2"] = gamma2
        rivers_ana_conf.run(nml, cwd=run_dir)
        with xr.open_dataset(join_output(run_dir, "roms_his.20000101000000")) as ds:
            assert float(np.squeeze(ds.attrs["gamma2"])) == gamma2
            for name in ("v", "vbar"):
                values = ds[name].values[-1]  # (..., eta_v, xi_rho); last record
                scale = np.abs(values).max()
                # the check needs flow along the walls (about 1e-5 m/s here)
                assert np.abs(values[..., 1]).max() > 1e-6 * scale, f"{name}: no flow along the west wall"
                for outside, inside in ((0, 1), (-1, -2)):  # west wall, east wall
                    np.testing.assert_allclose(
                        values[..., outside], gamma2 * values[..., inside],
                        rtol=0, atol=1e-9 * scale, err_msg=f"{name}, gamma2 = {gamma2}",
                    )

def test_filament(tmp_path, input_dir, reference_results):
    build_dir = tmp_path / "build"
    conf = ROMSConfiguration(location=build_dir)

    (build_dir / "ana_grid.h").symlink_to(ADDITIONAL_FILES / "filament_grid.h")
    (build_dir / "ana_init.h").symlink_to(ADDITIONAL_FILES / "filament_init.h")
    (build_dir / "ana_vmix.h").symlink_to(ADDITIONAL_FILES / "filament_vmix.h")

    conf.compile()

    nml = create_test_namelist_dict(input_dir)
    nml["TIME_STEPPING"].update({"dt": 5, "ndtfast": 60})
    nml["BASIC_OUTPUT_SETTINGS"]["output_period_his"] = 50
    nml["BOUNDARY_SETTINGS"].update({"ew_periodic": True, "ns_periodic": True})
    nml["GRID_SETTINGS"] = {"grdname": "", "ana_grid": True, "spherical": False, "curvgrid": False}
    nml["SURF_FRC_SETTINGS"]["surf_frc_type"] = "none"
    nml["INITIAL_CONDITIONS"] = {"inifile": "", "ana_initial": True}
    nml["FORCING_FILES"] = {"frcfiles": ""}
    # temperature only
    nml["PARAM_SETTINGS"].update(
        {"NP_XI": 2, "NP_ETA": 2, "LLm": 64, "MMm": 64, "nz": 32, "salinity": False}
    )
    # no LMD mixing: Akv and Akt from ana_vmix.h
    nml["VERTICAL_MIXING_SETTINGS"] = {"akv_bak": 0., "akt_bak": 0., "vmix_scheme": "analytical"}
    nml["HORIZONTAL_MIXING_SETTINGS"]["tnu2"] = 0.  # one tracer (no salinity), like akt_bak
    # linear equation of state: no Scoef and S0 without salinity
    nml["EOS_SETTINGS"] = {"eos": "linear", "rho0": 1000, "Tcoef": 0.2, "T0": 1.0}
    nml["S_COORD"]["theta_b"] = 2.0

    # both directions are periodic, so the template's open sides are ignored
    log = conf.run(nml, capture_output=True)
    assert "obc_west and obc_east ignored" in log and "obc_south and obc_north ignored" in log

    pv = get_summary_value(conf.location, prefix="roms_his.20000101000000")
    assert_output_matches_reference(reference_results, "filament", {"physics": pv})

