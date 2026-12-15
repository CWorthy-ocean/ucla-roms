"""Realistic (i.e. netCDF-input-based) test configurations inherited from UCLA"""
from ._assertions import assert_output_matches_reference
from ._helpers import (
    ADDITIONAL_FILES,
    ROMSConfiguration,
    create_test_namelist_dict,
    get_summary_value,
)

def test_rivers_real(tmp_path, input_dir, reference_results):
    conf = ROMSConfiguration(location=tmp_path / "build")
    conf.compile()

    nml = create_test_namelist_dict(input_dir)
    nml["RIVER_FRC_SETTINGS"] = {
        "river_source": True,
        "river_analytical": False,
        "nriv": 1,
    }
    nml["FORCING_FILES"]["frcfiles"].append(
        str(input_dir / "example_input_river_forcing.nc")
    )
    conf.run(nml)

    pv = get_summary_value(conf.location, prefix="roms_his.20100101000000")
    assert_output_matches_reference(reference_results, "rivers_real", {"physics": pv})

def test_pipes_real(tmp_path, input_dir, reference_results):
    conf = ROMSConfiguration(location=tmp_path / "build")
    conf.compile()

    nml = create_test_namelist_dict(input_dir)
    nml["VERTICAL_MIXING_SETTINGS"]["lmd_convec"] = True
    nml["V_SPONGE_SETTINGS"].update(v_sponge=0., v_sponge_trc=0.)  # the references have no sponge
    nml["TIME_STEPPING"]["dt"] = 20
    nml["BASIC_OUTPUT_SETTINGS"]["output_period_his"] = 400
    nml["FORCING_FILES"]["frcfiles"].append(
        str(input_dir / "example_input_pipe_forcing.nc")
    )
    nml["PIPE_FRC_SETTINGS"] = {
        "pipe_source": True,
        "p_analytical": False,
        "npip": 1,
    }
    conf.run(nml)

    pv = get_summary_value(conf.location, prefix="roms_his.20100101000000")
    assert_output_matches_reference(reference_results, "pipes_real", {"physics": pv})

def test_flux_frc(tmp_path, input_dir, reference_results):
    conf = ROMSConfiguration(location=tmp_path / "build")
    conf.compile()

    nml = create_test_namelist_dict(input_dir)
    nml["VERTICAL_MIXING_SETTINGS"]["lmd_convec"] = True
    nml["V_SPONGE_SETTINGS"].update(v_sponge=0., v_sponge_trc=0.)  # the references have no sponge
    nml["BASIC_OUTPUT_SETTINGS"]["output_period_his"] = 400
    nml["NUMERICS_SETTINGS"] = {"adv_isoneutral": True}
    conf.run(nml)

    pv = get_summary_value(conf.location, prefix="roms_his.20100101000000")
    assert_output_matches_reference(reference_results, "flux_frc", {"physics": pv})


def test_flux_frc_no_vsmooth(tmp_path, input_dir, reference_results):
    """lmd_vsmooth (VERTICAL_MIXING_SETTINGS) switches the vertical 1-2-1 smoothing of the
    interior mixing. The flux_frc setup, with and without the KPP boundary layers (the two
    code paths of lmd_vmix_tile): leaving the key out runs as .true., the hashed default
    (test_flux_frc); .false. runs, changes the mixing coefficients and is recorded in the
    output's "settings" attribute. The .false. run with KPP has its own reference."""
    import xarray as xr

    conf = ROMSConfiguration(location=tmp_path / "build")
    conf.compile()

    def run(label, **vmix):
        nml = create_test_namelist_dict(input_dir)
        nml["VERTICAL_MIXING_SETTINGS"]["lmd_convec"] = True
        nml["V_SPONGE_SETTINGS"].update(v_sponge=0., v_sponge_trc=0.)
        nml["BASIC_OUTPUT_SETTINGS"]["output_period_his"] = 400
        nml["NUMERICS_SETTINGS"] = {"adv_isoneutral": True}
        del nml["VERTICAL_MIXING_SETTINGS"]["lmd_vsmooth"]   # the default
        nml["VERTICAL_MIXING_SETTINGS"].update(vmix)
        run_dir = tmp_path / label
        run_dir.mkdir()
        conf.run(nml, cwd=run_dir)
        return get_summary_value(run_dir, prefix="roms_his.20100101000000")

    def hashes(summary):
        return {name: entry["sha256"] for name, entry in summary.variables.items()}

    off = {}
    no_kpp = {"lmd_kpp": False, "lmd_bkpp": False}
    for label, kpp in (("kpp", {}), ("no_kpp", no_kpp)):
        default = hashes(run(f"{label}_default", **kpp))
        on = hashes(run(f"{label}_on", lmd_vsmooth=True, **kpp))
        assert on == default, label
        off[label] = run(f"{label}_off", lmd_vsmooth=False, **kpp)
        for name in ("Akv", "Akt", "AKs"):
            assert hashes(off[label])[name] != on[name], (label, name)
        attrs = xr.open_dataset(off[label].path).attrs
        pairs = dict(p.split("=", 1) for p in attrs["settings"].split())
        assert pairs["lmd_vsmooth"] == ".false.", label
    # last: a missing or mismatching reference ends the test here
    assert_output_matches_reference(reference_results, "flux_frc_no_vsmooth", {"physics": off["kpp"]})
