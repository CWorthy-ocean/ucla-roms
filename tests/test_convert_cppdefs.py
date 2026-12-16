"""Tools-Roms/convert_cppdefs.py: an old case's cppdefs.opt into namelist settings, and the
check of a case directory that the case Makefiles run before every build.

The unit tests need no build. The two end-to-end tests compile an analytical case as the
suite does, convert the case's cppdefs.opt of release 0.16.0 together with a namelist that
leaves the converted settings at the template's values, and run the converted namelist: its
output must match the reference of the test that sets those settings by hand.
"""
import importlib.util
import subprocess
import sys

import f90nml
import pytest

from ._assertions import assert_output_matches_reference
from ._helpers import (
    ADDITIONAL_FILES,
    ROMS_ROOT,
    ROMSConfiguration,
    create_test_namelist_dict,
    get_summary_value,
)

CONVERTER = ROMS_ROOT / "Tools-Roms" / "convert_cppdefs.py"
OLD_CPPDEFS = ADDITIONAL_FILES / "old_cppdefs"

_spec = importlib.util.spec_from_file_location("convert_cppdefs", CONVERTER)
cc = importlib.util.module_from_spec(_spec)
sys.modules["convert_cppdefs"] = cc
_spec.loader.exec_module(cc)

# The cpp keys of the suite's cases at release 0.16.0 (tests/_helpers.py and
# tests/test_legacy_analytical_configs.py there)
UNIVERSAL = ["SOLVE3D", "UV_ADV", "UV_COR", "UV_VIS2", "TS_DIF2", "MASKING"]
OCEAN_PHYSICS = ["SALINITY", "NONLIN_EOS", "SPLIT_EOS",
                 "LMD_MIXING", "LMD_KPP", "LMD_BKPP", "LMD_RIMIX", "LMD_NONLOCAL"]
ANALYTICAL = ["ANA_GRID", "ANA_INITIAL", "ANA_SMFLUX", "ANA_SRFLUX", "ANA_STFLUX", "ANA_SSFLUX"]
RIVERS_KEYS = UNIVERSAL + OCEAN_PHYSICS + ANALYTICAL + ["LMD_CONVEC", "ANA_RIVER_USWC"]
FILAMENT_KEYS = UNIVERSAL + ANALYTICAL + ["ANA_VMIX", "NS_PERIODIC", "EW_PERIODIC", "FILAMENT_IDEAL"]


def _write_cppdefs(path, keys):
    path.write_text("".join(f"#define {k}\n" for k in keys) + '#include "set_global_definitions.h"\n')
    return path


def _defined(text, tmp_path):
    p = tmp_path / "cppdefs.opt"
    p.write_text(text)
    warnings = []
    return cc.read_cppdefs(p, warnings.append), warnings


def _assert_consistent(result, nml, skip=()):
    """Every converted setting that the namelist already has, it has with that value
    (except the (group, name) pairs in ``skip``)."""
    for group, values in result.settings.items():
        for name, value in values.items():
            if (group, name) in skip:
                continue
            if group in nml and name in nml[group]:
                assert nml[group][name] == value, (group, name, nml[group][name], value)


# The groups and keys that release 0.17 moved (a 0.16.0 conversion has none of them)
RETIRED_GROUPS = {"periodic_settings", "open_boundary_settings", "ubind_settings", "sss_correction",
                  "sst_correction", "dic_alk_correction", "rho0_settings", "lin_rho_eos_settings",
                  "tides_settings", "reference_date_settings", "stdout_diag_settings",
                  "lateral_visc_settings", "tracer_diff2", "gamma2_settings"}


def _convert_file(tmp_path, cpp_name, nml_name):
    """The 0.16.0 case files converted by the command line: the new namelist."""
    src = tmp_path / "namelist.nml"
    src.write_text((OLD_CPPDEFS / nml_name).read_text())
    p = _cli(OLD_CPPDEFS / cpp_name, src, cwd=tmp_path)
    assert p.returncode == 0, p.stdout + p.stderr
    return f90nml.read(tmp_path / "namelist_converted.nml"), p


# --- reading cppdefs.opt --------------------------------------------------------------


def test_read_cppdefs_conditionals(tmp_path):
    """#define and #undef in order, #ifdef/#ifndef/#if/#elif/#else, C and ! comments, and
    nothing after the include of set_global_definitions.h."""
    defined, warnings = _defined(
        "/* a comment\n#define IN_COMMENT\n*/\n"
        "! #define BANG_COMMENT\n"
        "#define REGIONAL\n#define A\n#undef A\n"
        "#if defined REGIONAL && !defined(OTHER)\n# define B\n#elif defined OTHER\n# define C\n#else\n# define D\n#endif\n"
        "#ifndef B\n# define E\n#else\n# define F 3\n#endif\n"
        "#if F > 2\n# define G\n#endif\n"
        '#include "set_global_definitions.h"\n#define AFTER\n',
        tmp_path,
    )
    assert set(defined) == {"REGIONAL", "B", "F", "G"}
    assert defined["F"] == "3"
    assert warnings == []


def test_read_cppdefs_continuation(tmp_path):
    """A directive continued with a backslash on the next line is read as one line."""
    defined, warnings = _defined("#define A\n#if defined A && \\\n    !defined B\n# define C\n#endif\n", tmp_path)
    assert set(defined) == {"A", "C"} and not warnings


def test_read_cppdefs_include(tmp_path):
    """An include next to the file is read in place."""
    (tmp_path / "cppdefs_UP.h").write_text("#define FROM_INCLUDE\n#undef SPONGE\n")
    defined, _ = _defined('#define SPONGE\n#include "cppdefs_UP.h"\n#define LAST\n', tmp_path)
    assert set(defined) == {"FROM_INCLUDE", "LAST"}


# --- conversion -----------------------------------------------------------------------


def test_template_0_16_0():
    """The 0.16.0 template cppdefs.opt with the 0.16.0 template namelist gives the settings
    of today's template namelist."""
    warnings = []
    defined = cc.read_cppdefs(OLD_CPPDEFS / "template_0.16.0.opt", warnings.append)
    r = cc.convert(defined, f90nml.read(OLD_CPPDEFS / "namelist_0.16.0.nml"))
    nml = f90nml.read(ROMS_ROOT / "src/namelist.nml")
    assert not r.errors and not warnings
    assert r.build_options == ["MARBL=yes"]
    s = r.settings
    assert s["numerics_settings"] == {
        "adv_isoneutral": False, "upstream_ts_land_curv": False, "parabolic_splines": False,
        "uv_adv": True, "uv_cor": True}
    assert s["eos_settings"] == {"eos": "nonlinear"}
    assert s["grid_settings"] == {"ana_grid": False, "curvgrid": True, "spherical": True}
    vm = s["vertical_mixing_settings"]
    assert vm["vmix_scheme"] == "lmd" and "lmd_mixing" not in vm and "ana_vmix" not in vm
    assert all(vm[k] for k in ("lmd_kpp", "lmd_bkpp", "lmd_nonlocal", "lmd_rimix"))
    assert vm["lmd_convec"] is False
    assert s["surf_frc_settings"]["surf_frc_type"] == "bulk"
    assert s["boundary_settings"]["obc_m2"] == "flather"
    assert not (RETIRED_GROUPS & set(s))
    assert s["marbl_biogeochemistry_settings"]["use_marbl"] is True
    assert s["marbl_biogeochemistry_settings"]["use_xco2air_forcing"] is True
    assert "use_xco2air_forcing" not in s.get("bgc_settings", {})
    # SPONGE is defined by the template: the sponge settings are the namelist's own
    assert "v_sponge" not in s.get("v_sponge_settings", {})


def test_template_0_16_0_namelist(tmp_path):
    """The command line on the 0.16.0 template: the new namelist has the 0.17 groups and none
    of the retired ones, and the values that the keys decided."""
    new, p = _convert_file(tmp_path, "template_0.16.0.opt", "namelist_0.16.0.nml")
    assert not (RETIRED_GROUPS & set(new))
    assert new["eos_settings"]["eos"] == "nonlinear"
    assert new["vertical_mixing_settings"]["vmix_scheme"] == "lmd"
    assert "lmd_mixing" not in new["vertical_mixing_settings"]
    b = new["boundary_settings"]
    assert b["obc_m2"] == "flather" and "ew_periodic" in b and "obc_west" in b
    assert "numerics_settings" in new and "eos" not in new["numerics_settings"]
    assert new["marbl_biogeochemistry_settings"]["use_xco2air_forcing"] is True
    assert "use_xco2air_forcing" not in new["bgc_settings"]
    assert not any(k.startswith("ERROR") for k in p.stderr.splitlines())
    _assert_time_stepping_and_horizontal_mixing(new, f90nml.read(OLD_CPPDEFS / "namelist_0.16.0.nml"))


def _assert_time_stepping_and_horizontal_mixing(new, old):
    """The five groups of release 0.17 that were folded are gone from the converted namelist `new`
    of the old namelist `old`; their keys are in TIME_STEPPING and HORIZONTAL_MIXING_SETTINGS
    with the old values (the build decided visc2 and tnu2, so those two are only checked to be
    there)."""
    folded = {"reference_date_settings", "stdout_diag_settings", "lateral_visc_settings",
              "tracer_diff2", "gamma2_settings"}
    assert not (folded & set(new))
    assert new["time_stepping"]["reference_date"] == old["reference_date_settings"]["reference_date"]
    assert new["time_stepping"]["code_check_mode"] == old["stdout_diag_settings"]["code_check_mode"]
    assert new["time_stepping"]["ntimes"] == old["time_stepping"]["ntimes"]   # the group's own keys stay
    hm = new["horizontal_mixing_settings"]
    assert hm["gamma2"] == old["gamma2_settings"]["gamma2"]
    assert "visc2" in hm and "tnu2" in hm


def test_template_consistent_with_template_namelist():
    """The converted settings of the 0.16.0 template are those of src/namelist.nml (only
    passes once the template has the 0.17 layout)."""
    defined = cc.read_cppdefs(OLD_CPPDEFS / "template_0.16.0.opt", print)
    r = cc.convert(defined, f90nml.read(OLD_CPPDEFS / "namelist_0.16.0.nml"))
    # The template shows the code defaults, so use_marbl is .false. there; the 0.16.0 template
    # (MARBL defined) converts to .true.
    _assert_consistent(
        r, f90nml.read(ROMS_ROOT / "src/namelist.nml"),
        skip={("marbl_biogeochemistry_settings", "use_marbl")},
    )


def test_iceland_0_16_0():
    """The 0.16.0 cppdefs.opt and namelist of the Iceland example with upscaling give the
    settings its namelist now has (CDR forcing on, upscaling off, MARBL with diagnostics)."""
    warnings = []
    defined = cc.read_cppdefs(OLD_CPPDEFS / "Iceland_parent_with_upscaling_0.16.0.opt", warnings.append)
    r = cc.convert(defined, f90nml.read(OLD_CPPDEFS / "Iceland_parent_with_upscaling_namelist_0.16.0.nml"))
    assert not r.errors and not warnings
    assert r.settings["cdr_frc_settings"]["cdr_source"] is True
    assert r.settings["upscale_settings"]["do_upscale"] is False
    assert r.settings["sponge_tune_settings"]["apply_sponge_tune"] is False
    assert not (RETIRED_GROUPS & set(r.settings))
    if "v_sponge_settings" in r.settings:
        assert "use_boundary_sponge" not in r.settings["v_sponge_settings"]
    # (the Example's namelist is checked in test_iceland_consistent_with_example)


def test_iceland_0_16_0_namelist(tmp_path):
    """The command line on the Iceland example of 0.16.0: the folded groups are in TIME_STEPPING
    and HORIZONTAL_MIXING_SETTINGS."""
    new, _ = _convert_file(tmp_path, "Iceland_parent_with_upscaling_0.16.0.opt",
                           "Iceland_parent_with_upscaling_namelist_0.16.0.nml")
    assert "stdout_diag_settings" in f90nml.read(
        OLD_CPPDEFS / "Iceland_parent_with_upscaling_namelist_0.16.0.nml")
    folded = {"reference_date_settings", "stdout_diag_settings", "lateral_visc_settings",
              "tracer_diff2", "gamma2_settings"}
    assert not (folded & set(new))
    assert "code_check_mode" in new["time_stepping"]
    assert {"visc2", "tnu2", "gamma2"} <= set(new["horizontal_mixing_settings"])


def test_iceland_consistent_with_example():
    """The converted settings are those of the Iceland example's namelist (only passes once
    the Examples have the 0.17 layout)."""
    defined = cc.read_cppdefs(OLD_CPPDEFS / "Iceland_parent_with_upscaling_0.16.0.opt", print)
    r = cc.convert(defined, f90nml.read(OLD_CPPDEFS / "Iceland_parent_with_upscaling_namelist_0.16.0.nml"))
    _assert_consistent(r, f90nml.read(ROMS_ROOT / "Examples/Iceland/Iceland_parent_with_upscaling/namelist.nml"))


def test_newer_case_stops():
    """A case newer than 0.16.0 stops the conversion: a namelist that already has settings
    that replaced keys (today's template), or a cppdefs.opt without any of the keys every
    0.16.0 case had (one of a later main, where a missing key no longer meant off)."""
    defined = cc.read_cppdefs(OLD_CPPDEFS / "template_0.16.0.opt", print)
    r = cc.convert(defined, f90nml.read(ROMS_ROOT / "src/namelist.nml"))
    assert any(e.startswith("the namelist already has settings that replaced cpp keys") for e in r.errors)
    # the same with an intermediate namelist: eos, which moved after #513, counts as well
    nml = f90nml.read(OLD_CPPDEFS / "namelist_0.16.0.nml")
    nml["numerics_settings"] = {"eos": "linear"}
    r = cc.convert(defined, nml)
    assert any("eos" in e for e in r.errors)
    r = cc.convert({"SOLVE3D": "", "TIDES": ""}, f90nml.read(OLD_CPPDEFS / "namelist_0.16.0.nml"))
    assert any(e.startswith("the cppdefs.opt defines none of") for e in r.errors)


def test_analytical_filament():
    """A filament case: linear equation of state, no LMD mixing, periodic, analytical
    grid, state and mixing, zero surface fluxes, no salinity; FILAMENT_IDEAL is an error."""
    nml = f90nml.read(OLD_CPPDEFS / "namelist_0.16.0.nml")
    r = cc.convert({k: "" for k in FILAMENT_KEYS}, nml)
    s = r.settings
    assert s["eos_settings"]["eos"] == "linear"
    assert s["vertical_mixing_settings"]["vmix_scheme"] == "analytical"
    assert s["grid_settings"] == {"ana_grid": True, "curvgrid": False, "spherical": False}
    assert s["initial_conditions"]["ana_initial"] is True
    b = s["boundary_settings"]
    assert b["ew_periodic"] is True and b["ns_periodic"] is True
    assert not any(b[k] for k in ("obc_west", "obc_east", "obc_south", "obc_north"))
    assert s["surf_frc_settings"]["surf_frc_type"] == "none"
    assert s["param_settings"]["salinity"] is False
    assert s["marbl_biogeochemistry_settings"]["use_marbl"] is False
    assert "use_xco2air_forcing" not in s["marbl_biogeochemistry_settings"]   # MARBL cases only
    assert not (RETIRED_GROUPS & set(s))
    assert [e for e in r.errors if e.startswith("FILAMENT_IDEAL")]


def test_marbl_without_diagnostics_and_forcing():
    """MARBL without MARBL_DIAGS and the BGC forcing keys: the diagnostics and the forcing
    switches are off."""
    nml = {"bgc_settings": {"wrt_bgc_dia_his": True}}
    r = cc.convert({k: "" for k in ["MARBL", "NONLIN_EOS"]}, nml)
    assert not r.errors
    b = r.settings["bgc_settings"]
    assert b["wrt_bgc_dia_his"] is False and b["wrt_bgc_dia_avg"] is False
    m = r.settings["marbl_biogeochemistry_settings"]
    assert not (m["use_xco2air_forcing"] or m["use_nox_forcing"] or m["use_nhy_forcing"])


def test_gated_switches():
    """A key that gated a namelist switch keeps the namelist's value when defined, and sets it
    .false. when not; SPONGE_TUNE's old switch ub_tune is renamed; TS_DIF2 and UV_VIS2
    without the key set the coefficients to zero."""
    nml = {"diagnostics_settings": {"diag_uv": True, "diag_trc": False},
           "sponge_tune_settings": {"ub_tune": True},
           "tracer_diff2": {"tnu2": [10.0, 10.0]}}
    r = cc.convert({"DIAGNOSTICS": "", "SPONGE_TUNE": ""}, nml)
    assert r.settings["diagnostics_settings"] == {"diag_uv": True, "diag_trc": False}
    assert r.settings["sponge_tune_settings"] == {"apply_sponge_tune": True}
    assert r.rename == {"sponge_tune_settings": {"ub_tune": "apply_sponge_tune"}}
    assert r.settings["horizontal_mixing_settings"]["tnu2"] == [0.0, 0.0]
    assert r.settings["horizontal_mixing_settings"]["visc2"] == 0.0
    r = cc.convert({}, nml)
    assert r.settings["diagnostics_settings"] == {"diag_uv": False, "diag_trc": False}


# The surface forcing of a 0.16.0 build (set_forces.F90 there): (keys, surf_frc_type or None
# for "no setting reproduces it")
SURFACE_FORCING = [
    (["BULK_FRC"], "bulk"),
    (["BULK_FRC", "ANA_SRFLUX", "LMD_KPP"], "bulk"),   # set_bulk_frc overwrote srflx
    (["BULK_FRC", "ANA_SMFLUX", "ANA_STFLUX", "ANA_SSFLUX", "ANA_SRFLUX"], "bulk"),
    ([], "flux"),
    (["ANA_SSFLUX"], "flux"),                 # set_flux_frc left the salt flux at zero anyway
    (["ANA_SRFLUX"], "flux"),                 # used only with LMD_KPP
    (["ANA_SMFLUX"], "none"),                 # set_flux_frc was skipped: every flux zero
    (["ANA_SMFLUX", "ANA_STFLUX", "ANA_SSFLUX", "ANA_SRFLUX"], "none"),
    (["ANA_STFLUX"], None),                   # file fluxes with the heat flux zeroed
    (["ANA_SRFLUX", "LMD_KPP"], None),        # file fluxes with the shortwave zeroed
]


@pytest.mark.parametrize("keys, frc", SURFACE_FORCING)
def test_surface_forcing(keys, frc):
    """BULK_FRC decides over the ANA_*FLUX keys; without it ANA_SMFLUX means 'none', and a
    flux build with some file fluxes zeroed is refused."""
    r = cc.convert({k: "" for k in ["MASKING", "NONLIN_EOS"] + keys}, {})
    if frc is None:
        assert any("No surf_frc_type does that" in e for e in r.errors), r.errors
    else:
        assert not r.errors and not r.warnings, (r.errors, r.warnings)
        assert r.settings["surf_frc_settings"]["surf_frc_type"] == frc


@pytest.mark.parametrize("keys, expected", [
    (["UV_VIS2", "TS_DIF2"], {}),
    (["UV_VIS2"], {"v_sponge_trc": 0.0}),
    (["TS_DIF2"], {"v_sponge": 0.0, "v_sponge_trc": 2.0}),
    ([], {"v_sponge": 0.0, "v_sponge_trc": 0.0}),
])
def test_sponge_without_viscosity_or_diffusion(keys, expected):
    """0.16.0 added the sponge to the viscosity only with UV_VIS2 and to the diffusivity
    only with TS_DIF2: the conversion keeps it off the other one."""
    nml = {"v_sponge_settings": {"v_sponge": 2.0, "v_sponge_trc": -1.0}}
    r = cc.convert({k: "" for k in ["MASKING", "SPONGE"] + keys}, nml)
    assert not r.errors
    got = dict(r.settings["v_sponge_settings"])
    assert got.pop("sponge_profile") == "linear"
    assert "use_boundary_sponge" not in got
    assert got == expected
    # an explicit tracer sponge is kept as it was
    nml["v_sponge_settings"]["v_sponge_trc"] = 0.5
    r = cc.convert({k: "" for k in ["MASKING", "SPONGE", "TS_DIF2"]}, nml)
    assert r.settings["v_sponge_settings"]["v_sponge_trc"] == 0.5


def test_lmd_convec_without_mixing_or_rimix():
    """LMD_CONVEC had no effect without LMD_MIXING, and an undefined one without LMD_RIMIX:
    lmd_convec = .false., which ROMS accepts (it stops on lmd_convec without both)."""
    r = cc.convert({k: "" for k in ["MASKING", "NONLIN_EOS", "LMD_CONVEC"]}, {})
    assert r.settings["vertical_mixing_settings"]["lmd_convec"] is False and not r.warnings
    r = cc.convert({k: "" for k in ["MASKING", "NONLIN_EOS", "LMD_MIXING", "LMD_CONVEC"]}, {})
    assert r.settings["vertical_mixing_settings"]["lmd_convec"] is False
    assert any(w.startswith("LMD_CONVEC was defined with LMD_MIXING but without LMD_RIMIX") for w in r.warnings)
    r = cc.convert({k: "" for k in ["MASKING", "NONLIN_EOS", "LMD_MIXING", "LMD_RIMIX", "LMD_CONVEC"]}, {})
    assert r.settings["vertical_mixing_settings"]["lmd_convec"] is True and not r.warnings


def test_obc_rad_normal_and_npo():
    """OBC_RAD_NORMAL decided over OBC_RAD_NPO in the old code."""
    r = cc.convert({k: "" for k in ["MASKING", "OBC_WEST", "OBC_RAD_NORMAL", "OBC_RAD_NPO"]}, {})
    assert not r.errors
    assert r.settings["boundary_settings"]["obc_rad"] == "normal"


def test_sponge_off_and_cpp_names():
    """SPONGE undefined switches the sponge off with v_sponge = v_sponge_trc = 0; the surface
    restoring and boundary keys are written under their 0.17 names; NONLIN_EOS undefined is
    eos = 'linear' in EOS_SETTINGS, read from its old group when the namelist has Tcoef."""
    r = cc.convert({k: "" for k in ["MASKING", "SFLX_CORR", "CFLX_CORR", "EW_PERIODIC", "OBC_WEST"]}, {})
    assert r.settings["v_sponge_settings"] == {"v_sponge": 0.0, "v_sponge_trc": 0.0, "sponge_profile": "linear"}
    assert r.settings["surface_restoring_settings"] == {
        "restore_sss": True, "restore_sst": False, "restore_dic_alk": True}
    assert r.settings["boundary_settings"]["ew_periodic"] is True
    assert r.settings["boundary_settings"]["obc_west"] is True
    assert r.settings["eos_settings"] == {"eos": "linear"}
    assert any("Tcoef" in w for w in r.warnings)
    old = {"lin_rho_eos_settings": {"tcoef": 0.2}}
    assert not cc.convert({"MASKING": ""}, old).warnings
    assert not cc.convert({"MASKING": ""}, {"eos_settings": {"tcoef": 0.2}}).warnings


def test_vmix_scheme_from_keys():
    """LMD_MIXING and ANA_VMIX give vmix_scheme as the value map says."""
    def scheme(*keys):
        r = cc.convert({k: "" for k in ["MASKING", "NONLIN_EOS", *keys]}, {})
        return r.settings["vertical_mixing_settings"]["vmix_scheme"], r.errors
    assert scheme("LMD_MIXING") == ("lmd", [])
    assert scheme("ANA_VMIX") == ("analytical", [])
    assert scheme() == ("background", [])


def test_conflicts_and_unknown_keys():
    r = cc.convert({k: "" for k in ["OBC_M2FLATHER", "OBC_M2SPECIFIED", "ANA_VMIX", "LMD_MIXING",
                                    "TS_DIF4", "NEUMANN_UV", "MY_OWN_SWITCH"]}, {})
    assert any("OBC_M2FLATHER and OBC_M2SPECIFIED" in e for e in r.errors)
    assert any("ANA_VMIX and LMD_MIXING" in e for e in r.errors)
    assert "vmix_scheme" not in r.settings.get("vertical_mixing_settings", {})
    assert any(e.startswith("TS_DIF4 was retired") for e in r.errors)
    assert any(e.startswith("NEUMANN_UV was retired") for e in r.errors)
    assert any("MY_OWN_SWITCH is not a ROMS key" in w for w in r.warnings)


# --- --since: a case set up on a ROMS between 0.16.0 and #521 -------------------------


def test_table_covers_every_key():
    """Every former key belongs to one pull request of the table (or came before 0.16.0, or
    never stopped a build); the table is in merge order, one commit per pull request."""
    table = cc.PRS[cc.BRANCH]
    in_table = [k for _, _, ks in table for k in ks]
    assert len(in_table) == len(set(in_table))
    assert cc.FORMER_KEYS <= set(in_table) | set(cc.BEFORE_0_16_0) | cc.HARMLESS
    assert set(in_table) <= cc.FORMER_KEYS | {"MARBL", "PARALLEL_IO"}   # build options now
    numbers = [n for n, _, _ in table]
    assert numbers == sorted(numbers) and table[-1][0] == 521
    assert len({c for _, c, _ in table}) == len(table)


def test_resolve_since():
    """0.16.0, a pull request number with or without #, and a commit of the table (full or
    short) are placed; a bad value, an unknown pull request, and a commit that cannot be
    placed (no checkout to ask) are refused with a message."""
    pos = {n: i for i, (n, _, _) in enumerate(cc.PRS[cc.BRANCH])}
    assert cc.resolve_since("0.16.0")[0].pos == -1
    assert cc.resolve_since("#513")[0].pos == pos[513]
    assert cc.resolve_since("515")[0].pos == pos[515]
    assert cc.resolve_since("4227b0722a310accc767242f9c1775beed2c4949")[0].pos == pos[513]
    assert cc.resolve_since("e20ebfa9")[0].pos == pos[515]
    for bad in ("xyz", "#999", "deadbeefcafe"):
        since, problem = cc.resolve_since(bad)
        assert since is None and problem.startswith(f"--since {bad}")


def test_resolve_since_by_ancestry():
    """A commit not in the table is placed after the last pull request it contains, by git
    ancestry in a ucla-roms checkout (skipped in a checkout without the history)."""
    p = subprocess.run(["git", "-C", str(ROMS_ROOT), "rev-parse", "--verify", "--quiet",
                        "e20ebfa97e4478ec37d6be3e997ba244bda87911^{commit}"], capture_output=True, text=True)
    if p.returncode != 0:
        pytest.skip("no ucla-roms history in this checkout")
    # the commit before #517 (#515's merge commit) and its parent (#513's)
    parent = subprocess.run(["git", "-C", str(ROMS_ROOT), "rev-parse", "1d26b88e^"],
                            capture_output=True, text=True).stdout.strip()
    pos = {n: i for i, (n, _, _) in enumerate(cc.PRS[cc.BRANCH])}
    assert cc.resolve_since(parent, ROMS_ROOT)[0].pos == pos[515]


def test_resolve_since_branch_commit(tmp_path):
    """A commit from a pull-request branch (here a new commit on #486's merge commit, in a
    shared clone) is refused: placed after #486, the keys of its own pull request would be
    taken as still deciding. One after #521 is placed."""
    pos = {n: i for i, (n, _, _) in enumerate(cc.PRS[cc.BRANCH])}
    base = dict((n, c) for n, c, _ in cc.PRS[cc.BRANCH])
    p = subprocess.run(["git", "-C", str(ROMS_ROOT), "rev-parse", "--verify", "--quiet",
                        base[521] + "^{commit}"], capture_output=True, text=True)
    if p.returncode != 0:
        pytest.skip("no ucla-roms history in this checkout")
    clone = tmp_path / "clone"
    subprocess.run(["git", "clone", "--quiet", "--shared", "--no-checkout", str(ROMS_ROOT), str(clone)], check=True)

    def commit_on(parent):
        env = {"GIT_AUTHOR_NAME": "t", "GIT_AUTHOR_EMAIL": "t@t", "GIT_COMMITTER_NAME": "t",
               "GIT_COMMITTER_EMAIL": "t@t", "PATH": "/usr/bin:/bin"}
        tree = parent + "^{tree}"
        return subprocess.run(["git", "-C", str(clone), "commit-tree", tree, "-p", parent, "-m", "x"],
                              capture_output=True, text=True, env=env, check=True).stdout.strip()

    since, problem = cc.resolve_since(commit_on(base[486]), clone)
    assert since is None and "pull-request branch" in problem and "#486" in problem
    since, problem = cc.resolve_since(commit_on(base[521]), clone)
    assert problem is None and since.pos == pos[521]
    # the parent of the table's first merge commit, and its own parent, come before the table
    first = cc.PRS[cc.BRANCH][0][1]
    older = subprocess.run(["git", "-C", str(clone), "rev-parse", first + "^^"], capture_output=True,
                           text=True, check=True).stdout.strip()
    assert cc.resolve_since(older, clone)[0].pos == -1


def test_since_mid_step_10():
    """A case set up after #513 and before #515: its cppdefs.opt still decides the LMD keys
    (here without LMD_KPP) and the later ones; its namelist already has eos. With --since 513
    it gets lmd_kpp = .false. and the rest of #515 and #517 from its keys, and eos is left alone."""
    keys = ["UV_ADV", "UV_COR", "CURVGRID", "SPHERICAL", "MASKING", "LMD_MIXING", "LMD_BKPP",
            "LMD_NONLOCAL", "LMD_RIMIX"]
    nml = f90nml.read(OLD_CPPDEFS / "namelist_0.16.0.nml")
    nml["numerics_settings"] = {"eos": "nonlinear"}   # an intermediate namelist: eos not yet moved
    nml["surf_frc_settings"]["surf_frc_type"] = "bulk"
    since, _ = cc.resolve_since("513")
    r = cc.convert({k: "" for k in keys}, nml, since)
    assert not r.errors
    vm = r.settings["vertical_mixing_settings"]
    assert vm["lmd_kpp"] is False and vm["vmix_scheme"] == "lmd" and vm["lmd_bkpp"] is True
    assert vm["lmd_convec"] is False
    assert r.settings["grid_settings"] == {"curvgrid": True, "spherical": True}
    assert r.settings["numerics_settings"] == {"uv_adv": True, "uv_cor": True}   # no eos
    assert set(r.settings) == {"vertical_mixing_settings", "grid_settings", "numerics_settings"}
    # without --since, the namelist's eos and surf_frc_type stop it, asking for --since
    r = cc.convert({k: "" for k in keys}, nml)
    assert any("--since" in e for e in r.errors)


def test_since_key_too_late():
    """A key ROMS already stopped the build on at the --since version cannot be in the case's
    cppdefs.opt: the conversion stops."""
    since, _ = cc.resolve_since("#513")
    r = cc.convert({k: "" for k in ["UV_ADV", "MASKING", "NONLIN_EOS", "TS_DIF4"]}, {}, since)
    assert any(e.startswith("NONLIN_EOS is defined, but ROMS stopped the build on it from #513") for e in r.errors)
    assert any(e.startswith("TS_DIF4 is defined, but ROMS stopped the build on it from #478") for e in r.errors)
    assert not [e for e in r.errors if e.startswith("UV_ADV") or e.startswith("MASKING")]


def test_cli_since_after_519(tmp_path):
    """A case set up after #519: nothing to convert, no file written, and the message says
    cppdefs.opt can be deleted; after #521 a case has no cppdefs.opt at all; a bad --since stops."""
    src = tmp_path / "namelist.nml"
    src.write_text("&GRID_SETTINGS\n  grdname = 'g.nc'\n/\n")
    cpp = _write_cppdefs(tmp_path / "cppdefs.opt", ["SOLVE3D", "TIDES"])
    p = _cli(cpp, src, "--since", "519", cwd=tmp_path)
    assert p.returncode == 0 and "Nothing to convert" in p.stdout and "Delete cppdefs.opt" in p.stdout
    assert not (tmp_path / "namelist_converted.nml").exists()
    p = _cli(cpp, src, "--since", "521", cwd=tmp_path)
    assert p.returncode == 1 and "has no cppdefs.opt" in p.stderr and "--namelist-only" in p.stderr
    p = _cli(cpp, src, "--since", "not-a-ref", cwd=tmp_path)
    assert p.returncode == 1 and "--since not-a-ref" in p.stderr


def test_cli_since_mid_step_10(tmp_path):
    """The command line with --since 513 writes lmd_kpp = .false. and keeps the namelist's eos
    (the migration stage then moves it into EOS_SETTINGS)."""
    src = tmp_path / "namelist.nml"
    src.write_text("&GRID_SETTINGS\n  grdname = 'g.nc'\n/\n&NUMERICS_SETTINGS\n  eos = 'linear'\n/\n")
    cpp = _write_cppdefs(tmp_path / "cppdefs.opt", ["UV_ADV", "UV_COR", "MASKING", "LMD_MIXING"])
    p = _cli(cpp, src, "--since", "#513", cwd=tmp_path)
    assert p.returncode == 0, p.stdout + p.stderr
    new = f90nml.read(tmp_path / "namelist_converted.nml")
    assert new["eos_settings"]["eos"] == "linear" and "eos" not in new["numerics_settings"]
    assert new["vertical_mixing_settings"]["lmd_kpp"] is False
    assert new["vertical_mixing_settings"]["vmix_scheme"] == "lmd"
    assert new["grid_settings"]["spherical"] is False


# --- the command line -----------------------------------------------------------------


def _cli(*args, cwd):
    return subprocess.run([sys.executable, str(CONVERTER), *map(str, args)], cwd=cwd,
                          capture_output=True, text=True)


def test_cli_writes_a_new_file(tmp_path):
    """The new namelist keeps the input's comments, sets the converted values, drops the old
    name of a renamed switch, and leaves the input untouched; the input itself, or an
    existing output, is refused."""
    src = tmp_path / "namelist.nml"
    src.write_text("! my case\n&GRID_SETTINGS\n  grdname = 'g.nc' ! the grid\n/\n"
                   "&SPONGE_TUNE_SETTINGS\n  ub_tune = .true.\n  sponge_timescale = 3600.\n/\n")
    before = src.read_text()
    cpp = _write_cppdefs(tmp_path / "cppdefs.opt", ["UV_ADV", "SPONGE_TUNE", "MASKING"])
    p = _cli(cpp, src, cwd=tmp_path)
    assert p.returncode == 0, p.stdout + p.stderr
    out = tmp_path / "namelist_converted.nml"
    text = out.read_text()
    assert src.read_text() == before
    assert "! my case" in text and "! the grid" in text
    new = f90nml.read(out)
    assert new["grid_settings"]["spherical"] is False and new["grid_settings"]["grdname"] == "g.nc"
    assert new["eos_settings"]["eos"] == "linear" and new["numerics_settings"]["uv_adv"] is True
    assert new["sponge_tune_settings"]["apply_sponge_tune"] is True
    assert "ub_tune" not in new["sponge_tune_settings"]
    assert _cli(cpp, src, cwd=tmp_path).returncode != 0                   # output exists
    assert _cli(cpp, src, "-o", src, "--overwrite", cwd=tmp_path).returncode != 0   # the input
    assert src.read_text() == before


def test_cli_arrays_and_renames(tmp_path):
    """Array settings over a repeat count or continuation lines come out right (f90nml.patch
    alone wrote 37*0.0 as 0.0*0.0), and the rename of ub_tune keeps the other items of its
    line and works in a group on one line."""
    src = tmp_path / "namelist.nml"
    src.write_text("&GRID_SETTINGS\n  grdname = 'g.nc'\n/\n"
                   "&SPONGE_TUNE_SETTINGS ub_tune = .true., sponge_timescale = 3600. /\n"
                   "&TRACER_DIFF2\n  tnu2 = 37*10.0 ! m2/s\n/\n"
                   "&LATERAL_VISC_SETTINGS\n  visc2 = 5.0\n/\n")
    cpp = _write_cppdefs(tmp_path / "cppdefs.opt", ["UV_ADV", "SPONGE_TUNE", "MASKING"])
    p = _cli(cpp, src, cwd=tmp_path)
    assert p.returncode == 0, p.stdout + p.stderr
    text = (tmp_path / "namelist_converted.nml").read_text()
    assert "tnu2 = 37*0.0 ! m2/s" in text
    new = f90nml.read(tmp_path / "namelist_converted.nml")
    assert new["horizontal_mixing_settings"]["tnu2"] == [0.0] * 37
    assert new["horizontal_mixing_settings"]["visc2"] == 0.0
    assert "tracer_diff2" not in new and "lateral_visc_settings" not in new
    assert new["sponge_tune_settings"]["apply_sponge_tune"] is True
    assert new["sponge_tune_settings"]["sponge_timescale"] == 3600.0
    assert "ub_tune" not in new["sponge_tune_settings"]

    src.write_text("&TRACER_DIFF2\n  tnu2 = 3*1.5, 2.0,\n         2.0 ! five\n  other = 1\n/\n"
                   "&SPONGE_TUNE_SETTINGS\n  apply_sponge_tune = .false.\n  ub_tune = .true. ! old\n/\n")
    p = _cli(cpp, src, "--overwrite", cwd=tmp_path)
    assert p.returncode == 0, p.stdout + p.stderr
    new = f90nml.read(tmp_path / "namelist_converted.nml")
    assert new["horizontal_mixing_settings"]["tnu2"] == [0.0] * 5
    assert "tnu2" not in new["tracer_diff2"] and new["tracer_diff2"]["other"] == 1   # unknown, left
    assert new["sponge_tune_settings"]["apply_sponge_tune"] is False
    assert "ub_tune" not in new["sponge_tune_settings"]


def test_cli_retired_key(tmp_path):
    """A retired key stops the conversion, and nothing is written, unless --force."""
    src = tmp_path / "namelist.nml"
    src.write_text("&GRID_SETTINGS\n  grdname = 'g.nc'\n/\n")
    cpp = _write_cppdefs(tmp_path / "cppdefs.opt", ["MASKING", "BIOLOGY_BEC2"])
    p = _cli(cpp, src, cwd=tmp_path)
    assert p.returncode == 1 and "BIOLOGY_BEC2 was retired" in p.stderr
    assert not (tmp_path / "namelist_converted.nml").exists()
    p = _cli(cpp, src, "--force", cwd=tmp_path)
    assert p.returncode == 1 and (tmp_path / "namelist_converted.nml").exists()


# --- the check of a case directory ----------------------------------------------------


def test_check_case(tmp_path):
    """A leftover cppdefs.opt, a former key in a case file's preprocessor lines, an include
    of cppdefs.opt, and a -D of a former key in the case's Makedefs.inc stop the build;
    names ROMS still defines, comments and ordinary code do not."""
    ok = tmp_path / "ok"
    ok.mkdir()
    (ok / "ana_grid.h").write_text("#ifdef MPI\n#endif\n#if defined MARBL\n#endif\n"
                                   "! #ifdef MASKING\n      rmask = 1. ! MASKING\n")
    assert cc.check_case(ok) == []
    assert _cli("--check-case", ok, cwd=tmp_path).returncode == 0

    bad = tmp_path / "bad"
    bad.mkdir()
    (bad / "cppdefs.opt").write_text("#define LMD_KPP\n")
    (bad / "ana_grid.h").write_text("#ifdef MASKING\n      rmask = 0.\n#endif\n#if defined SALINITY || defined MPI\n#endif\n")
    (bad / "my_mod.F90").write_text('#include "cppdefs.opt"\n')
    (bad / "Makedefs.inc").write_text("CPPFLAGS += -DLMD_KPP\n"
                                      "  USEPIO := $(shell grep -q '^[^!]*\\#define PARALLEL_IO' cppdefs.opt)\n")
    problems = cc.check_case(bad)
    assert len(problems) == 6
    assert any("Makedefs.inc:2" in p and "from an older ROMS" in p for p in problems)
    assert problems[0].startswith("cppdefs.opt is no longer used")
    assert any("ana_grid.h:1" in p and "masking is always on" in p for p in problems)
    assert any("ana_grid.h:4" in p and "SALINITY" in p for p in problems)
    assert any("my_mod.F90:1" in p for p in problems)
    assert any("Makedefs.inc:1" in p for p in problems)
    p = _cli("--check-case", bad, cwd=tmp_path)
    assert p.returncode == 1 and "convert_cppdefs.py cppdefs.opt" in p.stderr


def test_make_stops_on_old_case_files(tmp_path):
    """make in a case directory stops before building when the check fails."""
    (tmp_path / "Makefile").symlink_to(ROMS_ROOT / "Work/Makefile")
    (tmp_path / "cppdefs.opt").write_text("#define LMD_KPP\n")
    p = subprocess.run(["make"], cwd=tmp_path, capture_output=True, text=True)
    assert p.returncode != 0 and "cppdefs.opt is no longer used" in p.stderr
    assert not (tmp_path / "Compile").exists()


# --- end to end: convert an old case and run it ---------------------------------------


def _as_0_16_0(nml, keys):
    """``nml`` (of today) as a namelist of release 0.16.0 would have it: without the settings
    that replaced cpp keys, which the conversion is to set (the switches that were namelist
    keys at 0.16.0 already stay)."""
    r = cc.convert({k: "" for k in keys}, nml)
    old_names = {(p.group, n) for p in cc.PARTNERS.values() for n in p.names}
    lower = {g.lower(): g for g in nml}
    for group, values in r.settings.items():
        g = lower.get(group)
        if g is None:
            continue
        for name in values:
            key = next((k for k in nml[g] if k.lower() == name), None)
            if key is not None and (group, name) not in old_names:
                del nml[g][key]
    return nml


def _for_run(nml):
    """A namelist read back by f90nml (lower-case names) in the form ROMSConfiguration.run
    takes: upper-case groups, and NP_XI and NP_ETA in PARAM_SETTINGS."""
    d = {group.upper(): dict(values) for group, values in nml.todict().items()}
    for name in ("np_xi", "np_eta"):
        d["PARAM_SETTINGS"][name.upper()] = d["PARAM_SETTINGS"].pop(name)
    return d


def _convert(tmp_path, keys, nml, force=False):
    nml = _as_0_16_0(nml, keys)
    old = tmp_path / "old"
    old.mkdir()
    cpp = _write_cppdefs(old / "cppdefs.opt", keys)
    f90nml.write(nml, old / "namelist.nml")
    p = _cli(cpp, old / "namelist.nml", "-o", old / "converted.nml", *(["--force"] if force else []),
             cwd=old)
    assert (old / "converted.nml").exists(), p.stdout + p.stderr
    return f90nml.read(old / "converted.nml"), p


def test_converted_rivers(tmp_path, input_dir, reference_results):
    """test_rivers_ana's case from its keys at 0.16.0: the converted namelist gives
    test_rivers_ana's reference output."""
    build_dir = tmp_path / "build"
    conf = ROMSConfiguration(location=build_dir)
    (build_dir / "ana_grid.h").symlink_to(ADDITIONAL_FILES / "rivers_ana_grid.h")
    (build_dir / "ana_init.h").symlink_to(ADDITIONAL_FILES / "rivers_ana_init.h")
    (build_dir / "ana_frc_river.h").symlink_to(ADDITIONAL_FILES / "rivers_ana_frc_river.h")
    conf.compile()

    # test_rivers_ana's namelist without what the keys decide (left at the template's values)
    nml = create_test_namelist_dict(input_dir)
    nml["TIME_STEPPING"]["dt"] = 20
    nml["BASIC_OUTPUT_SETTINGS"]["output_period_his"] = 400
    nml["GRID_SETTINGS"]["grdname"] = ""
    nml["INITIAL_CONDITIONS"]["inifile"] = ""
    nml["FORCING_FILES"] = {"frcfiles": ""}
    nml["PARAM_SETTINGS"].update({"NP_XI": 2, "NP_ETA": 2, "LLm": 100, "MMm": 100, "nz": 10})
    nml["RIVER_FRC_SETTINGS"] = {"river_source": True, "river_analytical": True, "nriv": 1}
    converted, p = _convert(tmp_path, RIVERS_KEYS, nml)
    assert p.returncode == 0, p.stdout + p.stderr

    conf.run(_for_run(converted))
    pv = get_summary_value(conf.location, prefix="roms_his.20000101000000")
    assert_output_matches_reference(reference_results, "rivers_ana", {"physics": pv})


def test_converted_filament(tmp_path, input_dir, reference_results):
    """test_filament's case from its keys at 0.16.0 (FILAMENT_IDEAL, retired, needs --force:
    the case's ana_init.h declares hd): the converted namelist gives test_filament's
    reference output."""
    build_dir = tmp_path / "build"
    conf = ROMSConfiguration(location=build_dir)
    (build_dir / "ana_grid.h").symlink_to(ADDITIONAL_FILES / "filament_grid.h")
    (build_dir / "ana_init.h").symlink_to(ADDITIONAL_FILES / "filament_init.h")
    (build_dir / "ana_vmix.h").symlink_to(ADDITIONAL_FILES / "filament_vmix.h")
    conf.compile()

    nml = create_test_namelist_dict(input_dir)
    nml["TIME_STEPPING"].update({"dt": 5, "ndtfast": 60})
    nml["BASIC_OUTPUT_SETTINGS"]["output_period_his"] = 50
    nml["GRID_SETTINGS"]["grdname"] = ""
    nml["INITIAL_CONDITIONS"]["inifile"] = ""
    nml["FORCING_FILES"] = {"frcfiles": ""}
    nml["PARAM_SETTINGS"].update({"NP_XI": 2, "NP_ETA": 2, "LLm": 64, "MMm": 64, "nz": 32})
    nml["VERTICAL_MIXING_SETTINGS"] = {"akv_bak": 0., "akt_bak": 0.}
    nml["HORIZONTAL_MIXING_SETTINGS"]["tnu2"] = 0.
    nml["EOS_SETTINGS"].update({"rho0": 1000, "Tcoef": 0.2, "T0": 1.0})
    nml["S_COORD"]["theta_b"] = 2.0
    converted, p = _convert(tmp_path, FILAMENT_KEYS, nml, force=True)
    assert p.returncode == 1 and "FILAMENT_IDEAL was retired" in p.stderr

    conf.run(_for_run(converted))
    pv = get_summary_value(conf.location, prefix="roms_his.20000101000000")
    assert_output_matches_reference(reference_results, "filament", {"physics": pv})


# --- the migration stage: keys that moved in 0.17, with no cppdefs.opt -----------------

INTERMEDIATE = """\
! a case from a main between 0.16.0 and 0.17
&SURF_FRC_SETTINGS
  surf_frc_type = 'flux'    ! how the fluxes come
  sflx_corr = .true.        ! restore the salinity
  qcorrection = .false.
/

&SSS_CORRECTION
  dSSSdt = 5.   ! restoring rate (m/day)
/

&NUMERICS_SETTINGS
  uv_adv = .true.
  eos = 'linear'   ! equation of state
/

&VERTICAL_MIXING_SETTINGS
  lmd_mixing = .false.
  ana_vmix = .true.   ! analytical mixing
  lmd_kpp = .false.
/

&V_SPONGE_SETTINGS
  use_boundary_sponge = .false.
  v_sponge = 100.
/
"""


def _namelist_only(tmp_path, text, *args, name="in.nml"):
    src = tmp_path / name
    src.write_text(text)
    return src, _cli("--namelist-only", src, *args, cwd=tmp_path)


def test_namelist_only_intermediate(tmp_path):
    """An intermediate namelist is migrated: keys keep their values and comments, groups the
    keys moved to are created where the old group was, an old group left empty is deleted,
    and the value maps give vmix_scheme and zero sponge."""
    src, p = _namelist_only(tmp_path, INTERMEDIATE)
    assert p.returncode == 0, p.stdout + p.stderr
    out = tmp_path / "in_converted.nml"
    assert src.read_text() == INTERMEDIATE and out.exists()
    text = out.read_text()
    for comment in ("! a case from a main", "! how the fluxes come", "! restore the salinity",
                    "! restoring rate (m/day)", "! equation of state"):
        assert comment in text
    assert "restore_sss = .true.        ! restore the salinity" in text
    new = f90nml.read(out)
    assert new["surface_restoring_settings"] == {"restore_sss": True, "restore_sst": False, "dsssdt": 5.0}
    assert "sflx_corr" not in new["surf_frc_settings"] and new["surf_frc_settings"]["surf_frc_type"] == "flux"
    assert new["eos_settings"] == {"eos": "linear"} and "eos" not in new["numerics_settings"]
    assert new["vertical_mixing_settings"] == {"lmd_kpp": False, "vmix_scheme": "analytical"}
    assert new["v_sponge_settings"] == {"v_sponge": 0.0, "v_sponge_trc": 0.0}
    assert "sss_correction" not in new   # left empty: deleted
    assert "&SSS_CORRECTION" not in text.upper()
    # a created group is where the group it replaces was: SURFACE_RESTORING_SETTINGS right after
    # SURF_FRC_SETTINGS, EOS_SETTINGS right after NUMERICS_SETTINGS
    order = [g for g in new]
    assert order.index("surface_restoring_settings") == order.index("surf_frc_settings") + 1
    assert order.index("eos_settings") == order.index("numerics_settings") + 1
    assert "restore_sss" in p.stdout and "SURFACE_RESTORING_SETTINGS" in p.stdout


def test_namelist_only_idempotent(tmp_path):
    """The output of a migration has nothing left to migrate: no message of moves, no file."""
    _, p = _namelist_only(tmp_path, INTERMEDIATE)
    assert p.returncode == 0
    out = tmp_path / "in_converted.nml"
    again = _cli("--namelist-only", out, cwd=tmp_path)
    assert again.returncode == 0 and "Nothing to convert" in again.stdout
    assert not (tmp_path / "in_converted_converted.nml").exists()


def test_namelist_only_nothing_to_convert(tmp_path):
    """A namelist with no old key: exit 0, no file; the input is never the output; an
    existing output is refused."""
    src, p = _namelist_only(tmp_path, "&GRID_SETTINGS\n  grdname = 'g.nc'\n/\n")
    assert p.returncode == 0 and "Nothing to convert" in p.stdout
    assert not (tmp_path / "in_converted.nml").exists()
    src2, p = _namelist_only(tmp_path, INTERMEDIATE, "-o", "old.nml", "--overwrite", name="old.nml")
    assert p.returncode != 0 and src2.read_text() == INTERMEDIATE   # never over the input
    (tmp_path / "old_converted.nml").write_text("x")
    assert _cli("--namelist-only", src2, cwd=tmp_path).returncode != 0   # the output exists
    assert _cli("--namelist-only", src2, "--overwrite", cwd=tmp_path).returncode == 0
    p = _cli("--namelist-only", src2, "other.nml", cwd=tmp_path)
    assert p.returncode != 0   # a namelist alone: no cppdefs.opt, no second file


@pytest.mark.parametrize("body, expected", [
    ("cdr_forcing_parameterized = .true.\n  cdr_forcing_3d = .false.", "parameterized"),
    ("cdr_forcing_depth_profiles = .true.", "depth_profiles"),
    ("cdr_forcing_3d = .true.", "3d"),
    ("cdr_forcing_3d = .false.", None),
    ("cdr_forcing_3d = .true.\n  cdr_forcing_parameterized = .true.", "error"),
])
def test_namelist_only_cdr_forcing_type(tmp_path, body, expected):
    """The cdr_forcing flags become cdr_forcing_type; none on leaves the key out; two on is
    an error."""
    _, p = _namelist_only(tmp_path, f"&CDR_FRC_SETTINGS\n  cdr_source = .true.\n  {body}\n/\n")
    if expected == "error":
        assert p.returncode == 1 and "more than one" in p.stderr
        assert not (tmp_path / "in_converted.nml").exists()
        return
    assert p.returncode == 0, p.stdout + p.stderr
    new = f90nml.read(tmp_path / "in_converted.nml")["cdr_frc_settings"]
    assert new.get("cdr_forcing_type") == expected
    assert not [k for k in new if k.startswith("cdr_forcing_") and k != "cdr_forcing_type"]


@pytest.mark.parametrize("body, expected", [
    ("lmd_mixing = .true.", "lmd"),
    ("ana_vmix = .false.", "lmd"),
    ("lmd_mixing = .false.", "background"),
    ("lmd_mixing = .false.\n  ana_vmix = .true.", "analytical"),
    ("lmd_mixing = .false.\n  ana_vmix = .false.", "background"),
    ("ana_vmix = .true.", "error"),   # lmd_mixing defaults .true.: ROMS refused the pair
    ("lmd_mixing = .true.\n  ana_vmix = .true.", "error"),
])
def test_namelist_only_vmix_scheme(tmp_path, body, expected):
    """lmd_mixing and ana_vmix (with their defaults .true. and .false.) become vmix_scheme;
    the two on together is an error."""
    _, p = _namelist_only(tmp_path, f"&VERTICAL_MIXING_SETTINGS\n  {body}\n  lmd_kpp = .true.\n/\n")
    if expected == "error":
        assert p.returncode == 1 and "both .true." in p.stderr
        return
    assert p.returncode == 0, p.stdout + p.stderr
    new = f90nml.read(tmp_path / "in_converted.nml")["vertical_mixing_settings"]
    assert new == {"lmd_kpp": True, "vmix_scheme": expected}


@pytest.mark.parametrize("body, expected", [
    ("use_boundary_sponge = .true.\n  v_sponge = 50.", {"v_sponge": 50.0}),
    ("v_sponge = 50.", None),    # key absent: nothing to do
    ("use_boundary_sponge = .false.\n  v_sponge = 50.\n  v_sponge_trc = 20.", {"v_sponge": 0.0, "v_sponge_trc": 0.0}),
])
def test_namelist_only_boundary_sponge(tmp_path, body, expected):
    """use_boundary_sponge is removed: .false. sets v_sponge and v_sponge_trc to 0, .true. keeps
    the values."""
    _, p = _namelist_only(tmp_path, f"&V_SPONGE_SETTINGS\n  {body}\n/\n")
    assert p.returncode == 0, p.stdout + p.stderr
    if expected is None:
        assert "Nothing to convert" in p.stdout
        return
    assert f90nml.read(tmp_path / "in_converted.nml")["v_sponge_settings"] == expected


def test_namelist_only_drops_parallel_io(tmp_path):
    """parallel_io (a development-version namelist) is removed: the build decides, and the
    report says so; the other settings of the group stay."""
    _, p = _namelist_only(tmp_path, "&PIO_SETTINGS\n  parallel_io = .true.\n  pio_stride = 2\n/\n")
    assert p.returncode == 0, p.stdout + p.stderr
    assert "parallel_io" in p.stdout and "make PIO=yes" in p.stdout
    assert f90nml.read(tmp_path / "in_converted.nml")["pio_settings"] == {"pio_stride": 2}


def test_parallel_io_key_is_a_build_option_only():
    """PARALLEL_IO defined: build with make PIO=yes and write no namelist setting."""
    r = cc.convert({"PARALLEL_IO": ""}, f90nml.read(OLD_CPPDEFS / "namelist_0.16.0.nml"))
    assert "PIO=yes" in r.build_options
    assert "pio_settings" not in r.settings


def test_migrate_drops_old_key_the_cpp_conversion_decided():
    """A (group, key) that the cpp-key conversion sets is not migrated: the old key is
    dropped (cppdefs.opt decided), and the settings of the other keys move as usual."""
    text = ("&SURF_FRC_SETTINGS\n  sflx_corr = .false.\n  qcorrection = .true.\n/\n")
    m = cc.migrate(text, decided={("surface_restoring_settings", "restore_sss")})
    assert not m.errors
    new = f90nml.Parser().reads(m.text)
    assert new["surface_restoring_settings"] == {"restore_sst": True}
    assert "sflx_corr" not in new["surf_frc_settings"]
    assert any("cppdefs.opt decided" in line for line in m.report)


@pytest.mark.parametrize("open_, end", [("&", "/"), ("&", "&end"), ("$", "$end")])
def test_migrate_group_terminators(open_, end):
    """Groups closed with &end or $end (and opened with $), which Fortran reads accept too,
    are migrated like those closed with /."""
    text = (f"{open_}SURF_FRC_SETTINGS\n  surf_frc_type = 'flux'\n  sflx_corr = .true.\n{end}\n"
            f"{open_}SSS_CORRECTION\n  dSSSdt = 7.\n{end}\n")
    m = cc.migrate(text)
    assert not m.errors, m.errors
    new = f90nml.Parser().reads(m.text)
    assert new["surface_restoring_settings"] == {"restore_sss": True, "dsssdt": 7.0}
    assert new["surf_frc_settings"] == {"surf_frc_type": "flux"}
    assert "sss_correction" not in new


def _group_keys(nml):
    return {g: set(v) for g, v in nml.items()}


def test_namelist_only_main_since_0_16_0(tmp_path):
    """The template of main just before the five groups were folded (namelist_cc772c28.nml)
    converts to a namelist with the folded keys in TIME_STEPPING and HORIZONTAL_MIXING_SETTINGS,
    their values unchanged, and the same groups and keys as the 0.17.1 template
    (namelist_0.17.1.nml, a copy of src/namelist.nml at that tag)."""
    src, p = _namelist_only(tmp_path, (OLD_CPPDEFS / "namelist_cc772c28.nml").read_text())
    assert p.returncode == 0, p.stdout + p.stderr
    old = f90nml.read(src)
    out = tmp_path / "in_converted.nml"
    new = f90nml.read(out)
    folded = {"reference_date_settings", "stdout_diag_settings", "lateral_visc_settings",
              "tracer_diff2", "gamma2_settings"}
    assert folded <= set(old) and not (folded & set(new))
    assert new["time_stepping"]["reference_date"] == [2000, 1, 1]
    assert new["time_stepping"]["code_check_mode"] is False
    hm = new["horizontal_mixing_settings"]
    assert hm == {"visc2": old["lateral_visc_settings"]["visc2"], "tnu2": old["tracer_diff2"]["tnu2"],
                  "gamma2": old["gamma2_settings"]["gamma2"]}
    text = out.read_text()
    for comment in ("! Horizontal Laplacian kinematic viscosity (m2/s); 0 for none",
                    "! Horizontal Laplacian diffusion (m2/s) for each tracer; 0 for none",
                    "! diagnostics in stdout formatted for code testing"):
        assert comment in text
    # the converted template has the groups and keys of the 0.17.1 template (the values that
    # template shows differ in the TS_OUTPUT switches, which the conversion does not change).
    # It is frozen, so optional groups and keys added to src/namelist.nml since, which the
    # conversion has no reason to add, do not break this test.
    assert _group_keys(new) == _group_keys(f90nml.read(OLD_CPPDEFS / "namelist_0.17.1.nml"))
    assert f90nml.read(out)["ts_output_settings"]["wrt_temp"] is False


def test_template_keeps_the_0_17_1_keys():
    """Today's src/namelist.nml still has every group and key of the 0.17.1 template, which
    test_namelist_only_main_since_0_16_0 compares the converter's output with."""
    frozen = _group_keys(f90nml.read(OLD_CPPDEFS / "namelist_0.17.1.nml"))
    template = _group_keys(f90nml.read(ROMS_ROOT / "src/namelist.nml"))
    missing = {g: sorted(k - template.get(g, set())) for g, k in frozen.items()
               if k - template.get(g, set())}
    assert not missing, f"groups and keys of 0.17.1 missing from src/namelist.nml: {missing}"


def test_cpp_decided_tnu2_visc2_stay_where_the_old_key_was(tmp_path):
    """A 0.16.0 namelist with TRACER_DIFF2 and LATERAL_VISC_SETTINGS, with and without TS_DIF2 and
    UV_VIS2 in cppdefs.opt, ends with one tnu2 and one visc2, in HORIZONTAL_MIXING_SETTINGS only,
    with the value the build decided."""
    nml_text = ("&GRID_SETTINGS\n  grdname = 'g.nc'\n/\n"
                "&TRACER_DIFF2\n  tnu2 = 3*10.0 ! m2/s\n/\n"
                "&LATERAL_VISC_SETTINGS\n  visc2 = 5.0 ! viscosity\n/\n")
    for keys, tnu2, visc2 in ((["UV_ADV", "MASKING"], [0.0] * 3, 0.0),
                              (["UV_ADV", "MASKING", "TS_DIF2", "UV_VIS2"], [10.0] * 3, 5.0)):
        run = tmp_path / ("with" if "TS_DIF2" in keys else "without")
        run.mkdir()
        src = run / "namelist.nml"
        src.write_text(nml_text)
        cpp = _write_cppdefs(run / "cppdefs.opt", keys)
        p = _cli(cpp, src, cwd=run)
        assert p.returncode == 0, p.stdout + p.stderr
        out = run / "namelist_converted.nml"
        new = f90nml.read(out)
        assert new["horizontal_mixing_settings"] == {"tnu2": tnu2, "visc2": visc2}
        assert not ({"tracer_diff2", "lateral_visc_settings"} & set(new))
        text = out.read_text().upper()
        assert text.count("TNU2") == 1 and text.count("VISC2") == 1
        assert "! M2/S" in text and "! VISCOSITY" in text   # the comments went with the keys
        assert list(new).index("horizontal_mixing_settings") == 1   # where the first old group was


def test_migration_into_existing_time_stepping(tmp_path):
    """A key that moves into a group that exists is added at its end, with value and comment."""
    src, p = _namelist_only(
        tmp_path, "&TIME_STEPPING\n  ntimes = 5  ! steps\n  dt = 40\n/\n"
                  "&REFERENCE_DATE_SETTINGS\n  reference_date = 2012, 3, 4 ! the day\n/\n"
                  "&STDOUT_DIAG_SETTINGS code_check_mode = .true. /\n")
    assert p.returncode == 0, p.stdout + p.stderr
    out = tmp_path / "in_converted.nml"
    new = f90nml.read(out)
    assert new["time_stepping"] == {"ntimes": 5, "dt": 40, "reference_date": [2012, 3, 4],
                                    "code_check_mode": True}
    assert not ({"reference_date_settings", "stdout_diag_settings"} & set(new))
    text = out.read_text()
    assert "! steps" in text and "! the day" in text


def test_table_matches_roms_scan():
    """The migration table and the start-up scan of ROMS (the `retired` table in
    src/namelist_scan_mod.F90) list the same old keys and groups, so that ROMS stops on
    exactly what the converter moves."""
    import re
    text = (ROMS_ROOT / "src" / "namelist_scan_mod.F90").read_text()
    entries = {(g.upper(), k.upper()) for g, k in
               re.findall(r"retired_t\(\s*'([^']*)'\s*,\s*'([^']*)'", text)}
    whole = {g for g, k in entries if k == ""}
    keys = {(g, k) for g, k in entries if k}
    pairs, groups = cc.old_pairs()
    # every old key of the table is in ROMS, as itself or through its whole group
    missing = {(g, k) for g, k in pairs if (g, k) not in keys and g not in whole}
    assert not missing, f"in the converter, not in ROMS: {sorted(missing)}"
    # every retired group of the table is in ROMS, whole or with all of its keys
    for g in groups:
        mine = {k for gg, k in pairs if gg == g}
        assert g in whole or (mine and mine <= {k for gg, k in keys if gg == g}), g
    # and ROMS has nothing the converter does not move
    extra = {(g, k) for g, k in keys if (g, k) not in pairs and g not in groups}
    assert not extra, f"in ROMS, not in the converter: {sorted(extra)}"
    assert whole <= groups, f"whole groups in ROMS, not in the converter: {sorted(whole - groups)}"
