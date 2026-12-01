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


def _assert_consistent(result, nml):
    """Every converted setting that the namelist already has, it has with that value."""
    for group, values in result.settings.items():
        for name, value in values.items():
            if group in nml and name in nml[group]:
                assert nml[group][name] == value, (group, name, nml[group][name], value)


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
        "uv_adv": True, "uv_cor": True, "eos": "nonlinear"}
    assert s["grid_settings"] == {"ana_grid": False, "curvgrid": True, "spherical": True}
    assert all(s["vertical_mixing_settings"][k] for k in
               ("lmd_mixing", "lmd_kpp", "lmd_bkpp", "lmd_nonlocal", "lmd_rimix"))
    assert s["vertical_mixing_settings"]["lmd_convec"] is False
    assert s["surf_frc_settings"]["surf_frc_type"] == "bulk"
    assert s["open_boundary_settings"]["obc_m2"] == "flather"
    assert s["marbl_biogeochemistry_settings"]["use_marbl"] is True
    assert s["bgc_settings"]["use_xco2air_forcing"] is True
    _assert_consistent(r, nml)


def test_iceland_0_16_0():
    """The 0.16.0 cppdefs.opt and namelist of the Iceland example with upscaling give the
    settings its namelist now has (CDR forcing on, upscaling off, MARBL with diagnostics)."""
    warnings = []
    defined = cc.read_cppdefs(OLD_CPPDEFS / "Iceland_parent_with_upscaling_0.16.0.opt", warnings.append)
    r = cc.convert(defined, f90nml.read(OLD_CPPDEFS / "Iceland_parent_with_upscaling_namelist_0.16.0.nml"))
    nml = f90nml.read(ROMS_ROOT / "Examples/Iceland/Iceland_parent_with_upscaling/namelist.nml")
    assert not r.errors and not warnings
    assert r.settings["cdr_frc_settings"]["cdr_source"] is True
    assert r.settings["upscale_settings"]["do_upscale"] is False
    assert r.settings["sponge_tune_settings"]["apply_sponge_tune"] is False
    _assert_consistent(r, nml)


def test_newer_case_stops():
    """A case newer than 0.16.0 stops the conversion: a namelist that already has settings
    that replaced keys (today's template), or a cppdefs.opt without any of the keys every
    0.16.0 case had (one of a later main, where a missing key no longer meant off)."""
    defined = cc.read_cppdefs(OLD_CPPDEFS / "template_0.16.0.opt", print)
    r = cc.convert(defined, f90nml.read(ROMS_ROOT / "src/namelist.nml"))
    assert any(e.startswith("the namelist already has settings that replaced cpp keys") for e in r.errors)
    r = cc.convert({"SOLVE3D": "", "TIDES": ""}, f90nml.read(OLD_CPPDEFS / "namelist_0.16.0.nml"))
    assert any(e.startswith("the cppdefs.opt defines none of") for e in r.errors)


def test_analytical_filament():
    """A filament case: linear equation of state, no LMD mixing, periodic, analytical
    grid, state and mixing, zero surface fluxes, no salinity; FILAMENT_IDEAL is an error."""
    nml = f90nml.read(OLD_CPPDEFS / "namelist_0.16.0.nml")
    r = cc.convert({k: "" for k in FILAMENT_KEYS}, nml)
    s = r.settings
    assert s["numerics_settings"]["eos"] == "linear"
    assert s["vertical_mixing_settings"]["lmd_mixing"] is False
    assert s["vertical_mixing_settings"]["ana_vmix"] is True
    assert s["grid_settings"] == {"ana_grid": True, "curvgrid": False, "spherical": False}
    assert s["initial_conditions"]["ana_initial"] is True
    assert s["periodic_settings"] == {"ew_periodic": True, "ns_periodic": True}
    assert not any(s["open_boundary_settings"][k] for k in ("obc_west", "obc_east", "obc_south", "obc_north"))
    assert s["surf_frc_settings"]["surf_frc_type"] == "none"
    assert s["param_settings"]["salinity"] is False
    assert s["marbl_biogeochemistry_settings"]["use_marbl"] is False
    assert "bgc_settings" not in s   # read only with MARBL
    assert [e for e in r.errors if e.startswith("FILAMENT_IDEAL")]


def test_marbl_without_diagnostics_and_forcing():
    """MARBL without MARBL_DIAGS and the BGC forcing keys: the diagnostics and the forcing
    switches are off."""
    nml = {"bgc_settings": {"wrt_bgc_dia_his": True}}
    r = cc.convert({k: "" for k in ["MARBL", "NONLIN_EOS"]}, nml)
    assert not r.errors
    b = r.settings["bgc_settings"]
    assert b["wrt_bgc_dia_his"] is False and b["wrt_bgc_dia_avg"] is False
    assert not (b["use_xco2air_forcing"] or b["use_nox_forcing"] or b["use_nhy_forcing"])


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
    assert r.settings["tracer_diff2"]["tnu2"] == [0.0, 0.0]
    assert r.settings["lateral_visc_settings"]["visc2"] == 0.0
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
    ([], {"use_boundary_sponge": False}),
])
def test_sponge_without_viscosity_or_diffusion(keys, expected):
    """0.16.0 added the sponge to the viscosity only with UV_VIS2 and to the diffusivity
    only with TS_DIF2: the conversion keeps it off the other one."""
    nml = {"v_sponge_settings": {"v_sponge": 2.0, "v_sponge_trc": -1.0}}
    r = cc.convert({k: "" for k in ["MASKING", "SPONGE"] + keys}, nml)
    assert not r.errors
    got = dict(r.settings["v_sponge_settings"])
    assert got.pop("use_boundary_sponge") is expected.get("use_boundary_sponge", True)
    assert got.pop("sponge_profile") == "linear"
    assert got == {k: v for k, v in expected.items() if k != "use_boundary_sponge"}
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
    assert r.settings["open_boundary_settings"]["obc_rad"] == "normal"


def test_conflicts_and_unknown_keys():
    r = cc.convert({k: "" for k in ["OBC_M2FLATHER", "OBC_M2SPECIFIED", "ANA_VMIX", "LMD_MIXING",
                                    "TS_DIF4", "NEUMANN_UV", "MY_OWN_SWITCH"]}, {})
    assert any("OBC_M2FLATHER and OBC_M2SPECIFIED" in e for e in r.errors)
    assert any("ANA_VMIX and LMD_MIXING" in e for e in r.errors)
    assert any(e.startswith("TS_DIF4 was retired") for e in r.errors)
    assert any(e.startswith("NEUMANN_UV was retired") for e in r.errors)
    assert any("MY_OWN_SWITCH is not a ROMS key" in w for w in r.warnings)


def test_imex_igw():
    """IMEX_IGW (development versions only) becomes imex_igw in IMEX_IGW_SETTINGS, which every
    namelist needs now; a key and a namelist switch that disagreed stopped the old build."""
    base = [k for k in UNIVERSAL + OCEAN_PHYSICS]
    group = {"imex_igw_settings": {"imex_verbose": 1}}
    for keys, nml, imex in [
        (base + ["IMEX_IGW"], group, True),                                       # before imex_igw
        (base + ["IMEX_IGW"], {"imex_igw_settings": {"imex_igw": True}}, True),
        (base, {}, False),                                                        # a 0.16.0 case
        (base, {"imex_igw_settings": {"imex_igw": False}}, False),
    ]:
        r = cc.convert({k: "" for k in keys}, nml)
        assert not r.errors, (keys, nml, r.errors)
        assert r.settings["imex_igw_settings"] == {"imex_igw": imex}
    for keys, imex in [(base + ["IMEX_IGW"], False), (base, True)]:
        r = cc.convert({k: "" for k in keys}, {"imex_igw_settings": {"imex_igw": imex}})
        assert any("build stopped at start-up" in e for e in r.errors)


def test_imex_igw_group_added(tmp_path):
    """A namelist without IMEX_IGW_SETTINGS (every release) gets the group, with imex_igw."""
    src = tmp_path / "in.nml"
    src.write_text("&param_settings\n  nz = 10\n/\n")
    r = cc.convert({k: "" for k in UNIVERSAL + OCEAN_PHYSICS}, f90nml.read(src))
    cc.write_namelist(src, tmp_path / "out.nml", r)
    assert f90nml.read(tmp_path / "out.nml")["imex_igw_settings"]["imex_igw"] is False


# --- --since: a case set up on a ROMS between 0.16.0 and #521 -------------------------


def test_table_covers_every_key():
    """Every former key belongs to one pull request of the dev table (or came before 0.16.0, or
    never stopped a build), IMEX_IGW to #512; one commit per pull request; the last entry is
    #523, dev's twin of #521, which retired NEUMANN_UV."""
    assert cc.BRANCH == "dev"
    table = cc.PRS[cc.BRANCH]
    in_table = [k for _, _, ks in table for k in ks]
    assert len(in_table) == len(set(in_table))
    assert cc.FORMER_KEYS <= set(in_table) | set(cc.BEFORE_0_16_0) | cc.HARMLESS
    assert set(in_table) <= cc.FORMER_KEYS | {"MARBL", "PARALLEL_IO"}   # build options now
    assert cc.key_pr()["IMEX_IGW"][1] == "#512"
    assert table[-1][0] == 523 and table[-1][2] == ("NEUMANN_UV",)
    numbers = [n for n, _, _ in table]
    assert len(set(numbers)) == len(numbers)
    commits = [c for _, c, _ in table]
    assert len(set(commits)) == len(commits) and all(len(c) == 40 for c in commits)
    # the twins of main's pull requests, in the same order, with the same keys (plus IMEX_IGW)
    groups = lambda t: [sorted(set(ks) - {"IMEX_IGW"}) for _, _, ks in t if ks]
    assert groups(table) == groups(cc.PRS["main"])


def test_table_in_dev_merge_order():
    """The dev table follows dev's first-parent history (skipped without the history)."""
    p = subprocess.run(["git", "-C", str(ROMS_ROOT), "rev-parse", "--verify", "--quiet",
                        "cf3bf5917b2f60e5818b3ef7c78c052555bd04c5^{commit}"], capture_output=True, text=True)
    if p.returncode != 0:
        pytest.skip("no ucla-roms history in this checkout")
    log = subprocess.run(["git", "-C", str(ROMS_ROOT), "log", "--first-parent", "--reverse", "--format=%H",
                          f"{cc.RELEASE_0_16_0[1]}..cf3bf5917b2f60e5818b3ef7c78c052555bd04c5"],
                         capture_output=True, text=True).stdout.split()
    assert log == [c for _, c, _ in cc.PRS[cc.BRANCH]]


def test_resolve_since():
    """0.16.0, a pull request number with or without #, and a commit of the table (full or
    short) are placed; a bad value, an unknown pull request, and a commit that cannot be
    placed (no checkout to ask) are refused with a message."""
    pos = {n: i for i, (n, _, _) in enumerate(cc.PRS[cc.BRANCH])}
    assert cc.resolve_since("0.16.0")[0].pos == -1
    assert cc.resolve_since("#514")[0].pos == pos[514]
    assert cc.resolve_since("516")[0].pos == pos[516]
    assert cc.resolve_since("d8276678756b4724e08af7de175e8769e538a655")[0].pos == pos[514]
    assert cc.resolve_since("24709be0")[0].pos == pos[516]
    # main's #521 names dev's twin #523: the last entry
    assert cc.resolve_since("521")[0].pos == cc.resolve_since("523")[0].pos == len(cc.PRS[cc.BRANCH]) - 1
    for bad in ("xyz", "#999", "#513", "deadbeefcafe"):   # #513 is main's, not a dev pull request
        since, problem = cc.resolve_since(bad)
        assert since is None and problem.startswith(f"--since {bad}")


def test_resolve_since_by_ancestry():
    """A commit not in the table is placed after the last pull request it contains, by git
    ancestry in a ucla-roms checkout (skipped in a checkout without the history)."""
    p = subprocess.run(["git", "-C", str(ROMS_ROOT), "rev-parse", "--verify", "--quiet",
                        "24709be09b95878ba956eb2453d02a300e9c5a9c^{commit}"], capture_output=True, text=True)
    if p.returncode != 0:
        pytest.skip("no ucla-roms history in this checkout")
    # the parent of #518's merge commit is #516's
    parent = subprocess.run(["git", "-C", str(ROMS_ROOT), "rev-parse", "5e93b35e^"],
                            capture_output=True, text=True).stdout.strip()
    pos = {n: i for i, (n, _, _) in enumerate(cc.PRS[cc.BRANCH])}
    assert cc.resolve_since(parent, ROMS_ROOT)[0].pos == pos[516]


def test_resolve_since_branch_commit(tmp_path):
    """A commit from a pull-request branch (here a new commit on #487's merge commit, in a
    shared clone) is refused: placed after #487, the keys of its own pull request would be
    taken as still deciding. One after #523 is placed."""
    pos = {n: i for i, (n, _, _) in enumerate(cc.PRS[cc.BRANCH])}
    base = dict((n, c) for n, c, _ in cc.PRS[cc.BRANCH])
    p = subprocess.run(["git", "-C", str(ROMS_ROOT), "rev-parse", "--verify", "--quiet",
                        base[523] + "^{commit}"], capture_output=True, text=True)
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

    since, problem = cc.resolve_since(commit_on(base[487]), clone)
    assert since is None and "pull-request branch" in problem and "#487" in problem
    since, problem = cc.resolve_since(commit_on(base[523]), clone)
    assert problem is None and since.pos == pos[523]
    # the parent of the table's first merge commit, and its own parent, come before the table
    first = cc.PRS[cc.BRANCH][0][1]
    older = subprocess.run(["git", "-C", str(clone), "rev-parse", first + "^^"], capture_output=True,
                           text=True, check=True).stdout.strip()
    assert cc.resolve_since(older, clone)[0].pos == -1


def test_since_mid_step_10():
    """A case set up after #514 and before #516: its cppdefs.opt still decides the LMD keys
    (here without LMD_KPP) and the later ones; its namelist already has eos. With --since 514
    it gets lmd_kpp = .false. and the rest of #516 and #518 from its keys, and eos is left alone."""
    keys = ["UV_ADV", "UV_COR", "CURVGRID", "SPHERICAL", "MASKING", "LMD_MIXING", "LMD_BKPP",
            "LMD_NONLOCAL", "LMD_RIMIX"]
    nml = f90nml.read(OLD_CPPDEFS / "namelist_0.16.0.nml")
    nml["numerics_settings"] = {"eos": "nonlinear"}
    nml["surf_frc_settings"]["surf_frc_type"] = "bulk"
    since, _ = cc.resolve_since("514")
    r = cc.convert({k: "" for k in keys}, nml, since)
    assert not r.errors
    vm = r.settings["vertical_mixing_settings"]
    assert vm["lmd_kpp"] is False and vm["lmd_mixing"] is True and vm["lmd_bkpp"] is True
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
    since, _ = cc.resolve_since("#514")
    r = cc.convert({k: "" for k in ["UV_ADV", "MASKING", "NONLIN_EOS", "TS_DIF4", "IMEX_IGW"]}, {}, since)
    assert any(e.startswith("NONLIN_EOS is defined, but ROMS stopped the build on it from #514") for e in r.errors)
    assert any(e.startswith("TS_DIF4 is defined, but ROMS stopped the build on it from #480") for e in r.errors)
    assert any(e.startswith("IMEX_IGW is defined, but ROMS stopped the build on it from #512") for e in r.errors)
    assert not [e for e in r.errors if e.startswith("UV_ADV") or e.startswith("MASKING")]


def test_cli_since_after_520(tmp_path):
    """A case set up after #520: nothing to convert, no file written, and the message says
    cppdefs.opt can be deleted; after dev's twin of #521 (named by --since 521) a case has no
    cppdefs.opt at all; a bad --since stops."""
    src = tmp_path / "namelist.nml"
    src.write_text("&GRID_SETTINGS\n  grdname = 'g.nc'\n/\n")
    cpp = _write_cppdefs(tmp_path / "cppdefs.opt", ["SOLVE3D", "TIDES"])
    p = _cli(cpp, src, "--since", "520", cwd=tmp_path)
    assert p.returncode == 0 and "Nothing to convert" in p.stdout and "Delete cppdefs.opt" in p.stdout
    assert not (tmp_path / "namelist_converted.nml").exists()
    p = _cli(cpp, src, "--since", "521", cwd=tmp_path)
    assert p.returncode == 1 and "has no cppdefs.opt" in p.stderr
    p = _cli(cpp, src, "--since", "not-a-ref", cwd=tmp_path)
    assert p.returncode == 1 and "--since not-a-ref" in p.stderr


def test_cli_since_mid_step_10(tmp_path):
    """The command line with --since 514 writes lmd_kpp = .false. and keeps the namelist's eos."""
    src = tmp_path / "namelist.nml"
    src.write_text("&GRID_SETTINGS\n  grdname = 'g.nc'\n/\n&NUMERICS_SETTINGS\n  eos = 'linear'\n/\n")
    cpp = _write_cppdefs(tmp_path / "cppdefs.opt", ["UV_ADV", "UV_COR", "MASKING", "LMD_MIXING"])
    p = _cli(cpp, src, "--since", "#514", cwd=tmp_path)
    assert p.returncode == 0, p.stdout + p.stderr
    new = f90nml.read(tmp_path / "namelist_converted.nml")
    assert new["numerics_settings"]["eos"] == "linear"
    assert new["vertical_mixing_settings"]["lmd_kpp"] is False
    assert new["vertical_mixing_settings"]["lmd_mixing"] is True
    assert new["grid_settings"]["spherical"] is False


def test_since_after_512_before_514():
    """A dev case set up after #512 (IMEX_IGW and the numerics keys converted: its namelist
    has imex_igw and NUMERICS_SETTINGS) and before #514: its cppdefs.opt still decides the
    equation of state, LMD, the grid and momentum keys and MASKING. With --since 512, eos and the
    later settings come from its keys, imex_igw and the 10a settings are left alone, and no
    IMEX_IGW_SETTINGS group is written; without --since the namelist's settings stop it."""
    keys = ["UV_ADV", "UV_COR", "CURVGRID", "SPHERICAL", "MASKING", "LMD_MIXING", "LMD_KPP",
            "LMD_BKPP", "LMD_NONLOCAL", "LMD_RIMIX"]                       # no NONLIN_EOS: linear
    nml = f90nml.read(OLD_CPPDEFS / "namelist_0.16.0.nml")
    nml["imex_igw_settings"] = {"imex_igw": True}
    nml["numerics_settings"] = {"upstream_ts_land_curv": True}
    nml["surf_frc_settings"]["surf_frc_type"] = "bulk"
    nml["lin_rho_eos_settings"] = {"tcoef": 0.2, "t0": 1.0}
    since, problem = cc.resolve_since("512")
    assert problem is None and since.label == "#512"
    r = cc.convert({k: "" for k in keys}, nml, since)
    assert not r.errors, r.errors
    assert "imex_igw_settings" not in r.settings
    assert r.settings["numerics_settings"] == {"eos": "linear", "uv_adv": True, "uv_cor": True}
    assert r.settings["vertical_mixing_settings"]["lmd_kpp"] is True
    assert r.settings["grid_settings"] == {"curvgrid": True, "spherical": True}
    assert set(r.settings) == {"numerics_settings", "vertical_mixing_settings", "grid_settings"}
    r = cc.convert({k: "" for k in keys}, nml)
    assert any("--since" in e for e in r.errors)
    # before #512 (--since 510) IMEX_IGW still decided: with the key, imex_igw = .true.
    since, _ = cc.resolve_since("510")
    nml["imex_igw_settings"] = {"imex_verbose": 1}
    del nml["numerics_settings"]
    r = cc.convert({k: "" for k in keys + ["IMEX_IGW"]}, nml, since)
    assert not r.errors, r.errors
    assert r.settings["imex_igw_settings"] == {"imex_igw": True}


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
    assert new["numerics_settings"]["eos"] == "linear" and new["numerics_settings"]["uv_adv"] is True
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
    assert new["tracer_diff2"]["tnu2"] == [0.0] * 37
    assert new["sponge_tune_settings"]["apply_sponge_tune"] is True
    assert new["sponge_tune_settings"]["sponge_timescale"] == 3600.0
    assert "ub_tune" not in new["sponge_tune_settings"]

    src.write_text("&TRACER_DIFF2\n  tnu2 = 3*1.5, 2.0,\n         2.0 ! five\n  other = 1\n/\n"
                   "&SPONGE_TUNE_SETTINGS\n  apply_sponge_tune = .false.\n  ub_tune = .true. ! old\n/\n")
    p = _cli(cpp, src, "--overwrite", cwd=tmp_path)
    assert p.returncode == 0, p.stdout + p.stderr
    new = f90nml.read(tmp_path / "namelist_converted.nml")
    assert new["tracer_diff2"]["tnu2"] == [0.0] * 5 and new["tracer_diff2"]["other"] == 1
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


def test_converted_imex(tmp_path, input_dir, reference_results):
    """test_imex_igw_real's 'fixed' case from keys of a development version that still had
    IMEX_IGW (the 0.16.0 template's physics keys with flux forcing, no sponge, LMD_CONVEC
    and IMEX_IGW) and a namelist without imex_igw: the converted namelist gives
    test_imex_igw_real's reference output."""
    from .test_imex_igw import assert_imex_converged, imex_namelist

    build_dir = tmp_path / "build"
    conf = ROMSConfiguration(location=build_dir)
    conf.compile()

    warnings = []
    template = cc.read_cppdefs(OLD_CPPDEFS / "template_0.16.0.opt", warnings.append)
    drop = {"MARBL", "MARBL_DIAGS", "NHY_FORCING", "NOX_FORCING", "PCO2AIR_FORCING", "SPONGE", "BULK_FRC"}
    keys = sorted(set(template) - drop) + ["LMD_CONVEC", "IMEX_IGW"]
    converted, p = _convert(tmp_path, keys, imex_namelist(input_dir, "fixed"))
    assert p.returncode == 0, p.stdout + p.stderr
    assert converted["imex_igw_settings"]["imex_igw"] is True

    run_dir = tmp_path / "run"
    run_dir.mkdir()
    log = conf.run(_for_run(converted), cwd=run_dir, capture_output=True)
    assert_imex_converged(log)
    pv = get_summary_value(run_dir, prefix="roms_his.20100101000000")
    assert_output_matches_reference(reference_results, "imex_igw_real", {"physics": pv})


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
    nml["TRACER_DIFF2"] = {"tnu2": 0.}
    nml["LIN_RHO_EOS_SETTINGS"] = {"Tcoef": 0.2, "T0": 1.0}
    nml["RHO0_SETTINGS"]["rho0"] = 1000
    nml["S_COORD"]["theta_b"] = 2.0
    converted, p = _convert(tmp_path, FILAMENT_KEYS, nml, force=True)
    assert p.returncode == 1 and "FILAMENT_IDEAL was retired" in p.stderr

    conf.run(_for_run(converted))
    pv = get_summary_value(conf.location, prefix="roms_his.20000101000000")
    assert_output_matches_reference(reference_results, "filament", {"physics": pv})
