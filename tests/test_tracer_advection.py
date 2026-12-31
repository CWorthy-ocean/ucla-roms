"""Tracer advection schemes and the positivity limiter (TRACER_ADVECTION_SETTINGS),
chosen for the active tracers, temperature and salinity (active_*), and for the
passive tracers, every other tracer (passive_*).

One MARBL build serves every test. ``test_scheme_reference`` runs the realistic
MARBL case of test_bgc.py with each scheme and checks it against the reference
hashes. The other tests need no references: they compare runs with each other
or check the output directly.

- The template's group and no group give the same output (the default scheme
  is untouched), and the settings record holds the group's values.
- ``spline`` for both blocks is bit-identical to parabolic_splines = .true.,
  and ``c4`` on one block changes only that block's tracers.
- Each scheme gives the same output on one rank as on 2 x 2, which checks the
  halo exchanges of the limiting factor and of the MPDATA/HSIMT stencils.
- Positivity: a physics-only run with a passive tracer that is zero over part of
  the domain and jumps to one at a front. The default scheme makes it negative
  there; with the limiter it stays non-negative, through advection and lateral
  diffusion. MARBL is off, because its own tendencies can make tracers negative.
- Conservation: in the closed analytical box of test_cdr_box.py, the inventory
  of two passive tracers with fronts and empty cells stays constant to roundoff
  (2e-16 relative over 24 steps) under every scheme, with and without the
  limiter, which acts here under every scheme.
- The limiter's log report (posdef_report) leaves the model output
  bit-identical.
- u3_fade_monotone (faded u3 and a monotone limiter on every tracer): the
  front tracer stays within its initial range [0, 1]; the inventory of the
  closed box is conserved; the bounds check (u3_fade_monotone_check) reports
  no cell outside the bounds and no negative cell, and leaves the output
  bit-identical.
- Settings that cannot work stop ROMS at start-up.
"""
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest
import xarray as xr

from ._assertions import assert_output_matches_reference
from ._helpers import (
    ADDITIONAL_FILES,
    ROMSConfiguration,
    assert_run_rejected,
    create_test_namelist_dict,
    get_summary_value,
    join_output,
)
from .test_bgc import _marbl_nml
from .test_cdr_box import DT, NSTEPS, _write_box_cdr_file, box_namelist

GROUP = "TRACER_ADVECTION_SETTINGS"

# name: settings of TRACER_ADVECTION_SETTINGS
SCHEMES = {
    "hsimt": {"passive_horizontal": "hsimt"},
    "mpdata": {"passive_horizontal": "mpdata"},
    "mpdata_plain": {"passive_horizontal": "mpdata", "mpdata_plain": True, "mpdata_iters": 2},
    "posdef_limit": {"passive_posdef_limit": True},
    "mpdata_posdef_limit": {"passive_horizontal": "mpdata", "passive_posdef_limit": True},
    "c4": {"active_vertical": "c4", "passive_vertical": "c4"},
    "ts_hsimt": {"active_horizontal": "hsimt"},
    "u3_fade_monotone": {"u3_fade_monotone": True},
    "u3_fade_monotone_posdef_limit": {"u3_fade_monotone": True, "passive_posdef_limit": True},
}


@pytest.fixture(scope="module")
def tadv_conf(tmp_path_factory) -> ROMSConfiguration:
    """Compile the MARBL binary once for the whole module."""
    conf = ROMSConfiguration(location=tmp_path_factory.mktemp("tadv_build"), marbl=True)
    conf.compile()
    return conf


def _with_settings(nml: dict, settings: dict) -> dict:
    nml[GROUP] = {**nml.get(GROUP, {}), **settings}
    return nml


def _outputs(run_dir: Path, prefixes=("roms_his", "roms_bgc")) -> dict:
    """{prefix: OutputSummary} of the joined outputs of a MARBL-case run."""
    return {p: get_summary_value(run_dir, prefix=f"{p}.20100101000000") for p in prefixes}


def _hashes(summary) -> dict:
    return {name: v["sha256"] for name, v in summary.variables.items()}


@pytest.mark.parametrize("name", list(SCHEMES))
def test_scheme_reference(tmp_path, tadv_conf, input_dir, reference_results, name):
    """Each setting in the realistic MARBL case, against its reference."""
    tadv_conf.run(_with_settings(_marbl_nml(input_dir), SCHEMES[name]), cwd=tmp_path)
    out = _outputs(tmp_path)
    assert_output_matches_reference(
        reference_results, f"tracer_adv_{name}",
        {"physics": out["roms_his"], "bgc": out["roms_bgc"]},
    )


def test_empty_group_is_no_group(tmp_path, tadv_conf, input_dir):
    """The template's group (its defaults) changes nothing; the group's values are
    recorded in the output's settings attribute."""
    runs = {}
    for label in ("empty", "absent", "listed"):
        run_dir = tmp_path / label
        run_dir.mkdir()
        nml = _marbl_nml(input_dir)  # 10 steps, history every 5
        if label == "absent":
            del nml[GROUP]
        elif label == "listed":
            _with_settings(nml, {"passive_posdef_limit": True, "passive_vertical": "C4"})
        tadv_conf.run(nml, cwd=run_dir)
        runs[label] = _outputs(run_dir)
    for prefix in ("roms_his", "roms_bgc"):
        assert _hashes(runs["empty"][prefix]) == _hashes(runs["absent"][prefix]), prefix
    with xr.open_dataset(runs["listed"]["roms_his"].path) as ds:
        settings = ds.attrs["settings"]
    assert "passive_posdef_limit=.true." in settings
    assert "passive_vertical='c4'" in settings
    assert "active_horizontal='u3'" in settings
    assert "u3_fade_monotone=.false." in settings


def _variable_hashes(conf, nml: dict, run_dir: Path) -> dict:
    """{variable: sha256} over the history and BGC outputs of a short run."""
    run_dir.mkdir()
    conf.run(nml, cwd=run_dir)  # 10 steps, history every 5
    return {f"{p}:{v}": h for p, s in _outputs(run_dir).items() for v, h in _hashes(s).items()}


def test_vertical_choices(tmp_path, tadv_conf, input_dir):
    """'spline' for both blocks is parabolic_splines = .true., bit for bit, and
    differs from the default; 'c4' on the passive block changes the BGC tracers, and on
    temperature and salinity changes them."""
    base = _variable_hashes(tadv_conf, _marbl_nml(input_dir), tmp_path / "u3")
    nml = _marbl_nml(input_dir)
    nml.setdefault("NUMERICS_SETTINGS", {})["parabolic_splines"] = True
    global_spline = _variable_hashes(tadv_conf, nml, tmp_path / "parabolic_splines")
    block_spline = _variable_hashes(
        tadv_conf, _with_settings(_marbl_nml(input_dir), {"active_vertical": "spline", "passive_vertical": "spline"}),
        tmp_path / "spline")
    bgc_c4 = _variable_hashes(tadv_conf, _with_settings(_marbl_nml(input_dir), {"passive_vertical": "c4"}),
                              tmp_path / "bgc_c4")
    ts_c4 = _variable_hashes(tadv_conf, _with_settings(_marbl_nml(input_dir), {"active_vertical": "c4"}),
                             tmp_path / "ts_c4")
    assert global_spline == block_spline
    assert global_spline["roms_his:temp"] != base["roms_his:temp"]
    assert bgc_c4["roms_bgc:NO3"] != base["roms_bgc:NO3"]
    assert ts_c4["roms_his:temp"] != base["roms_his:temp"]


def _single_rank_inputs(input_dir: Path, target: Path) -> Path:
    """The shared inputs, partitioned for one rank (partit 1 1) in ``target``."""
    target.mkdir()
    for source in input_dir.glob("*.nc"):
        if source.stem.split(".")[-1].isdigit():
            continue  # a 2 x 2 piece
        shutil.copy(source, target / source.name)
        if (input_dir / f"{source.stem}.0.nc").exists():
            subprocess.run(["partit", "1", "1", source.name], cwd=target, check=True,
                           capture_output=True)
    return target


def _repoint(value, old: str, new: str):
    if isinstance(value, str):
        return value.replace(old, new)
    if isinstance(value, list):
        return [_repoint(v, old, new) for v in value]
    return value


# name: settings of the tiling test; the multi-pass MPDATA cases exercise the
# exchanges of the intermediate field and the antidiffusive velocities between passes
TILING = {
    **{name: SCHEMES[name] for name in
       ("hsimt", "mpdata", "mpdata_plain", "posdef_limit", "mpdata_posdef_limit", "ts_hsimt",
        "u3_fade_monotone", "u3_fade_monotone_posdef_limit")},
    "mpdata_iters_2": {"passive_horizontal": "mpdata", "mpdata_iters": 2},
}


@pytest.mark.parametrize("name", list(TILING))
def test_tiling_invariance(tmp_path, tadv_conf, input_dir, name):
    """The same output on 1 x 1 as on 2 x 2, to roundoff: a wrong halo (of the
    limiting factor, or of the MPDATA/HSIMT stencils) gives differences of the
    size of the field at the tile edges. (With gfortran -O0 the outputs are
    bit-identical; other compilers may round differently per decomposition.)"""
    one_rank_inputs = _single_rank_inputs(input_dir, tmp_path / "inputs_1x1")
    outputs = {}
    for npx, npy in ((2, 2), (1, 1)):
        run_dir = tmp_path / f"{npx}x{npy}"
        run_dir.mkdir()
        nml = _with_settings(_marbl_nml(input_dir), TILING[name])
        nml["PARAM_SETTINGS"]["NP_XI"] = npx
        nml["PARAM_SETTINGS"]["NP_ETA"] = npy
        if npx == 1:
            for group in nml:
                for key in nml[group]:
                    nml[group][key] = _repoint(nml[group][key], str(input_dir),
                                               str(one_rank_inputs))
        tadv_conf.run(nml, cwd=run_dir)
        outputs[(npx, npy)] = {p: s.path for p, s in _outputs(run_dir).items()}
    for prefix in ("roms_his", "roms_bgc"):
        with xr.open_dataset(outputs[(2, 2)][prefix]) as tiled, \
             xr.open_dataset(outputs[(1, 1)][prefix]) as single:
            differ = {}
            for v in tiled.data_vars:
                if tiled[v].dtype.kind != "f":
                    continue
                a, b = tiled[v].values, single[v].values
                if not np.array_equal(np.isnan(a), np.isnan(b)):
                    differ[v] = "NaN in only one"
                    continue
                if np.isnan(a).all():
                    continue
                scale = max(float(np.nanmax(np.abs(a))), 1e-30)
                rel = float(np.nanmax(np.abs(a - b))) / scale
                if rel > 1e-10:
                    differ[v] = rel
        assert not differ, f"{prefix}: 1 x 1 and 2 x 2 differ (relative to the field's maximum): {differ}"


def _front_ini(input_dir: Path, out: Path) -> Path:
    """The test initial conditions plus passive_tracer1: 1 where temp is above its
    median, 0 elsewhere, so the tracer has sharp fronts next to empty cells."""
    name = "example_input_bgc_initial_conditions"
    with xr.open_dataset(input_dir / f"{name}.nc", decode_cf=False) as ds:
        threshold = float(np.median(ds["temp"].values))
    for rank in range(4):
        with xr.open_dataset(input_dir / f"{name}.{rank}.nc", decode_cf=False) as ds:
            ds = ds.load()
        # A plain array, not xr.where's DataArray: assigning that replaces the dataset's
        # coordinates with copies that carry no attributes (xarray 2026.12), and ROMS then
        # stops at an ocean_time without units.
        front = np.where(ds["temp"].values > threshold, 1.0, 0.0)
        ds["passive_tracer1"] = (ds["temp"].dims, front)
        ds.to_netcdf(out / f"ini_front.{rank}.nc", format="NETCDF3_64BIT")
    return out / "ini_front.nc"


def _front_range(tadv_conf, input_dir, run_dir: Path, settings: dict) -> tuple:
    """(min, max) of the front tracer at the end of a physics-only run, and the log."""
    run_dir.mkdir()
    nml = create_test_namelist_dict(input_dir)  # physics only: use_marbl = .false.
    nml["PARAM_SETTINGS"]["nt_passive"] = 1
    nml["INITIAL_CONDITIONS"]["inifile"] = str(_front_ini(input_dir, run_dir))
    nml["TS_OUTPUT_SETTINGS"]["wrt_passive"] = True
    nml["TIME_STEPPING"]["ntimes"] = 40
    nml["BASIC_OUTPUT_SETTINGS"]["output_period_his"] = 400
    nml["HORIZONTAL_MIXING_SETTINGS"]["tnu2"] = [0.0, 0.0, 50.0]  # lateral diffusion of the passive tracer
    _with_settings(nml, settings)
    log = tadv_conf.run(nml, cwd=run_dir, capture_output=True)
    summary = get_summary_value(run_dir, prefix="roms_his.20100101000000")
    with xr.open_dataset(summary.path) as ds:
        return float(ds["passive_tracer1"].min()), float(ds["passive_tracer1"].max()), log


def test_limiter_keeps_tracer_non_negative(tmp_path, tadv_conf, input_dir):
    """The default scheme undershoots below zero at the fronts; the limiter does
    not, with lateral diffusion on as well."""
    default_min, _, _ = _front_range(tadv_conf, input_dir, tmp_path / "default", {})
    limited_min, _, _ = _front_range(tadv_conf, input_dir, tmp_path / "limited",
                                     {"passive_posdef_limit": True})
    assert default_min < 0, f"the default scheme should undershoot here (min {default_min})"
    assert limited_min >= 0, f"the limited tracer went negative (min {limited_min})"


def test_u3_fade_monotone_bounds(tmp_path, tadv_conf, input_dir):
    """With u3_fade_monotone the front tracer (0 and 1) stays within [0, 1], where the
    default scheme undershoots, and the bounds check, on every step, finds no cell
    outside the limiter's bounds and no negative cell."""
    tmin, tmax, log = _front_range(tadv_conf, input_dir, tmp_path / "monotone",
                                   {"u3_fade_monotone": True, "u3_fade_monotone_check": 1})
    # the limiter's own tolerance: 1e-12 of the bound (rounding of the update)
    assert 0.0 <= tmin and tmax <= 1.0 + 1e-12, f"the front tracer left [0, 1]: [{tmin}, {tmax}]"
    lines = [ln for ln in log.splitlines() if "mono limiter, step" in ln]
    assert lines, "no bounds-check lines in the log"
    for ln in lines:
        assert ", outside bounds 0," in ln and ", negative 0," in ln, ln


def test_limiter_diagnostics(tmp_path, tadv_conf, input_dir):
    """The log report only reads the limiter's factor: the history and BGC output
    are bit-identical with it on."""
    limited = {"passive_posdef_limit": True}
    off = _variable_hashes(tadv_conf, _with_settings(_marbl_nml(input_dir), limited),
                           tmp_path / "off")
    on = _variable_hashes(tadv_conf, _with_settings(_marbl_nml(input_dir),
                                                    {**limited, "posdef_report": True}),
                          tmp_path / "on")
    assert on == off


def test_u3_fade_monotone_check_leaves_output(tmp_path, tadv_conf, input_dir):
    """The bounds check of u3_fade_monotone only reads: the history and BGC output
    are bit-identical with it on every step, and the key changes the output."""
    default = _variable_hashes(tadv_conf, _marbl_nml(input_dir), tmp_path / "default")
    monotone = {"u3_fade_monotone": True}
    off = _variable_hashes(tadv_conf, _with_settings(_marbl_nml(input_dir), monotone),
                           tmp_path / "off")
    on = _variable_hashes(tadv_conf, _with_settings(_marbl_nml(input_dir),
                                                    {**monotone, "u3_fade_monotone_check": 1}),
                          tmp_path / "on")
    assert on == off
    assert off["roms_his:temp"] != default["roms_his:temp"]


# name: settings of the conservation test (the limiter acts on the passive tracers)
BOX_SCHEMES = {
    "default": {},
    "posdef_limit": {"passive_posdef_limit": True},
    "c4_posdef_limit": {"passive_vertical": "c4", "passive_posdef_limit": True},
    "hsimt": {"passive_horizontal": "hsimt"},
    "hsimt_posdef_limit": {"passive_horizontal": "hsimt", "passive_posdef_limit": True},
    "mpdata": {"passive_horizontal": "mpdata"},
    "mpdata_posdef_limit": {"passive_horizontal": "mpdata", "passive_posdef_limit": True},
    "u3_fade_monotone": {"u3_fade_monotone": True},
}
N_PASSIVE = 2


@pytest.fixture(scope="module")
def box_conf(tmp_path_factory) -> ROMSConfiguration:
    """The analytical closed box of test_cdr_box.py, with passive tracers that start
    as a 3-D checkerboard of ones and zeros (tadv_box_ana_init.h)."""
    build_dir = tmp_path_factory.mktemp("tadv_box_build")
    conf = ROMSConfiguration(location=build_dir)
    (build_dir / "ana_grid.h").symlink_to(ADDITIONAL_FILES / "cdr_box_ana_grid.h")
    (build_dir / "ana_init.h").symlink_to(ADDITIONAL_FILES / "tadv_box_ana_init.h")
    conf.compile()
    return conf


def _inventories(run_dir: Path) -> dict:
    """{tracer: inventory sum(Hz*t*area) at each output record}, from the history
    (tracers) and the random output (Hz) written at the same steps, and the
    passive fields themselves."""
    his = join_output(run_dir, sorted({p.name.rsplit(".", 2)[0] for p in run_dir.glob("roms_his.*.0.nc")})[0])
    rnd = join_output(run_dir, sorted({p.name.rsplit(".", 2)[0] for p in run_dir.glob("roms_rnd.*.0.nc")})[0])
    with xr.open_dataset(his, decode_times=False) as h, xr.open_dataset(rnd, decode_times=False) as r:
        hz = r["Hz"].values[:, :, 1:-1, 1:-1]  # interior cells; the area is the same everywhere
        out = {}
        for n in range(1, N_PASSIVE + 1):
            c = h[f"passive_tracer{n}"].values[-hz.shape[0]:, :, 1:-1, 1:-1]
            out[n] = (hz * c).sum(axis=(1, 2, 3))
            out[f"min{n}"] = float(c.min())
            out[f"field{n}"] = c
    return out


# {name of an unlimited BOX_SCHEMES case: its _inventories}, filled by test_box_conservation
_BOX_UNLIMITED = {}


def _box_run(box_conf, input_dir, run_dir: Path, settings: dict) -> dict:
    """One run of the closed box with ``settings``; its _inventories."""
    run_dir.mkdir(exist_ok=True)
    cdr_file = _write_box_cdr_file(run_dir, n_tracers=2 + N_PASSIVE)
    nml = box_namelist(input_dir, cdr_file)
    nml["PARAM_SETTINGS"]["nt_passive"] = N_PASSIVE
    nml["TS_OUTPUT_SETTINGS"]["wrt_passive"] = True
    nml["HORIZONTAL_MIXING_SETTINGS"]["tnu2"] = [0.0, 0.0] + [20.0] * N_PASSIVE
    period = NSTEPS // 4 * DT
    nml["BASIC_OUTPUT_SETTINGS"].update({"output_period_his": period, "nrpf_his": 10})
    nml["RANDOM_OUTPUT_SETTINGS"] = {"do_random": True, "output_period_random": period,
                                     "nrpf_random": 10}
    _with_settings(nml, settings)
    box_conf.run(nml, cwd=run_dir)
    return _inventories(run_dir)


@pytest.mark.parametrize("name", list(BOX_SCHEMES))
def test_box_conservation(tmp_path, box_conf, input_dir, name):
    """Closed box, CDR releases driving the flow (their water carries no passive
    tracer), lateral diffusion on: the passive inventories stay constant to roundoff,
    and with the limiter the tracers stay non-negative and the limiter acts: the
    passive fields differ from the same scheme without it. (With HSIMT it acts only
    on the lateral diffusion of the first steps, which is evaluated from t(nrhs) and
    applied after the advection.) The default scheme takes one of the tracers below
    zero here, so the box tests the limiter where it matters."""
    settings = BOX_SCHEMES[name]
    inv = _box_run(box_conf, input_dir, tmp_path, settings)
    limited = settings.get("passive_posdef_limit", False)
    if not limited:
        _BOX_UNLIMITED[name] = inv

    for n in range(1, N_PASSIVE + 1):
        rel = np.abs(inv[n] / inv[n][0] - 1.0).max()
        assert rel < 1e-12, f"passive_tracer{n}: inventory changed by {rel:.2e} (relative)"
    if name == "default":
        assert min(inv[f"min{n}"] for n in range(1, N_PASSIVE + 1)) < 0.0, "no undershoot to test"
    if limited:
        assert min(inv[f"min{n}"] for n in range(1, N_PASSIVE + 1)) >= 0.0
        unlimited_settings = {k: v for k, v in settings.items() if k != "passive_posdef_limit"}
        unlimited_name = next((k for k, v in BOX_SCHEMES.items() if v == unlimited_settings),
                              f"unlimited_{name}")
        if unlimited_name not in _BOX_UNLIMITED:
            _BOX_UNLIMITED[unlimited_name] = _box_run(box_conf, input_dir, tmp_path / "unlimited",
                                                      unlimited_settings)
        ref = _BOX_UNLIMITED[unlimited_name]
        assert not all(np.array_equal(inv[f"field{n}"], ref[f"field{n}"])
                       for n in range(1, N_PASSIVE + 1)), "the limiter did not act"


# case: (settings, other namelist changes, stable substrings of the message)
STOPS = {
    "unknown_horizontal": ({"passive_horizontal": "weno"}, {}, ["passive_horizontal = 'weno'"]),
    "unknown_vertical": ({"active_vertical": "quick"}, {}, ["active_vertical = 'quick'"]),
    "hsimt_with_vertical": ({"passive_horizontal": "hsimt", "passive_vertical": "c4"}, {},
                            ["passive_horizontal = 'hsimt'", "advects vertically"]),
    "c4_with_parabolic_splines": ({"active_vertical": "c4"},
                                  {"NUMERICS_SETTINGS": {"parabolic_splines": True}},
                                  ["active_vertical = 'c4'", "parabolic_splines"]),
    "mpdata_iters": ({"passive_horizontal": "mpdata", "mpdata_iters": 0}, {},
                     ["mpdata_iters must be >= 1"]),
    "adv_isoneutral": ({"passive_posdef_limit": True},
                       {"NUMERICS_SETTINGS": {"adv_isoneutral": True}},
                       ["do not work with adv_isoneutral"]),
    "diag_trc": ({"passive_horizontal": "hsimt"}, {"DIAGNOSTICS_SETTINGS": {"diag_trc": True}},
                 ["do not work with adv_isoneutral"]),
    "do_upscale": ({"passive_horizontal": "mpdata"}, {"UPSCALE_SETTINGS": {"do_upscale": True}},
                   ["do not work with adv_isoneutral"]),
    "ts_mpdata": ({"active_horizontal": "mpdata"}, {},
                  ["active_horizontal = 'mpdata'", "passive_horizontal"]),
    "report_without_limiter": ({"posdef_report": True}, {},
                               ["posdef_report needs passive_posdef_limit"]),
    "cdr_lite_limiter": ({"passive_posdef_limit": True}, {"PARAM_SETTINGS": {"nt_cdr_dor": 1}},
                         ["CDR_LITE"]),
    "cdr_lite_mpdata": ({"passive_horizontal": "mpdata"}, {"PARAM_SETTINGS": {"nt_cdr_oae": 1}},
                        ["CDR_LITE"]),
    "u3_fade_monotone_adv_isoneutral": ({"u3_fade_monotone": True},
                                        {"NUMERICS_SETTINGS": {"adv_isoneutral": True}},
                                        ["u3_fade_monotone fades", "adv_isoneutral"]),
    "u3_fade_monotone_hsimt": ({"u3_fade_monotone": True, "passive_horizontal": "hsimt"}, {},
                               ["u3_fade_monotone limits every tracer and needs"]),
    "u3_fade_monotone_cdr_lite": ({"u3_fade_monotone": True}, {"PARAM_SETTINGS": {"nt_cdr_oae": 1}},
                                  ["u3_fade_monotone", "CDR_LITE"]),
    "u3_fade_monotone_do_upscale": ({"u3_fade_monotone": True},
                                    {"UPSCALE_SETTINGS": {"do_upscale": True}},
                                    ["u3_fade_monotone does not work with do_upscale"]),
    "u3_fade_monotone_check_alone": ({"u3_fade_monotone_check": 10}, {},
                                     ["u3_fade_monotone_check needs u3_fade_monotone"]),
    "u3_fade_monotone_check_negative": ({"u3_fade_monotone": True, "u3_fade_monotone_check": -1}, {},
                                        ["u3_fade_monotone_check must be >= 0"]),
}


@pytest.mark.parametrize("case", list(STOPS))
def test_rejected_settings(tmp_path, tadv_conf, input_dir, case):
    settings, other, messages = STOPS[case]
    nml = _with_settings(_marbl_nml(input_dir), settings)
    nml["TIME_STEPPING"]["ntimes"] = 1
    for group, values in other.items():
        nml.setdefault(group, {}).update(values)
    assert_run_rejected(tadv_conf, nml, tmp_path, ["TRACER_ADVECTION_SETTINGS", *messages],
                        label=case)
