"""Tracer advection schemes and the positivity limiter (TRACER_ADVECTION_SETTINGS),
chosen for temperature and salinity (ts_*) and for the BGC tracers (bgc_*).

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
  limiter, which acts here except under the monotone HSIMT.
- The limiter diagnostics (posdef_report, posdef_output_3d, wimp_output_3d)
  leave the model output bit-identical and write sensible means to
  <root>_posdef.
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
    "hsimt": {"bgc_horizontal": "hsimt"},
    "mpdata": {"bgc_horizontal": "mpdata"},
    "mpdata_plain": {"bgc_horizontal": "mpdata", "mpdata_plain": True, "mpdata_iters": 2},
    "posdef_limit": {"bgc_posdef_limit": True},
    "mpdata_posdef_limit": {"bgc_horizontal": "mpdata", "bgc_posdef_limit": True},
    "c4": {"ts_vertical": "c4", "bgc_vertical": "c4"},
    "ts_hsimt": {"ts_horizontal": "hsimt"},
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
            _with_settings(nml, {"bgc_posdef_limit": True, "bgc_vertical": "C4"})
        tadv_conf.run(nml, cwd=run_dir)
        runs[label] = _outputs(run_dir)
    for prefix in ("roms_his", "roms_bgc"):
        assert _hashes(runs["empty"][prefix]) == _hashes(runs["absent"][prefix]), prefix
    with xr.open_dataset(runs["listed"]["roms_his"].path) as ds:
        settings = ds.attrs["settings"]
    assert "bgc_posdef_limit=.true." in settings
    assert "bgc_vertical='c4'" in settings
    assert "ts_horizontal='u3'" in settings


def _variable_hashes(conf, nml: dict, run_dir: Path) -> dict:
    """{variable: sha256} over the history and BGC outputs of a short run."""
    run_dir.mkdir()
    conf.run(nml, cwd=run_dir)  # 10 steps, history every 5
    return {f"{p}:{v}": h for p, s in _outputs(run_dir).items() for v, h in _hashes(s).items()}


def test_vertical_choices(tmp_path, tadv_conf, input_dir):
    """'spline' for both blocks is parabolic_splines = .true., bit for bit, and
    differs from the default; 'c4' on the BGC block changes the BGC tracers, and on
    temperature and salinity changes them."""
    base = _variable_hashes(tadv_conf, _marbl_nml(input_dir), tmp_path / "u3")
    nml = _marbl_nml(input_dir)
    nml.setdefault("NUMERICS_SETTINGS", {})["parabolic_splines"] = True
    global_spline = _variable_hashes(tadv_conf, nml, tmp_path / "parabolic_splines")
    block_spline = _variable_hashes(
        tadv_conf, _with_settings(_marbl_nml(input_dir), {"ts_vertical": "spline", "bgc_vertical": "spline"}),
        tmp_path / "spline")
    bgc_c4 = _variable_hashes(tadv_conf, _with_settings(_marbl_nml(input_dir), {"bgc_vertical": "c4"}),
                              tmp_path / "bgc_c4")
    ts_c4 = _variable_hashes(tadv_conf, _with_settings(_marbl_nml(input_dir), {"ts_vertical": "c4"}),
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


@pytest.mark.parametrize("name", ["hsimt", "mpdata", "posdef_limit", "mpdata_posdef_limit", "ts_hsimt"])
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
        nml = _with_settings(_marbl_nml(input_dir), SCHEMES[name])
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


def _front_minimum(tadv_conf, input_dir, run_dir: Path, settings: dict) -> float:
    run_dir.mkdir()
    nml = create_test_namelist_dict(input_dir)  # physics only: use_marbl = .false.
    nml["PARAM_SETTINGS"]["nt_passive"] = 1
    nml["INITIAL_CONDITIONS"]["inifile"] = str(_front_ini(input_dir, run_dir))
    nml["TS_OUTPUT_SETTINGS"]["wrt_passive"] = True
    nml["TIME_STEPPING"]["ntimes"] = 40
    nml["BASIC_OUTPUT_SETTINGS"]["output_period_his"] = 400
    nml["HORIZONTAL_MIXING_SETTINGS"]["tnu2"] = [0.0, 0.0, 50.0]  # lateral diffusion of the passive tracer
    _with_settings(nml, settings)
    tadv_conf.run(nml, cwd=run_dir)
    summary = get_summary_value(run_dir, prefix="roms_his.20100101000000")
    with xr.open_dataset(summary.path) as ds:
        return float(ds["passive_tracer1"].min())


def test_limiter_keeps_tracer_non_negative(tmp_path, tadv_conf, input_dir):
    """The default scheme undershoots below zero at the fronts; the limiter does
    not, with lateral diffusion on as well."""
    default_min = _front_minimum(tadv_conf, input_dir, tmp_path / "default", {})
    limited_min = _front_minimum(tadv_conf, input_dir, tmp_path / "limited",
                                 {"bgc_posdef_limit": True})
    assert default_min < 0, f"the default scheme should undershoot here (min {default_min})"
    assert limited_min >= 0, f"the limited tracer went negative (min {limited_min})"


def test_limiter_diagnostics(tmp_path, tadv_conf, input_dir):
    """The diagnostics only read the limiter's factor: the history and BGC output
    are bit-identical with them on, and <root>_posdef holds fractions in [0, 1],
    with limiting where the MARBL case starts with empty cells."""
    limited = {"bgc_posdef_limit": True}
    diags = {**limited, "posdef_report": True, "posdef_output_3d": True,
             "output_period_posdef": 100, "wimp_output_3d": True,
             "posdef_output_tracers": ["NO3", "spChl", "Fe"]}
    off = _variable_hashes(tadv_conf, _with_settings(_marbl_nml(input_dir), limited),
                           tmp_path / "off")
    on = _variable_hashes(tadv_conf, _with_settings(_marbl_nml(input_dir), diags),
                          tmp_path / "on")
    assert on == off
    pieces = sorted((tmp_path / "on").glob("roms_posdef.*.?.nc"))
    assert pieces, "no <root>_posdef file"
    prefix = pieces[0].name.rsplit(".", 2)[0]
    path = get_summary_value(tmp_path / "on", prefix=prefix).path
    with xr.open_dataset(path) as ds:
        assert ds.sizes["time"] == 2  # 10 steps of 20 s, a record every 100 s
        names = [f"{t}{s}" for t in ("NO3", "spChl", "Fe")
                 for s in ("_limfrac", "_lim1mR", "_limempty")] + ["wimp_frac", "wimp_on"]
        for name in names:
            values = ds[name].values
            assert np.all((values >= 0) & (values <= 1)), name
        # The test case starts with empty spChl cells, which the limiter stops
        # (R = 0); NO3 and Fe are not limited in 10 steps, and the implicit
        # vertical advection does not switch on here.
        assert float(ds["spChl_limfrac"].max()) > 0
        assert float(ds["spChl_limempty"].max()) > 0
        for t in ("NO3", "spChl", "Fe"):
            assert np.all(ds[f"{t}_lim1mR"].values <= ds[f"{t}_limfrac"].values), t


# name: settings of the conservation test (the limiter acts on the passive tracers)
BOX_SCHEMES = {
    "default": {},
    "posdef_limit": {"bgc_posdef_limit": True},
    "c4_posdef_limit": {"bgc_vertical": "c4", "bgc_posdef_limit": True},
    "hsimt": {"bgc_horizontal": "hsimt"},
    "hsimt_posdef_limit": {"bgc_horizontal": "hsimt", "bgc_posdef_limit": True},
    "mpdata": {"bgc_horizontal": "mpdata"},
    "mpdata_posdef_limit": {"bgc_horizontal": "mpdata", "bgc_posdef_limit": True},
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
    (tracers) and the random output (Hz) written at the same steps."""
    his = join_output(run_dir, sorted({p.name.rsplit(".", 2)[0] for p in run_dir.glob("roms_his.*.0.nc")})[0])
    rnd = join_output(run_dir, sorted({p.name.rsplit(".", 2)[0] for p in run_dir.glob("roms_rnd.*.0.nc")})[0])
    with xr.open_dataset(his, decode_times=False) as h, xr.open_dataset(rnd, decode_times=False) as r:
        hz = r["Hz"].values[:, :, 1:-1, 1:-1]  # interior cells; the area is the same everywhere
        out = {}
        for n in range(1, N_PASSIVE + 1):
            c = h[f"passive_tracer{n}"].values[-hz.shape[0]:, :, 1:-1, 1:-1]
            out[n] = (hz * c).sum(axis=(1, 2, 3))
            out[f"min{n}"] = float(c.min())
    return out


@pytest.mark.parametrize("name", list(BOX_SCHEMES))
def test_box_conservation(tmp_path, box_conf, input_dir, name):
    """Closed box, CDR releases driving the flow (their water carries no passive
    tracer), lateral diffusion on: the passive inventories stay constant to roundoff,
    and with the limiter the tracers stay non-negative and the limiter acts
    (except with HSIMT, which needs it nowhere). The default scheme takes one of the
    tracers below zero here, so the box tests the limiter where it matters."""
    cdr_file = _write_box_cdr_file(tmp_path, n_tracers=2 + N_PASSIVE)
    nml = box_namelist(input_dir, cdr_file)
    nml["PARAM_SETTINGS"]["nt_passive"] = N_PASSIVE
    nml["TS_OUTPUT_SETTINGS"]["wrt_passive"] = True
    nml["HORIZONTAL_MIXING_SETTINGS"]["tnu2"] = [0.0, 0.0] + [20.0] * N_PASSIVE
    period = NSTEPS // 4 * DT
    nml["BASIC_OUTPUT_SETTINGS"].update({"output_period_his": period, "nrpf_his": 10})
    nml["RANDOM_OUTPUT_SETTINGS"] = {"do_random": True, "output_period_random": period,
                                     "nrpf_random": 10}
    settings = dict(BOX_SCHEMES[name])
    if settings.get("bgc_posdef_limit"):
        settings.update({"posdef_output_3d": True, "output_period_posdef": NSTEPS * DT,
                         "posdef_output_tracers": [f"passive_tracer{n}" for n in range(1, N_PASSIVE + 1)]})
    _with_settings(nml, settings)
    box_conf.run(nml, cwd=tmp_path)

    inv = _inventories(tmp_path)
    for n in range(1, N_PASSIVE + 1):
        rel = np.abs(inv[n] / inv[n][0] - 1.0).max()
        assert rel < 1e-12, f"passive_tracer{n}: inventory changed by {rel:.2e} (relative)"
    if name == "default":
        assert min(inv[f"min{n}"] for n in range(1, N_PASSIVE + 1)) < 0.0, "no undershoot to test"
    if settings.get("bgc_posdef_limit"):
        assert min(inv[f"min{n}"] for n in range(1, N_PASSIVE + 1)) >= 0.0
        pdef = join_output(tmp_path, sorted({p.name.rsplit(".", 2)[0]
                                             for p in tmp_path.glob("roms_posdef.*.0.nc")})[0])
        with xr.open_dataset(pdef, decode_times=False) as ds:
            acted = float(ds["passive_tracer1_limfrac"].max()) > 0
        # HSIMT is monotone: it never draws a cell below zero, so the limiter idles
        assert acted == (settings.get("bgc_horizontal") != "hsimt"), f"limiter acted: {acted}"


# case: (settings, other namelist changes, stable substrings of the message)
STOPS = {
    "unknown_horizontal": ({"bgc_horizontal": "weno"}, {}, ["bgc_horizontal = 'weno'"]),
    "unknown_vertical": ({"ts_vertical": "quick"}, {}, ["ts_vertical = 'quick'"]),
    "hsimt_with_vertical": ({"bgc_horizontal": "hsimt", "bgc_vertical": "c4"}, {},
                            ["bgc_horizontal = 'hsimt'", "advects vertically"]),
    "c4_with_parabolic_splines": ({"ts_vertical": "c4"},
                                  {"NUMERICS_SETTINGS": {"parabolic_splines": True}},
                                  ["ts_vertical = 'c4'", "parabolic_splines"]),
    "mpdata_iters": ({"bgc_horizontal": "mpdata", "mpdata_iters": 0}, {},
                     ["mpdata_iters must be >= 1"]),
    "adv_isoneutral": ({"bgc_posdef_limit": True},
                       {"NUMERICS_SETTINGS": {"adv_isoneutral": True}},
                       ["do not work with adv_isoneutral"]),
    "diag_trc": ({"bgc_horizontal": "hsimt"}, {"DIAGNOSTICS_SETTINGS": {"diag_trc": True}},
                 ["do not work with adv_isoneutral"]),
    "do_upscale": ({"bgc_horizontal": "mpdata"}, {"UPSCALE_SETTINGS": {"do_upscale": True}},
                   ["do not work with adv_isoneutral"]),
    "ts_mpdata": ({"ts_horizontal": "mpdata"}, {},
                  ["ts_horizontal = 'mpdata'", "bgc_horizontal"]),
    "report_without_limiter": ({"posdef_report": True}, {},
                               ["posdef_report and posdef_output_3d need bgc_posdef_limit"]),
    "output_unknown_tracer": ({"bgc_posdef_limit": True, "posdef_output_3d": True,
                               "posdef_output_tracers": ["XYZ"]}, {},
                              ["unknown tracer 'XYZ' in posdef_output_tracers"]),
    "output_temperature": ({"bgc_posdef_limit": True, "posdef_output_3d": True,
                            "posdef_output_tracers": ["temp"]}, {},
                           ["'temp' is not limited"]),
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
