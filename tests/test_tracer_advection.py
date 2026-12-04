"""Per-tracer advection schemes and the positivity limiter (TRACER_ADVECTION_SETTINGS).

One MARBL build serves every test. ``test_scheme_reference`` runs the realistic
MARBL case of test_bgc.py with each scheme on every BGC tracer and checks it
against the reference hashes. The other tests need no references: they compare
runs with each other or check the output directly.

- An empty group and no group give the same output (the default scheme is
  untouched), and the settings record names the lists.
- Each scheme gives the same output on one rank as on 2 x 2, which checks the
  halo exchanges of the limiting factor and of the MPDATA/HSIMT stencils.
- Positivity: a physics-only run with a passive tracer that is zero over part of
  the domain and jumps to one at a front. The default scheme makes it negative
  there; with the limiter it stays non-negative, through advection and lateral
  diffusion. MARBL is off, because its own tendencies can make tracers negative.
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
    ROMSConfiguration,
    assert_run_rejected,
    create_test_namelist_dict,
    get_summary_value,
)
from .test_bgc import _marbl_nml

GROUP = "TRACER_ADVECTION_SETTINGS"

# name: settings of TRACER_ADVECTION_SETTINGS
SCHEMES = {
    "hsimt": {"hsimt_tracers": "ALL_BGC"},
    "mpdata": {"mpdata_tracers": "ALL_BGC"},
    "mpdata_plain": {"mpdata_tracers": "ALL_BGC", "mpdata_plain": True, "mpdata_iters": 2},
    "posdef_limit": {"posdef_limit_tracers": "ALL_BGC"},
    "mpdata_posdef_limit": {"mpdata_tracers": "ALL_BGC", "posdef_limit_tracers": "ALL_BGC"},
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
    """Each scheme on ALL_BGC in the realistic MARBL case, against its reference."""
    tadv_conf.run(_with_settings(_marbl_nml(input_dir), SCHEMES[name]), cwd=tmp_path)
    out = _outputs(tmp_path)
    assert_output_matches_reference(
        reference_results, f"tracer_adv_{name}",
        {"physics": out["roms_his"], "bgc": out["roms_bgc"]},
    )


def test_empty_group_is_no_group(tmp_path, tadv_conf, input_dir):
    """The template's group with empty lists changes nothing; listing tracers is
    recorded in the output's settings attribute."""
    runs = {}
    for label in ("empty", "absent", "listed"):
        run_dir = tmp_path / label
        run_dir.mkdir()
        nml = _marbl_nml(input_dir)
        nml["TIME_STEPPING"]["ntimes"] = 4
        if label == "absent":
            del nml[GROUP]
        elif label == "listed":
            _with_settings(nml, {"posdef_limit_tracers": ["NO3", "spChl"]})
        tadv_conf.run(nml, cwd=run_dir)
        runs[label] = _outputs(run_dir)
    for prefix in ("roms_his", "roms_bgc"):
        assert _hashes(runs["empty"][prefix]) == _hashes(runs["absent"][prefix]), prefix
    with xr.open_dataset(runs["listed"]["roms_his"].path) as ds:
        settings = ds.attrs["settings"]
    assert "posdef_limit_tracers='NO3,spChl'" in settings
    assert "mpdata_tracers=''" in settings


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


@pytest.mark.parametrize("name", ["hsimt", "mpdata", "posdef_limit", "mpdata_posdef_limit"])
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
        ds["passive_tracer1"] = xr.where(ds["temp"] > threshold, 1.0, 0.0).astype("f8")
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
                                 {"posdef_limit_tracers": "passive_tracer1"})
    assert default_min < 0, f"the default scheme should undershoot here (min {default_min})"
    assert limited_min >= 0, f"the limited tracer went negative (min {limited_min})"


# case: (settings, other namelist changes, stable substrings of the message)
STOPS = {
    "unknown_tracer": ({"posdef_limit_tracers": "NOT_A_TRACER"}, {}, ["NOT_A_TRACER"]),
    "both_schemes": ({"mpdata_tracers": "NO3", "hsimt_tracers": "NO3"}, {},
                     ["NO3", "mpdata_tracers", "hsimt_tracers"]),
    "mpdata_iters": ({"mpdata_tracers": "NO3", "mpdata_iters": 0}, {},
                     ["mpdata_iters must be >= 1"]),
    "adv_isoneutral": ({"posdef_limit_tracers": "NO3"},
                       {"NUMERICS_SETTINGS": {"adv_isoneutral": True}},
                       ["do not work with adv_isoneutral"]),
    "diag_trc": ({"hsimt_tracers": "NO3"}, {"DIAGNOSTICS_SETTINGS": {"diag_trc": True}},
                 ["do not work with adv_isoneutral"]),
    "do_upscale": ({"mpdata_tracers": "NO3"}, {"UPSCALE_SETTINGS": {"do_upscale": True}},
                   ["do not work with adv_isoneutral"]),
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
