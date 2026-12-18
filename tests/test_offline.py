"""Offline tracer mode (``OFFLINE_SETTINGS``, ``offline_step_mod.F90``) run end to end.

One online run with bulk surface forcing writes, every third step, the physics offline mode
reads (zeta, ubar, vbar, u, v, AKs, temp). Offline runs then advance two passive
tracers on it: ``passive_tracer1``, a smooth field with smooth boundary values (so
that water crosses the open boundaries carrying tracer), and ``passive_tracer2``,
uniform 1 with boundary values 1. Properties are checked, not hashes, so they keep
holding when later commits change the offline numerics at roundoff:

- the budgets close: every OFF-INV ``rel`` (tracer inventory against surface flux
  and boundary inflow) and OFF-VOL ``colres_max`` (column volume budget) are at
  roundoff, every step;
- a uniform tracer stays uniform without surface freshwater flux (constancy);
- with ``offline_bulk_frc`` the budget includes the rain and evaporation: ``colres_max``
  stays at roundoff only because the diagnosed free surface holds ``dt*(P - E)``;
- a restart is exact, with and without ``offline_bulk_frc``: N steps equal N/2 steps
  plus a restart for the rest, bit for bit in every history variable (``rho``
  included), with ``offline_reuse_physics`` at its default. The restart step is not a
  multiple of 3, where a bug in reading the next step's physics once showed. With
  ``offline_bulk_frc`` the SST is read, and it must not reach ``temp`` in the output
  or the restart file, or the restarted run's start-up density would differ;
- temp and salt are not stepped: every history record holds their start-up values;
- the CDR-LiTE edge export (``do_upscale``) is written and closes against the OFF-INV boundary
  term of the same tracer (``test_upscale_export_closes_boundary_budget``).

The test uses ``offline_zeta_mode = 'carry'``, where the inventory is exact and the
volume budget (``vol_resid``) closes. With ``offline_read_ts`` the saved salt is read
into the output, so a restart of such a run takes ``rho`` from the restart file's salt
(not tested here).
"""
import re
import subprocess
from pathlib import Path

import numpy as np
import pytest
import xarray as xr

from ._helpers import ROMSConfiguration, create_test_namelist_dict, join_output

ONLINE_DT = 40
# The offline dt differs from the online one (the physics is interpolated in time). With dt = 30 s and the
# restart at step 7, (start_time + (k-1)*dt)*sec2day + dt*sec2day != (start_time + k*dt)*sec2day as doubles
# (start_time = 3.156192e8 s, sec2day = 1/86400): the time a step reads its n+1 physics at ('current' with
# tdays set to n+1) differs in the last bit from tdays + dt*sec2day ('forward'). With dt = 40 the two
# are equal at every step, and a restart test cannot tell them apart.
DT = 30
NTIMES = 14        # offline steps
NHALF = 7          # the restart step: not a multiple of 3
PHYSICS_EVERY = 3  # online steps between the saved physics records, so that the offline steps interpolate in time
# online steps: the physics must reach a record strictly after the end of the offline run
ONLINE_NTIMES = PHYSICS_EVERY * (NTIMES * DT // (PHYSICS_EVERY * ONLINE_DT) + 1)
TOL = 1e-12
# History variables that a restart does not carry, found by running this test: omega, w and AKs at a run's
# first record hold the last step of the run that wrote the restart, which a restarted run has not made.
FIRST_RECORD_DIAGNOSTICS = {"omega", "w", "AKs"}
SIDES = ("west", "east", "south", "north")
INPUTS = ["example_input_boundary_forcing.nc", "example_input_bgc_initial_conditions.nc"]


def _smooth(shape_like: xr.DataArray, phase: float) -> np.ndarray:
    """A smooth field of the dimensions of ``shape_like``, between 0.6 and 1.4 and different at each
    record of its first dimension (the second dimension of a boundary variable is the level)."""
    shape = shape_like.shape
    grids = np.meshgrid(*[np.linspace(0, 1, n) for n in shape], indexing="ij")
    arg = sum((k + 1) * g for k, g in enumerate(grids[1:])) * 2.0
    return (1.0 + 0.4 * np.sin(arg + phase + grids[0] * 1.5)).astype(np.float32)


@pytest.fixture(scope="module")
def offline_conf(tmp_path_factory) -> ROMSConfiguration:
    """The physics build (no MARBL), compiled once: offline is a run-time setting."""
    conf = ROMSConfiguration(location=tmp_path_factory.mktemp("offline_build"))
    conf.compile()
    return conf


def _write_tracer_inputs(input_dir: Path, out: Path, smooth: tuple, uniform: tuple) -> Path:
    """The initial and boundary files of the suite with tracers added, partitioned as the suite runs:
    ``smooth`` tracers get a smooth field (phase 0 in the boundary file, 1 in the initial file), ``uniform``
    ones are 1 with boundary values 1."""
    params = create_test_namelist_dict(input_dir)["PARAM_SETTINGS"]
    layout = f"{params['np_xi']} {params['np_eta']}"
    for name in INPUTS:
        with xr.open_dataset(input_dir / name, decode_cf=False) as ds:
            ds = ds.load()
        if name == INPUTS[0]:
            for side in SIDES:
                template = ds[f"temp_{side}"]
                for tracer in smooth:
                    ds[f"{tracer}_{side}"] = (template.dims, _smooth(template, 0.0))
                for tracer in uniform:
                    ds[f"{tracer}_{side}"] = (template.dims, np.ones(template.shape, np.float32))
        else:
            template = ds["temp"]
            for tracer in smooth:
                ds[tracer] = (template.dims, _smooth(template, 1.0))
            for tracer in uniform:
                ds[tracer] = (template.dims, np.ones(template.shape, np.float32))
        ds.to_netcdf(out / name, format="NETCDF3_64BIT")
        subprocess.run(f"partit {layout} {name}", cwd=out, shell=True, check=True)
    return out


@pytest.fixture(scope="module")
def tracer_inputs(input_dir, tmp_path_factory) -> Path:
    """The initial and boundary files of the suite with two passive tracers added, partitioned as the suite runs."""
    return _write_tracer_inputs(
        input_dir, tmp_path_factory.mktemp("offline_inputs"), ("passive_tracer1",), ("passive_tracer2",)
    )


def _online_namelist(input_dir: Path) -> dict:
    nml = create_test_namelist_dict(input_dir)
    nml["TIME_STEPPING"].update(dt=ONLINE_DT, ntimes=ONLINE_NTIMES)
    nml["FORCING_FILES"]["frcfiles"] = [
        str(input_dir / "example_input_boundary_forcing.nc"),
        str(input_dir / "example_input_surface_forcing.nc"),
    ]
    nml["SURF_FRC_SETTINGS"]["surf_frc_type"] = "bulk"
    nml["BASIC_OUTPUT_SETTINGS"].update(
        wrt_file_his=True, output_period_his=PHYSICS_EVERY * ONLINE_DT,
        nrpf_his=ONLINE_NTIMES // PHYSICS_EVERY + 1
    )
    nml["TS_OUTPUT_SETTINGS"].update(wrt_temp=True, wrt_salt=True)
    return nml


@pytest.fixture(scope="module")
def physics(offline_conf, input_dir, tmp_path_factory) -> Path:
    """The saved physics: the online run's history, a record every PHYSICS_EVERY steps, as ``<dir>/roms_his.<date>.nc``."""
    run_dir = tmp_path_factory.mktemp("offline_online_run")
    offline_conf.run(_online_namelist(input_dir), cwd=run_dir)
    his = sorted(run_dir.glob("roms_his.*.0.nc"))
    assert len(his) == 1, "the online history must be one file"
    joined = join_output(run_dir, his[0].name[: -len(".0.nc")])
    with xr.open_dataset(joined, decode_cf=False) as ds:
        assert ds.sizes["time"] == ONLINE_NTIMES // PHYSICS_EVERY + 1
        for var in ("zeta", "ubar", "vbar", "u", "v", "AKs", "temp"):
            assert var in ds, f"the online history has no {var}"
    return joined


def _offline_namelist(input_dir, tracer_inputs, physics, bulk: bool, **offline) -> dict:
    nml = _online_namelist(input_dir)
    nml["TIME_STEPPING"].update(dt=DT, ntimes=NTIMES, ninfo=1)
    nml["PARAM_SETTINGS"]["nt_passive"] = 2
    nml["INITIAL_CONDITIONS"]["inifile"] = str(tracer_inputs / INPUTS[1])
    nml["FORCING_FILES"]["frcfiles"] = [
        str(tracer_inputs / INPUTS[0]),
        str(input_dir / "example_input_surface_forcing.nc"),
        str(physics),
    ]
    nml["BASIC_OUTPUT_SETTINGS"].update(
        wrt_Akt=False, wrt_avg_Akt=False, output_period_his=DT, nrpf_his=NHALF,
        wrt_file_rst=True, output_period_rst=NHALF * DT,
    )
    nml["OFFLINE_SETTINGS"] = {
        "offline": True, "offline_zeta_mode": "carry", "offline_bulk_frc": bulk, **offline,
    }
    return nml


def _number(text: str) -> float:
    """A Fortran ES number; with a three-digit exponent the E is dropped (1.000-100)."""
    return float(re.sub(r"(\d)([-+]\d{3})$", r"\1E\2", text))


def _budget(output: str) -> dict:
    """The OFF-VOL and OFF-INV lines of a run's log: ``{"colres_max": [...], "vol_resid": [...], "vol": [...],
    "rel": {tracer: [...]}, "pe_vol": [...]}``."""
    num = r"([-+0-9.EeD]+)"
    colres = [_number(m) for m in re.findall(rf"OFF-VOL .*?colres_max=\s*{num}", output)]
    vol_resid = [_number(m) for m in re.findall(rf"OFF-VOL .*?vol_resid=\s*{num}", output)]
    vol = [_number(m) for m in re.findall(rf"OFF-VOL .*? vol=\s*{num}", output)]
    pe_vol = [_number(m) for m in re.findall(rf"OFF-VOL .*?pe_vol=\s*{num}", output)]
    rel: dict[str, list] = {}
    for name, value in re.findall(rf"OFF-INV .*? trc=(\S+) .*? rel=\s*{num}", output):
        rel.setdefault(name, []).append(_number(value))
    return {"colres_max": colres, "vol_resid": vol_resid, "vol": vol, "rel": rel, "pe_vol": pe_vol}


def _assert_budget_closes(output: str, bulk: bool):
    budget = _budget(output)
    # a line at every step: the budget cannot close by not being printed
    assert len(budget["colres_max"]) >= NTIMES, "OFF-VOL lines missing"
    assert max(budget["colres_max"]) <= TOL, f"OFF-VOL colres_max {max(budget['colres_max'])}"
    # the domain volume closes against the boundary, river and P - E volume
    assert len(budget["vol_resid"]) == len(budget["vol"]) == len(budget["colres_max"])
    worst = max(abs(r) / v for r, v in zip(budget["vol_resid"], budget["vol"]))
    assert worst <= TOL, f"OFF-VOL |vol_resid|/vol {worst}"
    assert sorted(budget["rel"]) == ["passive_tracer1", "passive_tracer2"]
    for name, values in budget["rel"].items():
        assert len(values) >= NTIMES, f"OFF-INV lines of {name} missing"
        assert max(abs(v) for v in values) <= TOL, f"OFF-INV rel of {name}: {max(map(abs, values))}"
    # with bulk forcing the budget must have had a P - E to close
    pe = max(abs(v) for v in budget["pe_vol"])
    assert (pe > 0) == bulk, f"pe_vol {pe} with offline_bulk_frc = {bulk}"


@pytest.fixture(scope="module")
def offline_runs(offline_conf, input_dir, tracer_inputs, physics, tmp_path_factory) -> dict:
    """The full offline run (with its restart at step NHALF), the run restarted from that restart, and
    the same pair with offline_bulk_frc: ``{name: {"dir": run directory, "log": its output}}``."""
    runs = {}

    def do(name, nml):
        run_dir = tmp_path_factory.mktemp(f"offline_{name}")
        log = offline_conf.run(nml, cwd=run_dir, capture_output=True)
        runs[name] = {"dir": run_dir, "log": log}

    for prefix, bulk in (("", False), ("bulk_", True)):
        do(f"{prefix}full", _offline_namelist(input_dir, tracer_inputs, physics, bulk=bulk))
        first_rst = sorted(runs[f"{prefix}full"]["dir"].glob("roms_rst.*.0.nc"))[0]
        nml = _offline_namelist(input_dir, tracer_inputs, physics, bulk=bulk)
        nml["INITIAL_CONDITIONS"]["inifile"] = str(first_rst.parent / (first_rst.name[: -len(".0.nc")] + ".nc"))
        nml["TIME_STEPPING"]["ntimes"] = NTIMES - NHALF
        do(f"{prefix}restarted", nml)
    return runs


def _history(run_dir: Path) -> xr.Dataset:
    """The joined history files of a run (NHALF records each, to divide the restart period), as one dataset
    in time order."""
    parts = []
    for p in sorted(run_dir.glob("roms_his.*.0.nc")):
        with xr.open_dataset(join_output(run_dir, p.name[: -len(".0.nc")]), decode_cf=False) as ds:
            parts.append(ds.load())
    return xr.concat(parts, dim="time", data_vars="minimal", coords="minimal", compat="override")


def test_budget_closes(offline_runs):
    """Tracer inventory and column volume close to roundoff at every step."""
    _assert_budget_closes(offline_runs["full"]["log"], bulk=False)


def test_budget_closes_with_rain_and_evaporation(offline_runs):
    """With offline_bulk_frc the diagnosed free surface includes dt*(P - E), so the volume
    budget (which counts it) still closes, and so does the tracer inventory."""
    _assert_budget_closes(offline_runs["bulk_full"]["log"], bulk=True)


def test_uniform_tracer_stays_uniform(offline_runs, input_dir):
    """A tracer that is 1 everywhere, with boundary values 1 and no freshwater flux, stays 1."""
    his = _history(offline_runs["full"]["dir"])
    with xr.open_dataset(input_dir / "example_input_grid.nc") as grid:
        mask = grid["mask_rho"].values > 0
    tracer = his["passive_tracer2"].values
    assert tracer.shape[0] == NTIMES + 1
    wet = np.broadcast_to(mask, tracer.shape[:1] + (1,) + mask.shape)
    wet = np.broadcast_to(wet, tracer.shape)
    assert np.abs(tracer - 1.0)[wet].max() <= TOL
    # the other tracer did move, so the run advanced something
    moved = np.abs(his["passive_tracer1"].values[-1] - his["passive_tracer1"].values[0])
    assert moved[wet[-1]].max() > 1e-4


def test_restart_read_time_rounds_apart(input_dir):
    """The restart test can only tell the n+1 read time from the next step's n time if they differ as
    doubles at the restart step, for the start time of this run. If the inputs change so that they no
    longer do, change DT."""
    with xr.open_dataset(input_dir / INPUTS[1], decode_cf=False) as ini:
        start = float(np.ravel(ini["ocean_time"].values)[0])
    sec2day = 1 / 86400
    step_n1 = ((start + (NHALF - 1) * DT) * sec2day) + DT * sec2day   # tdays + dt*sec2day ('forward')
    next_n = (start + NHALF * DT) * sec2day                           # what the next step computes at n
    assert step_n1 != next_n, f"start time {start}: the read times agree, the restart test cannot see the bug"


@pytest.mark.parametrize("prefix", ["", "bulk_"], ids=["no_bulk_frc", "bulk_frc"])
def test_restart_is_exact(offline_runs, prefix):
    """N steps equal N/2 steps plus a restart for the rest, bit for bit, in every history variable that
    is model state (all but FIRST_RECORD_DIAGNOSTICS at the restart record), rho included: offline does
    not step temp and salt, so every record, and the restart, must carry their start-up values."""
    full = _history(offline_runs[f"{prefix}full"]["dir"])
    restarted = _history(offline_runs[f"{prefix}restarted"]["dir"])
    times_full = full["ocean_time"].values
    times_restarted = restarted["ocean_time"].values
    assert times_restarted[0] == NHALF * DT + times_full[0]
    common = [(i, int(np.flatnonzero(times_full == t)[0])) for i, t in enumerate(times_restarted)]
    assert len(common) == NTIMES - NHALF + 1
    variables = [
        v for v in restarted.data_vars
        if restarted[v].dims and restarted[v].dims[0] == "time" and v != "time_step"
    ]
    assert "passive_tracer1" in variables and "zeta" in variables
    differ = []
    for v in variables:
        for ir, jf in common:
            if ir == 0 and v in FIRST_RECORD_DIAGNOSTICS:
                continue
            if not np.array_equal(restarted[v].values[ir], full[v].values[jf]):
                differ.append((v, float(times_restarted[ir])))
    assert differ == [], f"restart differs from the continuous run in {differ[:10]}"


@pytest.mark.parametrize("name", ["full", "bulk_full"])
def test_temp_and_salt_keep_their_start_up_values(offline_runs, name):
    """Offline steps neither temp nor salt, and these runs read no salt (and with offline_bulk_frc the SST
    stays out of temp): every history record holds the start-up values (not, every other record, the untouched
    second time slot, or the read SST)."""
    his = _history(offline_runs[name]["dir"])
    for v in ("temp", "salt"):
        first = his[v].values[0]
        assert np.abs(first).max() > 0
        for rec in range(1, his.sizes["time"]):
            assert np.array_equal(his[v].values[rec], first), f"{v} at record {rec} differs from the start-up values"


# ---- CDR-LiTE edge export (do_upscale) --------------------------------------------------------------------
CDR_TRACERS = ("CDR_OAE_ALK1", "CDR_OAE_DIC1")
SENSITIVITY = "carbonate_sensitivity.nc"


@pytest.fixture(scope="module")
def cdr_inputs(input_dir, tmp_path_factory) -> Path:
    """The initial and boundary files with the two CDR_LITE tracers of ``nt_cdr_oae = 1``: ALK1 smooth, DIC1 uniform."""
    out = _write_tracer_inputs(
        input_dir, tmp_path_factory.mktemp("offline_cdr_inputs"), (CDR_TRACERS[0],), (CDR_TRACERS[1],)
    )
    # CDR_LITE tracers read the carbonate sensitivities of their air-sea CO2 flux from frcfiles. Zero marks a
    # missing record (no gas exchange), which keeps the surface flux out of the budget; the records bracket the run
    with xr.open_dataset(input_dir / "example_input_grid.nc") as grid:
        shape = (2, *grid["mask_rho"].shape)
    ds = xr.Dataset()
    for name in ("ddic_dco2", "ddic_dalk"):
        ds[f"{name}_time"] = (f"{name}_time", np.array([3600.0, 3700.0]), {"units": "days since 2000-01-01"})
        ds[name] = ((f"{name}_time", "eta_rho", "xi_rho"), np.zeros(shape))
    ds.to_netcdf(out / SENSITIVITY, format="NETCDF3_64BIT")
    params = create_test_namelist_dict(input_dir)["PARAM_SETTINGS"]
    subprocess.run(f"partit {params['np_xi']} {params['np_eta']} {SENSITIVITY}", cwd=out, shell=True, check=True)
    return out


@pytest.fixture(scope="module")
def upscale_run(offline_conf, input_dir, cdr_inputs, physics, tmp_path_factory) -> dict:
    """An offline run of the two CDR_LITE tracers with ``do_upscale``, one ``_uscl`` record per step, and a
    boundary sponge on the tracers strong enough that much of what leaves goes by mixing (as in
    test_upscaling.py; ALK1 only, DIC1 is uniform and has no mixing flux): ``{"dir": run directory, "log": its output}``."""
    nml = _offline_namelist(input_dir, cdr_inputs, physics, bulk=False)
    nml["PARAM_SETTINGS"].update(nt_passive=0, nt_cdr_oae=1)
    nml["INITIAL_CONDITIONS"]["inifile"] = str(cdr_inputs / INPUTS[1])
    nml["FORCING_FILES"]["frcfiles"][0] = str(cdr_inputs / INPUTS[0])
    nml["FORCING_FILES"]["frcfiles"].append(str(cdr_inputs / SENSITIVITY))
    nml["V_SPONGE_SETTINGS"]["v_sponge"] = 400.0
    nml["UPSCALE_SETTINGS"].update(do_upscale=True, output_period_upscale=DT, nrpf_upscale=NHALF)  # divides the restart period
    run_dir = tmp_path_factory.mktemp("offline_upscale")
    log = offline_conf.run(nml, cwd=run_dir, capture_output=True)
    return {"dir": run_dir, "log": log}


def _upscale_export(run_dir: Path, tracer: str) -> tuple:
    """The outward export of ``tracer`` through all open sides, integrated over the run; the sum of the
    absolute side totals; and the first ``avg_begin_time`` and last ``avg_end_time``. Each ``_uscl`` record
    averages one window, ``[avg_begin_time, avg_end_time]``, of the per-step boundary rates. Serial I/O writes
    one file per boundary rank, each with the sides of its own tile."""
    total = 0.0
    scale = 0.0
    sides_seen = set()
    begins, ends = [], []
    for piece in sorted(run_dir.glob("roms_uscl.*.nc")):
        with xr.open_dataset(piece, decode_times=False, decode_timedelta=False) as ds:
            begin, end = ds["avg_begin_time"].values, ds["avg_end_time"].values
            length = end - begin
            np.testing.assert_allclose(length, DT, rtol=0, atol=1e-6)  # one step per record
            begins.append(begin.min())
            ends.append(end.max())
            for side in SIDES:
                if f"{tracer}_add_{side}" not in ds:
                    continue
                per_record = ds[f"{tracer}_add_{side}"].values.reshape(len(length), -1).sum(axis=1)
                total += float(np.sum(per_record * length))
                scale += float(np.sum(np.abs(per_record) * length))
                sides_seen.add(side)
    assert sides_seen == set(SIDES)
    return total, scale, min(begins), max(ends)


def _final_inventory_change(output: str, tracer: str) -> float:
    """``inv - inv0`` of the last OFF-INV line of ``tracer``, which is the net inflow through the open-boundary,
    river and wet/dry faces (``bry``) when the surface, gas and source terms are zero, as they are in this run;
    inventories print 13 digits, ``bry`` only 7."""
    num = r"([-+0-9.EeD]+)"
    lines = re.findall(
        rf"OFF-INV .*? trc={tracer} inv=\s*{num} inv0=\s*{num} surf=\s*{num} gas=\s*{num} bry=.*? src=\s*{num}",
        output,
    )
    assert len(lines) >= NTIMES, f"OFF-INV lines of {tracer} missing"
    inv, inv0, surf, gas, src = map(_number, lines[-1])
    assert surf == gas == src == 0.0, "the run was to have no surface, gas or source term"
    return inv - inv0


@pytest.mark.parametrize("tracer", CDR_TRACERS)
def test_upscale_export_closes_boundary_budget(upscale_run, input_dir, tracer):
    """What the ``_uscl`` file exports of a CDR_LITE tracer, integrated over the run, is minus the inventory
    change of that tracer (its OFF-INV ``inv - inv0``, which is the ``bry`` term here).

    The faces are the same: the test run has no river, and its interior land has no flux, so the faces the
    budget counts (open-boundary and wet/dry faces, which ``offline_acc_bry_flux`` takes in step3d_t and t3dmix)
    carry flux only where ``wrt_upscale`` exports it (step3d_t's ``calc_forcing_rates`` and the
    ``add_mixing_rates`` calls), outward instead of inward. They agree to about 1e-9 (the sums differ in
    order, the log prints the inventories to 13 digits).
    Only ALK1 tests the mixing part: DIC1 is uniform (1, with boundary values 1), so its mixing flux is zero.
    A missing ``wrt_upscale`` call, one before ``t3dmix`` (the mixing flux of the step is lost: ALK1 fails) or
    one after ``time`` advances breaks it: every window is then labelled one step late, which the first
    ``avg_begin_time`` and last ``avg_end_time`` checks catch."""
    assert sorted(upscale_run["dir"].glob("roms_uscl.*.nc")), "no _uscl file written"
    export, scale, first_begin, last_end = _upscale_export(upscale_run["dir"], tracer)
    change = _final_inventory_change(upscale_run["log"], tracer)
    assert scale > 0 and abs(change) > 0, "nothing crossed the boundary: the test cannot see an error"
    # the windows run from the start of the run to its end, not one step later
    with xr.open_dataset(input_dir / INPUTS[1], decode_cf=False) as ini:
        start = float(np.ravel(ini["ocean_time"].values)[0])
    assert first_begin == start, f"first window begins at {first_begin}, the run at {start}"
    assert last_end == start + NTIMES * DT, f"last window ends at {last_end}, the run at {start + NTIMES * DT}"
    np.testing.assert_allclose(export, -change, rtol=0, atol=1e-7 * scale)
