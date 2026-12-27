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
- with ``offline_read_swflx`` the saved P - E (``swflx``, linear in time at the step midpoint) is what the driver adds:
  ``pe_vol`` is the exact sum of ``dt*swflx*area``, the free surface differs from the run without P - E by the time
  integral of the saved ``swflx``, the budget closes and the restart is exact (``SWFLX_*``);
- the checks of the saved ``swflx`` (units, coverage of the run) and of the flux correction file's ``swflx_source`` stop a
  run that would use the wrong P - E, and let the matching one through;
- temp and salt are not stepped: every history record holds their start-up values;
- offline reproduces online (pytest size: a small box, 20 minutes; not the 24 h regional comparison of the port plan):
  the tracers of an online run, stepped offline on the physics that run saved every step, keep a mass-weighted skill
  of 99.999 % (same time step) at every record, 99.97 % with another offline time step; tracer 1 carries a boundary
  signal that changes during the run (``test_offline_reproduces_online``);
- the exact replay (``offline_read_step_fields``): the tracers of an online run that wrote the per-step fluxes and
  diffusivities (``wrt_offline_step``), stepped offline on physics thinned to every third step plus those files,
  equal the online tracers to roundoff, per-rank and with PIO; without the read they do not (``test_exact_replay``),
  and the run stops when the per-step file lacks the record of a step;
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

from ._helpers import ROMSConfiguration, assert_run_rejected, create_test_namelist_dict, join_output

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


def _patch(shape_like: xr.DataArray) -> np.ndarray:
    """A Gaussian patch (0 at the edges, 1 at its centre, in the upper levels of the western half) of the
    dimensions of ``shape_like`` (time, level, eta, xi): a field with gradients that starts from zero."""
    t, k, j, i = np.meshgrid(*[np.linspace(0, 1, n) for n in shape_like.shape], indexing="ij")
    arg = ((i - 0.35) / 0.2) ** 2 + ((j - 0.5) / 0.3) ** 2 + ((k - 0.8) / 0.3) ** 2
    return np.exp(-arg).astype(np.float32)


def _write_tracer_inputs(
    input_dir: Path, out: Path, smooth: tuple, uniform: tuple, patch: tuple = (), smooth_bry: bool = True
) -> Path:
    """The initial and boundary files of the suite with tracers added, partitioned as the suite runs:
    ``smooth`` tracers get a smooth field (phase 0 in the boundary file, 1 in the initial file), ``uniform``
    ones are 1 with boundary values 1, ``patch`` ones a Gaussian patch (``_patch``) with boundary values 0. With
    ``smooth_bry`` false the smooth tracers have no boundary values here (a file of their own supplies them)."""
    params = create_test_namelist_dict(input_dir)["PARAM_SETTINGS"]
    layout = f"{params['np_xi']} {params['np_eta']}"
    for name in INPUTS:
        with xr.open_dataset(input_dir / name, decode_cf=False) as ds:
            ds = ds.load()
        if name == INPUTS[0]:
            for side in SIDES:
                template = ds[f"temp_{side}"]
                for tracer in smooth if smooth_bry else ():
                    ds[f"{tracer}_{side}"] = (template.dims, _smooth(template, 0.0))
                for tracer in uniform:
                    ds[f"{tracer}_{side}"] = (template.dims, np.ones(template.shape, np.float32))
                for tracer in patch:
                    ds[f"{tracer}_{side}"] = (template.dims, np.zeros(template.shape, np.float32))
        else:
            template = ds["temp"]
            for tracer in smooth:
                ds[tracer] = (template.dims, _smooth(template, 1.0))
            for tracer in uniform:
                ds[tracer] = (template.dims, np.ones(template.shape, np.float32))
            for tracer in patch:
                ds[tracer] = (template.dims, _patch(template))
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
    nml = _online_namelist(input_dir)
    # the online P - E as a real run saves it (a snapshot every PHYSICS_EVERY steps, the first one period after the
    # start, none at it): the history and everything else of the run is unchanged by it
    nml["SURF_FLX_OUTPUT_SETTINGS"].update(
        wrt_swflx=True, sflx_avg=False, output_period_sflx=PHYSICS_EVERY * ONLINE_DT,
        nrpf_sflx=ONLINE_NTIMES // PHYSICS_EVERY,
    )
    offline_conf.run(nml, cwd=run_dir)
    his = sorted(run_dir.glob("roms_his.*.0.nc"))
    assert len(his) == 1, "the online history must be one file"
    joined = join_output(run_dir, his[0].name[: -len(".0.nc")])
    with xr.open_dataset(joined, decode_cf=False) as ds:
        assert ds.sizes["time"] == ONLINE_NTIMES // PHYSICS_EVERY + 1
        for var in ("zeta", "ubar", "vbar", "u", "v", "AKs", "temp"):
            assert var in ds, f"the online history has no {var}"
    return joined


@pytest.fixture(scope="module")
def online_swflx(physics) -> Path:
    """The online run's own saved P - E (``wrt_swflx``), joined like the history: ``roms_flx_his.<date>.nc`` (the date of its first record) in the
    physics run's directory, ONLINE_NTIMES // PHYSICS_EVERY snapshots at the physics cadence."""
    run_dir = physics.parent
    files = sorted(run_dir.glob("roms_flx_his.*.0.nc"))
    assert len(files) == 1, "the online surface flux file must be one file"
    joined = join_output(run_dir, files[0].name[: -len(".0.nc")])
    with xr.open_dataset(joined, decode_cf=False) as ds:
        assert ds.sizes["time"] == ONLINE_NTIMES // PHYSICS_EVERY
        assert ds["swflx"].attrs["units"] == "m/s"
    return joined


def _offline_namelist(input_dir, tracer_inputs, physics, bulk: bool, swflx_file: Path | None = None, **offline) -> dict:
    """``swflx_file``: a saved P - E file (``swflx_inputs``) to add to frcfiles; ``offline`` are OFFLINE_SETTINGS."""
    nml = _online_namelist(input_dir)
    nml["TIME_STEPPING"].update(dt=DT, ntimes=NTIMES, ninfo=1)
    nml["PARAM_SETTINGS"]["nt_passive"] = 2
    nml["INITIAL_CONDITIONS"]["inifile"] = str(tracer_inputs / INPUTS[1])
    nml["FORCING_FILES"]["frcfiles"] = [
        str(tracer_inputs / INPUTS[0]),
        str(input_dir / "example_input_surface_forcing.nc"),
        str(physics),
    ]
    if swflx_file is not None:
        nml["FORCING_FILES"]["frcfiles"].append(str(swflx_file))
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


def _assert_budget_closes(
    output: str, bulk: bool, ntimes: int = NTIMES, tracers: tuple = ("passive_tracer1", "passive_tracer2")
):
    budget = _budget(output)
    # a line at every step: the budget cannot close by not being printed
    assert len(budget["colres_max"]) >= ntimes, "OFF-VOL lines missing"
    assert max(budget["colres_max"]) <= TOL, f"OFF-VOL colres_max {max(budget['colres_max'])}"
    # the domain volume closes against the boundary, river and P - E volume
    assert len(budget["vol_resid"]) == len(budget["vol"]) == len(budget["colres_max"])
    worst = max(abs(r) / v for r, v in zip(budget["vol_resid"], budget["vol"]))
    assert worst <= TOL, f"OFF-VOL |vol_resid|/vol {worst}"
    assert sorted(budget["rel"]) == sorted(tracers)
    for name, values in budget["rel"].items():
        assert len(values) >= ntimes, f"OFF-INV lines of {name} missing"
        assert max(abs(v) for v in values) <= TOL, f"OFF-INV rel of {name}: {max(map(abs, values))}"
    # with bulk forcing the budget must have had a P - E to close
    pe = max(abs(v) for v in budget["pe_vol"])
    assert (pe > 0) == bulk, f"pe_vol {pe} with offline_bulk_frc = {bulk}"


# ---- the saved P - E (offline_read_swflx) -------------------------------------------------------------------
# S(t, x, y) = (SWFLX_A + SWFLX_B*(t - t_ref))*f(x, y): linear in time, so that the linear interpolation between the
# records reproduces it exactly and the value at the step midpoint differs from the one at n (or at the record before)
# by SWFLX_B*dt/2 (or more): about 3 % of S per step at the start, a visible error in the integral. f is smooth,
# positive and not uniform. About 1e-7 m/s, as a heavy rain (a few metres a day), so that its effect on zeta, after
# a few minutes, is 1e-4 m.
SWFLX_A = 1.0e-7           # m/s at t_ref
SWFLX_B = 2.0e-7 / 480.0   # m/s per s: S triples in 480 s
SWFLX_FILE = "swflx.nc"


def _swflx_pattern(shape: tuple) -> np.ndarray:
    """f(x, y) of a field of shape (eta, xi): between 0.5 and 1.5."""
    eta, xi = np.meshgrid(np.arange(shape[0]), np.arange(shape[1]), indexing="ij")
    return 1.0 + 0.5 * np.sin(2 * np.pi * xi / shape[1]) * np.cos(np.pi * eta / shape[0])


def _swflx_values(seconds, tref: float, pattern: np.ndarray) -> np.ndarray:
    """S at the times ``seconds`` (record, eta, xi), in m/s."""
    seconds = np.asarray(seconds, float)
    return (SWFLX_A + SWFLX_B * (seconds - tref))[:, None, None] * pattern[None]


def _write_swflx(out: Path, name: str, times: np.ndarray, time_attrs: dict, tref: float, pattern: np.ndarray,
                 units: str = "m/s") -> Path:
    """The saved P - E of the online run as ``wrt_swflx`` writes it: ``swflx`` (time, eta_rho, xi_rho) in
    ``units`` and ``ocean_time`` in seconds at ``times`` (the attributes of the physics file's), written on the
    whole grid and partitioned as the suite runs."""
    ds = xr.Dataset()
    ds["ocean_time"] = ("time", np.asarray(times, float), time_attrs)
    ds["swflx"] = (("time", "eta_rho", "xi_rho"), _swflx_values(times, tref, pattern), {"units": units})
    ds.to_netcdf(out / name, format="NETCDF3_64BIT")
    params = create_test_namelist_dict(Path("."))["PARAM_SETTINGS"]
    subprocess.run(f"partit {params['np_xi']} {params['np_eta']} {name}", cwd=out, shell=True, check=True)
    return out / name


@pytest.fixture(scope="module")
def swflx_inputs(physics, tmp_path_factory) -> dict:
    """The saved P - E at the physics file's record times (so it covers the run with a record after its end), and
    the pieces of S: ``{"dir", "file", "times", "attrs", "tref", "pattern"}``."""
    out = tmp_path_factory.mktemp("offline_swflx_inputs")
    with xr.open_dataset(physics, decode_cf=False) as ds:
        times, attrs, shape = ds["ocean_time"].values.astype(float), dict(ds["ocean_time"].attrs), ds["zeta"].shape[1:]
    pattern = _swflx_pattern(shape)
    tref = float(times[0])
    file = _write_swflx(out, SWFLX_FILE, times, attrs, tref, pattern)
    return {"dir": out, "file": file, "times": times, "attrs": attrs, "tref": tref, "pattern": pattern}


@pytest.fixture(scope="module")
def offline_runs(offline_conf, input_dir, tracer_inputs, physics, swflx_inputs, tmp_path_factory) -> dict:
    """The full offline run (with its restart at step NHALF), the run restarted from that restart, and
    the same pair with offline_bulk_frc and with offline_read_swflx (``bulk_``, ``read_swflx_``):
    ``{name: {"dir": run directory, "log": its output}}``."""
    runs = {}

    def do(name, nml):
        run_dir = tmp_path_factory.mktemp(f"offline_{name}")
        log = offline_conf.run(nml, cwd=run_dir, capture_output=True)
        runs[name] = {"dir": run_dir, "log": log}

    cases = (
        ("", False, {}), ("bulk_", True, {}),
        ("read_swflx_", False, {"swflx_file": swflx_inputs["file"], "offline_read_swflx": True}),
    )
    for prefix, bulk, extra in cases:
        do(f"{prefix}full", _offline_namelist(input_dir, tracer_inputs, physics, bulk=bulk, **extra))
        first_rst = sorted(runs[f"{prefix}full"]["dir"].glob("roms_rst.*.0.nc"))[0]
        nml = _offline_namelist(input_dir, tracer_inputs, physics, bulk=bulk, **extra)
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


def test_budget_closes_with_saved_rain_and_evaporation(offline_runs):
    """With offline_read_swflx the diagnosed free surface includes dt*swflx of the saved P - E, so the volume budget
    (which counts it) and the tracer inventory close with a P - E present (``pe_vol`` nonzero). Guards the key
    reaching the driver at all (with no ``set_offline_swflx`` call swflx stays 0 and ``pe_vol`` is 0) and the
    ``swflx`` the free-surface update and the budget share. It does not tell the n read from the n+1/2 read:
    the budget closes with either, or with the n read missing. ``test_restart_is_exact[read_swflx]`` catches a
    missing n read, ``test_saved_pe_volume_is_the_integral_of_swflx`` and ``test_saved_pe_changes_zeta_by_its_time_integral``
    a P - E read at the wrong time."""
    _assert_budget_closes(offline_runs["read_swflx_full"]["log"], bulk=True)   # bulk: the run has a P - E to close


def test_saved_pe_volume_is_the_integral_of_swflx(offline_runs, swflx_inputs, input_dir):
    """The last ``pe_vol`` is the sum over the steps of dt * the wet-cell sum of S(t_n + dt/2) * area, with S the
    saved P - E at the step midpoint (the corrector's value, linear in time between the saved records). It
    would be about 3 % off with S at n instead of n + dt/2 and further off without time interpolation (both
    checked below, so that the test can see the difference); the log prints pe_vol to 7 digits, so the
    tolerance is 2e-6 (a rounding error is 5e-7). Guards the ``frc_time = '1/2 fwd'`` read of the second
    ``set_offline_swflx`` call, and ``set_frc_data``'s time interpolation of ``nc_swflx``."""
    with xr.open_dataset(input_dir / "example_input_grid.nc") as grid:
        area = 1.0 / (grid["pm"].values * grid["pn"].values) * (grid["mask_rho"].values > 0)
    area = area[1:-1, 1:-1]   # the model's interior points (LLm x MMm): the grid file has one more row and column each side
    his = _history(offline_runs["read_swflx_full"]["dir"])
    start = float(his["ocean_time"].values[0])
    steps = start + DT * np.arange(NTIMES)

    def volume(times):
        values = _swflx_values(times, swflx_inputs["tref"], swflx_inputs["pattern"])[:, 1:-1, 1:-1]
        return DT * float(np.sum(values * area[None]))

    expected = volume(steps + DT / 2)
    pe_vol = _budget(offline_runs["read_swflx_full"]["log"])["pe_vol"]
    assert len(pe_vol) == NTIMES
    assert pe_vol[-1] == pytest.approx(expected, rel=2e-6, abs=0)
    assert abs(volume(steps) - expected) > 100 * 2e-6 * expected, "the test could not tell S at n from S at n + dt/2"
    # a record before the midpoint (no time interpolation): the previous record time
    records = swflx_inputs["times"]
    before = records[np.searchsorted(records, steps + DT / 2, side="right") - 1]
    assert abs(volume(before) - expected) > 100 * 2e-6 * expected, "the test could not tell interpolation from none"


def test_saved_pe_changes_zeta_by_its_time_integral(offline_runs, swflx_inputs, input_dir):
    """The free surface of the offline_read_swflx run minus that of the run without P - E is the time integral of
    the saved S up to each record, at every wet point: both recover the barotropic flux from the same saved
    geometry, so the only difference is the ``dt*swflx`` the first one adds each step. The history holds
    ``zeta`` in double precision and the difference is 1e-4 m at the end: the tolerance is 1e-12 m, a million times
    smaller than what reading S at n would change. The points compared are the model's interior wet points (the
    grid file's outer ring is not stepped and the history holds 0 there). Guards the ``dt*swflx`` term of ``offline_zeta_new``
    (with the n+1/2 value: ``frc_time`` of the second call) for the values the reader fills."""
    with xr.open_dataset(input_dir / "example_input_grid.nc") as grid:
        wet = grid["mask_rho"].values[1:-1, 1:-1] > 0
    pe = _history(offline_runs["read_swflx_full"]["dir"])
    ref = _history(offline_runs["full"]["dir"])
    seconds = pe["ocean_time"].values
    np.testing.assert_array_equal(seconds, ref["ocean_time"].values)
    tref, pattern = swflx_inputs["tref"], swflx_inputs["pattern"]
    t0 = seconds[0]
    tau = seconds - t0
    # integral of (A + B*(s - tref)) from t0 to t
    integral = SWFLX_A * tau + SWFLX_B / 2 * ((seconds - tref) ** 2 - (t0 - tref) ** 2)
    expected = (integral[:, None, None] * pattern[None])[:, 1:-1, 1:-1]
    difference = (pe["zeta"].values - ref["zeta"].values)[:, 1:-1, 1:-1]
    assert np.abs(expected[-1][wet]).max() > 1e-4, "the saved P - E must move the free surface measurably"
    assert np.abs((difference - expected)[:, wet]).max() <= 1e-12
    # S at n instead of n + dt/2 would integrate to this: the test must see that
    at_n = np.concatenate([[0.0], np.cumsum(DT * (SWFLX_A + SWFLX_B * (seconds[:-1] - tref)))])
    assert np.abs((at_n[:, None, None] * pattern[None, 1:-1, 1:-1] - expected)[:, wet]).max() > 1e-9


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


SURFACE_MOVES = 0.5   # m: the steady pump moves the surface at least this far (OFF-VOL zeta_dmax: 10.7 m carried, 0.76 m a step)


@pytest.mark.parametrize("mode", ["carry", "diagnose"])
def test_uniform_tracer_stays_uniform_while_the_surface_moves(
    offline_conf, input_dir, tracer_inputs, physics, tmp_path, mode
):
    """Constancy with a fast surface, plain steps: the steady gyre of TRANSPORT_COURANT with its pump (TRANSPORT_PUMP), whose
    divergence moves the surface by metres (at least SURFACE_MOVES from the saved one, OFF-VOL zeta_dmax), at DT. In both
    modes that impose the column budget it closes and a uniform tracer stays uniform to TOL ('read' imposes none). A
    fixture with flow through the land faces (_fast_physics) fails it."""
    phys = _fast_physics(physics, input_dir, tmp_path, TRANSPORT_COURANT, pump=TRANSPORT_PUMP)
    nml = _offline_namelist(input_dir, tracer_inputs, phys, bulk=False, offline_zeta_mode=mode)
    (tmp_path / "run").mkdir()
    log = offline_conf.run(nml, cwd=tmp_path / "run", capture_output=True)
    if mode == "carry":
        _assert_budget_closes(log, bulk=False)
    else:   # 'diagnose' restarts each step from the saved surface: the column budget closes, the inventory need not
        assert max(_budget(log)["colres_max"]) <= TOL
    moved = [_number(m) for m in re.findall(r"OFF-VOL .*?zeta_dmax=\s*([-+0-9.EeD]+)", log)]
    assert len(moved) == NTIMES and max(moved) >= SURFACE_MOVES, moved
    assert np.abs(_wet_values(input_dir, _history(tmp_path / "run")) - 1.0).max() <= TOL


DRY_PUMP, DRY_STEP = 0.89, 12   # with TRANSPORT_COURANT, two columns keep 0.12 m of 21-23 m at step DRY_STEP (< 1 %)


def test_offline_stops_when_a_column_dries(offline_conf, input_dir, tracer_inputs, physics, tmp_path):
    """A carried surface that leaves a column less than 1 % of its depth (the steady gyre of TRANSPORT_COURANT with a
    pump of DRY_PUMP, in 'carry': still wet at DRY_STEP, empty one step later) stops the run in that step, before its
    tracer step (no budget line for it), naming the step, the column and the remedy. A stop only at zero thickness
    comes a step later. Without the stop the run ends normally with its budgets closed (with a pump of 0.8 a uniform
    tracer reached 1.5e5); with the stop raised but checked only at the next output, that step's tracer step runs."""
    phys = _fast_physics(physics, input_dir, tmp_path, TRANSPORT_COURANT, pump=DRY_PUMP)
    nml = _offline_namelist(input_dir, tracer_inputs, phys, bulk=False, offline_zeta_mode="carry")
    (tmp_path / "run").mkdir()
    assert_run_rejected(offline_conf, nml, tmp_path / "run",
                        [f"at step {DRY_STEP}, the free surface left a column with less than 1 % of its depth as water at i =",
                         "use offline_flux_cor (Tools-Roms/flux_cor) or offline_relax_zeta"],
                        label="dry_column", absent=["MPI_run_time =", f"OFF-VOL iic= {DRY_STEP} tdays"])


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


def _assert_restart_exact(full_dir: Path, restarted_dir: Path):
    """The restarted run's history equals the continuous run's from the restart on, bit for bit."""
    full = _history(full_dir)
    restarted = _history(restarted_dir)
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


@pytest.mark.parametrize("prefix", ["", "bulk_", "read_swflx_"], ids=["no_bulk_frc", "bulk_frc", "read_swflx"])
def test_restart_is_exact(offline_runs, prefix):
    """N steps equal N/2 steps plus a restart for the rest, bit for bit, in every history variable that
    is model state (all but FIRST_RECORD_DIAGNOSTICS at the restart record), rho included: offline does
    not step temp and salt, so every record, and the restart, must carry their start-up values. With ``read_swflx_``
    it also catches a missing read of the saved P - E at n (the predictor's omega then sees another swflx than the
    continuous run's, which the restart does not repeat)."""
    _assert_restart_exact(offline_runs[f"{prefix}full"]["dir"], offline_runs[f"{prefix}restarted"]["dir"])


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


def _physics_with_temp(physics: Path, out: Path, levels: slice, shift: float = 8.0) -> Path:
    """A copy of the saved physics (the per-rank files the runs read, next to the joined ``physics`` file) with ``shift``
    added to ``temp`` at ``levels`` (the vertical axis, level 1 first, level nz last); returns the joined file's name in ``out``."""
    tiles = sorted(physics.parent.glob(physics.name[: -len(".nc")] + ".?.nc"))
    assert tiles, "the physics run left no per-rank files"
    for tile in tiles:
        with xr.open_dataset(tile, decode_cf=False) as ds:
            ds = ds.load()
        temp = ds["temp"].values.copy()
        temp[:, levels] += shift
        ds["temp"] = (ds["temp"].dims, temp, ds["temp"].attrs)
        ds.to_netcdf(out / tile.name, format="NETCDF3_64BIT", unlimited_dims=["time"])
    return out / physics.name


def test_sst_is_the_top_level_of_the_saved_temp(offline_conf, input_dir, tracer_inputs, physics, offline_runs, tmp_path_factory):
    """Offline uses the saved ``temp`` at its top level (``k = nz``) only: here with ``offline_bulk_frc`` the evaporation, so
    the P - E volume of the budget (``pe_vol``). Changing every level but the top one changes nothing; changing the top one
    does. A reader that took another level (level 1, the bottom), or averaged the levels, would fail the first check."""
    with xr.open_dataset(physics, decode_cf=False) as ds:
        nz = ds.sizes["s_rho"]
    reference = _budget(offline_runs["bulk_full"]["log"])["pe_vol"]
    assert len(reference) >= NTIMES and max(abs(v) for v in reference) > 0

    def pe_vol(name: str, levels: slice) -> list:
        out = tmp_path_factory.mktemp(f"offline_sst_{name}")
        (out / "physics").mkdir()  # not the run directory: the run writes a history of the same name
        moved = _physics_with_temp(physics, out / "physics", levels)
        log = offline_conf.run(
            _offline_namelist(input_dir, tracer_inputs, moved, bulk=True), cwd=out, capture_output=True
        )
        return _budget(log)["pe_vol"]

    assert pe_vol("below_top", slice(0, nz - 1)) == reference, "a level below the top one reached the SST"
    assert pe_vol("top", slice(nz - 1, nz)) != reference, "the top level did not reach the SST: the test cannot see an error"


def test_ndtfast_may_be_left_out(offline_conf, input_dir, tracer_inputs, physics, tmp_path):
    """Offline steps no barotropic mode, so TIME_STEPPING ndtfast may be left out. It then falls back to 30,
    as with the implicit free surface, and sets dtfast; the output attributes must not carry the 'not set'
    marker."""
    nml = _offline_namelist(input_dir, tracer_inputs, physics, bulk=False)
    del nml["TIME_STEPPING"]["ndtfast"]
    nml["TIME_STEPPING"]["ntimes"] = 2
    offline_conf.run(nml, cwd=tmp_path)
    his = sorted(tmp_path.glob("roms_his.*.0.nc"))
    assert his, "the run wrote no history"
    with xr.open_dataset(his[0], decode_cf=False) as ds:
        assert int(ds.attrs["ndtfast"]) == 30
        assert float(ds.attrs["dtfast"]) == pytest.approx(DT / 30)


def test_diagnostics_off_changes_no_output(offline_conf, input_dir, tracer_inputs, physics, tmp_path):
    """offline_diagnostics = .false. skips the boundary-flux budget (no face lists, no per-level accumulation) and
    prints no budget; the tracers it writes are bit for bit those of the run with it on."""
    his = {}
    for diag in (True, False):
        run_dir = tmp_path / f"diag_{diag}"
        run_dir.mkdir()
        nml = _offline_namelist(input_dir, tracer_inputs, physics, bulk=False, offline_diagnostics=diag)
        nml["TIME_STEPPING"]["ntimes"] = 4
        output = offline_conf.run(nml, cwd=run_dir, capture_output=True)
        assert ("OFF-VOL" in output) == diag
        files = sorted(run_dir.glob("roms_his.*.0.nc"))
        assert files, "the run wrote no history"
        his[diag] = files[0]
    with xr.open_dataset(his[True], decode_cf=False) as on, xr.open_dataset(his[False], decode_cf=False) as off:
        for name in ("passive_tracer1", "passive_tracer2"):
            assert np.array_equal(on[name].values, off[name].values), name


# ---- the checks of the saved P - E and of the flux correction's swflx_source ------------------------------------
def test_online_swflx_file_starts_one_period_after_the_online_start(
    offline_conf, input_dir, tracer_inputs, physics, online_swflx, tmp_path
):
    """The online run's real P - E file has its first record one output period after the online start, never at it
    (``wrt_swflx`` writes a record when an output period has passed). An offline read_swflx run that starts at the
    online start, as this one does, therefore stops at start-up: the saved swflx starts after the run does. The
    documented remedy is to start the offline run at or after the first swflx record (from the online history
    there). Guards the start-side branch of ``check_var_time_coverage`` for ``nc_swflx``."""
    with xr.open_dataset(online_swflx, decode_cf=False) as sf, xr.open_dataset(physics, decode_cf=False) as his:
        assert sf["ocean_time"].values[0] == his["ocean_time"].values[0] + PHYSICS_EVERY * ONLINE_DT
    nml = _offline_namelist(input_dir, tracer_inputs, physics, bulk=False, swflx_file=online_swflx,
                            offline_read_swflx=True)
    assert_run_rejected(
        offline_conf, nml, tmp_path,
        ["the saved swflx starts at t =", "the first swflx record must be at or before the start"],
        label="online swflx file from the online start", absent=["MPI_run_time ="],
    )


def test_saved_pe_file_must_cover_the_run(offline_conf, input_dir, tracer_inputs, physics, swflx_inputs, tmp_path):
    """A swflx file whose records all lie at or before the end of the run stops the run at start-up, naming swflx
    (the physics file covers it). Guards ``check_var_time_coverage`` being called for ``nc_swflx``."""
    short = _write_swflx(
        tmp_path, "swflx_short.nc", swflx_inputs["times"][:3], swflx_inputs["attrs"], swflx_inputs["tref"],
        swflx_inputs["pattern"],
    )
    assert swflx_inputs["times"][2] <= swflx_inputs["times"][0] + NTIMES * DT   # the run needs more
    nml = _offline_namelist(input_dir, tracer_inputs, physics, bulk=False, swflx_file=short, offline_read_swflx=True)
    run_dir = tmp_path / "run"
    run_dir.mkdir()
    assert_run_rejected(
        offline_conf, nml, run_dir,
        ["the saved swflx ends at t =", "the last step reads swflx at the end of the run", "files holding swflx"],
        label="short swflx file", absent=["MPI_run_time ="],
    )


@pytest.mark.parametrize("units", ["kg m-2 s-1", "mm/s"])
def test_saved_pe_units_must_be_metres_per_second(
    offline_conf, input_dir, tracer_inputs, physics, swflx_inputs, tmp_path, units
):
    """A swflx file in other units than m/s (or m s-1) stops the run at start-up, naming the file and the units.
    Guards ``check_swflx_units``."""
    wrong = _write_swflx(
        tmp_path, "swflx_units.nc", swflx_inputs["times"], swflx_inputs["attrs"], swflx_inputs["tref"],
        swflx_inputs["pattern"], units=units,
    )
    nml = _offline_namelist(input_dir, tracer_inputs, physics, bulk=False, swflx_file=wrong, offline_read_swflx=True)
    run_dir = tmp_path / "run"
    run_dir.mkdir()
    assert_run_rejected(
        offline_conf, nml, run_dir, ["swflx_units", f'has units "{units}"', "needs m/s (or m s-1)"],
        label=f"swflx in {units}", absent=["MPI_run_time ="],
    )


def test_saved_pe_in_metres_per_second_alternative_spelling_runs(
    offline_conf, input_dir, tracer_inputs, physics, swflx_inputs, offline_runs, tmp_path
):
    """``m s-1`` (frc_output's spelling) is accepted, and the run is the one that reads ``m/s``: the same zeta.
    Guards ``check_swflx_units`` against refusing the second spelling."""
    alt = _write_swflx(
        tmp_path, "swflx_alt.nc", swflx_inputs["times"], swflx_inputs["attrs"], swflx_inputs["tref"],
        swflx_inputs["pattern"], units="m s-1",
    )
    nml = _offline_namelist(input_dir, tracer_inputs, physics, bulk=False, swflx_file=alt, offline_read_swflx=True)
    run_dir = tmp_path / "run"
    run_dir.mkdir()
    offline_conf.run(nml, cwd=run_dir)
    np.testing.assert_array_equal(_history(run_dir)["zeta"].values, _history(offline_runs["read_swflx_full"]["dir"])["zeta"].values)


COR_FILE = "flux_cor.nc"
COR_EVERY = 4        # steps per correction interval (4 * DT = 120 s, the physics record spacing)


def _write_zero_flux_cor(out: Path, physics: Path, input_dir: Path, source: str | None, name: str = COR_FILE,
                         dt: float = DT) -> Path:
    """A flux correction file in the format ``init_offline_flux_cor`` and ``set_offline_flux_cor`` read, with zero
    correction: ``du_cor0/1/2`` on the u faces, ``dv_cor0/1/2`` on the v faces, ``cor_time`` in seconds (one record
    at the start of each interval of COR_EVERY*DT seconds and a closing one after the run), global attribute ``dt``
    (the run's ``dt``) and, unless ``source`` is None, ``swflx_source``; partitioned as the suite runs."""
    with xr.open_dataset(physics, decode_cf=False) as ds:
        nu, nv = ds["ubar"].shape[1:], ds["vbar"].shape[1:]
        attrs = dict(ds["ocean_time"].attrs)
    with xr.open_dataset(input_dir / INPUTS[1], decode_cf=False) as ini:
        start = float(np.ravel(ini["ocean_time"].values)[0])
    nint = -(-NTIMES // COR_EVERY)
    seconds = start + COR_EVERY * DT * np.arange(nint + 1)
    ds = xr.Dataset(attrs={"dt": float(dt)} | ({} if source is None else {"swflx_source": source}))
    ds["cor_time"] = ("cor_time", seconds, attrs)
    for stem, shape, dims in (("du_cor", nu, ("eta_rho", "xi_u")), ("dv_cor", nv, ("eta_v", "xi_rho"))):
        for k in range(3):
            ds[f"{stem}{k}"] = (("cor_time", *dims), np.zeros((nint + 1, *shape)))
    ds.to_netcdf(out / name, format="NETCDF3_64BIT")
    params = create_test_namelist_dict(input_dir)["PARAM_SETTINGS"]
    subprocess.run(f"partit {params['np_xi']} {params['np_eta']} {name}", cwd=out, shell=True, check=True)
    return out / name


def _flux_cor_namelist(input_dir, tracer_inputs, physics, cor: Path, swflx_file: Path, read_swflx: bool,
                       ntimes: int = NTIMES) -> dict:
    nml = _offline_namelist(
        input_dir, tracer_inputs, physics, bulk=False, swflx_file=swflx_file if read_swflx else None,
        offline_flux_cor=True, offline_read_swflx=read_swflx,
    )
    nml["FORCING_FILES"]["frcfiles"].append(str(cor))
    nml["TIME_STEPPING"]["ntimes"] = ntimes
    return nml


@pytest.mark.parametrize(
    "source, read_swflx, name",
    [("none", False, "none"), ("saved:online_swflx", True, "saved")],
)
def test_flux_cor_swflx_source_matching_runs(
    offline_conf, input_dir, tracer_inputs, physics, swflx_inputs, offline_runs, tmp_path, source, read_swflx, name
):
    """A correction file that states the P - E it was made for runs with that P - E, and a zero correction changes
    nothing: every history variable equals that of the run without the correction (``full``, or ``read_swflx_full``
    for the saved P - E). Guards ``init_offline_flux_cor``'s ``swflx_source`` comparison against refusing a match
    (either way round), and the reading of the file's format by the test itself."""
    cor = _write_zero_flux_cor(tmp_path, physics, input_dir, source)
    nml = _flux_cor_namelist(input_dir, tracer_inputs, physics, cor, swflx_inputs["file"], read_swflx)
    run_dir = tmp_path / "run"
    run_dir.mkdir()
    log = offline_conf.run(nml, cwd=run_dir, capture_output=True)
    assert f"offline_flux_cor: swflx_source = {source}" in log
    ref = _history(offline_runs["read_swflx_full" if read_swflx else "full"]["dir"])
    got = _history(run_dir)
    assert "zeta" in got and "passive_tracer1" in got
    for v in got.data_vars:
        if got[v].dims and got[v].dims[0] == "time" and v != "time_step":
            assert np.array_equal(got[v].values, ref[v].values), f"{v} differs from the run without the zero correction"


@pytest.mark.parametrize(
    "source, read_swflx, messages",
    [
        ("none", True, ["states swflx_source = 'none' (made for P - E = 0)", "but offline_read_swflx = .true.",
                        "set offline_read_swflx = .false., or remake the correction with the saved swflx"]),
        ("saved:online_swflx", False,
         ["states swflx_source = 'saved:online_swflx' (made with a saved swflx subtracted)",
          "but offline_read_swflx = .false.", "set offline_read_swflx = .true."]),
    ],
    ids=["none_with_read_swflx", "saved_without_read_swflx"],
)
def test_flux_cor_swflx_source_mismatch_stops(
    offline_conf, input_dir, tracer_inputs, physics, swflx_inputs, tmp_path, source, read_swflx, messages
):
    """A correction file made for another P - E than the run uses stops the run at start-up, naming the file, what it
    states and what to set. Guards each of the two mismatch branches of ``init_offline_flux_cor``."""
    cor = _write_zero_flux_cor(tmp_path, physics, input_dir, source)
    nml = _flux_cor_namelist(input_dir, tracer_inputs, physics, cor, swflx_inputs["file"], read_swflx)
    run_dir = tmp_path / "run"
    run_dir.mkdir()
    assert_run_rejected(
        offline_conf, nml, run_dir, [str(cor.with_suffix("")), "the flux correction file", *messages],
        label=f"swflx_source {source!r}, offline_read_swflx = {read_swflx}", absent=["MPI_run_time ="],
    )


@pytest.mark.parametrize("source", ["None", "saved", "the online swflx", " none"],
                         ids=["None", "no_colon", "free_text", "leading_space"])
@pytest.mark.parametrize("read_swflx", [False, True], ids=["no_read_swflx", "read_swflx"])
def test_flux_cor_unexpected_swflx_source_stops(
    offline_conf, input_dir, tracer_inputs, physics, swflx_inputs, tmp_path, read_swflx, source
):
    """A swflx_source other than exactly ``none`` or ``saved:NAME`` (what make_flux_cor.py writes) stops the run at
    start-up with either setting, naming the file and the value and what the attribute must be. Guards the
    unexpected-value branch of ``init_offline_flux_cor``."""
    cor = _write_zero_flux_cor(tmp_path, physics, input_dir, source)
    nml = _flux_cor_namelist(input_dir, tracer_inputs, physics, cor, swflx_inputs["file"], read_swflx)
    run_dir = tmp_path / "run"
    run_dir.mkdir()
    assert_run_rejected(
        offline_conf, nml, run_dir,
        [str(cor.with_suffix("")), f"has swflx_source = '{source}'", "must be 'none' or 'saved:NAME'"],
        label=f"swflx_source {source!r}", absent=["MPI_run_time ="],
    )


@pytest.mark.parametrize("read_swflx", [False, True], ids=["no_read_swflx", "read_swflx"])
def test_flux_cor_without_swflx_source_runs_with_a_note(
    offline_conf, input_dir, tracer_inputs, physics, swflx_inputs, tmp_path, read_swflx
):
    """A correction file that does not state its P - E (older files) runs with either setting, printing one note that
    it is not checked. Guards the absent-attribute branch of ``init_offline_flux_cor`` (it must neither stop nor
    stay silent)."""
    cor = _write_zero_flux_cor(tmp_path, physics, input_dir, None)
    nml = _flux_cor_namelist(input_dir, tracer_inputs, physics, cor, swflx_inputs["file"], read_swflx, ntimes=2)
    run_dir = tmp_path / "run"
    run_dir.mkdir()
    log = offline_conf.run(nml, cwd=run_dir, capture_output=True)
    assert log.count("does not state the P - E it was made for") == 1
    assert "swflx_source =" not in log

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


# ---- offline reproduces online -------------------------------------------------------------------------------
# This is the pytest-size version of the offline-reproduces-online gate (a 40 x 20 x 10 box, 20 minutes, a few
# seconds of run time), not the 24 h regional (GOM) comparison of the port plan; the regional run is made by hand.
R5_NTIMES = 30     # online steps compared
SPIN_UP = 10       # online steps before the comparison starts
R5_TRACERS = ("passive_tracer1", "passive_tracer2")
# passive_tracer1: smooth, with boundary values that change in time (SKILL_BRY), so it carries the open-boundary and
#   time-interpolation test: water enters carrying a boundary signal of period BRY_PERIOD.
# passive_tracer2: a patch from zero in the interior with boundary value 0, which never touches the open boundary
#   in the run: the interior advection and mixing test.
SKILL_BRY = "skill_tracer1_boundary.nc"
BRY_PERIOD = 160.0   # s: tracer 1's boundary values oscillate by +-BRY_AMP around 1 with this period
BRY_AMP = 0.8
BRY_EVERY = 20.0     # s between the records of that file
SKILL_CASES = {      # name: (offline_zeta_mode, offline dt); the physics is saved every online step (ONLINE_DT)
    "carry": ("carry", ONLINE_DT),
    "diagnose": ("diagnose", ONLINE_DT),
    # offline steps that fall between the saved records, so the physics is interpolated in time
    "carry_dt30": ("carry", 30),
    "diagnose_dt30": ("diagnose", 30),
}
COMPARE_EVERY = 120  # s: output of every offline run; a multiple of both time steps, so the records can be compared
# Largest 1 - SS (``_mass_skill``) allowed at any record after the first, by the layer thicknesses used and by whether
# the offline time step is the online one. Each is at least 3 times the largest value measured (gnu, -O0), in brackets:
# the margin is for compiler and roundoff-level changes, and for later changes to the offline numerics.
# - online Hz for both runs, compares the tracer alone (same dt: 1e-5, measured 2.9e-6; other dt: 3e-4, 7.1e-5);
# - each run's own Hz also compares the free surface, which offline diagnoses from the saved instantaneous ubar and
#   vbar and not from the fast-mode averages the online 3D step used (4e-4 to 5e-4 m rms; same dt: 5e-5, measured
#   1.2e-5, in 'carry'; other dt: 3e-4, 7.1e-5).
# With another dt the offline tracer scheme has another truncation error than the online one, which does not cancel
# (the error of the offline runs is first order in dt, as found in the regional comparison), so its bound is loose;
# what that case tests is that the interpolated physics still closes the budgets (test_offline_skill_run_budget_closes)
# and gives no gross error. The same-dt cases carry the sensitivity: they fail, for example, with the corrector's
# boundary values dropped (1 - SS of tracer 1 3e-4), or with the physics at n+1 read 0.3 dt early (2e-5 to 1e-4).
# Not seen by these tests: changing the half-step velocity from the mean of the saved ends to 0.4/0.6 weights
# (1 - SS 4.9e-6, against 2.7e-6), and reading the predictor's boundary values at n instead of n+1/2 (< 1e-8).
SKILL_MAX_ERROR = {
    "online_hz": {"same_dt": 1e-5, "other_dt": 3e-4},
    "own_hz": {"same_dt": 5e-5, "other_dt": 3e-4},
}


@pytest.fixture(scope="module")
def skill_inputs(input_dir, tmp_path_factory) -> Path:
    """Initial and boundary files of the skill runs, with tracer 1's boundary values in a file of their own,
    ``SKILL_BRY``, with records every BRY_EVERY seconds."""
    out = _write_tracer_inputs(
        input_dir, tmp_path_factory.mktemp("offline_skill_inputs"), (R5_TRACERS[0],), (),
        patch=(R5_TRACERS[1],), smooth_bry=False,
    )
    with xr.open_dataset(out / INPUTS[0], decode_cf=False) as bry, \
            xr.open_dataset(out / INPUTS[1], decode_cf=False) as ini:
        bry, start = bry.load(), float(np.ravel(ini["ocean_time"].values)[0])
    nrec = int(3000 // BRY_EVERY)
    seconds = np.arange(nrec) * BRY_EVERY
    ds = xr.Dataset()
    ds["bry_time"] = ("bry_time", start / 86400 + seconds / 86400, bry["bry_time"].attrs)
    for side in SIDES:
        template = bry[f"temp_{side}"]
        grids = np.meshgrid(*[np.linspace(0, 1, n) for n in template.shape[1:]], indexing="ij")
        space = sum((k + 1) * g for k, g in enumerate(grids)) * 2.0   # the space dependence of ``_smooth``
        values = 1.0 + BRY_AMP * np.sin(space[None] + 2 * np.pi * seconds[:, None, None] / BRY_PERIOD)
        ds[f"{R5_TRACERS[0]}_{side}"] = (template.dims, values.astype(np.float32))
    ds.to_netcdf(out / SKILL_BRY, format="NETCDF3_64BIT")
    params = create_test_namelist_dict(input_dir)["PARAM_SETTINGS"]
    subprocess.run(f"partit {params['np_xi']} {params['np_eta']} {SKILL_BRY}", cwd=out, shell=True, check=True)
    return out


def _skill_frcfiles(input_dir: Path, skill_inputs: Path) -> list:
    return [
        str(skill_inputs / INPUTS[0]), str(skill_inputs / SKILL_BRY),
        str(input_dir / "example_input_surface_forcing.nc"),
    ]


def _online_skill_namelist(input_dir: Path, skill_inputs: Path, ntimes: int, inifile: str) -> dict:
    """Online namelist of the skill test: the two tracers, history (physics and tracers) every step."""
    nml = _online_namelist(input_dir)
    nml["TIME_STEPPING"].update(dt=ONLINE_DT, ntimes=ntimes)
    nml["PARAM_SETTINGS"]["nt_passive"] = len(R5_TRACERS)
    nml["INITIAL_CONDITIONS"]["inifile"] = inifile
    nml["FORCING_FILES"]["frcfiles"] = _skill_frcfiles(input_dir, skill_inputs)
    nml["BASIC_OUTPUT_SETTINGS"].update(output_period_his=ONLINE_DT, nrpf_his=ntimes + 1)
    return nml


@pytest.fixture(scope="module")
def spun_up(offline_conf, input_dir, skill_inputs, tmp_path_factory) -> str:
    """The start of the comparison: an online run of SPIN_UP steps from the initial file, whose restart is the
    initial file of the runs below, online and offline, as a base name.

    Not the initial file itself: in the first two online steps from it the half-step velocity next to an open
    boundary, which the tracer boundary condition (inflow relaxation) uses, is not the mean of the saved velocities
    at the ends of the step, as the offline step takes it (southern boundary, second step: online 0.0369 m/s, offline
    0.0295 m/s, saved ends 0.0310 and 0.0281). The tracer in the boundary row then differs by 2e-4 (of 0.6) for good,
    and 1 - SS reaches 8e-5. From the third step on the two half-step velocities agree to 1%."""
    nml = _online_skill_namelist(input_dir, skill_inputs, SPIN_UP, str(skill_inputs / INPUTS[1]))
    nml["BASIC_OUTPUT_SETTINGS"].update(
        wrt_file_his=False, wrt_file_rst=True, output_period_rst=SPIN_UP * ONLINE_DT, nrpf_his=SPIN_UP
    )
    run_dir = tmp_path_factory.mktemp("offline_skill_spinup")
    offline_conf.run(nml, cwd=run_dir)
    rst = sorted(run_dir.glob("roms_rst.*.0.nc"))[0]
    return str(rst.parent / (rst.name[: -len(".0.nc")] + ".nc"))


@pytest.fixture(scope="module")
def online_truth(offline_conf, input_dir, skill_inputs, spun_up, tmp_path_factory) -> Path:
    """An online run that continues from ``spun_up``, steps the two tracers and writes the history, physics and
    tracers, every step: R5_NTIMES + 1 steps (an offline step reads the physics at the end of its run and needs one
    record after it). These are the physics the offline runs read, and the tracers they must reproduce."""
    nml = _online_skill_namelist(input_dir, skill_inputs, R5_NTIMES + 1, spun_up)
    run_dir = tmp_path_factory.mktemp("offline_skill_online")
    offline_conf.run(nml, cwd=run_dir)
    his = sorted(run_dir.glob("roms_his.*.0.nc"))
    assert len(his) == 1
    return join_output(run_dir, his[0].name[: -len(".0.nc")])


@pytest.fixture(scope="module")
def skill_offline(offline_conf, input_dir, skill_inputs, spun_up, online_truth, tmp_path_factory) -> dict:
    """The tracers advanced offline on the online run's saved physics, from the same initial file, with its tracer
    advection and mixing settings and bulk freshwater forcing, for each of SKILL_CASES (zeta mode, time step; a time
    step other than ONLINE_DT makes the offline steps read the physics between its saved records):
    ``{case: {"log": its output, "history": the joined history, one record every COMPARE_EVERY s}}``."""
    runs = {}
    for case, (mode, dt) in SKILL_CASES.items():
        nml = _online_namelist(input_dir)
        nml["TIME_STEPPING"].update(dt=dt, ntimes=R5_NTIMES * ONLINE_DT // dt, ninfo=1)
        nml["PARAM_SETTINGS"]["nt_passive"] = len(R5_TRACERS)
        nml["INITIAL_CONDITIONS"]["inifile"] = spun_up
        nml["FORCING_FILES"]["frcfiles"] = _skill_frcfiles(input_dir, skill_inputs) + [str(online_truth)]
        nml["BASIC_OUTPUT_SETTINGS"].update(
            wrt_Akt=False, wrt_avg_Akt=False, output_period_his=COMPARE_EVERY,
            nrpf_his=R5_NTIMES * ONLINE_DT // COMPARE_EVERY + 1,
        )
        nml["OFFLINE_SETTINGS"] = {"offline": True, "offline_zeta_mode": mode, "offline_bulk_frc": True}
        run_dir = tmp_path_factory.mktemp(f"offline_skill_{case}")
        log = offline_conf.run(nml, cwd=run_dir, capture_output=True)
        his = sorted(run_dir.glob("roms_his.*.0.nc"))
        assert len(his) == 1
        runs[case] = {"log": log, "history": join_output(run_dir, his[0].name[: -len(".0.nc")])}
    return runs


_COORD = create_test_namelist_dict(Path("."))   # the s-coordinate of the test namelists
_NZ = _COORD["PARAM_SETTINGS"]["nz"]


def _layer_thickness(zeta: np.ndarray, h: np.ndarray) -> np.ndarray:
    """Hz (record, level, eta, xi) from ``zeta``: a copy of ``set_depth_mod`` and ``set_scoord_mod`` (the
    history files hold neither Hz nor z_w, so it cannot be checked against the model's own)."""
    theta_s, theta_b, hc = _COORD["S_COORD"]["theta_s"], _COORD["S_COORD"]["theta_b"], _COORD["S_COORD"]["hc"]

    def stretch(sc):
        csrf = (1 - np.cosh(theta_s * sc)) / (np.cosh(theta_s) - 1)
        return (np.exp(theta_b * csrf) - 1) / (1 - np.exp(-theta_b))

    sc = (np.arange(_NZ + 1) - _NZ) / _NZ            # levels 0..nz at the w points
    cs = np.where(sc == 0, 0.0, stretch(sc))
    cs[0] = -1.0
    z_w = zeta[:, None] + (zeta[:, None] + h) * (hc * sc[None, :, None, None] + cs[None, :, None, None] * h) / (hc + h)
    z_w[:, 0] = -h
    return np.diff(z_w, axis=1)


def _mass_skill(online: xr.Dataset, offline: xr.Dataset, grid: xr.Dataset, tracer: str, own_hz: bool) -> np.ndarray:
    """Thyng et al. (2021) Eq. 1 at every record, on the tracer mass D = Hz*C*(cell area) of the wet cells:
    ``1 - sqrt(<(D_on - D_off)**2>) / sqrt(<D_on**2>)``. ``own_hz``: each run's Hz from its own zeta; otherwise the
    online one for both."""
    h = grid["h"].values
    area = 1.0 / (grid["pm"].values * grid["pn"].values)
    wet = np.broadcast_to(grid["mask_rho"].values > 0, (_NZ, *h.shape))
    hz_on = _layer_thickness(online["zeta"].values, h)
    hz_off = _layer_thickness(offline["zeta"].values, h) if own_hz else hz_on
    d_on = hz_on * online[tracer].values * area
    d_off = hz_off * offline[tracer].values * area
    skill = []
    for rec in range(d_on.shape[0]):
        err = np.sqrt(np.mean((d_on[rec] - d_off[rec])[wet] ** 2))
        skill.append(1.0 - err / np.sqrt(np.mean(d_on[rec][wet] ** 2)))
    return np.array(skill)


@pytest.mark.parametrize("case", SKILL_CASES)
@pytest.mark.parametrize("tracer", R5_TRACERS)
@pytest.mark.parametrize("hz", SKILL_MAX_ERROR)
def test_offline_reproduces_online(skill_offline, online_truth, input_dir, case, tracer, hz):
    """Offline tracers on the online run's saved physics (the same advection and mixing; offline steps of the
    online dt and of another one) keep a mass-weighted skill within SKILL_MAX_ERROR of 1 against the online tracers
    at every record after the first (the shared initial state), in both zeta modes, with the online layer
    thicknesses for both runs and with each run's own."""
    with xr.open_dataset(online_truth) as on, xr.open_dataset(skill_offline[case]["history"]) as off, \
            xr.open_dataset(input_dir / "example_input_grid.nc") as grid:
        on, off, grid = on.load(), off.load(), grid.load()
    nrec = R5_NTIMES * ONLINE_DT // COMPARE_EVERY + 1
    assert off.sizes["time"] == nrec
    on = on.isel(time=slice(0, R5_NTIMES + 1, COMPARE_EVERY // ONLINE_DT))  # the records of the offline times
    np.testing.assert_array_equal(on["ocean_time"].values, off["ocean_time"].values)
    assert np.abs(on[tracer].values[-1] - on[tracer].values[0]).max() > 1e-3, "the online tracer did not move"
    skill = _mass_skill(on, off, grid, tracer, own_hz=hz == "own_hz")[1:]
    print(f"{tracer} {case} {hz}: min skill {skill.min():.9f}")
    bound = SKILL_MAX_ERROR[hz]["same_dt" if SKILL_CASES[case][1] == ONLINE_DT else "other_dt"]
    assert 1 - skill.min() <= bound, f"1 - skill {1 - skill.min()} at record {1 + int(skill.argmin())}, bound {bound}"


def test_offline_skill_run_budget_closes(skill_offline):
    """The offline runs of the skill test in 'carry' close their volume and tracer budgets, with rain and evaporation."""
    for case in ("carry", "carry_dt30"):
        ntimes = R5_NTIMES * ONLINE_DT // SKILL_CASES[case][1]
        _assert_budget_closes(skill_offline[case]["log"], bulk=True, ntimes=ntimes, tracers=R5_TRACERS)


# ---- skipped tracers (offline_skip_zero_tracers) -------------------------------------------------------------
# Five CDR_LITE pairs with nothing alike: 1 is released from step 3, 2 starts nonzero, 3 is released from step 9 (after
# the restart of step NHALF), 4 has boundary data (ALK4, from the files) and nothing else, 5 never gets anything.
# Stepping every tracer, or skipping the zero ones, must give the same values, bit for bit.
SKIP_NPAIRS = 5
SKIP_TRACERS = [f"CDR_OAE_{kind}{n}" for n in range(1, SKIP_NPAIRS + 1) for kind in ("ALK", "DIC")]
SKIP_RELEASE_S = {1: 60.0, 3: 240.0}   # seconds after the start at which the ALK release of the pair begins (1 s ramp)
SKIP_FILE = "cdr_skip_release.nc"


def _skip_cdr_file(out: Path) -> Path:
    """Two parameterized ALK releases (tracer-flux, 1000 mmol/s), on ALK1 and ALK3, zero until their start."""
    day = 86400.0
    t0 = 3653.0   # the start of the run, in days
    times = np.array([t0 - 1] + [t0 + s / day for r in SKIP_RELEASE_S.values() for s in (r, r + 1.0)] + [t0 + 2])
    times = np.unique(times)
    nt = 2 + 2 * SKIP_NPAIRS   # temp, salt and the pairs
    flux = np.zeros((len(times), nt, 2))
    for icdr, (pair, start) in enumerate(SKIP_RELEASE_S.items()):
        flux[times >= t0 + (start + 1.0) / day - 1e-9, 2 + 2 * (pair - 1), icdr] = 1.0e3
    ds = xr.Dataset(
        {
            "cdr_trcflx": (("cdr_time", "nt", "ncdr_parm"), flux, {"units": "mmol/s"}),
            "cdr_lon": (("ncdr_prof",), np.full(2, -120.64)),
            "cdr_lat": (("ncdr_prof",), np.full(2, 34.5349)),
            "cdr_dep": (("ncdr_parm",), np.full(2, 10.0)),
            "cdr_hsc": (("ncdr_parm",), np.full(2, 360.0)),
            "cdr_vsc": (("ncdr_parm",), np.full(2, 5.0)),
        },
        coords={
            "cdr_time": ("cdr_time", times, {"units": "days"}),
            "ncdr_parm": ("ncdr_parm", np.arange(2).astype("int32")),
            "nt": ("nt", np.arange(nt).astype("int32")),
        },
    )
    ds.to_netcdf(out / SKIP_FILE)
    return out / SKIP_FILE


@pytest.fixture(scope="module")
def skip_inputs(input_dir, tmp_path_factory) -> Path:
    """Initial and boundary files of the five pairs (ALK2 smooth and DIC2 uniform in both; ALK4 uniform in the boundary
    file only), the carbonate sensitivities (nonzero, so that the DIC tracers' gas flux reads their ALK) and the release file."""
    out = _write_tracer_inputs(
        input_dir, tmp_path_factory.mktemp("offline_skip_inputs"), (SKIP_TRACERS[2],), (SKIP_TRACERS[3],)
    )
    with xr.open_dataset(out / INPUTS[0], decode_cf=False) as ds:
        ds = ds.load()
    for side in SIDES:
        template = ds[f"temp_{side}"]
        ds[f"{SKIP_TRACERS[6]}_{side}"] = (template.dims, np.ones(template.shape, np.float32))
    ds.to_netcdf(out / INPUTS[0], format="NETCDF3_64BIT")
    params = create_test_namelist_dict(input_dir)["PARAM_SETTINGS"]
    subprocess.run(f"partit {params['np_xi']} {params['np_eta']} {INPUTS[0]}", cwd=out, shell=True, check=True)
    with xr.open_dataset(input_dir / "example_input_grid.nc") as grid:
        shape = (2, *grid["mask_rho"].shape)
    sens = xr.Dataset()
    for name, value in (("ddic_dco2", 1.0), ("ddic_dalk", 0.9)):
        sens[f"{name}_time"] = (f"{name}_time", np.array([3600.0, 3700.0]), {"units": "days since 2000-01-01"})
        sens[name] = ((f"{name}_time", "eta_rho", "xi_rho"), np.full(shape, value))
    sens.to_netcdf(out / SENSITIVITY, format="NETCDF3_64BIT")
    subprocess.run(f"partit {params['np_xi']} {params['np_eta']} {SENSITIVITY}", cwd=out, shell=True, check=True)
    _skip_cdr_file(out)
    return out


def _skip_namelist(input_dir, skip_inputs, physics, skip: bool) -> dict:
    nml = _offline_namelist(input_dir, skip_inputs, physics, bulk=False, offline_skip_zero_tracers=skip)
    nml["PARAM_SETTINGS"].update(nt_passive=0, nt_cdr_oae=SKIP_NPAIRS)
    nml["FORCING_FILES"]["frcfiles"].append(str(skip_inputs / SENSITIVITY))
    nml["CDR_FRC_SETTINGS"].update({
        "cdr_source": True, "cdr_forcing_type": "parameterized", "cdr_relocate_to_wet_pts": True,
        "cdr_ncdr_parm": 2, "cdr_file": str(skip_inputs / SKIP_FILE),
    })
    return nml


@pytest.fixture(scope="module")
def skip_runs(offline_conf, input_dir, skip_inputs, physics, tmp_path_factory) -> dict:
    """The run with the skip (``skip``), the same stepping every tracer (``all``), and the skip run restarted at step
    NHALF (``restarted``): ``{name: {"dir": run directory, "log": its output}}``."""
    runs = {}

    def do(name, nml):
        run_dir = tmp_path_factory.mktemp(f"offline_skip_{name}")
        runs[name] = {"dir": run_dir, "log": offline_conf.run(nml, cwd=run_dir, capture_output=True)}

    do("skip", _skip_namelist(input_dir, skip_inputs, physics, True))
    do("all", _skip_namelist(input_dir, skip_inputs, physics, False))
    first_rst = sorted(runs["skip"]["dir"].glob("roms_rst.*.0.nc"))[0]
    nml = _skip_namelist(input_dir, skip_inputs, physics, True)
    nml["INITIAL_CONDITIONS"]["inifile"] = str(first_rst.parent / (first_rst.name[: -len(".0.nc")] + ".nc"))
    nml["TIME_STEPPING"]["ntimes"] = NTIMES - NHALF
    do("restarted", nml)
    return runs


def _skip_steps(log: str) -> dict:
    """``{tracer: step}`` of the 'stepped from now on' lines of a log."""
    return {name: int(step) for step, name in re.findall(r"OFFLINE skip: iic=\s*(\d+) tracer stepped from now on: (\S+)", log)}


def test_skipping_zero_tracers_changes_nothing(skip_runs):
    """Every tracer of every history record, and every OFF-INV line, is what stepping all the tracers gives; the
    log shows the skip: 8 of the 10 tracers zero at start-up, 6 skipped from the first step (ALK4 is in the boundary files,
    and its DIC4 follows it), pair 1 stepped from step 3, pair 3 from step 9, pair 5 never; without it there is
    none of that. The tracers that must have moved did, and the others are zero."""
    skip, every = skip_runs["skip"], skip_runs["all"]
    inv = lambda log: re.findall(r"OFF-INV .*", log)
    assert len(inv(skip["log"])) == len(inv(every["log"])) >= NTIMES * len(SKIP_TRACERS)
    assert inv(skip["log"]) == inv(every["log"])
    a, b = _history(skip["dir"]), _history(every["dir"])
    final = {}
    for name in SKIP_TRACERS:
        assert np.array_equal(a[name].values, b[name].values), f"{name} differs"
        final[name] = float(np.abs(a[name].values[-1]).max())
    for name in SKIP_TRACERS[:8]:
        assert final[name] > 0, f"{name} did not move"
    assert final["CDR_OAE_ALK5"] == final["CDR_OAE_DIC5"] == 0.0
    assert "OFFLINE skip: 8 of 10 passive/CDR tracers are zero at start-up" in skip["log"]
    assert "OFFLINE skip: 6 tracers skipped from the first step on" in skip["log"]
    assert _skip_steps(skip["log"]) == {
        "CDR_OAE_ALK1": 3, "CDR_OAE_DIC1": 3, "CDR_OAE_ALK3": 9, "CDR_OAE_DIC3": 9,
    }
    assert "OFFLINE skip" not in every["log"]


def test_skip_restart_is_exact(skip_runs):
    """A restart at step NHALF, with pairs 3 and 5 still skipped and pair 1 already stepped, gives the continuous run's
    tracers; it starts with the 4 tracers of pairs 3 and 5, and steps pair 3 from step 9 as the continuous run does."""
    full, restarted = skip_runs["skip"], skip_runs["restarted"]
    a, b = _history(full["dir"]), _history(restarted["dir"])
    times_a, times_b = a["ocean_time"].values, b["ocean_time"].values
    assert times_b[0] == NHALF * DT + times_a[0]
    for name in SKIP_TRACERS:
        for ir, t in enumerate(times_b):
            jf = int(np.flatnonzero(times_a == t)[0])
            assert np.array_equal(b[name].values[ir], a[name].values[jf]), f"{name} at {t}"
    assert "OFFLINE skip: 4 of 10 passive/CDR tracers are zero at start-up" in restarted["log"]
    assert _skip_steps(restarted["log"]) == {"CDR_OAE_ALK3": 9, "CDR_OAE_DIC3": 9}


# ---- one input at a time: a river, a depth-profile release, a surface flux, and one rank ---------------------------
# Each case is a tracer that is zero and has one input that turns nonzero mid-run (or at the first step): the skip run
# must equal the run stepping every tracer, and must have skipped the tracer until then.
T0_DAYS = 3653.0   # the start of the run


def _ramp_times(start_s: float) -> np.ndarray:
    """Record times (days) of a quantity zero before ``start_s`` seconds after the start and constant from 1 s later."""
    return np.array([T0_DAYS - 1.0, T0_DAYS + start_s / 86400.0, T0_DAYS + (start_s + 1.0) / 86400.0, T0_DAYS + 2.0])


def _river_file(out: Path, input_dir: Path, name: str, times: np.ndarray, values, nt: int = 3) -> Path:
    """One river (the example's), 2000 m3/s; temp 17, salt 1 and the last tracer ``values`` at the record ``times`` (days)."""
    with xr.open_dataset(input_dir / "example_input_river_forcing.nc", decode_cf=False) as ex:
        ex = ex.load()
    trc = np.zeros((len(times), nt, 1))
    trc[:, 0, 0] = 17.0
    trc[:, 1, 0] = 1.0
    trc[:, nt - 1, 0] = values
    ds = xr.Dataset(
        {
            "river_volume": (("river_time", "nriver"), np.full((len(times), 1), 2000.0), {"units": "m^3/s"}),
            "river_tracer": (("river_time", "ntracers", "nriver"), trc),
            "river_index": (("eta_rho", "xi_rho"), ex["river_index"].values),
            "river_fraction": (("eta_rho", "xi_rho"), ex["river_fraction"].values),
        },
        coords={"river_time": ("river_time", times, {"units": "days"})},
    )
    ds.to_netcdf(out / name, format="NETCDF3_64BIT")
    params = create_test_namelist_dict(input_dir)["PARAM_SETTINGS"]
    subprocess.run(f"partit {params['np_xi']} {params['np_eta']} {name}", cwd=out, shell=True, check=True)
    return out / name


def _dp_file(out: Path, tracer: str, start_s: float) -> Path:
    """A depth-profile release of ``tracer``: 1000 mmol/s over the ten layers from ``start_s`` seconds after the start."""
    times = _ramp_times(start_s)
    flux = np.zeros((len(times), 10, 1, 1))
    flux[2:] = 100.0
    ds = xr.Dataset(
        {
            "cdr_trcflx_profile": (("cdr_time", "s_rho", "tracer", "ncdr_prof"), flux, {"units": "mmol/s"}),
            "cdr_layer_thickness": (("cdr_time", "s_rho", "ncdr_prof"), np.ones((len(times), 10, 1))),
            "cdr_trc_name": (("tracer",), np.array([tracer.encode()], dtype="S16")),
            "cdr_lon": (("ncdr_prof",), np.full(1, -120.64)),
            "cdr_lat": (("ncdr_prof",), np.full(1, 34.5349)),
        },
        coords={"cdr_time": ("cdr_time", times, {"units": "days"}), "s_rho": ("s_rho", np.arange(10, dtype="int32"))},
    )
    ds.to_netcdf(out / "cdr_skip_dp.nc", encoding={"cdr_trc_name": {"char_dim_name": "nchar"}})
    return out / "cdr_skip_dp.nc"


def _flux_file(out: Path, input_dir: Path, tracer: str, start_s: float) -> Path:
    """The surface flux ``<tracer>_flx`` (mmol/m2/s), zero until ``start_s`` seconds after the start and then 1e-3."""
    times = _ramp_times(start_s)
    with xr.open_dataset(input_dir / "example_input_grid.nc") as grid:
        shape = grid["mask_rho"].shape
    flux = np.zeros((len(times), *shape))
    flux[2:] = 1.0e-3
    ds = xr.Dataset(
        {f"{tracer}_flx": (("CDR_time", "eta_rho", "xi_rho"), flux)},
        coords={"CDR_time": ("CDR_time", times, {"units": "days since 2000-01-01"})},
    )
    name = "flux_skip.nc"
    ds.to_netcdf(out / name, format="NETCDF3_64BIT")
    params = create_test_namelist_dict(input_dir)["PARAM_SETTINGS"]
    subprocess.run(f"partit {params['np_xi']} {params['np_eta']} {name}", cwd=out, shell=True, check=True)
    return out / name


def _skip_pair_runs(offline_conf, input_dir, skip_inputs, physics, tmp_path, edit, layout=None) -> tuple:
    """The skip run and the all-tracers run of ``_skip_namelist`` edited by ``edit(nml)``: (logs, skip dir, all dir)."""
    logs = {}
    for name, skip in (("skip", True), ("all", False)):
        nml = _skip_namelist(input_dir, skip_inputs, physics, skip)
        edit(nml)
        if layout is not None:
            nml = _relayout(nml, tmp_path / "inputs", *layout)
        (tmp_path / name).mkdir()
        logs[name] = offline_conf.run(nml, cwd=tmp_path / name, capture_output=True)
    return logs, tmp_path / "skip", tmp_path / "all"


def _relayout(nml: dict, target: Path, npx: int, npy: int) -> dict:
    """Copy every input of nml into target, partitioned for npx x npy ranks, and repoint nml."""
    import shutil

    target.mkdir(parents=True, exist_ok=True)

    def move(path: str) -> str:
        p = Path(path)
        dst = target / p.name
        if not dst.exists():
            shutil.copy(p, dst)
            if (p.parent / f"{p.stem}.0.nc").exists():
                subprocess.run(["partit", str(npx), str(npy), p.name], cwd=target, check=True, capture_output=True)
        return str(dst)

    nml["GRID_SETTINGS"]["grdname"] = move(nml["GRID_SETTINGS"]["grdname"])
    nml["INITIAL_CONDITIONS"]["inifile"] = move(nml["INITIAL_CONDITIONS"]["inifile"])
    nml["FORCING_FILES"]["frcfiles"] = [move(f) for f in nml["FORCING_FILES"]["frcfiles"]]
    if nml["CDR_FRC_SETTINGS"].get("cdr_source"):
        nml["CDR_FRC_SETTINGS"]["cdr_file"] = move(nml["CDR_FRC_SETTINGS"]["cdr_file"])
    nml["PARAM_SETTINGS"]["np_xi"] = npx
    nml["PARAM_SETTINGS"]["np_eta"] = npy
    return nml


def _assert_skip_equals_all(logs, skip_dir, all_dir, tracers, first_step: int, skipped_before: int, moving=None):
    """Same tracers and OFF-INV lines; ``skipped_before`` tracers skipped from the first step, all stepped from step
    ``first_step`` (the 'stepped from now on' lines), and the tracers moved."""
    a, b = _history(skip_dir), _history(all_dir)
    for name in tracers:
        assert np.array_equal(a[name].values, b[name].values), f"{name} differs"
        if moving is None or name in moving:
            assert np.abs(b[name].values[-1]).max() > 0, f"{name} did not move"
    inv = lambda log: re.findall(r"OFF-INV .*", log)
    assert inv(logs["skip"]) == inv(logs["all"])
    assert f"OFFLINE skip: {skipped_before} tracers skipped from the first step on" in logs["skip"]
    steps = _skip_steps(logs["skip"])
    assert sorted(steps) == sorted(tracers) and set(steps.values()) == {first_step}, steps
    assert "OFFLINE skip" not in logs["all"]


def test_river_turning_nonzero_mid_run(offline_conf, input_dir, skip_inputs, physics, tmp_path):
    """A passive tracer whose river value turns nonzero at the start of step 6 (zero at the n+1/2 of step 5): the predictor
    of step 6 reads it, so the predictor check must step the tracer then."""
    river = _river_file(skip_inputs, input_dir, "river_mid_run.nc", _ramp_times(145.0), [0, 0, 5, 5])

    def edit(nml):
        nml["PARAM_SETTINGS"].update(nt_passive=1, nt_cdr_oae=0)
        nml["CDR_FRC_SETTINGS"]["cdr_source"] = False
        nml["FORCING_FILES"]["frcfiles"].append(str(river))
        nml["RIVER_FRC_SETTINGS"].update(river_source=True, nriv=1)

    logs, a, b = _skip_pair_runs(offline_conf, input_dir, skip_inputs, physics, tmp_path, edit)
    _assert_skip_equals_all(logs, a, b, ["passive_tracer1"], first_step=6, skipped_before=1)


def test_river_nonzero_only_at_the_first_predictor(offline_conf, input_dir, skip_inputs, physics, tmp_path):
    """A river value nonzero at the first step's n and zero from n+1/2 on (the n of step 1 is the start): the first
    predictor must read it, so the tracer is never skipped (0 skipped from the first step)."""
    times = np.array([T0_DAYS - 1.0, T0_DAYS + 10.0 / 86400.0, T0_DAYS + 2.0])
    river = _river_file(skip_inputs, input_dir, "river_first_step.nc", times, [5, 0, 0])

    def edit(nml):
        nml["PARAM_SETTINGS"].update(nt_passive=1, nt_cdr_oae=0)
        nml["CDR_FRC_SETTINGS"]["cdr_source"] = False
        nml["FORCING_FILES"]["frcfiles"].append(str(river))
        nml["RIVER_FRC_SETTINGS"].update(river_source=True, nriv=1)

    logs, a, b = _skip_pair_runs(offline_conf, input_dir, skip_inputs, physics, tmp_path, edit)
    # The OFF-INV lines are not compared here: at 4 ranks two ranks hold +-2.4e-3 of the tracer, cancelling to 2e-12,
    # so the printed inventory depends on the order MPI_Allreduce adds the per-rank sums. That order is the same in
    # every run of one setup but differs between these two runs, whose fields and per-rank sums are bit-identical.
    assert np.array_equal(_history(a)["passive_tracer1"].values, _history(b)["passive_tracer1"].values)
    assert np.abs(_history(b)["passive_tracer1"].values[-1]).max() > 0
    assert "OFFLINE skip: 0 tracers skipped from the first step on" in logs["skip"]


def test_depth_profile_release_starting_mid_run(offline_conf, input_dir, skip_inputs, physics, tmp_path):
    """A depth_profiles release of ALK1 (cdr_flx is 1 all run, the release is in cdr_prf) from step 6: the pair is skipped
    until then, whatever the forcing type."""
    dp = _dp_file(skip_inputs, "CDR_OAE_ALK1", 145.0)

    def edit(nml):
        nml["PARAM_SETTINGS"].update(nt_passive=0, nt_cdr_oae=1)
        nml["CDR_FRC_SETTINGS"].update(cdr_forcing_type="depth_profiles", cdr_ncdr_parm=0, cdr_nz_chd=10, cdr_file=str(dp))

    logs, a, b = _skip_pair_runs(offline_conf, input_dir, skip_inputs, physics, tmp_path, edit)
    _assert_skip_equals_all(logs, a, b, SKIP_TRACERS[:2], first_step=6, skipped_before=2)


def test_surface_flux_turning_nonzero_mid_run(offline_conf, input_dir, skip_inputs, physics, tmp_path):
    """A CDR DIC tracer whose only input is a surface flux file, nonzero from step 6 (and no release, river or boundary
    data): the pair is skipped until then."""
    flx = _flux_file(skip_inputs, input_dir, "CDR_OAE_DIC1", 145.0)

    def edit(nml):
        nml["PARAM_SETTINGS"].update(nt_passive=0, nt_cdr_oae=1)
        nml["CDR_FRC_SETTINGS"]["cdr_source"] = False
        nml["FORCING_FILES"]["frcfiles"].append(str(flx))

    logs, a, b = _skip_pair_runs(offline_conf, input_dir, skip_inputs, physics, tmp_path, edit)
    _assert_skip_equals_all(logs, a, b, SKIP_TRACERS[:2], first_step=6, skipped_before=2, moving=[SKIP_TRACERS[1]])


def test_skipping_is_exact_on_one_rank(offline_conf, input_dir, skip_inputs, physics, tmp_path):
    """The five-pair run of ``test_skipping_zero_tracers_changes_nothing`` on one rank."""
    logs, a, b = _skip_pair_runs(offline_conf, input_dir, skip_inputs, physics, tmp_path, lambda nml: None, layout=(1, 1))
    ha, hb = _history(a), _history(b)
    for name in SKIP_TRACERS:
        assert np.array_equal(ha[name].values, hb[name].values), f"{name} differs"
    assert _skip_steps(logs["skip"]) == {"CDR_OAE_ALK1": 3, "CDR_OAE_DIC1": 3, "CDR_OAE_ALK3": 9, "CDR_OAE_DIC3": 9}


# ---- exact replay of the online run (wrt_offline_step, offline_read_step_fields) ---------------------------
# An online run with bulk surface forcing (rain and evaporation, so P - E is nonzero) saves, every step, the predictor's
# and the corrector's layer fluxes, AKs and P - E (``roms_offstep``). Offline, on the history thinned to every REPLAY_EVERY steps (so that the physics is
# interpolated in time, and the SST with it) plus those files, with offline_bulk_frc = .true., the tracers must be the online ones. Per-rank and PIO builds.
REPLAY_STEPS = 31       # online steps; the history has a record at each, from the start
REPLAY_OFF_STEPS = 27   # offline steps: the thinned history (every REPLAY_EVERY) needs a record strictly after the end
REPLAY_EVERY = 3
REPLAY_NRPF = 12        # records per per-step file: three files of 12, 12 and 7 records
# Largest |online - offline| of a tracer (values 0 to 2) allowed in the replay: the largest found was 9e-15 (gnu, -O0, 4
# ranks, per rank and with PIO), so 1e-12 leaves a factor 100 for compilers and later changes at roundoff. The same run
# without the read differs by 5e-3 or more; it must differ by REPLAY_MIN_WITHOUT, so that the read is what makes them equal.
# obc_t = 'gradient': the tracer boundary values with 'orlanski' still use the half-step velocity of the interpolated
# physics, which the replay does not give (the same test with 'orlanski': 5e-4 and 8e-5 with the read, 7e-3 and 5e-3 without).
REPLAY_OBC_T = "gradient"
REPLAY_TOL = 1e-12
REPLAY_MIN_WITHOUT = 1e-8


@pytest.fixture(scope="module", params=[False, True], ids=["per_rank", "parallel_io"])
def step_conf(request, tmp_path_factory) -> ROMSConfiguration:
    """The physics build, per-rank and with PIO."""
    pio = request.param
    conf = ROMSConfiguration(location=tmp_path_factory.mktemp("step_build_pio" if pio else "step_build"), pio=pio)
    conf.compile()
    return conf


@pytest.fixture(scope="module")
def step_grid_dir(step_conf, input_dir, tmp_path_factory) -> Path:
    """The directory of the grid and surface forcing files: the suite's inputs, or for PIO classic-format copies (it reads
    joined files)."""
    if not step_conf.pio:
        return input_dir
    out = tmp_path_factory.mktemp("step_pio_grid")
    for name in ("example_input_grid.nc", "example_input_surface_forcing.nc"):
        with xr.open_dataset(input_dir / name, decode_cf=False) as ds:
            ds.load().to_netcdf(out / name, format="NETCDF3_64BIT")
    return out


def _step_namelist(grid_dir: Path, skill_inputs: Path, ntimes: int) -> dict:
    """The two tracers (``skill_inputs``) from the initial file, bulk surface forcing (rain and evaporation), history
    every step."""
    nml = create_test_namelist_dict(grid_dir)
    nml["TIME_STEPPING"].update(dt=ONLINE_DT, ntimes=ntimes)
    nml["PARAM_SETTINGS"]["nt_passive"] = len(R5_TRACERS)
    nml["INITIAL_CONDITIONS"]["inifile"] = str(skill_inputs / INPUTS[1])
    nml["FORCING_FILES"]["frcfiles"] = [
        str(skill_inputs / INPUTS[0]), str(skill_inputs / SKILL_BRY), str(grid_dir / "example_input_surface_forcing.nc"),
    ]
    nml["SURF_FRC_SETTINGS"]["surf_frc_type"] = "bulk"
    nml["BOUNDARY_SETTINGS"]["obc_t"] = REPLAY_OBC_T
    nml["BASIC_OUTPUT_SETTINGS"].update(output_period_his=ONLINE_DT, nrpf_his=ntimes + 1)
    nml["TS_OUTPUT_SETTINGS"].update(wrt_temp=True, wrt_salt=True)
    return nml


def _joined_outputs(conf: ROMSConfiguration, run_dir: Path, root: str) -> list:
    """The files ``<root>.<date>`` of a run, in time order, each joined (one file per date with PIO, one per rank without)."""
    if conf.pio:
        return sorted(run_dir.glob(f"{root}.*.nc"))
    prefixes = sorted(f.name[: -len(".0.nc")] for f in run_dir.glob(f"{root}.*.0.nc"))
    return [join_output(run_dir, prefix) for prefix in prefixes]


def _partition(conf: ROMSConfiguration, path: Path) -> Path:
    """A file written whole, as the per-rank build reads it (``<name>.<rank>.nc`` beside it); PIO reads it as it is."""
    if not conf.pio:
        params = create_test_namelist_dict(path.parent)["PARAM_SETTINGS"]
        subprocess.run(f"partit {params['np_xi']} {params['np_eta']} {path.name}", cwd=path.parent, shell=True, check=True)
    return path


def _step_online(conf, grid_dir, skill_inputs, tmp_path_factory, name: str, wrt: bool) -> dict:
    nml = _step_namelist(grid_dir, skill_inputs, REPLAY_STEPS)
    if wrt:
        nml["OFFLINE_STEP_OUTPUT_SETTINGS"] = {"wrt_offline_step": True, "nrpf_offline_step": REPLAY_NRPF}
    run_dir = tmp_path_factory.mktemp(name)
    conf.run(nml, cwd=run_dir)
    (history,) = _joined_outputs(conf, run_dir, "roms_his")
    return {"dir": run_dir, "history": history, "steps": _joined_outputs(conf, run_dir, "roms_offstep")}


@pytest.fixture(scope="module")
def step_online(step_conf, step_grid_dir, skill_inputs, tmp_path_factory) -> dict:
    """The online run that saves the per-step fields, and the same run without them."""
    return {
        "with": _step_online(step_conf, step_grid_dir, skill_inputs, tmp_path_factory, "step_online", True),
        "without": _step_online(step_conf, step_grid_dir, skill_inputs, tmp_path_factory, "step_online_off", False),
    }


def _replay_namelist(conf, grid_dir, skill_inputs, thinned: Path, steps: list, read: bool) -> dict:
    nml = _step_namelist(grid_dir, skill_inputs, REPLAY_OFF_STEPS)
    nml["FORCING_FILES"]["frcfiles"] += [str(thinned)] + ([str(f) for f in steps] if read else [])
    nml["BASIC_OUTPUT_SETTINGS"].update(wrt_Akt=False, wrt_avg_Akt=False)
    nml["OFFLINE_SETTINGS"] = {
        "offline": True, "offline_zeta_mode": "carry", "offline_bulk_frc": True, "offline_read_step_fields": read,
    }
    return nml


@pytest.fixture(scope="module")
def thinned_physics(step_conf, step_online, tmp_path_factory) -> Path:
    """The online history at every REPLAY_EVERY-th step (the time variable and the attributes kept)."""
    out = tmp_path_factory.mktemp("step_replay_physics") / "thinned_physics.nc"
    with xr.open_dataset(step_online["with"]["history"], decode_cf=False) as ds:
        ds.isel(time=slice(0, None, REPLAY_EVERY)).load().to_netcdf(out, format="NETCDF3_64BIT")
    return _partition(step_conf, out)


@pytest.fixture(scope="module")
def step_replay(step_conf, step_grid_dir, skill_inputs, step_online, thinned_physics, tmp_path_factory) -> dict:
    """Offline runs on the thinned physics, with the per-step files read (``read``) and without (``noread``)."""
    runs = {}
    for name, read in (("read", True), ("noread", False)):
        nml = _replay_namelist(step_conf, step_grid_dir, skill_inputs, thinned_physics, step_online["with"]["steps"], read)
        run_dir = tmp_path_factory.mktemp(f"step_replay_{name}")
        log = step_conf.run(nml, cwd=run_dir, capture_output=True)
        (history,) = _joined_outputs(step_conf, run_dir, "roms_his")
        runs[name] = {"history": history, "log": log, "dir": run_dir}
    return runs


def _tracer_difference(online: Path, offline: Path) -> dict:
    """``{tracer: (largest |online - offline| over the records of the offline run, largest change of the online tracer)}``."""
    with xr.open_dataset(online) as on, xr.open_dataset(offline) as off:
        n = off.sizes["time"]
        np.testing.assert_array_equal(on["ocean_time"].values[:n], off["ocean_time"].values)
        out = {}
        for tracer in R5_TRACERS:
            a, b = on[tracer].values[:n], off[tracer].values
            out[tracer] = (float(np.abs(a - b).max()), float(np.abs(a[-1] - a[0]).max()))
        return out


def test_step_output_does_not_change_the_run(step_online):
    """With wrt_offline_step the history of the online run is bit for bit the one without it."""
    with xr.open_dataset(step_online["with"]["history"]) as a, xr.open_dataset(step_online["without"]["history"]) as b:
        assert set(a.data_vars) == set(b.data_vars)
        for name in a.data_vars:
            assert np.array_equal(a[name].values, b[name].values, equal_nan=True), f"{name} differs"
    assert not step_online["without"]["steps"], "a run without wrt_offline_step wrote a per-step file"


def test_step_file_layout(step_online):
    """One record per step, stamped with the start of the step, in files of REPLAY_NRPF records: the six 3-D fields on the
    history's grids and the two P - E fields, the time variable with the units of ocean_time and the global attribute dt."""
    files = step_online["with"]["steps"]
    assert len(files) == -(-REPLAY_STEPS // REPLAY_NRPF)
    times = []
    with xr.open_dataset(step_online["with"]["history"], decode_cf=False) as his:
        for path in files:
            with xr.open_dataset(path, decode_cf=False) as ds:
                assert ds.attrs["dt"] == ONLINE_DT
                assert ds["offstep_time"].attrs["units"] == his["ocean_time"].attrs["units"]
                assert ds["offstep_time"].attrs["long_name"] == his["ocean_time"].attrs["long_name"]
                for kind in ("pred", "corr"):
                    assert ds[f"swflx_{kind}"].dims == ("time", "eta_rho", "xi_rho")
                    assert ds[f"swflx_{kind}"].attrs["units"] == "m/s"
                    assert np.abs(ds[f"swflx_{kind}"].values).max() > 0, "the online P - E is zero"
                    assert ds[f"FlxU_{kind}"].dims == ("time", "s_rho", "eta_rho", "xi_u")
                    assert ds[f"FlxV_{kind}"].dims == ("time", "s_rho", "eta_v", "xi_rho")
                    assert ds[f"AKs_{kind}"].dims == ("time", "s_w", "eta_rho", "xi_rho")
                    assert ds[f"FlxU_{kind}"].attrs["units"] == "m3/s"
                    assert ds[f"AKs_{kind}"].attrs["units"] == his["AKs"].attrs["units"]
                    assert np.abs(ds[f"FlxU_{kind}"].values).max() > 0
                times.append(ds["offstep_time"].values)
        # the history has a record at every step, the first at the start: the step's start is the time of its record
        np.testing.assert_array_equal(np.concatenate(times), his["ocean_time"].values[:REPLAY_STEPS])
    assert [len(t) for t in times] == [REPLAY_NRPF, REPLAY_NRPF, REPLAY_STEPS - 2 * REPLAY_NRPF]


def test_exact_replay(step_replay, step_online):
    """The tracers stepped offline on the thinned physics and the per-step files equal the online tracers to roundoff; the
    same run without the read does not, so the read is what makes them equal."""
    read = _tracer_difference(step_online["with"]["history"], step_replay["read"]["history"])
    noread = _tracer_difference(step_online["with"]["history"], step_replay["noread"]["history"])
    print(f"replay |online - offline| (with read, without read, online change): "
          f"{ {t: (read[t][0], noread[t][0], read[t][1]) for t in R5_TRACERS} }")
    for tracer in R5_TRACERS:
        assert read[tracer][1] > 1e-3, f"the online {tracer} did not move"
        assert read[tracer][0] <= REPLAY_TOL, f"{tracer}: {read[tracer][0]} with the per-step read"
        assert noread[tracer][0] >= REPLAY_MIN_WITHOUT, f"{tracer}: {noread[tracer][0]} without the read"


def _stopped(conf, nml, run_dir, message: str, label: str):
    assert_run_rejected(conf, nml, run_dir, [message], label=label, absent=["MPI_run_time ="])


def test_replay_stops_without_the_record_of_a_step(step_conf, step_grid_dir, skill_inputs, step_online, thinned_physics,
                                                   tmp_path):
    """The per-step file must hold a record at the start of every step: ROMS stops at start-up when the first or the last is
    missing, and at the step when one in between is."""
    steps = step_online["with"]["steps"]
    with xr.open_mfdataset(steps, decode_cf=False, combine="nested", concat_dim="time") as ds:
        full = ds.load()
    for label, drop, message in (
        ("starts later", [0, 1], "no per-step record at the start of the first step"),
        ("ends early", [REPLAY_OFF_STEPS - 1], "no per-step record at the start of the last step"),
        ("gap", [10], "no record at the start of the step, t ="),
    ):
        keep = [i for i in range(full.sizes["time"]) if i not in drop]
        broken = tmp_path / f"broken_{label.replace(' ', '_')}.nc"
        full.isel(time=keep).to_netcdf(broken, format="NETCDF3_64BIT")
        _partition(step_conf, broken)
        nml = _replay_namelist(step_conf, step_grid_dir, skill_inputs, thinned_physics, [broken], True)
        _stopped(step_conf, nml, tmp_path, message, label)


def test_replay_stops_with_files_out_of_time_order(step_conf, step_grid_dir, skill_inputs, step_online, thinned_physics,
                                                   tmp_path):
    """Per-step files listed out of time order stop at start-up, saying to list them in time order."""
    steps = list(step_online["with"]["steps"])
    steps[0], steps[1] = steps[1], steps[0]
    nml = _replay_namelist(step_conf, step_grid_dir, skill_inputs, thinned_physics, steps, True)
    _stopped(step_conf, nml, tmp_path, "list them in time order, earliest first", "swapped files")


def test_replay_with_records_repeated_at_a_file_boundary(step_conf, step_grid_dir, skill_inputs, step_online,
                                                         thinned_physics, tmp_path):
    """Files in time order whose records overlap, as a crash restart leaves them (records 0-11, 6-23 and 24-30), are
    replayed: the earlier file's records are used, and the tracers still equal the online ones."""
    first, second, third = step_online["with"]["steps"]
    with xr.open_dataset(first, decode_cf=False) as a, xr.open_dataset(second, decode_cf=False) as b:
        merged = xr.concat([a.isel(time=slice(6, None)).load(), b.load()], dim="time", data_vars="minimal",
                           coords="minimal", compat="override")
        merged.attrs = b.attrs
        merged.to_netcdf(tmp_path / "overlap.nc", format="NETCDF3_64BIT")
    _partition(step_conf, tmp_path / "overlap.nc")
    nml = _replay_namelist(step_conf, step_grid_dir, skill_inputs, thinned_physics,
                           [first, tmp_path / "overlap.nc", third], True)
    step_conf.run(nml, cwd=tmp_path, capture_output=True)
    (history,) = _joined_outputs(step_conf, tmp_path, "roms_his")
    for tracer, (diff, moved) in _tracer_difference(step_online["with"]["history"], history).items():
        assert moved > 1e-3, f"the online {tracer} did not move"
        assert diff <= REPLAY_TOL, f"{tracer}: {diff} with overlapping files"

# ---- local sub-steps (offline_substeps, offline_substep_mod.F90) -------------------------------------------------------
# The box straddles both rank seams of the 2x2 layout (xi 20|21, eta 10|11) and sits clear of the open boundaries, where
# no zone is made. The test box has no column near Courant number 0.9, so the zone is forced.
BOX = [15, 24, 6, 13]
ZONE_LINE = re.compile(r"OFFLINE substeps: step (\d+) N (\d+) zone columns (\d+)")


def _zone_lines(log: str) -> list:
    """``[(N, zone columns)]`` of every logged step."""
    return [(int(n), int(c)) for _, n, c in ZONE_LINE.findall(log)]


def _substep_nml(input_dir, tracer_inputs, physics, **offline) -> dict:
    return _offline_namelist(input_dir, tracer_inputs, physics, bulk=False, offline_substeps=True, **offline)


def _wet_values(input_dir, his, name="passive_tracer2"):
    """The history values of ``name`` at the wet points, every record and level."""
    with xr.open_dataset(input_dir / "example_input_grid.nc") as grid:
        mask = grid["mask_rho"].values > 0
    values = his[name].values
    return values[np.broadcast_to(mask, values.shape)]


@pytest.fixture(scope="module")
def substep_runs(offline_conf, input_dir, tracer_inputs, physics, tmp_path_factory) -> dict:
    """The switch on with no box ('empty'), with the forced box and N = 3 ('box'), and that run restarted ('box_restarted')."""
    runs = {}

    def do(name, nml):
        run_dir = tmp_path_factory.mktemp(f"substep_{name}")
        runs[name] = {"dir": run_dir, "log": offline_conf.run(nml, cwd=run_dir, capture_output=True)}

    box = {"offline_substep_box": BOX, "offline_substep_n": 3}
    do("empty", _substep_nml(input_dir, tracer_inputs, physics))
    do("box", _substep_nml(input_dir, tracer_inputs, physics, **box))
    first_rst = sorted(runs["box"]["dir"].glob("roms_rst.*.0.nc"))[0]
    nml = _substep_nml(input_dir, tracer_inputs, physics, **box)
    nml["INITIAL_CONDITIONS"]["inifile"] = str(first_rst.parent / (first_rst.name[: -len(".0.nc")] + ".nc"))
    nml["TIME_STEPPING"]["ntimes"] = NTIMES - NHALF
    do("box_restarted", nml)
    return runs


def test_substeps_without_a_zone_change_nothing(offline_runs, substep_runs):
    """T1: the switch on, no box and no fast column (none above the default offline_substep_courant 0.3): every tracer of every record equals the switch-off run."""
    off, on = _history(offline_runs["full"]["dir"]), _history(substep_runs["empty"]["dir"])
    for name in ("passive_tracer1", "passive_tracer2"):
        assert np.array_equal(off[name].values, on[name].values), name
    assert set(_zone_lines(substep_runs["empty"]["log"])) == {(0, 0)}


def test_substeps_in_a_forced_box(offline_runs, substep_runs, input_dir):
    """T2: a box across both rank seams, N = 3: the budget closes, a uniform tracer stays uniform, the zone exists and
    changed the other tracer."""
    log = substep_runs["box"]["log"]
    _assert_budget_closes(log, bulk=False)
    his = _history(substep_runs["box"]["dir"])
    assert np.abs(_wet_values(input_dir, his) - 1.0).max() <= TOL
    zones = _zone_lines(log)
    assert len(zones) == NTIMES and all(n == 3 and c > 0 for n, c in zones)
    off = _history(offline_runs["full"]["dir"])
    assert np.abs(his["passive_tracer1"].values - off["passive_tracer1"].values).max() > 1e-6


def test_substeps_restart_is_exact(substep_runs):
    """T3: with the forced box, a run restarted mid-way equals the continuous run."""
    _assert_restart_exact(substep_runs["box"]["dir"], substep_runs["box_restarted"]["dir"])


def test_substeps_keep_to_the_rank_layout(offline_conf, input_dir, tracer_inputs, physics, substep_runs, tmp_path):
    """T6: the forced-box run on 2x1 ranks equals the one on 2x2."""
    nml = _relayout(_substep_nml(input_dir, tracer_inputs, physics, offline_substep_box=BOX, offline_substep_n=3),
                    tmp_path / "inputs", 2, 1)
    (tmp_path / "run").mkdir()
    offline_conf.run(nml, cwd=tmp_path / "run", capture_output=True)
    a, b = _history(substep_runs["box"]["dir"]), _history(tmp_path / "run")
    for name in ("passive_tracer1", "passive_tracer2"):
        assert np.array_equal(a[name].values, b[name].values), name


def test_substep_zone_leaves_river_cells_out(offline_conf, input_dir, tracer_inputs, physics, substep_runs, tmp_path):
    """T4: a box around the river's wet cells: the budget closes with the river (concentration 1 in the uniform tracer), and
    the zone has fewer columns than the same box without the river, whose faces keep the ordinary flux."""
    with xr.open_dataset(input_dir / "example_input_river_forcing.nc") as ex:
        j, i = np.argwhere(ex["river_index"].values > 0)[0]
    box = [max(int(i) - 4, 1), int(i) + 4, max(int(j) - 4, 1), int(j) + 4]
    river = _river_file(tmp_path, input_dir, "river_box.nc", _ramp_times(0.0), 1.0, nt=4)
    nml = _substep_nml(input_dir, tracer_inputs, physics, offline_substep_box=box, offline_substep_n=3)
    nml["FORCING_FILES"]["frcfiles"].append(str(river))
    nml["RIVER_FRC_SETTINGS"].update(river_source=True, nriv=1)
    (tmp_path / "run").mkdir()
    log = offline_conf.run(nml, cwd=tmp_path / "run", capture_output=True)
    _assert_budget_closes(log, bulk=False)
    with_river = _zone_lines(log)[0][1]
    nml = _substep_nml(input_dir, tracer_inputs, physics, offline_substep_box=box, offline_substep_n=3)
    (tmp_path / "plain").mkdir()
    without = _zone_lines(offline_conf.run(nml, cwd=tmp_path / "plain", capture_output=True))[0][1]
    assert 0 < with_river < without, (with_river, without, box)


def _edited_physics(physics: Path, input_dir: Path, out: Path, name: str, edit) -> Path:
    """A copy of the saved physics with ``edit(variable name, values)`` applied to every variable but the time ones,
    partitioned as the suite runs."""
    with xr.open_dataset(physics, decode_cf=False) as ds:
        ds = ds.load()
    for v in ds.data_vars:
        if ds[v].dims and ds[v].dims[0] == "time" and v not in ("ocean_time", "time_step"):
            ds[v].values[...] = edit(v, ds[v].values)
    ds.to_netcdf(out / name, format="NETCDF3_64BIT")
    params = create_test_namelist_dict(input_dir)["PARAM_SETTINGS"]
    subprocess.run(f"partit {params['np_xi']} {params['np_eta']} {name}", cwd=out, shell=True, check=True)
    return out / name


def _steady(name, values):
    return np.broadcast_to(values[0:1], values.shape)


COURANT_NATURAL = 2.5   # the gyre's largest column Courant number: N = ceil(2.5/0.8) = 4
BAND_CENTRE, BAND_RADIUS, BAND_COURANT = (4.0, 9.5), 3.5, 1.5   # a gyre over the western open-boundary band
COURANT_TOO_FAST = 20.0  # ... and this one needs more than 16 sub-steps
EDGE_RATIO = 0.8   # the sub-steps' error in the zone against the plain run at 2*DT (measured 0.64)


TRACERS = ("passive_tracer1", "passive_tracer2")


def _substep_errors(offline_conf, input_dir, tracer_inputs, phys, tmp_path, k, box=None, reach=None, n=None, flux_cor=False):
    """Runs on the physics ``phys``: "small" plain at ``k``*DT/``n``, "big" plain at ``k``*DT, and "sub" at ``k``*DT with the
    sub-steps, ``offline_substep_n = n`` (default ``k``, so "small" is at DT) and the forced ``box`` (``[i0, i1, j0, j1]``,
    default the whole interior). Returns
    ``{tracer: (d_sub, d_big)}`` for passive_tracer1 (not uniform) and passive_tracer2 (uniform): the relative error against "small", over the wet cells of the zone, that is the
    box grown by ``reach`` cells (default: all of it) outside the 2-cell band at the open boundaries, where the zone never
    goes. Outside the zone the sub-step run is the plain run at ``k``*DT, and the band would dominate the error there.
    With ``flux_cor`` every run has offline_flux_cor on, with a zero correction (``_write_zero_flux_cor``)."""
    with xr.open_dataset(input_dir / "example_input_grid.nc") as grid:
        mask = grid["mask_rho"].values > 0
    ny, nx = mask.shape[0] - 2, mask.shape[1] - 2
    box = box or [1, nx, 1, ny]
    n = n or k
    assert (k * DT) % n == 0
    forced = {"offline_substeps": True, "offline_substep_n": n, "offline_substep_box": box}
    nbig = NTIMES // k       # the large steps; every run covers the same time, one history record per large step
    his = {}
    for name, dt, offline in (("small", k * DT // n, {}), ("big", k * DT, {}), ("sub", k * DT, forced)):
        (tmp_path / name).mkdir()
        if flux_cor:
            offline = offline | {"offline_flux_cor": True}
        nml = _offline_namelist(input_dir, tracer_inputs, phys, bulk=False, **offline)
        nml["TIME_STEPPING"].update(dt=dt, ntimes=nbig * k * DT // dt)
        nml["BASIC_OUTPUT_SETTINGS"].update(output_period_his=k * DT, nrpf_his=nbig, output_period_rst=nbig * k * DT)
        if flux_cor:
            cor = _write_zero_flux_cor(tmp_path / name, phys, input_dir, "none", dt=dt)
            nml["FORCING_FILES"]["frcfiles"].append(str(cor))
        offline_conf.run(nml, cwd=tmp_path / name, capture_output=True)
        his[name] = {t: _history(tmp_path / name)[t].values for t in TRACERS}
    jj, ii = np.meshgrid(np.arange(ny + 2), np.arange(nx + 2), indexing="ij")
    around = np.ones_like(mask)
    if reach is not None:
        around = ((ii >= box[0] - reach) & (ii <= box[1] + reach) & (jj >= box[2] - reach) & (jj <= box[3] + reach))
    band = (ii <= 2) | (ii >= nx - 1) | (jj <= 2) | (jj >= ny - 1)
    region = np.broadcast_to(mask & around & ~band, his["small"]["passive_tracer1"].shape)   # the zone, edge rows included

    def dist(run, t):
        return np.linalg.norm((his[run][t] - his["small"][t])[region]) / np.linalg.norm(his["small"][t][region])
    return {t: (dist("sub", t), dist("big", t)) for t in TRACERS}


def test_substep_edges_add_no_error_beyond_the_large_step(
    offline_conf, input_dir, tracer_inputs, physics, tmp_path
):
    """Guards the edge treatment: on steady physics (no sampling error of the transports in time), a forced box with N = 2
    at 2*DT is closer to the plain run at DT, in the zone (the box grown by 2 cells, edge rows included), than the plain
    run at 2*DT is: at most ``EDGE_RATIO`` of its error. The error is measured there only: outside the zone the sub-step
    run is the plain run at 2*DT, and the open-boundary band, where the zone never goes, would dominate it. A first-order
    upstream edge flux (47 times the large step's error), or outside cells held at T(n) while the outer step's edge faces
    read the step's n+1/2 value, fail it."""
    steady = _edited_physics(physics, input_dir, tmp_path, "steady_phys.nc", _steady)
    d_sub, d_plain = _substep_errors(offline_conf, input_dir, tracer_inputs, steady, tmp_path, 2, box=BOX, reach=2)[TRACERS[0]]
    print(f"edge guard: d_sub = {d_sub:.4e}, d_plain = {d_plain:.4e}")
    assert d_plain > 0 and d_sub <= EDGE_RATIO * d_plain


def test_substeps_keep_the_open_boundary_band_out_of_the_zone(offline_conf, input_dir, tracer_inputs, physics, tmp_path):
    """A box over the whole interior: the zone still leaves the 2 cells at every open boundary, and the budget closes at
    roundoff (without the band the open-boundary faces take part in the sub-steps and OFF-INV is off by 1e-7)."""
    nml = _substep_nml(input_dir, tracer_inputs, physics, offline_substep_box=[1, 39, 1, 19], offline_substep_n=3)
    log = offline_conf.run(nml, cwd=tmp_path, capture_output=True)
    _assert_budget_closes(log, bulk=False)
    columns = {c for _, c in _zone_lines(log)}
    with xr.open_dataset(input_dir / "example_input_grid.nc") as grid:
        wet = grid["mask_rho"].values[3:-3, 3:-3] > 0     # interior cells 3..n-2: the zone's reach
    assert columns == {int(wet.sum())}, (columns, int(wet.sum()))


SCALED_COURANT = re.compile(r"zone max Courant ([0-9.]+)")
FAST_CENTRE = (20.0, 9.5)   # (xi, eta) of the fast gyre, in ROMS interior indices
FAST_RADIUS = 5.0           # cells; the gyre and its pump are zero beyond, clear of the open boundaries (land: _fast_physics)


def _fast_physics(physics, input_dir, out, courant, centre=FAST_CENTRE, radius=FAST_RADIUS, weights=None, pump=0.0):
    """The saved physics, steady (the first record), with a compact barotropic gyre added to u, v, ubar and vbar, strong
    enough that the largest column outflow Courant number at DT is ``courant``. The gyre is the curl of a stream function
    on the C grid, so its transports are non-divergent (the carried free surface keeps its height, the Courant number
    stays what it was set to) and the same velocity serves every level and the barotropic mode. With ``weights`` (one per record of the
    physics) the gyre's amplitude at each record is that many times the one set by the Courant number (default 1). With
    ``pump`` the unit field also has a divergent part, a source at the gyre's centre of ``pump`` times the gyre's size, so
    the carried surface moves with the transports. No transport crosses a land face, as in the files ROMS writes: the
    pump's source reaches the last wet row north of the gyre, and a flow from there into the land would mix the land
    cells' zero into the coastal cells' tracer (a uniform tracer there then drifts by up to 8e-2, in 'carry' and
    'diagnose')."""
    with xr.open_dataset(input_dir / "example_input_grid.nc") as grid:
        pm, pn, h, wet = (grid[v].values.astype(float) for v in ("pm", "pn", "h", "mask_rho"))
    ny, nx = h.shape[0] - 2, h.shape[1] - 2
    with xr.open_dataset(physics, decode_cf=False) as ds:
        ds = ds.load()
    zeta = ds["zeta"].values[0].astype(float)
    depth = h + zeta
    depth_u, depth_v = 0.5 * (depth[:, :-1] + depth[:, 1:]), 0.5 * (depth[:-1] + depth[1:])
    dn_u, dm_v = 2.0 / (pn[:, :-1] + pn[:, 1:]), 2.0 / (pm[:-1] + pm[1:])
    # the stream function at the psi points, (i + 1/2, j + 1/2), unit amplitude
    jj, ii = np.meshgrid(np.arange(ny + 1) + 0.5, np.arange(nx + 1) + 0.5, indexing="ij")
    r2 = ((ii - centre[0]) ** 2 + (jj - centre[1]) ** 2) / radius**2
    psi = np.where(r2 < 1.0, (1.0 - r2) ** 2, 0.0)
    flux_u = np.zeros_like(depth_u)    # transports through the u faces (m3/s) and v faces
    flux_v = np.zeros_like(depth_v)
    flux_u[1:-1, :] = -(psi[1:, :] - psi[:-1, :])
    flux_v[:, 1:-1] = psi[:, 1:] - psi[:, :-1]
    if pump:     # a source at the centre: the potential at the rho points, the flux down its gradient
        jr, ir = np.meshgrid(np.arange(ny + 2), np.arange(nx + 2), indexing="ij")
        q2 = ((ir - centre[0]) ** 2 + (jr - centre[1]) ** 2) / radius**2
        phi = np.where(q2 < 1.0, (1.0 - q2) ** 2, 0.0)
        flux_u[1:-1, :] += pump * (phi[1:-1, :-1] - phi[1:-1, 1:])
        flux_v[:, 1:-1] += pump * (phi[:-1, 1:-1] - phi[1:, 1:-1])
    flux_u *= wet[:, :-1] * wet[:, 1:]    # closed land faces
    flux_v *= wet[:-1] * wet[1:]
    gyre_u, gyre_v = flux_u / (depth_u * dn_u), flux_v / (depth_v * dm_v)     # velocities (m/s) per unit amplitude

    def column_courant(amplitude):
        ubar = ds["ubar"].values[0] + amplitude * gyre_u
        vbar = ds["vbar"].values[0] + amplitude * gyre_v
        fu, fv = ubar * depth_u * dn_u, vbar * depth_v * dm_v
        fu, fv = fu[1:-1], fv[:, 1:-1]         # the faces around the interior cells (rows 1..ny, columns 1..nx)
        outflow = np.maximum(fu[:, 1:], 0) - np.minimum(fu[:, :-1], 0) + np.maximum(fv[1:], 0) - np.minimum(fv[:-1], 0)
        return (DT * pm[1:-1, 1:-1] * pn[1:-1, 1:-1] * outflow / depth[1:-1, 1:-1]).max()

    low, high = 0.0, 1.0
    while column_courant(high) < courant:
        high *= 2
    for _ in range(60):    # the Courant number grows with the amplitude from the steady physics' own value
        mid = 0.5 * (low + high)
        low, high = (mid, high) if column_courant(mid) < courant else (low, mid)
    amplitude = 0.5 * (low + high)

    def edit(name, values):
        values = np.array(np.broadcast_to(values[0:1], values.shape))
        weight = np.ones(len(values)) if weights is None else np.asarray(weights, dtype=float)
        weight = weight.reshape((-1,) + (1,) * (values.ndim - 1))
        if name in ("u", "ubar"):
            values += amplitude * weight * gyre_u
        elif name in ("v", "vbar"):
            values += amplitude * weight * gyre_v
        return values
    tag = "_".join(map(str, weights or ()))
    return _edited_physics(physics, input_dir, out, f"fast_{courant}_{centre[0]}_{tag}_{pump}.nc", edit)


def test_substeps_make_a_zone_from_the_courant_number(offline_conf, input_dir, tracer_inputs, physics, tmp_path):
    """No box, no forced N: a gyre with a column Courant number of COURANT_NATURAL puts fast columns in the domain, so the zone appears,
    N is ceil(cmax/0.8) of the zone's largest Courant number (logged), the budget closes and a uniform tracer stays
    uniform. Guards the Courant test and the choice of N."""
    fast = _fast_physics(physics, input_dir, tmp_path, COURANT_NATURAL)
    nml = _substep_nml(input_dir, tracer_inputs, fast)
    (tmp_path / "run").mkdir()
    log = offline_conf.run(nml, cwd=tmp_path / "run", capture_output=True)
    _assert_budget_closes(log, bulk=False)
    zones = _zone_lines(log)
    assert any(c > 0 for _, c in zones), zones
    courant = [float(x) for x in SCALED_COURANT.findall(log)]
    first = next(c for (n, columns), c in zip(zones, courant) if columns)
    assert abs(first - COURANT_NATURAL) < 0.1, first      # the logged Courant number is the one the gyre was made for
    _assert_n_follows_the_courant_number(zones, courant)
    his = _history(tmp_path / "run")
    assert np.abs(_wet_values(input_dir, his) - 1.0).max() <= TOL


def _assert_n_follows_the_courant_number(zones, courant):
    """Every logged step with a zone has N = ceil(c/0.8), at least 2, for its logged zone max Courant number c (to the
    three decimals of the log)."""
    for (n, columns), c in zip(zones, courant):
        if columns:
            assert n in (max(2, int(np.ceil((c - 1e-3) / 0.8))), max(2, int(np.ceil((c + 1e-3) / 0.8)))), (n, c)


def test_substeps_take_n_from_a_forced_box(offline_conf, input_dir, tracer_inputs, physics, tmp_path):
    """A forced box over the gyre of COURANT_NATURAL with offline_substep_courant at twice that (no column is fast): N
    still follows the zone's own largest Courant number (N = 4), not the threshold (which would give N = 7). Guards
    the Courant number the zone search reduces for a box (the box and the columns it grows into)."""
    fast = _fast_physics(physics, input_dir, tmp_path, COURANT_NATURAL)
    nml = _substep_nml(input_dir, tracer_inputs, fast, offline_substep_box=BOX, offline_substep_courant=2 * COURANT_NATURAL)
    (tmp_path / "run").mkdir()
    log = offline_conf.run(nml, cwd=tmp_path / "run", capture_output=True)
    zones, courant = _zone_lines(log), [float(x) for x in SCALED_COURANT.findall(log)]
    assert zones and all(columns > 0 for _, columns in zones), zones
    assert max(courant) < 2 * COURANT_NATURAL, courant
    _assert_n_follows_the_courant_number(zones, courant)


def test_substeps_stop_when_more_than_16_are_needed(offline_conf, input_dir, tracer_inputs, physics, tmp_path):
    """Currents so fast that N would be above 16: the run stops, naming the limit and the remedy."""
    fast = _fast_physics(physics, input_dir, tmp_path, COURANT_TOO_FAST)
    nml = _substep_nml(input_dir, tracer_inputs, fast)
    (tmp_path / "run").mkdir()
    assert_run_rejected(offline_conf, nml, tmp_path / "run", ["needs more than 16 sub-steps", "lower dt"],
                        label="n_above_16", absent=["MPI_run_time ="])


def test_substeps_without_horizontal_diffusion(offline_conf, input_dir, tracer_inputs, physics, tmp_path):
    """The forced box with no sponge and no diffusion (the diff_on = .false. path): the budget closes, a uniform tracer
    stays uniform, and one rank gives bit for bit the result of four, with the box straddling the rank seams."""
    import copy

    nml = _substep_nml(input_dir, tracer_inputs, physics, offline_substep_box=BOX, offline_substep_n=3)
    nml["V_SPONGE_SETTINGS"] = {"v_sponge": 0.0, "v_sponge_trc": 0.0}
    nml.setdefault("HORIZONTAL_MIXING_SETTINGS", {})["tnu2"] = [0.0, 0.0, 0.0, 0.0]
    one = _relayout(copy.deepcopy(nml), tmp_path / "inputs1", 1, 1)
    (tmp_path / "four").mkdir()
    (tmp_path / "one").mkdir()
    log = offline_conf.run(nml, cwd=tmp_path / "four", capture_output=True)
    offline_conf.run(one, cwd=tmp_path / "one", capture_output=True)
    _assert_budget_closes(log, bulk=False)
    four, single = _history(tmp_path / "four"), _history(tmp_path / "one")
    assert np.abs(_wet_values(input_dir, four) - 1.0).max() <= TOL
    assert all(n == 3 and c > 0 for n, c in _zone_lines(log))
    for name in ("passive_tracer1", "passive_tracer2"):
        assert np.array_equal(four[name].values, single[name].values), name


def test_substeps_with_tracers_that_start_later(offline_conf, input_dir, skip_inputs, physics, tmp_path):
    """Sub-steps on in a forced box with ``offline_skip_zero_tracers`` (the default) and CDR releases that begin after the
    first zone step (pair 1 is stepped from step 3, pair 3 from step 9): the saved tracer slots follow the number of
    stepped tracers, and every tracer of every record and every OFF-INV line equals the run that steps them all."""
    def edit(nml):
        nml["OFFLINE_SETTINGS"].update(offline_substeps=True, offline_substep_box=BOX, offline_substep_n=2)

    logs, skip_dir, all_dir = _skip_pair_runs(offline_conf, input_dir, skip_inputs, physics, tmp_path, edit)
    assert _skip_steps(logs["skip"]) == {"CDR_OAE_ALK1": 3, "CDR_OAE_DIC1": 3, "CDR_OAE_ALK3": 9, "CDR_OAE_DIC3": 9}
    assert all(n == 2 and c > 0 for n, c in _zone_lines(logs["skip"]))
    inv = lambda log: re.findall(r"OFF-INV .*", log)
    assert len(inv(logs["skip"])) == len(inv(logs["all"])) >= NTIMES * len(SKIP_TRACERS)
    assert inv(logs["skip"]) == inv(logs["all"])
    a, b = _history(skip_dir), _history(all_dir)
    for name in SKIP_TRACERS:
        assert np.array_equal(a[name].values, b[name].values), f"{name} differs"
    assert np.abs(a["CDR_OAE_ALK1"].values[-1]).max() > 0


def test_substeps_count_a_release_outside_their_box_once(offline_conf, input_dir, skip_inputs, physics, tmp_path):
    """A forced box on the release's rank (2x2) whose box and saved region leave the release cell out: the inner pass
    must not add the release there (it would not be restored), so every CDR tracer's budget closes at roundoff. Without
    the tile bound on step3d_t's release loop the release is counted twice (OFF-INV rel about 0.5)."""
    def edit(nml):
        nml["OFFLINE_SETTINGS"].update(offline_substeps=True, offline_substep_box=[30, 35, 3, 6], offline_substep_n=3)

    logs, skip_dir, all_dir = _skip_pair_runs(offline_conf, input_dir, skip_inputs, physics, tmp_path, edit)
    assert all(n == 3 and c > 0 for n, c in _zone_lines(logs["skip"]))
    rel = _budget(logs["skip"])["rel"]
    for name in ("CDR_OAE_ALK1", "CDR_OAE_DIC1"):
        assert len(rel[name]) >= NTIMES, f"OFF-INV lines of {name} missing"
        assert max(abs(v) for v in rel[name]) <= TOL, f"OFF-INV rel of {name}: {max(map(abs, rel[name]))}"
    assert np.abs(_history(skip_dir)["CDR_OAE_ALK1"].values[-1]).max() > 0


FAST_LEFT_OUT = re.compile(r"OFFLINE substeps: step (\d+) (\d+) fast columns left out \(open-boundary band or river\), max Courant ([0-9.]+)")


def test_substeps_log_the_fast_columns_they_leave_out(offline_conf, input_dir, tracer_inputs, physics, tmp_path):
    """A gyre over the western open-boundary band puts fast columns (above ``offline_substep_courant``, the default) where
    the zone never goes: the run logs them on the first step they appear (with the gyre's Courant number, above 0.9), and the budget still closes at roundoff, which it would not
    if those columns took part in the sub-steps (``test_substeps_keep_the_open_boundary_band_out_of_the_zone``)."""
    fast = _fast_physics(physics, input_dir, tmp_path, BAND_COURANT, centre=BAND_CENTRE, radius=BAND_RADIUS)
    nml = _substep_nml(input_dir, tracer_inputs, fast)
    ninfo = 5
    nml["TIME_STEPPING"]["ninfo"] = ninfo     # the suite logs every step; the cadence shows only with ninfo > 1
    logged = sorted({1, NTIMES} | set(range(ninfo, NTIMES + 1, ninfo)))   # the first step, every ninfo steps, the last
    (tmp_path / "run").mkdir()
    log = offline_conf.run(nml, cwd=tmp_path / "run", capture_output=True)
    _assert_budget_closes(log, bulk=False, ntimes=len(logged) - 1)   # OFF-INV on the ninfo cadence: not at step 1
    lines = [(int(s), int(n), float(c)) for s, n, c in FAST_LEFT_OUT.findall(log)]
    assert lines, "no line on the fast columns left out"
    assert lines[0][1] > 0 and lines[0][2] > 0.9, lines[0]
    assert [s for s, _, _ in lines] == logged, lines


THRESHOLD_COURANT = 0.6    # between the default offline_substep_courant (0.3) and 0.9


def test_substeps_courant_threshold(offline_conf, input_dir, tracer_inputs, physics, tmp_path):
    """The key sets the threshold: a steady gyre with a column Courant number of THRESHOLD_COURANT makes a zone at the
    default ``offline_substep_courant`` (0.3; N = 2 for a Courant number below 1.6), and none with
    ``offline_substep_courant = 0.9``. A module that ignores the key (a fixed 0.9 or a fixed 0.3) fails one of the two."""
    fast = _fast_physics(physics, input_dir, tmp_path, THRESHOLD_COURANT)
    zones = {}
    for name, extra in (("default", {}), ("high", {"offline_substep_courant": 0.9})):
        nml = _substep_nml(input_dir, tracer_inputs, fast, **extra)
        (tmp_path / name).mkdir()
        log = offline_conf.run(nml, cwd=tmp_path / name, capture_output=True)
        _assert_budget_closes(log, bulk=False)
        zones[name] = _zone_lines(log)
    assert len(zones["default"]) == NTIMES and any(c > 0 for _, c in zones["default"]), zones["default"]
    assert all(n == 2 for n, c in zones["default"] if c > 0), zones["default"]
    assert set(zones["high"]) == {(0, 0)}, zones["high"]


AKS_K, AKS_STRENGTH, AKS_RATIO = 2, 4.0, 0.02
# The transports test: the physics records are PHYSICS_EVERY*ONLINE_DT = 120 s apart, so K = 4 puts the gyre's kinks on the
# big steps. Measured, passive_tracer1, d_sub/d_big: 0.265 real; with the transports held at the step's value 0.976 (with
# the surface term q, 0.971); 0.976 with the old barotropic removal (the gyre is barotropic); the bound is TRANSPORT_RATIO.
TRANSPORT_K, TRANSPORT_COURANT, TRANSPORT_PUMP, TRANSPORT_RATIO = 4, 0.4, 0.2, 0.4   # ratio measured 0.265
CONVERGE_RATIO = 0.5       # the difference from plain dt/N at N = TRANSPORT_K, at most this share of that at N = 2
RAIN_TOL = 2e-5            # the uniform tracer with rain: largest |sub-steps - plain| (2e-6; 1.3e-4 without the box's rain)


def test_substeps_follow_aks_in_time(offline_conf, input_dir, tracer_inputs, physics, tmp_path):
    """Steady transports, and a vertical diffusivity AKs that grows linearly in time (record r is (1 + AKS_STRENGTH * r /
    (records - 1)) times the first): in a box over the whole interior the sub-steps at AKS_K*DT stay at most ``AKS_RATIO``
    of the plain run's error against the plain run at DT, because AKs follows the sub-steps (taken at the end of each, as a
    plain run at DT does). With AKs held at the step's value they are no better than the plain run at AKS_K*DT."""
    def edit(name, values):
        if name == "AKs":    # the first record is zero (the online run's start): ramp from the second
            ramp = 1.0 + AKS_STRENGTH * np.arange(len(values)) / (len(values) - 1)
            return values[1:2] * ramp.reshape((-1,) + (1,) * (values.ndim - 1))
        return np.broadcast_to(values[0:1], values.shape)

    phys = _edited_physics(physics, input_dir, tmp_path, "aks_ramp_phys.nc", edit)
    d_sub, d_big = _substep_errors(offline_conf, input_dir, tracer_inputs, phys, tmp_path, AKS_K)[TRACERS[0]]
    print(f"AKs in time: d_sub = {d_sub:.4e}, d_big = {d_big:.4e}, ratio = {d_sub / d_big:.3f}")
    assert d_big > 0 and d_sub <= AKS_RATIO * d_big


@pytest.mark.parametrize("flux_cor", [False, True], ids=["plain", "flux_cor"])
def test_substeps_follow_the_transports_in_time(offline_conf, input_dir, tracer_inputs, physics, tmp_path, flux_cor):
    """The transports follow the sub-steps. Everything steady but a gyre whose amplitude is a triangle wave in time (-A, +A,
    -A, ... at the physics records, 120 s apart = TRANSPORT_K*DT, so it is linear within each big step and a plain run at DT
    sees it exactly), with a divergent part (TRANSPORT_PUMP of its size) so the carried surface moves. The peak column
    Courant number is TRANSPORT_COURANT at DT. In a box over the whole interior the sub-steps at TRANSPORT_K*DT stay at most
    ``TRANSPORT_RATIO`` of the plain run's error against the plain run at DT on passive_tracer1: transports held at the
    step's value (zero for a full reversal) or the old removal of the barotropic offset give 0.97 to 0.98, and with the
    correction below, transports at n+1 without their barotropic flux 0.548. passive_tracer2, uniform, stays uniform:
    the three runs agree on it to TOL while the pump moves the carried surface. With offline_flux_cor (every run, a zero
    correction) the transports at n+1 come from the correction's branch and must pass the same bounds. Leaving the
    correction itself out of them is not caught: it only moves transport within the step (with a steady correction of
    half the gyre's size the result changed by 0.6 % on a steady gyre)."""
    n = xr.open_dataset(physics, decode_cf=False).sizes["time"]
    phys = _fast_physics(physics, input_dir, tmp_path, TRANSPORT_COURANT, weights=[(-1) ** (r + 1) for r in range(n)],
                         pump=TRANSPORT_PUMP)
    errors = _substep_errors(offline_conf, input_dir, tracer_inputs, phys, tmp_path, TRANSPORT_K, flux_cor=flux_cor)
    for t in TRACERS:
        d_sub, d_big = errors[t]
        print(f"transports in time {t}: d_sub = {d_sub:.4e}, d_big = {d_big:.4e}, ratio = {d_sub / d_big:.3f}")
    d_sub, d_big = errors["passive_tracer1"]
    assert d_big > 0 and d_sub <= TRANSPORT_RATIO * d_big, (d_sub, d_big)
    d_sub, d_big = errors["passive_tracer2"]
    assert max(d_sub, d_big) <= TOL, (d_sub, d_big)


def test_substeps_approach_plain_dt_over_n(offline_conf, input_dir, tracer_inputs, physics, tmp_path):
    """A sub-stepped run is a run at dt/N: on the reversing gyre of the transport test, with a box over the whole interior
    at TRANSPORT_K*DT, the difference from a plain run at dt/N falls as N grows (N = 4 at most CONVERGE_RATIO of N = 2).
    Sub-steps that take the physics of the wrong time (fractions of the step that do not follow N) fail it."""
    n_rec = xr.open_dataset(physics, decode_cf=False).sizes["time"]
    phys = _fast_physics(physics, input_dir, tmp_path, TRANSPORT_COURANT, weights=[(-1) ** (r + 1) for r in range(n_rec)],
                         pump=TRANSPORT_PUMP)
    d = {}
    for n in (2, TRANSPORT_K):
        (tmp_path / f"n{n}").mkdir()
        d[n] = _substep_errors(offline_conf, input_dir, tracer_inputs, phys, tmp_path / f"n{n}", TRANSPORT_K, n=n)["passive_tracer1"][0]
        print(f"against plain dt/{n}: d_sub = {d[n]:.4e}")
    assert d[TRANSPORT_K] <= CONVERGE_RATIO * d[2], d


def test_substeps_with_rain(offline_runs, offline_conf, input_dir, tracer_inputs, physics, swflx_inputs, tmp_path):
    """The forced box of T2 with the saved P - E (offline_read_swflx): the budget closes with the rain, and the uniform
    tracer, which the rain dilutes, stays within RAIN_TOL of the plain run's. The box's vertical velocity must carry the
    rain of its columns (without it the difference is 1.3e-4)."""
    nml = _offline_namelist(input_dir, tracer_inputs, physics, bulk=False, swflx_file=swflx_inputs["file"],
                            offline_read_swflx=True, offline_substeps=True, offline_substep_box=BOX, offline_substep_n=3)
    log = offline_conf.run(nml, cwd=tmp_path, capture_output=True)
    _assert_budget_closes(log, bulk=True)   # bulk: the run has a P - E to close
    sub, plain = _history(tmp_path), _history(offline_runs["read_swflx_full"]["dir"])
    d = np.abs(_wet_values(input_dir, sub) - _wet_values(input_dir, plain)).max()
    print(f"rain: uniform tracer, largest |sub - plain| = {d:.3e}")
    assert d <= RAIN_TOL, d


@pytest.mark.parametrize("case", ["no_offline", "hsimt", "upscale", "n1", "n17", "box", "courant", "step_fields"])
def test_substeps_stops(offline_conf, input_dir, tracer_inputs, physics, tmp_path, case):
    """T7: the settings the sub-steps cannot serve stop the run, naming themselves."""
    nml = _substep_nml(input_dir, tracer_inputs, physics)
    off = nml["OFFLINE_SETTINGS"]
    if case == "no_offline":
        off["offline"] = False
        message = "offline_substeps = .true. needs offline = .true."
    elif case == "hsimt":
        nml["TRACER_ADVECTION_SETTINGS"] = {"passive_horizontal": "hsimt"}
        message = "needs passive_horizontal = 'u3'"
    elif case == "upscale":
        nml["UPSCALE_SETTINGS"] = {"do_upscale": True}
        nml["PARAM_SETTINGS"]["nt_cdr_oae"] = 1     # do_upscale needs CDR_LITE tracers
        message = "does not work with do_upscale = .true."
    elif case in ("n1", "n17"):
        off["offline_substep_n"] = int(case[1:])
        message = "needs offline_substep_n = 0 (from the Courant number) or 2 to 16"
    elif case == "courant":
        off["offline_substep_courant"] = 0.0
        message = "needs offline_substep_courant above 0"
    elif case == "step_fields":
        off["offline_read_step_fields"] = True
        message = "with offline_substeps = .true. does not work with offline_read_step_fields = .true."
    else:
        off["offline_substep_box"] = [10, 5, 1, 4]
        message = "needs offline_substep_box = i0 i1 j0 j1 with i0 <= i1 and j0 <= j1"
    assert_run_rejected(offline_conf, nml, tmp_path, [message], label=case, absent=["MPI_run_time ="])
