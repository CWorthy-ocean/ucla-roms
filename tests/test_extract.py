"""Boundary data for nested child domains (``extract_data.F90``).

Two child grids sit in the open water of the test parent, each with a
nesting file from roms-tools' ``make_nesting_info`` and its own variable
prefix: child A is aligned with the parent and on its vertical grid (no
vertical remapping); child B is rotated against the parent and on its own
vertical grid (remapped). They lie on different ranks of the 2x2 tiling and
each crosses a tile boundary.

Each build, with and without PIO (make PIO=yes), runs the children alone and then
together, and each child's boundary data from the two-child run must equal
its run alone bit for bit: with PIO each child's joined
``<extract_root_name>_bry`` file, without it every variable of the per-rank
``_ext`` files (which extract_data_join would split by prefix). The
PIO two-child output is also checked against the reference hashes;
the interpolation and remapping are the same code in both builds. Neither
run switches on the budget diagnostics: calc_pflx computes the pressure fluxes without them;
the runs that do not ask for them leave calc_pflx off. Child A is also run
with the pressure fluxes up and vp, which must be written, non-zero, equal
to the reference hashes in both builds, and with PIO independent of
the tiling. The settings extract_data rejects for several children stop
ROMS at startup with a message. Every variable of the boundary files must
hold data: with PIO the joined file used to define every tracer on
every boundary and leave the ones output_vars does not request (passive,
CDR_LITE, bgc) at the netCDF fill value. With PIO, child A's
boundary records must equal the parent history at their bry_time,
interpolated with extract_data's weights; the 3D fields used to be one
parent step older. The boundary data must not depend on how the parent grid
angle is written: 2 pi added at every other parent point changes nothing.
A point that extract_data would interpolate from parent land only stops
ROMS when extraction starts, instead of writing NaN boundary data. A child
name of 20 characters, the most C-Star allows, names the boundary file and
its variables and dimensions in full in both builds.
"""
import hashlib
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest
import roms_tools as rt
import xarray as xr

from ._assertions import assert_output_matches_reference
from ._helpers import (
    ROMS_ROOT,
    ROMSConfiguration,
    assert_run_rejected,
    create_test_namelist_dict,
    summarize_output,
    summarize_values,
)
from ._roms_input_file_generation import create_roms_grid

# netCDF's default fill value for doubles: a variable defined but never written
NC_FILL_DOUBLE = 9.969209968386869e36

# The inputs of create_test_namelist_dict, copied to classic netCDF for the
# PIO build: PIO reads them joined, through PnetCDF.
PIO_INPUTS = [
    "example_input_grid.nc",
    "example_input_bgc_initial_conditions.nc",
    "example_input_boundary_forcing.nc",
    "example_input_surface_flux_forcing.nc",
]

# Child grids: centre (parent i, j) and roms-tools Grid arguments. The vertical
# grid parameters are also the N_chd/theta_s_chd/theta_b_chd/hc_chd entries.
CHILDREN = {
    "A": dict(prefix="child", at=(11, 7), nx=16, ny=8, size_x=8, size_y=4, rot=-37.4,
              N=10, theta_s=6.0, theta_b=6.0, hc=25.0),
    "B": dict(prefix="childb", at=(30, 8), nx=10, ny=10, size_x=5, size_y=5, rot=-25.0,
              N=6, theta_s=5.0, theta_b=2.0, hc=20.0),
}

OUTPUT_PERIOD = 200  # s: 4 records over the 800 s run, all in one file

# The longest child name C-Star allows: 20 letters, digits or '-'
LONG_NAME = "wyville-thomson-ridg"


@pytest.fixture(scope="module")
def nesting_files(tmp_path_factory) -> dict[str, Path]:
    """Nesting files of the two children, made against the test parent grid,
    plus child A's with the pressure fluxes up and vp ("A_pflx"), with a
    prefix ROMS cannot read ("A_underscore"), with the passive tracers
    ("A_passive") or w ("A_w") requested at its rho points, with the
    prefix LONG_NAME and the passive tracers ("A_long"), and with a prefix one
    character too long ("A_too_long")."""
    out = tmp_path_factory.mktemp("nesting")
    parent = create_roms_grid()
    lon, lat = parent.ds.lon_rho.values, parent.ds.lat_rho.values
    files = {}
    variants = [("A", "A", False, None), ("B", "B", False, None),
                ("A_pflx", "A", True, None), ("A_underscore", "A", False, "child_a"),
                ("A_long_base", "A", False, LONG_NAME),
                ("A_too_long", "A", False, LONG_NAME + "e")]
    for key, name, pflx, prefix in variants:
        c = CHILDREN[name]
        i, j = c["at"]
        child = rt.Grid(
            center_lon=float(lon[j, i]) - 360, center_lat=float(lat[j, i]),
            nx=c["nx"], ny=c["ny"], size_x=c["size_x"], size_y=c["size_y"], rot=c["rot"],
            N=c["N"], theta_s=c["theta_s"], theta_b=c["theta_b"], hc=c["hc"],
        )
        files[key] = out / f"nesting_{key}.nc"
        rt.make_nesting_info(
            parent_grid=parent, child_grid=child, filepath=str(files[key]),
            prefix=prefix or c["prefix"], period=float(OUTPUT_PERIOD), include_bgc=False,
            include_pressure_fluxes=pflx, verbose=False, format="NETCDF3_64BIT_OFFSET",
        )
    # Child A whose rho-point objects also request the passive tracers, or w
    for key, base, extra in (("A_passive", "A", "passive"), ("A_w", "A", "w"),
                             ("A_long", "A_long_base", "passive")):
        with xr.open_dataset(files[base], decode_cf=False) as ds:
            ds = ds.load()
        for name in ds.data_vars:
            if name.endswith("_r"):
                ds[name].attrs["output_vars"] += f", {extra}"
        files[key] = out / f"nesting_{key}.nc"
        ds.to_netcdf(files[key], format="NETCDF3_64BIT")
    return files


@pytest.fixture(scope="module")
def pio_input_dir(input_dir, tmp_path_factory) -> Path:
    """Classic-format copies of the joined inputs, for the PIO build."""
    out = tmp_path_factory.mktemp("pio_inputs")
    for name in PIO_INPUTS:
        with xr.open_dataset(input_dir / name, decode_cf=False) as ds:
            ds.load().to_netcdf(out / name, format="NETCDF3_64BIT")
    return out


@pytest.fixture(scope="module", params=[False, True], ids=["per_rank", "parallel_io"])
def extract_conf(request, tmp_path_factory) -> ROMSConfiguration:
    """Physics-only realistic build, without and with PIO, and without
    budget diagnostics: calc_pflx computes up and vp without them (test_pressure_fluxes),
    as in the C-Star Forge builds."""
    pio = request.param
    build_dir = tmp_path_factory.mktemp("extract_build_pio" if pio else "extract_build")
    conf = ROMSConfiguration(location=build_dir, pio=pio)
    conf.compile()
    return conf


def _nml(conf, input_dir, pio_input_dir, children: list[dict], scalars=()) -> dict:
    """Namelist extracting boundary data for ``children`` (dicts as in CHILDREN,
    plus ``file`` and ``root``). One child is written as scalars, as before;
    so are the settings named in ``scalars`` (child 1's value only)."""
    nml = create_test_namelist_dict(pio_input_dir if conf.pio else input_dir)
    nml["V_SPONGE_SETTINGS"].update(v_sponge=0., v_sponge_trc=0.)  # the references have no sponge
    settings = {
        "extract_file": [str(c["file"]) for c in children],
        "extract_root_name": [c["root"] for c in children],
        "N_chd": [c["N"] for c in children],
        "theta_s_chd": [c["theta_s"] for c in children],
        "theta_b_chd": [c["theta_b"] for c in children],
        "hc_chd": [c["hc"] for c in children],
    }
    if len(children) == 1:
        scalars = settings.keys()
    settings = {k: v[0] if k in scalars else v for k, v in settings.items()}
    nml["EXTRACT_DATA_SETTINGS"].update(
        do_extract=True, output_period_extract=OUTPUT_PERIOD, nrpf_extract=10, **settings
    )
    return nml


def _child(conf, nesting_files, name: str) -> dict:
    """Child ``name`` for this build: without PIO all children share
    one s_rho, so child B keeps its stretching but takes child A's N."""
    c = dict(CHILDREN[name], file=nesting_files[name], root=f"child{name}")
    if not conf.pio and name == "B":
        c["N"] = CHILDREN["A"]["N"]
    return c


def _var_hashes(path: Path) -> dict[str, str]:
    """``{variable: SHA-256}`` of the stored values, undecoded."""
    with xr.open_dataset(path, decode_cf=False) as ds:
        return {n: hashlib.sha256(ds[n].values.tobytes()).hexdigest() for n in sorted(ds.data_vars)}


def _per_rank_hashes(run_dir: Path) -> dict[str, str]:
    """``{"<rank>/<variable>": SHA-256}`` over the per-rank ``roms_ext`` files."""
    hashes = {}
    for path in sorted(run_dir.glob("roms_ext.*.nc")):
        rank = path.name.split(".")[-2]
        hashes.update({f"{rank}/{v}": h for v, h in _var_hashes(path).items()})
    assert hashes, f"no roms_ext files in {run_dir}"
    return hashes


def _boundary_values(conf, run_dir: Path, root: str = "childA") -> dict[str, np.ndarray]:
    """``{"<var>_<bnd>": values}`` of every data variable in the boundary
    output of ``run_dir``: the joined ``<root>_bry`` file with PIO,
    else the per-rank ``_ext`` files (``<prefix>_<var>_<bnd>``, each rank's
    points in rank order). The time variables are left out."""
    if conf.pio:
        (path,) = run_dir.glob(f"{root}_bry.*.nc")
        with xr.open_dataset(path, decode_cf=False) as ds:
            return {n: ds[n].values for n in ds.data_vars if n != "bry_time"}
    values = {}
    for path in sorted(run_dir.glob("roms_ext.*.nc")):
        with xr.open_dataset(path, decode_cf=False) as ds:
            for n in ds.data_vars:
                if not n.endswith("_time"):
                    values.setdefault(n.split("_", 1)[1], []).append(ds[n].values)
    assert values, f"no roms_ext files in {run_dir}"
    return {n: np.concatenate([v.ravel() for v in vs]) for n, vs in values.items()}


def _assert_all_written(values: dict[str, np.ndarray]) -> None:
    """Every value is finite and none is the fill value of a variable that
    was defined but never written."""
    assert [n for n, v in values.items() if not np.isfinite(v).all()] == []
    assert [n for n, v in values.items() if (v == NC_FILL_DOUBLE).any()] == []


def test_two_children(tmp_path, extract_conf, input_dir, pio_input_dir, nesting_files,
                      reference_results):
    """Each child's data from the two-child run equal its run alone, bit for bit."""
    conf = extract_conf
    runs = {"A": ["A"], "B": ["B"], "AB": ["A", "B"]}
    for run, names in runs.items():
        run_dir = tmp_path / run
        run_dir.mkdir()
        children = [_child(conf, nesting_files, n) for n in names]
        conf.run(_nml(conf, input_dir, pio_input_dir, children), cwd=run_dir)
        if conf.pio:
            for name in names:
                _assert_all_written(_boundary_values(conf, run_dir, f"child{name}"))
        else:
            _assert_all_written(_boundary_values(conf, run_dir))

    if not conf.pio:
        # Variables are named <prefix>_<var>_<bnd> (plus ocean_time), so the
        # two-child files hold exactly the variables of both runs alone.
        alone = {**_per_rank_hashes(tmp_path / "A"), **_per_rank_hashes(tmp_path / "B")}
        both = _per_rank_hashes(tmp_path / "AB")
        assert both.keys() == alone.keys()
        assert [k for k in both if both[k] != alone[k]] == []
        return

    summaries = {}
    for name in ("A", "B"):
        (both,) = (tmp_path / "AB").glob(f"child{name}_bry.*.nc")
        (alone,) = (tmp_path / name).glob(f"child{name}_bry.*.nc")
        assert _var_hashes(both) == _var_hashes(alone), f"child {name}"
        summaries[f"child{name}"] = summarize_output(both)

        # The child's own grid and vertical levels, all four records
        nx, ny, n = CHILDREN[name]["nx"] + 2, CHILDREN[name]["ny"] + 2, CHILDREN[name]["N"]
        with xr.open_dataset(both, decode_cf=False) as ds:
            assert (ds.sizes["xi_rho"], ds.sizes["eta_rho"], ds.sizes["s_rho"]) == (nx, ny, n)
            assert ds["temp_south"].shape == (800 // OUTPUT_PERIOD, n, nx)

    assert_output_matches_reference(reference_results, "extract_two_children_pio", summaries)


def _bilinear(field: np.ndarray, i: np.ndarray, j: np.ndarray, mask: np.ndarray) -> np.ndarray:
    """``field`` (..., eta, xi) at the fractional indices ``i``, ``j`` of its
    own grid, with extract_data's weights (compute_coef): bilinear, times
    ``mask``, normalised."""
    i0, j0 = np.floor(i).astype(int), np.floor(j).astype(int)
    fx, fy = i - i0, j - j0
    corners = [(0, 0, (1 - fx) * (1 - fy)), (1, 0, fx * (1 - fy)),
               (0, 1, (1 - fx) * fy), (1, 1, fx * fy)]
    weights = np.stack([c * mask[j0 + dj, i0 + di] for di, dj, c in corners])
    weights /= weights.sum(axis=0)
    return sum(field[..., j0 + dj, i0 + di] * w for (di, dj, _), w in zip(corners, weights))


def _expected_boundary(his, h: int, grid, nest, var: str, bnd: str) -> np.ndarray:
    """What extract_data writes to ``<var>_<bnd>`` (no vertical remapping)
    from history record ``h`` of the parent. The nesting file holds absolute
    parent indices; rho indices are 0.5 larger, as in init_extract_data, and
    the history and grid files index u from i = 1 and v from j = 1.
    Velocities are rotated from the parent's grid to the child's by the
    parent grid angle at the point minus the child's angle there."""
    if var in ("zeta", "temp", "salt"):
        i, j = nest[f"child_{bnd}_r"].values
        return _bilinear(his[var].values[h], i + 0.5, j + 0.5, grid["mask_rho"].values)
    i, j, ang = nest[f"child_{bnd}_{'u' if var in ('u', 'ubar') else 'v'}"].values
    ang = _bilinear(grid["angle"].values, i + 0.5, j + 0.5, grid["mask_rho"].values) - ang
    xi, eta = ("u", "v") if var in ("u", "v") else ("ubar", "vbar")
    ui = _bilinear(his[xi].values[h], i, j + 0.5, grid["mask_u"].values)
    vi = _bilinear(his[eta].values[h], i + 0.5, j, grid["mask_v"].values)
    if var in ("u", "ubar"):
        return np.cos(ang) * ui - np.sin(ang) * vi
    return np.sin(ang) * ui + np.cos(ang) * vi


def test_boundary_data_at_record_time(tmp_path, extract_conf, input_dir, pio_input_dir,
                                      nesting_files):
    """Each boundary record holds the parent's state at its bry_time: child
    A's zeta, ubar, vbar, temp, salt, u and v (not remapped: child A has the
    parent's vertical grid) equal the parent history, written every step, at
    the record's time, interpolated and rotated as extract_data does.
    do_extract_data runs at the end of the step, when time is already n+1;
    it used to take the 3D fields at nstp (time n), one step older than the
    record and its 2D fields. temp, u and v change over one step, so that lag
    fails here. The other tracers, which the history file does not hold, are
    read the same way. Both builds share these lines of do_extract_data; the
    joined PIO files are compared."""
    conf = extract_conf
    if not conf.pio:
        pytest.skip("only PIO writes joined history and boundary files")
    nml = _nml(conf, input_dir, pio_input_dir, [_child(conf, nesting_files, "A")])
    steps, dt = nml["TIME_STEPPING"]["ntimes"], nml["TIME_STEPPING"]["dt"]
    nml["BASIC_OUTPUT_SETTINGS"].update(output_period_his=dt, nrpf_his=steps + 1)
    nml["TS_OUTPUT_SETTINGS"].update(wrt_temp=True, wrt_salt=True)
    conf.run(nml, cwd=tmp_path)

    (bry_path,) = tmp_path.glob("childA_bry.*.nc")
    (his_path,) = tmp_path.glob("roms_his.*.nc")
    with (
        xr.open_dataset(bry_path, decode_cf=False) as bry,
        xr.open_dataset(his_path, decode_cf=False) as his,
        xr.open_dataset(nesting_files["A"], decode_cf=False) as nest,
        xr.open_dataset(pio_input_dir / "example_input_grid.nc", decode_cf=False) as grid,
    ):
        his_time = his["ocean_time"].values  # s; bry_time is in days
        assert len(his_time) == steps + 1
        assert bry.sizes["time"] == steps * dt // OUTPUT_PERIOD
        for rec, day in enumerate(bry["bry_time"].values):
            (h,) = np.flatnonzero(np.abs(his_time - day * 86400) < 1e-3)
            assert h > 0, f"record {rec} at the initial time"
            for bnd in ("south", "north", "east", "west"):
                for var in ("zeta", "ubar", "vbar", "temp", "salt", "u", "v"):
                    name = f"{var}_{bnd} record {rec}"
                    now = _expected_boundary(his, h, grid, nest, var, bnd)
                    scale = np.abs(now).max()
                    err = float(np.abs(bry[f"{var}_{bnd}"].values[rec] - now).max() / scale)
                    assert err <= 1e-12, f"{name}: max relative difference {err:.2e}"
                    if var in ("temp", "u", "v"):
                        before = _expected_boundary(his, h - 1, grid, nest, var, bnd)
                        change = float(np.abs(now - before).max() / scale)
                        assert change > 1e-7, f"{name}: changes by {change:.2e} in a step"


def _pflx_values(conf, run_dir: Path) -> dict[str, np.ndarray]:
    """``{"<var>_<bnd>": values}`` of child A's up and vp in ``run_dir``."""
    names = [f"{v}_{bnd}" for v in ("up", "vp") for bnd in ("south", "north", "east", "west")]
    if conf.pio:
        (path,) = run_dir.glob("childA_bry.*.nc")
        with xr.open_dataset(path, decode_cf=False) as ds:
            nx, ny = CHILDREN["A"]["nx"] + 2, CHILDREN["A"]["ny"] + 2
            nrec = 800 // OUTPUT_PERIOD
            for bnd, n_u, n_v in (("south", nx - 1, nx), ("east", ny, ny - 1)):
                assert ds[f"up_{bnd}"].shape == (nrec, n_u)
                assert ds[f"vp_{bnd}"].shape == (nrec, n_v)
            values = {n: ds[n].values for n in names}
    else:
        # per-rank files hold <prefix>_<var>_<bnd> where the rank has points
        values = {}
        for path in sorted(run_dir.glob("roms_ext.*.nc")):
            with xr.open_dataset(path, decode_cf=False) as ds:
                for n in names:
                    if f"child_{n}" in ds:
                        values.setdefault(n, []).append(ds[f"child_{n}"].values.ravel())
        values = {n: np.concatenate(v) for n, v in values.items()}
    assert sorted(values) == sorted(names)
    return values


def test_pressure_fluxes(tmp_path, extract_conf, input_dir, pio_input_dir, nesting_files,
                         reference_results):
    """The pressure fluxes up and vp (roms-tools include_pressure_fluxes) are
    written for every boundary, in both builds (PIO used to abort on
    up), and are non-zero at every point of child A, which lies in open water
    (they are all zero when calc_pressure_flux does not run). With
    PIO, which reads the joined inputs, the 2x2
    run gives the same values as a run on one rank. The values are checked
    against the reference hashes in both builds, so that a change to
    calc_pressure_flux or to how extract_data copies up and vp into its buffer
    (it used to shift them by two cells, with zeros next to the tile edges)
    shows up in either build."""
    conf = extract_conf
    child = dict(_child(conf, nesting_files, "A"), file=nesting_files["A_pflx"])
    nml = _nml(conf, input_dir, pio_input_dir, [child])
    nml["CALC_PFLX_SETTINGS"].update(calc_pflx=True, pflx_timescale=3600)
    conf.run(nml, cwd=tmp_path)
    values = _pflx_values(conf, tmp_path)
    assert all(np.isfinite(v).all() for v in values.values())
    assert [n for n, v in values.items() if (v == 0).any()] == []

    if conf.pio:
        one = tmp_path / "one_rank"
        one.mkdir()
        nml["PARAM_SETTINGS"].update(NP_XI=1, NP_ETA=1)
        conf.run(nml, cwd=one)
        single = _pflx_values(conf, one)
        for n, v in values.items():
            scale = np.abs(single[n]).max()
            assert np.abs(v - single[n]).max() <= 1e-10 * scale, n

    # Last: a mismatch ends the test. The per-rank values come from the
    # files of the 2x2 tiling, in rank order.
    if conf.pio:
        key, (source,) = "extract_pressure_fluxes_pio", tmp_path.glob("childA_bry.*.nc")
    else:
        key, source = "extract_pressure_fluxes", tmp_path
    assert_output_matches_reference(
        reference_results, key, {"childA": summarize_values(source, values)}
    )


def _passive_ini(conf, input_dir, pio_input_dir, out: Path, n_tracers: int = 1) -> Path:
    """The test initial conditions with passive_tracer1 ... passive_tracer<n_tracers>
    = temp, joined (for PIO) or as the four per-rank pieces; returns the namelist name."""
    name = "example_input_bgc_initial_conditions"
    if conf.pio:
        pieces = [(pio_input_dir / f"{name}.nc", out / "ini_passive.nc")]
    else:
        pieces = [(input_dir / f"{name}.{r}.nc", out / f"ini_passive.{r}.nc") for r in range(4)]
    for source, target in pieces:
        with xr.open_dataset(source, decode_cf=False) as ds:
            ds = ds.load()
        for n in range(1, n_tracers + 1):
            ds[f"passive_tracer{n}"] = ds["temp"]
        ds.to_netcdf(target, format="NETCDF3_64BIT")
    return out / "ini_passive.nc"


def test_all_variables_written(tmp_path, extract_conf, input_dir, pio_input_dir,
                               nesting_files):
    """With a passive tracer in the run, the boundary output holds exactly
    the variables output_vars requests, every one written (finite, never the
    fill value): the roms-tools default (zeta, temp, salt; ubar, u; vbar, v)
    without the tracer, and with it once the rho points request 'passive'.
    PIO used to define every tracer on every boundary, so without
    the request passive_tracer1_<bnd> held the fill value (with CDR_LITE the
    same happened to CDR_OAE_*/CDR_DOR_*, and to every bgc tracer without
    'bgc'). The request must not change the other variables (the substring
    match of output_vars used to read 'passive' as a request for v too).
    The passive tracer starts as a copy of temp."""
    conf = extract_conf
    ini = _passive_ini(conf, input_dir, pio_input_dir, tmp_path)
    expected = {f"{v}_{bnd}" for v in ("zeta", "temp", "salt", "ubar", "u", "vbar", "v")
                for bnd in ("south", "north", "east", "west")}
    values = {}
    for run in ("A", "A_passive"):
        run_dir = tmp_path / run
        run_dir.mkdir()
        child = dict(_child(conf, nesting_files, "A"), file=nesting_files[run])
        nml = _nml(conf, input_dir, pio_input_dir, [child])
        nml["PARAM_SETTINGS"]["nt_passive"] = 1
        nml["INITIAL_CONDITIONS"]["inifile"] = str(ini)
        if run == "A_passive":
            nml["TS_OUTPUT_SETTINGS"]["wrt_passive"] = False
        else:
            del nml["TS_OUTPUT_SETTINGS"]["wrt_passive"]  # on if left out
        conf.run(nml, cwd=run_dir)
        values[run] = _boundary_values(conf, run_dir)
        _assert_all_written(values[run])
        # wrt_passive: the passive tracer is in the history file, or not
        his = sorted(run_dir.glob("*_his.*.nc"))
        with xr.open_dataset(his[0], decode_times=False) as ds:
            assert ("passive_tracer1" in ds) == (run == "A")
            if run == "A":
                assert np.isfinite(ds["passive_tracer1"].values).all()
                assert (ds["passive_tracer1"].values != 0).any()

    passive = {f"passive_tracer1_{bnd}" for bnd in ("south", "north", "east", "west")}
    assert sorted(values["A"]) == sorted(expected)
    assert sorted(values["A_passive"]) == sorted(expected | passive)
    changed = [n for n in expected
               if not np.array_equal(values["A"][n], values["A_passive"][n])]
    assert changed == []
    for n in passive:
        tracer, temp = values["A_passive"][n], values["A"][n.replace("passive_tracer1", "temp")]
        assert (tracer != 0).all(), n
        assert np.abs(tracer - temp).max() <= 1e-2 * np.abs(temp).max(), n


def _boundary_dim(var: str, bnd: str) -> str:
    """The child dimension along boundary ``bnd`` of ``var``: u points lie
    between rho points along xi, v points along eta."""
    along = "xi" if bnd in ("south", "north") else "eta"
    if along == "xi" and var in ("u", "ubar"):
        return "xi_u"
    if along == "eta" and var in ("v", "vbar"):
        return "eta_v"
    return f"{along}_rho"


def test_long_child_name(tmp_path, extract_conf, input_dir, pio_input_dir, nesting_files):
    """A child name of 20 characters (LONG_NAME, the most C-Star allows) is
    child A's nesting-file prefix and its extract_root_name, and the boundary
    file extract_data_join (without PIO) or ROMS (with PIO) writes is
    ``<name>_bry``, with child A's dimensions and variables. Without PIO
    extract_data used to hold the names in 20- and 40-character buffers: past
    12 characters the dname attributes of the per-rank files lost the end of
    ``<name>_eta_rho`` (at 15, both ``eta_rho`` and ``eta_v`` became ``eta_``
    in the joined file; at 19 and 20, an empty name), the time variable lost
    ``_time``, and ``<name>_passive_tracer1_<bnd>`` lost the end of its
    boundary name."""
    conf = extract_conf
    assert len(LONG_NAME) == 20
    ini = _passive_ini(conf, input_dir, pio_input_dir, tmp_path)
    child = dict(_child(conf, nesting_files, "A"), file=nesting_files["A_long"], root=LONG_NAME)
    nml = _nml(conf, input_dir, pio_input_dir, [child])
    nml["PARAM_SETTINGS"]["nt_passive"] = 1
    nml["INITIAL_CONDITIONS"]["inifile"] = str(ini)
    conf.run(nml, cwd=tmp_path)

    variables = ("zeta", "temp", "salt", "passive_tracer1", "ubar", "u", "vbar", "v")
    bnds = ("south", "north", "east", "west")
    if not conf.pio:
        # Every name in full in the per-rank files, then joined
        ext_files = sorted(tmp_path.glob("roms_ext.*.nc"))
        names, dnames = set(), {}
        for path in ext_files:
            with xr.open_dataset(path, decode_cf=False) as ds:
                names.update(ds.data_vars)
                dnames.update({n: ds[n].attrs["dname"] for n in ds.data_vars if "dname" in ds[n].attrs})
        assert names == {"ocean_time", f"{LONG_NAME}_time"} | {
            f"{LONG_NAME}_{v}_{bnd}" for v in variables for bnd in bnds}
        assert dnames == {f"{LONG_NAME}_{v}_{bnd}": f"{LONG_NAME}_{_boundary_dim(v, bnd)}"
                          for v in variables for bnd in bnds}
        # It exits 0 on errors too; its log is in the captured output
        subprocess.run(["extract_data_join", *(p.name for p in ext_files)],
                       cwd=tmp_path, check=True)

    (path,) = tmp_path.glob(f"{LONG_NAME}_bry.*.nc")
    nx, ny = CHILDREN["A"]["nx"] + 2, CHILDREN["A"]["ny"] + 2
    with xr.open_dataset(path, decode_cf=False) as ds:
        assert {d: ds.sizes[d] for d in ("xi_rho", "xi_u", "eta_rho", "eta_v")} == {
            "xi_rho": nx, "xi_u": nx - 1, "eta_rho": ny, "eta_v": ny - 1}
        assert set(ds.data_vars) == {"bry_time"} | {f"{v}_{bnd}" for v in variables for bnd in bnds}
        for v in variables:
            for bnd in bnds:
                assert ds[f"{v}_{bnd}"].dims[-1] == _boundary_dim(v, bnd), f"{v}_{bnd}"
        _assert_all_written({n: ds[n].values for n in ds.data_vars if n != "bry_time"})


N_EXTRACT_TRACERS = 100  # 1 time variable + 4 * (7 + 100) = 429 variables for the child, over the old 256


def test_many_variables_per_child(tmp_path, extract_conf, input_dir, pio_input_dir, nesting_files):
    """extract_data_join held no more than 256 variables per set, so child
    A with N_EXTRACT_TRACERS passive tracers (429 variables in its extract files)
    wrote past its arrays. Now the joined <child>_bry file holds every tracer on
    all four boundaries, written. A bounds-checked build of extract_data_join
    joins the same files (past about 80 tracers it wrote past the time-only
    set's tables, which a regular build may not show). With one rank's file
    missing, extract_data_join exits non-zero; it used to exit 0."""
    conf = extract_conf
    if conf.pio:
        pytest.skip("extract_data_join joins the per-rank build's files only")
    ini = _passive_ini(conf, input_dir, pio_input_dir, tmp_path, N_EXTRACT_TRACERS)
    child = dict(_child(conf, nesting_files, "A"), file=nesting_files["A_long"], root=LONG_NAME)
    nml = _nml(conf, input_dir, pio_input_dir, [child])
    nml["PARAM_SETTINGS"]["nt_passive"] = N_EXTRACT_TRACERS
    nml["INITIAL_CONDITIONS"]["inifile"] = str(ini)
    conf.run(nml, cwd=tmp_path)

    ext_files = sorted(tmp_path.glob("roms_ext.*.nc"))
    assert ext_files
    subprocess.run(["extract_data_join", *(p.name for p in ext_files)], cwd=tmp_path, check=True)

    (path,) = tmp_path.glob(f"{LONG_NAME}_bry.*.nc")
    bnds = ("south", "north", "east", "west")
    tracers = {f"passive_tracer{n}_{bnd}" for n in range(1, N_EXTRACT_TRACERS + 1) for bnd in bnds}
    with xr.open_dataset(path, decode_cf=False) as ds:
        missing = sorted(tracers - set(ds.data_vars))
        assert not missing, f"{len(missing)} variables missing, such as {missing[:3]}"
        _assert_all_written({n: ds[n].values for n in ds.data_vars if n != "bry_time"})

    # The same join with a bounds-checked copy of the tool (BUILD_MODE=debug: -fcheck=all with gnu)
    tools = tmp_path / "debug_tools"
    shutil.copytree(ROMS_ROOT / "Tools-Roms", tools / "Tools-Roms",
                    ignore=shutil.ignore_patterns("*.o", "*.mod", "*.fpp", "*.f", "extract_data_join"))
    (tools / "src").mkdir()
    shutil.copy(ROMS_ROOT / "src" / "Makedefs.inc", tools / "src")
    subprocess.run(["make", "BUILD_MODE=debug", "extract_data_join"], cwd=tools / "Tools-Roms", check=True,
                   stdout=subprocess.DEVNULL)
    checked = tmp_path / "checked"
    checked.mkdir()
    for p in ext_files:
        (checked / p.name).symlink_to(p)
    result = subprocess.run([str(tools / "Tools-Roms" / "extract_data_join"), *(p.name for p in ext_files)],
                            cwd=checked, check=False, text=True, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, timeout=300)
    assert result.returncode == 0, result.stdout[-2000:]
    assert list(checked.glob(f"{LONG_NAME}_bry.*.nc"))

    incomplete = tmp_path / "incomplete"
    incomplete.mkdir()
    for p in ext_files[:-1]:  # the last rank's file is missing (and 4 names are the least it takes)
        (incomplete / p.name).symlink_to(p)
    result = subprocess.run(["extract_data_join", *(p.name for p in ext_files)], cwd=incomplete,
                            check=False, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                            timeout=120)
    assert "Incomplete set" in result.stdout, result.stdout[-2000:]
    assert result.returncode != 0, "extract_data_join exited 0 on an incomplete set"
    assert not list(incomplete.glob(f"{LONG_NAME}_bry.*.nc"))


def test_parent_angle_wrap(tmp_path, extract_conf, input_dir, pio_input_dir, nesting_files):
    """The rotation of the parent velocities into the child frame does not
    depend on how the parent grid angle is written: with 2 pi added to or
    subtracted from the angle at every other parent point, which is what an
    angle field crossing +-pi looks like, the boundary data of the rotated
    child B are unchanged (the velocities to roundoff, the rest bit for bit).
    extract_data used to average the four parent angles around each point
    linearly, which across the wrap gives an angle up to pi off."""
    import netCDF4

    conf = extract_conf
    src_dir = pio_input_dir if conf.pio else input_dir
    # the joined grid and, read without PIO, its per-rank pieces
    grid_dir = tmp_path / "wrapped_grid"
    grid_dir.mkdir()
    for src in src_dir.glob("example_input_grid*.nc"):
        dst = grid_dir / src.name
        dst.write_bytes(src.read_bytes())
        with netCDF4.Dataset(dst, "a") as ds:
            angle = ds["angle"][:]
            j, i = np.indices(angle.shape[-2:])
            shift = np.where(angle < 0, 2 * np.pi, -2 * np.pi) * ((i + j) % 2 == 0)
            ds["angle"][:] = angle + shift
    values = {}
    for run in ("plain", "wrapped"):
        run_dir = tmp_path / run
        run_dir.mkdir()
        nml = _nml(conf, input_dir, pio_input_dir, [_child(conf, nesting_files, "B")])
        if run == "wrapped":
            nml["GRID_SETTINGS"]["grdname"] = str(grid_dir / "example_input_grid.nc")
        conf.run(nml, cwd=run_dir)
        values[run] = _boundary_values(conf, run_dir, "childB")

    assert sorted(values["plain"]) == sorted(values["wrapped"])
    for name, plain in values["plain"].items():
        wrapped = values["wrapped"][name]
        if name.split("_")[0] in ("u", "v", "ubar", "vbar"):
            assert np.abs(plain).max() > 0, name
            assert np.abs(wrapped - plain).max() <= 1e-12 * np.abs(plain).max(), name
        else:
            assert np.array_equal(wrapped, plain), name


def test_children_request_different_variables(tmp_path, extract_conf, input_dir,
                                              pio_input_dir, nesting_files):
    """Two children whose nesting files request different variables: child
    A's rho points request 'passive', child B's do not. Each child's
    boundary file holds exactly its own requests, all written. (Defining a
    variable in a child's file because another child requests it would
    leave it at the fill value, as for a MARBL parent nesting one child
    with bgc and one without.)"""
    conf = extract_conf
    if not conf.pio:
        pytest.skip("only PIO writes one boundary file per child")
    ini = _passive_ini(conf, input_dir, pio_input_dir, tmp_path)
    a = dict(_child(conf, nesting_files, "A"), file=nesting_files["A_passive"])
    b = _child(conf, nesting_files, "B")
    nml = _nml(conf, input_dir, pio_input_dir, [a, b])
    nml["PARAM_SETTINGS"]["nt_passive"] = 1
    nml["INITIAL_CONDITIONS"]["inifile"] = str(ini)
    conf.run(nml, cwd=tmp_path)
    values = {c: _boundary_values(conf, tmp_path, f"child{c}") for c in "AB"}
    passive = {f"passive_tracer1_{bnd}" for bnd in ("south", "north", "east", "west")}
    assert passive <= set(values["A"])
    assert passive & set(values["B"]) == set()
    _assert_all_written(values["A"])
    _assert_all_written(values["B"])


def test_rejected_settings(tmp_path, extract_conf, input_dir, pio_input_dir, nesting_files):
    """Settings that cannot work (for several children, or with PIO)
    stop ROMS at startup."""
    conf = extract_conf
    a, b = _child(conf, nesting_files, "A"), _child(conf, nesting_files, "B")
    # a scalar sets child 1 only, and child 2 has no stretching defaults
    stretching = ("theta_s_chd", "theta_b_chd", "hc_chd")
    cases = {
        "scalar_stretching": ([a, b], stretching, "theta_s_chd(2) is not set"),
        # ROMS takes the prefix as the variable names up to their first '_'
        "underscore_prefix": (
            [dict(a, file=nesting_files["A_underscore"])], (),
            "prefix containing '_' is not supported",
        ),
        # C-Star caps child names at 20 characters; without PIO a longer
        # prefix was cut in obj%set, with PIO it worked and is now rejected too
        "long_prefix": (
            [dict(a, file=nesting_files["A_too_long"])], (),
            [f"the prefix {LONG_NAME}e of", "longer than 20 characters"],
        ),
    }
    if conf.pio:
        # each child's file is named from its extract_root_name
        cases["shared_root"] = ([a, dict(b, root=a["root"])], (), "share extract_root_name")
        # do_extract_data has no PIO write for w
        cases["w"] = ([dict(a, file=nesting_files["A_w"])], (), "is not supported in a build with PIO")
    else:
        # all children share the per-rank files: one prefix and one N_chd each
        cases["shared_prefix"] = ([a, dict(a, root="childA2")], (), "share the prefix child")
        cases["different_N"] = (
            [a, dict(b, N=CHILDREN["B"]["N"])], (), "must have the same N_chd"
        )
    for case, (children, scalars, message) in cases.items():
        run_dir = tmp_path / case
        run_dir.mkdir()
        nml = _nml(conf, input_dir, pio_input_dir, children, scalars)
        assert_run_rejected(conf, nml, run_dir, message if isinstance(message, list) else [message], label=case)


# Parent (i, j) of the test grid's land, in the nesting files' absolute
# indices: on its coast, where only the rho points west of a point are land,
# and on land
WEST_LAND = (22.25, 14.75)
ON_LAND = (20.25, 18.25)


def _land_stencils(grid, x: float, y: float) -> set[str]:
    """The stencils of init_extract_data for a point at parent (x, y) whose
    weighted cells are all land (compute_coef's weight sum is zero): the
    rho points around the point, west of it and south of it, and the u and v
    points around it. The grid file indexes u from i = 1 and v from j = 1."""
    stencils = {
        "rho": ("mask_rho", x + 0.5, y + 0.5),
        "rho_west": ("mask_rho", x - 0.5, y + 0.5),
        "rho_south": ("mask_rho", x + 0.5, y - 0.5),
        "u": ("mask_u", x, y + 0.5),
        "v": ("mask_v", x + 0.5, y),
    }
    land = set()
    for name, (mask, i, j) in stencils.items():
        m = grid[mask].values
        i0, j0 = int(np.floor(i)), int(np.floor(j))
        fx, fy = i - i0, j - j0
        weights = ((1 - fx) * (1 - fy), fx * (1 - fy), (1 - fx) * fy, fx * fy)
        cells = (m[j0, i0], m[j0, i0 + 1], m[j0 + 1, i0], m[j0 + 1, i0 + 1])
        if sum(w * c for w, c in zip(weights, cells)) == 0:
            land.add(name)
    return land


def _moved(child: dict, obj: str, at: tuple[float, float], out: Path) -> dict:
    """``child`` with a copy of its nesting file in which every point of
    object ``obj`` is at parent ``at``. One place keeps the object's points
    together on one rank, as extract_data expects."""
    with xr.open_dataset(child["file"], decode_cf=False) as ds:
        ds = ds.load()
    points = ds[obj].values.copy()
    points[0], points[1] = at
    ds[obj].values = points
    path = out / f"{Path(child['file']).stem}_{obj}.nc"
    ds.to_netcdf(path, format="NETCDF3_64BIT")
    return dict(child, file=path)


def test_points_on_parent_land(tmp_path, extract_conf, input_dir, pio_input_dir,
                               nesting_files):
    """A nesting-file point that extract_data would interpolate from parent
    land only stops ROMS when extraction starts, with a message naming the
    object, the stencil and the point, instead of writing NaN boundary data
    (a coastal child's u_west was NaN this way). Only the
    stencils that a point's variables use count: the rho points west of a u
    point are used only to remap u to the child's vertical grid, so the same
    place is fine for a u point of child A (not remapped) and a v point of
    child B."""
    conf = extract_conf
    with xr.open_dataset(input_dir / "example_input_grid.nc") as grid:
        assert _land_stencils(grid, *WEST_LAND) == {"rho_west"}
        assert _land_stencils(grid, *ON_LAND) == {"rho", "rho_west", "rho_south", "u", "v"}
    a, b = _child(conf, nesting_files, "A"), _child(conf, nesting_files, "B")
    other_stencils = ["rho points around the point", "rho points south of the point",
                      "u points around the point", "v points around the point"]
    cases = {
        "rho": (a, "child_west_r", ON_LAND, "rho points around the point", ()),
        # child B is remapped
        "u_remapped": (b, "childb_west_u", WEST_LAND, "rho points west of the point",
                       other_stencils),
    }
    for case, (child, obj, at, stencil, absent) in cases.items():
        run_dir = tmp_path / case
        run_dir.mkdir()
        child = _moved(child, obj, at, run_dir)
        nml = _nml(conf, input_dir, pio_input_dir, [child])
        messages = [f"{obj} in {child['file']}:",
                    "interpolate from parent cells that are all land",
                    f"(stencil: {stencil}", "The first is point 1 of",
                    f"at parent (i,j) = ({at[0]:.3f}, {at[1]:.3f})"]
        assert_run_rejected(conf, nml, run_dir, messages, label=case, absent=absent)

    # No false stop: these objects do not use the land stencil (roms-tools'
    # u objects request ubar and u, its v objects vbar and v)
    run_dir = tmp_path / "unused_stencils"
    run_dir.mkdir()
    children = [_moved(a, "child_west_u", WEST_LAND, run_dir),
                _moved(b, "childb_west_v", WEST_LAND, run_dir)]
    conf.run(_nml(conf, input_dir, pio_input_dir, children), cwd=run_dir)
    for root in ("childA", "childB") if conf.pio else ("childA",):
        _assert_all_written(_boundary_values(conf, run_dir, root))
