"""CDR releases, analytical restarts, monthly restarts and output in a small closed box.

One analytical build (without ``PARALLEL_IO``; a spherical grid without the
curvilinear terms, and the initial state, from ``ana_grid.h`` and ``ana_init.h``) and a forcing
file with two parameterized volume releases: A in one cell, B spread over
several cells around the corner of the 2x2 tiles. Each test says what it
checks. The tests compare runs with each other or with values computed
here, so they need no reference hashes.
"""
import copy
import datetime
import shutil
import subprocess

import netCDF4
import numpy as np
import pytest
import xarray as xr

from ._helpers import (
    ADDITIONAL_FILES,
    BOUNDS_CHECK_FFLAGS,
    CLOSED_BOX,
    MAKE_CMD,
    ROMS_ROOT,
    ROMSConfiguration,
    assert_run_rejected,
    create_test_namelist_dict,
    get_summary_value,
    join_output,
)

DX = 500.0           # cell size of cdr_box_ana_grid.h [m]
DEPTH = 100.0        # its flat bottom [m]
NZ = 10
LAT0 = 45.0
M_PER_DEG = 111195.0
NSTEPS = 24          # steps of a whole run; restarts every NSTEPS // 2 steps
DT = 60.0
MAX_RANKS = 6        # largest tiling of these tests (3x2)
A_CELL = (8, 24)     # release A's global (i, j)
A_VOLUME, A_DEPTH, A_VSC = 200.0, 60.0, 5.0
B_CENTRE = (16.5, 16.5)   # release B's centre in global (i, j) index units


def _box_configuration(tmp_path_factory, name, make_args="") -> ROMSConfiguration:
    build_dir = tmp_path_factory.mktemp(name)
    conf = ROMSConfiguration(location=build_dir)
    (build_dir / "ana_grid.h").symlink_to(ADDITIONAL_FILES / "cdr_box_ana_grid.h")
    (build_dir / "ana_init.h").symlink_to(ADDITIONAL_FILES / "cdr_box_ana_init.h")
    conf.compile(make_args)
    return conf


@pytest.fixture(scope="module")
def box_conf(tmp_path_factory) -> ROMSConfiguration:
    """Compile the analytical CDR box once for this module."""
    return _box_configuration(tmp_path_factory, "cdr_box_build")


@pytest.fixture(scope="module")
def box_cdr_file(tmp_path_factory):
    """Two constant volume releases (classic CDF-5): A in the single cell at global
    (8, 24), 200 m3/s at 60 m; B Gaussian (cdr_hsc 700 m, about 40 cells) centred on
    the corner of the 2x2 tiles, 300 m3/s at 30 m. The water is at 7 C and 35 psu.

    Without PARALLEL_IO each rank opens its own piece <name>.<rank>.nc of a file
    listed in frcfiles (the CDR file itself is read whole, as cdr_file), so the
    pieces are links to the file."""
    return _write_box_cdr_file(tmp_path_factory.mktemp("cdr_box_input"))


def _write_box_cdr_file(directory, a_cell=A_CELL, volumes=(A_VOLUME, 300.0), n_tracers=2):
    """The file of the two releases, with release A in the cell ``a_cell``. The
    water is at 7 C and 35 psu, and carries none of any further tracer."""
    path = directory / "cdr_box.nc"
    x = np.array([(a_cell[0] - 0.5) * DX, 16 * DX])
    y = np.array([(a_cell[1] - 0.5) * DX, 16 * DX])
    vol = np.array(volumes)
    ds = xr.Dataset(
        {
            "cdr_volume": (("cdr_time", "ncdr_parm"), np.tile(vol, (2, 1))),
            "cdr_tracer": (("cdr_time", "nt", "ncdr_parm"),
                           np.tile(np.array([7.0, 35.0] + [0.0] * (n_tracers - 2))[None, :, None],
                                   (2, 1, 2))),
            "cdr_lon": (("ncdr_prof",), x / (M_PER_DEG * np.cos(np.deg2rad(LAT0)))),
            "cdr_lat": (("ncdr_prof",), LAT0 + y / M_PER_DEG),
            "cdr_dep": (("ncdr_parm",), [A_DEPTH, 30.0]),
            "cdr_hsc": (("ncdr_parm",), [0.0, 700.0]),
            "cdr_vsc": (("ncdr_parm",), [A_VSC, 5.0]),
        },
        coords={"cdr_time": ("cdr_time", [-1.0, 1000.0], {"units": "days"})},
    )
    ds.to_netcdf(path, format="NETCDF3_64BIT_DATA", engine="netcdf4")
    for rank in range(MAX_RANKS):
        path.with_name(f"cdr_box.{rank}.nc").symlink_to(path)
    return path


def box_namelist(input_dir, cdr_file, np_xi=2, np_eta=2) -> dict:
    """The box's namelist. The CDR file is also listed in frcfiles, so that only
    test_cdr_file_without_frcfiles depends on finding it without that."""
    nml = create_test_namelist_dict(input_dir)
    nml["VERTICAL_MIXING_SETTINGS"]["lmd_convec"] = True
    nml["TIME_STEPPING"].update({"dt": DT, "ndtfast": 12, "ntimes": NSTEPS})
    nml["BOUNDARY_SETTINGS"].update(CLOSED_BOX)
    nml["GRID_SETTINGS"] = {"grdname": "", "ana_grid": True, "spherical": True, "curvgrid": False}
    nml["SURF_FRC_SETTINGS"]["surf_frc_type"] = "none"
    nml["INITIAL_CONDITIONS"] = {"inifile": "", "ana_initial": True}
    nml["FORCING_FILES"] = {"frcfiles": [str(cdr_file)]}
    nml["S_COORD"].update({"theta_s": 0.0, "theta_b": 0.0, "hc": 1.0e4})
    nml["PARAM_SETTINGS"].update({"NP_XI": np_xi, "NP_ETA": np_eta, "LLm": 32, "MMm": 32, "nz": NZ})
    nml["BASIC_OUTPUT_SETTINGS"].update({"output_period_his": NSTEPS * DT, "nrpf_his": 1})
    nml["CDR_FRC_SETTINGS"].update({
        "cdr_source": True,
        "cdr_file": str(cdr_file),
        "cdr_ncdr_parm": 2,
        "cdr_forcing_type": "parameterized",
        "cdr_volume": True,
    })
    return nml


def his_prefix(run_dir, last=True) -> str:
    """Prefix of the last (or first) history file of run_dir; with one record per
    file these hold the end (the start) of the run."""
    names = sorted({p.name.rsplit(".", 2)[0] for p in run_dir.glob("roms_his.*.0.nc")})
    assert len(names) == 2, names
    return names[-1] if last else names[0]


def test_cdr_file_without_frcfiles(box_conf, box_cdr_file, input_dir, tmp_path):
    """The CDR file is found with frcfiles empty (it was searched only once per
    entry of frcfiles), with the same results as when it is listed there."""
    runs = {}
    for label, frcfiles in (("empty", ""), ("listed", [str(box_cdr_file)])):
        run_dir = tmp_path / label
        run_dir.mkdir()
        nml = box_namelist(input_dir, box_cdr_file)
        nml["FORCING_FILES"] = {"frcfiles": frcfiles}
        box_conf.run(nml, cwd=run_dir)
        runs[label] = get_summary_value(run_dir, his_prefix(run_dir)).variables
    assert runs["empty"] == runs["listed"]


def test_ana_initial_restart(box_conf, box_cdr_file, input_dir, tmp_path):
    """With ana_initial, inifile names a restart file that is read over the
    analytical state: the restarted half reproduces the continuous run (the
    INITIAL_CONDITIONS group was not read, so the restart started over)."""
    nml = box_namelist(input_dir, box_cdr_file)
    half = NSTEPS // 2
    nml["BASIC_OUTPUT_SETTINGS"].update({
        "wrt_file_rst": True, "output_period_rst": half * DT, "output_period_his": half * DT,
    })
    # precheck: every output file period divides the restart period
    nml["SPONGE_TUNE_SETTINGS"].update({"output_period_sponge": half * DT, "nrpf_sponge": 1})
    whole = tmp_path / "whole"
    whole.mkdir()
    box_conf.run(nml, cwd=whole)
    rst = sorted({p.name.rsplit(".", 2)[0] for p in whole.glob("roms_rst.*.0.nc")})
    assert len(rst) == 2, rst

    restarted = tmp_path / "restarted"
    restarted.mkdir()
    nml2 = copy.deepcopy(nml)
    nml2["INITIAL_CONDITIONS"]["inifile"] = str(whole / f"{rst[0]}.nc")
    nml2["TIME_STEPPING"]["ntimes"] = half
    log = box_conf.run(nml2, cwd=restarted, capture_output=True)
    assert "read over the analytical state" in log

    a = get_summary_value(whole, rst[1], vars_to_exclude=["time_step"]).variables
    b = get_summary_value(restarted, rst[1], vars_to_exclude=["time_step"]).variables
    assert a == b


def test_ana_initial_missing_inifile(box_conf, box_cdr_file, input_dir, tmp_path):
    """With ana_initial, an inifile that does not exist stops the run."""
    nml = box_namelist(input_dir, box_cdr_file)
    nml["INITIAL_CONDITIONS"]["inifile"] = str(tmp_path / "no_such_file.nc")
    assert_run_rejected(box_conf, nml, tmp_path, [
        "Cannot find input file",
        "with ana_initial = .true., leave it empty to start from the analytical state",
    ], label="inifile")


def test_cdr_release_tiling(box_conf, box_cdr_file, input_dir, tmp_path):
    """The multi-cell release B gives bit-identical results with 2x2, 1x1 and
    uneven 3x2 tiles (its normalization was a sum of per-rank partial sums)."""
    runs = {}
    for np_xi, np_eta in ((2, 2), (1, 1), (3, 2)):
        run_dir = tmp_path / f"t{np_xi}x{np_eta}"
        run_dir.mkdir()
        box_conf.run(box_namelist(input_dir, box_cdr_file, np_xi, np_eta), cwd=run_dir)
        runs[(np_xi, np_eta)] = get_summary_value(run_dir, his_prefix(run_dir)).variables
    differ = {tiles: sorted(k for k in v if v[k]["sha256"] != runs[(2, 2)][k]["sha256"])
              for tiles, v in runs.items()}
    assert all(not d for d in differ.values()), f"variables differing from 2x2: {differ}"


def _expected_w_at_release_a() -> np.ndarray:
    """w at release A's column in the at-rest initial state: pm*pn times the
    cumulative release profile at the w-levels (the temp profile of cdr_frc:
    exp(-((z_r0 + dep)/vsc)^2) Hz0, normalized), interpolated to the rho levels
    with wvlcty_tile's 4-point stencil. Rest-state levels of the box: theta_s =
    theta_b = 0 (so Cs = -s^2), hc = 1e4."""
    hc = 1.0e4
    s_r = (np.arange(1, NZ + 1) - NZ - 0.5) / NZ
    s_w = (np.arange(NZ + 1) - NZ) / NZ
    z_r = DEPTH * (hc * s_r - DEPTH * s_r**2) / (hc + DEPTH)
    z_w = DEPTH * (hc * s_w - DEPTH * s_w**2) / (hc + DEPTH)
    prf = np.exp(-((z_r + A_DEPTH) / A_VSC) ** 2) * np.diff(z_w)
    prf /= prf.sum()
    wk = np.concatenate([[0.0], np.cumsum(A_VOLUME * prf)]) / DX**2     # w-levels 0..NZ
    w = np.empty(NZ)
    w[NZ - 1] = 0.375 * wk[NZ] + 0.75 * wk[NZ - 1] - 0.125 * wk[NZ - 2]
    for k in range(NZ - 1, 1, -1):                                       # rho level k (1-based)
        w[k - 1] = 0.5625 * (wk[k] + wk[k - 1]) - 0.0625 * (wk[k + 1] + wk[k - 2])
    w[0] = -0.125 * wk[2] + 0.75 * wk[1] + 0.375 * wk[0]
    return w


def test_output_w_includes_cdr_volume(box_conf, box_cdr_file, input_dir, tmp_path):
    """The output vertical velocity w includes the water of CDR volume releases,
    as omega does. The initial history record is written at rest, so there w is
    the release term alone: pm*pn*Q times the cumulative profile, interpolated
    to the rho levels, at release A (8e-4 m/s above it), and zero away from A
    and B (it used to be zero everywhere)."""
    nml = box_namelist(input_dir, box_cdr_file, 1, 1)
    nml["TIME_STEPPING"]["ntimes"] = 1
    nml["BASIC_OUTPUT_SETTINGS"]["output_period_his"] = DT
    box_conf.run(nml, cwd=tmp_path)
    with netCDF4.Dataset(tmp_path / f"{his_prefix(tmp_path, last=False)}.0.nc") as ds:
        w = np.asarray(ds["w"][0])                  # (s_rho, eta_rho, xi_rho), boundary rows included
    i, j = A_CELL
    np.testing.assert_allclose(w[:, j, i], _expected_w_at_release_a(), rtol=1e-10, atol=1e-18)
    assert w[-1, j, i] == pytest.approx(A_VOLUME / DX**2, rel=1e-12)
    jj, ii = np.meshgrid(np.arange(w.shape[1]), np.arange(w.shape[2]), indexing="ij")
    away = np.hypot(ii - B_CENTRE[0], jj - B_CENTRE[1]) > 6
    away[j, i] = False
    assert np.abs(w[:, away]).max() < 1e-15


def test_output_is_cdf5(box_conf, box_cdr_file, input_dir, tmp_path):
    """Without PARALLEL_IO the per-rank output files (grid, history, averages,
    restart) are classic CDF-5, as with PARALLEL_IO (they were netCDF-4), and
    they still join."""
    nml = box_namelist(input_dir, box_cdr_file)
    nml["BASIC_OUTPUT_SETTINGS"].update({
        "wrt_file_rst": True, "output_period_rst": NSTEPS * DT,
        "wrt_file_avg": True, "output_period_avg": NSTEPS * DT, "nrpf_avg": 1,
    })
    nml["SPONGE_TUNE_SETTINGS"].update({"output_period_sponge": NSTEPS * DT, "nrpf_sponge": 1})
    run_dir = tmp_path / "run"
    run_dir.mkdir()
    box_conf.run(nml, cwd=run_dir)
    pieces = sorted(run_dir.glob("roms_*.nc"))
    kinds = {p.name.split(".")[0] for p in pieces}
    assert {"roms_grd", "roms_his", "roms_avg", "roms_rst"} <= kinds, kinds
    for piece in pieces:
        with netCDF4.Dataset(piece) as ds:
            assert ds.data_model == "NETCDF3_64BIT_DATA", f"{piece.name}: {ds.data_model}"
    assert "zeta" in get_summary_value(run_dir, his_prefix(run_dir)).variables


@pytest.fixture(scope="module")
def box_diag_conf(tmp_path_factory) -> ROMSConfiguration:
    """The box, compiled with array bounds checking."""
    return _box_configuration(tmp_path_factory, "cdr_box_diag_build",
                              make_args=f'USER_FFLAGS="{BOUNDS_CHECK_FFLAGS}"')


def test_momentum_diagnostics_edges_are_fill(box_diag_conf, box_cdr_file, input_dir, tmp_path):
    """Without PARALLEL_IO, the momentum diagnostics (diag_uv) leave the physical-
    boundary rows of u and columns of v unwritten; the per-rank files are written
    without fill, so these cells are now set to the fill value explicitly, as
    they read in the netCDF-4 files (they became undefined, zeros in practice,
    with CDF-5). Checked in the joined file, where they are its outer rows
    (u) and columns (v)."""
    nml = box_namelist(input_dir, box_cdr_file)
    nml["TIME_STEPPING"]["ntimes"] = 2
    nml["DIAGNOSTICS_SETTINGS"] = {
        "diag_avg": False, "diag_uv": True, "diag_trc": False,
        "output_period_diag": int(DT), "nrpf_diag": 10,   # integers in diagnostics.F90
    }
    box_diag_conf.run(nml, cwd=tmp_path)
    (piece,) = tmp_path.glob("roms_dia.*.0.nc")
    joined = join_output(tmp_path, piece.name.rsplit(".", 2)[0])
    with netCDF4.Dataset(joined) as ds:
        for name, edges, interior in (
            ("u_pgr", lambda a: [a[:, :, 0, :], a[:, :, -1, :]], lambda a: a[:, :, 1:-1, :-1]),
            ("v_pgr", lambda a: [a[:, :, :, 0], a[:, :, :, -1]], lambda a: a[:, :, :-1, 1:-1]),
        ):
            var = ds[name]
            var.set_auto_mask(False)
            values = var[...]
            fill = getattr(var, "_FillValue", netCDF4.default_fillvals[var.dtype.str[1:]])
            for edge in edges(values):
                assert np.all(edge == fill), f"{name}: an edge cell is not the fill value"
            assert not np.any(interior(values) == fill), f"{name}: fill value inside the domain"


def test_tracer_diagnostics_on_unequal_tiles(box_diag_conf, box_cdr_file, input_dir, tmp_path):
    """The tracer diagnostics (diag_trc) on tiles wider than tall (32 x 8) and taller
    than wide (8 x 32). diag_t_adv_hc4 copied grd(1,1:nx) into grd(0,1:ny) at the west
    and east edges: on wide tiles that wrote past the end of grd, heap corruption that
    could crash the run as late as MPI_Finalize; on tall tiles it left rows nx+1:ny of the
    edge unset. Built with bounds checking, the wide-tile run stops there (an index out of
    range); gfortran's check also stops the tall-tile run (an array bound mismatch)."""
    for np_xi, np_eta in ((1, 4), (4, 1)):
        nml = box_namelist(input_dir, box_cdr_file, np_xi, np_eta)
        nml["TIME_STEPPING"]["ntimes"] = 2
        nml["DIAGNOSTICS_SETTINGS"] = {
            "diag_avg": False, "diag_uv": False, "diag_trc": True,
            "output_period_diag": int(DT), "nrpf_diag": 10,   # integers in diagnostics.F90
        }
        nml["TS_OUTPUT_SETTINGS"].update({"wrt_temp_dia": True, "wrt_salt_dia": True})
        run_dir = tmp_path / f"t{np_xi}x{np_eta}"
        run_dir.mkdir()
        box_diag_conf.run(nml, cwd=run_dir)
        assert list(run_dir.glob("roms_dia.*.0.nc")), f"{np_xi}x{np_eta}: no diagnostics file"


def test_nhmg_closed_box_runs(box_diag_conf, box_cdr_file, input_dir, tmp_path):
    """A non-hydrostatic run in a domain with closed walls runs to its end, on a
    bounds-checked build. At the closed southern and northern walls the boundary
    condition on ``w`` used an index along the wall that was never set, which could
    crash the run (the gfortran build always catches it, see BOUNDS_CHECK_FFLAGS)."""
    nml = box_namelist(input_dir, box_cdr_file)
    nml["NHMG_SETTINGS"]["nhmg"] = True
    log = box_diag_conf.run(nml, cwd=tmp_path, capture_output=True)
    assert "nhmg = .true. (non-hydrostatic solver on" in log
    path = join_output(tmp_path, his_prefix(tmp_path))
    with xr.open_dataset(path, decode_times=False) as ds:
        for var in ("zeta", "u", "v", "w"):
            assert np.isfinite(ds[var].values).all(), var
            assert ds[var].any(), var


# More passive tracers than the output name table once held: it had a fixed 180 entries, with temp at
# entry 10 and five mixing and boundary-layer names after the last tracer, so 164 besides temp and salt.
N_MANY = 200
# name: (long_name, units) of the history file; past entry 180 with N_MANY tracers
MIXING_OUTPUT = {
    "Akv": ("vertical viscosity coefficient", "meter2 second-1"),
    "Akt": ("vertical thermal conductivity coefficient", "meter2 second-1"),
    "AKs": ("salinity vertical diffusion coefficient", "meter2 second-1"),
    "hbls": ("Thickness of KPP surface boundary layer", "meter"),
    "hbbl": ("Thickness of KPP bottom boundary layer", "meter"),
}


def test_output_with_more_than_180_tracers(box_diag_conf, input_dir, tmp_path):
    """With N_MANY passive tracers (no CDR release), a bounds-checked run writes its history,
    average and restart files: the history and restart files hold every tracer, and the history
    and average files the mixing and boundary-layer variables under their names and units."""
    nml = box_namelist(input_dir, "")
    nml["CDR_FRC_SETTINGS"]["cdr_source"] = False
    nml["FORCING_FILES"] = {"frcfiles": ""}
    nml["PARAM_SETTINGS"]["nt_passive"] = N_MANY
    nml["TS_OUTPUT_SETTINGS"]["wrt_passive"] = True
    nml["VERTICAL_MIXING_SETTINGS"].update({"vmix_scheme": "lmd", "lmd_kpp": True, "lmd_bkpp": True})
    period = NSTEPS // 2 * DT
    nml["BASIC_OUTPUT_SETTINGS"].update({
        "wrt_file_his": True, "output_period_his": period, "nrpf_his": 1,
        "wrt_file_avg": True, "output_period_avg": period, "nrpf_avg": 1,
        "wrt_file_rst": True, "output_period_rst": period,
    })
    box_diag_conf.run(nml, cwd=tmp_path)

    passive = [f"passive_tracer{n}" for n in range(1, N_MANY + 1)]
    for kind, tracers, mixing_prefix in (("his", passive, ""), ("avg", [], "averaged "),
                                         ("rst", ["temp", "salt"] + passive, None)):
        prefixes = sorted({p.name.rsplit(".", 2)[0] for p in tmp_path.glob(f"roms_{kind}.*.0.nc")})
        assert prefixes, f"no roms_{kind} output"
        with xr.open_dataset(join_output(tmp_path, prefixes[-1]), decode_times=False) as ds:
            missing = [v for v in tracers if v not in ds]
            assert not missing, f"roms_{kind}: {len(missing)} tracers missing, such as {missing[:3]}"
            if mixing_prefix is None:
                continue
            for name, (long_name, units) in MIXING_OUTPUT.items():
                assert name in ds, f"roms_{kind}: no {name}"
                got = (ds[name].attrs.get("long_name"), ds[name].attrs.get("units"))
                assert got == (mixing_prefix + long_name, units), f"roms_{kind} {name}: {got}"


N_OVER_NCJOIN_LIMIT = 360  # restart file: 360 tracers + temp, salt, ... > 350 variables (the old limit)


def test_ncjoin_many_variables_and_exit_status(box_diag_conf, input_dir, tmp_path):
    """ncjoin has no fixed limit on the variables of a file: a run with
    N_OVER_NCJOIN_LIMIT passive tracers (restart file over 350 variables, the old
    maxvars) is joined with every tracer in the history and the restart file.
    When a set cannot be joined (inconsistent, or a rank's file missing) ncjoin
    exits non-zero, says ERROR and writes no joined file; it used to exit 0, or loop
    forever when a set with another number of ranks followed an incomplete one. A
    file that is not a partial file, after a joined set, is ignored: exit 0 and
    no other file (it used to start a set of -1 files and write a stray file)."""
    nml = box_namelist(input_dir, "")
    nml["CDR_FRC_SETTINGS"]["cdr_source"] = False
    nml["FORCING_FILES"] = {"frcfiles": ""}
    nml["PARAM_SETTINGS"]["nt_passive"] = N_OVER_NCJOIN_LIMIT
    nml["TS_OUTPUT_SETTINGS"]["wrt_passive"] = True
    period = NSTEPS // 2 * DT
    nml["BASIC_OUTPUT_SETTINGS"].update({
        "wrt_file_his": True, "output_period_his": period, "nrpf_his": 1,
        "wrt_file_rst": True, "output_period_rst": period,
    })
    box_diag_conf.run(nml, cwd=tmp_path)

    passive = [f"passive_tracer{n}" for n in range(1, N_OVER_NCJOIN_LIMIT + 1)]
    for kind, tracers in (("his", passive), ("rst", ["temp", "salt"] + passive)):
        prefixes = sorted({p.name.rsplit(".", 2)[0] for p in tmp_path.glob(f"roms_{kind}.*.0.nc")})
        assert prefixes, f"no roms_{kind} output"
        with xr.open_dataset(join_output(tmp_path, prefixes[-1]), decode_times=False) as ds:
            missing = [v for v in tracers if v not in ds]
            assert not missing, f"roms_{kind}: {len(missing)} tracers missing, such as {missing[:3]}"
            if kind == "rst":
                assert len(ds.variables) > 350

    # An inconsistent set: one rank's file has an extra dimension
    bad = tmp_path / "inconsistent"
    bad.mkdir()
    for path in tmp_path.glob(f"{prefixes[-1]}.?.nc"):
        shutil.copy(path, bad / path.name)
    with netCDF4.Dataset(bad / f"{prefixes[-1]}.1.nc", "a") as ds:
        ds.createDimension("extra_dimension", 3)
    result = subprocess.run(f"ncjoin {prefixes[-1]}.?.nc", cwd=bad, shell=True, check=False,
                            text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    assert "different number of dimensions" in result.stdout, result.stdout[-2000:]
    assert "ERROR" in result.stdout
    assert result.returncode != 0, "ncjoin exited 0 although the set was not joined"
    assert not (bad / f"{prefixes[-1]}.nc").exists()

    # An incomplete set: the last rank's file is missing
    incomplete = tmp_path / "incomplete"
    incomplete.mkdir()
    for path in sorted(tmp_path.glob(f"{prefixes[-1]}.?.nc"))[:-1]:
        shutil.copy(path, incomplete / path.name)
    result = subprocess.run(f"ncjoin {prefixes[-1]}.?.nc", cwd=incomplete, shell=True, check=False,
                            text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    assert "Incomplete set" in result.stdout, result.stdout[-2000:]
    assert result.returncode != 0, "ncjoin exited 0 on an incomplete set"
    assert not (incomplete / f"{prefixes[-1]}.nc").exists()

    # The incomplete set followed by a set with another number of ranks (the joined
    # file, marked as a set of one): the error, then the next set is joined. ncjoin
    # used to read the next file over and over, hence the timeout.
    shutil.copy(tmp_path / f"{prefixes[-1]}.nc", incomplete / "zz_one.0.nc")
    with netCDF4.Dataset(incomplete / "zz_one.0.nc", "a") as ds:
        ds.setncattr("partition", np.array([0, 1, 1, 1], dtype="i4"))
    result = subprocess.run(f"ncjoin {prefixes[-1]}.?.nc zz_one.0.nc", cwd=incomplete, shell=True,
                            check=False, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                            timeout=60)
    assert "Incomplete set" in result.stdout, result.stdout[-2000:]
    assert result.returncode != 0, "ncjoin exited 0 on an incomplete set"
    assert not (incomplete / f"{prefixes[-1]}.nc").exists()
    assert (incomplete / "zz_one.nc").exists(), result.stdout[-2000:]

    # A joined file after the set (as a wildcard can match): joined, exit 0, nothing else written
    trailing = tmp_path / "trailing"
    trailing.mkdir()
    for path in tmp_path.glob(f"{prefixes[-1]}.?.nc"):
        shutil.copy(path, trailing / path.name)
    shutil.copy(tmp_path / f"{prefixes[-1]}.nc", trailing / "zz_joined.nc")
    before = {p.name for p in trailing.iterdir()}
    result = subprocess.run(f"ncjoin {prefixes[-1]}.?.nc zz_joined.nc", cwd=trailing, shell=True,
                            check=False, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    assert result.returncode == 0, result.stdout[-2000:]
    assert {p.name for p in trailing.iterdir()} == before | {f"{prefixes[-1]}.nc"}


def _copy_partial_files(src_dir, dst_dir, names, int64_var=None):
    """Copy partial files, optionally with one variable stored as int64 (a type ncjoin does not copy)."""
    dst_dir.mkdir()
    for name in names:
        with netCDF4.Dataset(src_dir / name) as src, netCDF4.Dataset(dst_dir / name, "w", format=src.data_model) as dst:
            dst.setncatts({a: src.getncattr(a) for a in src.ncattrs()})
            for dim in src.dimensions.values():
                dst.createDimension(dim.name, None if dim.isunlimited() else len(dim))
            for var in src.variables.values():
                dtype = "i8" if var.name == int64_var else var.dtype
                dst.createVariable(var.name, dtype, var.dimensions)[...] = var[...]


def test_ncjoin_rho_points_only_and_unknown_type(tmp_path):
    """ncjoin joins a file without u points (no xi_u dimension). ncjoin reset the
    id of the xi_u dimension in a typo, so it held what was on the stack, and when that matched
    another dimension's id the join came out wrong with exit 0, or crashed, at random. A copy of
    ncjoin built with gfortran's -finit-integer=2, the id of eta_rho, makes that deterministic
    (ifx's test build starts integers at 0, so there this half cannot fail).
    A partitioned variable of a type ncjoin does not copy (int64) stops the set with exit 1; ncjoin
    printed the error, wrote the file without the variable's values and exited 0."""
    shape = (2, 8, 12)
    values = {"temp": np.arange(np.prod(shape)).reshape(shape) * 0.5,
              "salt": np.arange(np.prod(shape)).reshape(shape) + 30.0}
    src = tmp_path / "src"
    src.mkdir()
    with netCDF4.Dataset(src / "rho.nc", "w", format="NETCDF4") as ds:   # dimension ids 1, 2, 3
        for dim, size in (("xi_rho", shape[2]), ("eta_rho", shape[1]), ("time", None)):
            ds.createDimension(dim, size)
        for name, v in values.items():
            ds.createVariable(name, "f8", ("time", "eta_rho", "xi_rho"))[:] = v
        ds.createVariable("ocean_time", "f8", ("time",))[:] = [0.0, 60.0]
    subprocess.run("partit 2 1 rho.nc", cwd=src, shell=True, check=True, stdout=subprocess.DEVNULL)
    pieces = ["rho.0.nc", "rho.1.nc"]

    tools = tmp_path / "tools"
    shutil.copytree(ROMS_ROOT / "Tools-Roms", tools / "Tools-Roms",
                    ignore=shutil.ignore_patterns("*.o", "*.mod", "*.fpp", "*.f", "ncjoin"))
    (tools / "src").mkdir()
    shutil.copy(ROMS_ROOT / "src" / "Makedefs.inc", tools / "src")
    fflags = "" if "COMPILER=intel" in MAKE_CMD else "-finit-integer=2"   # no such ifx option
    subprocess.run(f'{MAKE_CMD} ncjoin USER_FFLAGS="{fflags}"', cwd=tools / "Tools-Roms", shell=True,
                   check=True, stdout=subprocess.DEVNULL)
    join = tmp_path / "join"
    _copy_partial_files(src, join, pieces)
    result = subprocess.run([str(tools / "Tools-Roms" / "ncjoin"), *pieces], cwd=join, check=False,
                            capture_output=True, text=True, timeout=60)
    assert result.returncode == 0, result.stdout[-2000:]
    with netCDF4.Dataset(join / "rho.nc") as ds:
        for name, v in values.items():
            assert np.array_equal(ds[name][:], v), name

    bad = tmp_path / "int64"
    _copy_partial_files(src, bad, pieces, int64_var="temp")
    result = subprocess.run(["ncjoin", *pieces], cwd=bad, check=False, capture_output=True, text=True,
                            timeout=60)
    assert "has unknown type" in result.stdout, result.stdout[-2000:]
    assert result.returncode != 0, "ncjoin exited 0 although a variable was not joined"


def test_ncjoin_exits_1_when_no_set_is_joined(tmp_path):
    """ncjoin exits 1 when it joins nothing: no arguments, or only files it ignores (a file that is
    not a partial file, a name that does not exist, as an unmatched glob passes in bash). It
    printed a warning for each file and exited 0, so a script went on without the joined file."""
    with netCDF4.Dataset(tmp_path / "whole.nc", "w") as ds:
        ds.createDimension("x", 3)
        ds.createVariable("a", "f8", ("x",))[:] = [1.0, 2.0, 3.0]
    for args, expect in [([], "Usage"), (["whole.nc"], "no set of partial files"),
                         (["roms_his.*.nc"], "no set of partial files")]:
        result = subprocess.run(["ncjoin", *args], cwd=tmp_path, check=False, capture_output=True,
                                text=True, timeout=60)
        assert result.returncode == 1, (args, result.returncode, result.stdout[-1000:])
        assert expect in result.stdout, (args, result.stdout[-1000:])


PARTICLE_FILL = netCDF4.default_fillvals["f8"]


def _write_particle_set(path, prefix, tiles, tracks, nrec, npart=3, cells=8):
    """Partial particle files laid out as ROMS writes them: particles(time, seven, npart) with the
    tag first, and the fill value in the rows after a record's particles. tracks maps each tag to
    {record: node}, or {record: (node, node)} for a tag in two places; a particle's x, y, z, u, v,
    w follow from its tag and the record."""
    npx, npy = tiles
    for node in range(npx * npy):
        ix, iy = node % npx, node // npx
        nx = cells // npx + (2 if npx == 1 else 1)
        ny = cells // npy + (2 if npy == 1 else 1)
        with netCDF4.Dataset(path / f"{prefix}.{node}.nc", "w", format="NETCDF3_64BIT_DATA") as ds:
            ds.createDimension("time", None)
            for dim, size in (("xi_rho", nx), ("xi_u", nx - 1), ("eta_rho", ny), ("eta_v", ny - 1),
                              ("npart", npart), ("seven", 7)):
                ds.createDimension(dim, size)
            ds.partition = np.array([node, npx * npy, 1 + ix * nx, 1 + iy * ny], "i4")
            time = ds.createVariable("ocean_time", "f8", ("time",))
            time.units, time.long_name = "second", "Time since 2000/01/01"
            values = np.full((nrec, 7, npart), PARTICLE_FILL)
            for rec in range(nrec):
                here = sorted((t for t in tracks for n in np.atleast_1d(tracks[t].get(rec, [])) if n == node),
                              key=lambda t: (t % 7, t))
                for row, tag in enumerate(here):           # not in tag order
                    values[rec, :, row] = [tag] + [tag * 100 + rec * 10 + c for c in range(1, 7)]
            time[:] = 60.0 * np.arange(nrec)
            ds.createVariable("particles", "f8", ("time", "seven", "npart"))[:] = values


def _particle_join_problems(joined, pieces) -> list:
    """What a joined particle file gets wrong: every particle of every record of every piece must be
    in it under its tag, each tag once and in order, a record without a tag's particle must keep
    the fill value, and ocean_time must be that of the pieces."""
    with netCDF4.Dataset(joined) as ds:
        ds.set_auto_mask(False)
        tags, part, time = ds["ptag"][:], ds["particles"][:], ds["ocean_time"][:]
        time_atts = {a: ds["ocean_time"].getncattr(a) for a in ds["ocean_time"].ncattrs()}
    problems, seen, found = [], np.zeros(part.shape[:2], bool), set()
    for k, piece in enumerate(pieces):
        with netCDF4.Dataset(piece) as ds:
            ds.set_auto_mask(False)
            values = ds["particles"][:]
            if not np.array_equal(time, ds["ocean_time"][:]):
                problems.append(f"ocean_time of piece {k}")
            if time_atts != {a: ds["ocean_time"].getncattr(a) for a in ds["ocean_time"].ncattrs()}:
                problems.append(f"ocean_time attributes of piece {k}")
        for rec in range(values.shape[0]):
            for row in values[rec].T:
                if not row[0] < 1e30:
                    break                                  # the fill value after the particles
                found.add(row[0])
                i = np.searchsorted(tags, row[0])
                if i == len(tags) or tags[i] != row[0]:
                    problems.append(f"tag {row[0]} missing")
                elif not np.array_equal(part[rec, i], row[1:]):
                    problems.append(f"tag {row[0]}, record {rec}")
                else:
                    seen[rec, i] = True
    if list(tags) != sorted(found):
        problems.append(f"ptag has {len(tags)} entries for {len(found)} particles")
    if not np.all(part[~seen] == PARTICLE_FILL):
        problems.append("records without a particle hold values")
    return problems


def test_particle_join(tmp_path):
    """particle_join joins partial particle files: on 2x2 tiles with particles that cross tiles (2
    and 11, so two tiles list them), a tile that sees 5 particles over the records with room for 3
    at a time, and a particle that leaves (3); a set from one tile, alone and after the first set in
    one call; a set without particles (all have left), which gets an empty tag dimension. It did
    not compile; its list of a tile's particles had room for one record only, and a set of one file
    crashed it. A set it cannot join (a tile with a record less; a tag in two places in a record,
    which kept the last one written) exits 1, and -d deletes the partial files of the joined sets
    only. The copy used here is built with bounds checking, as writing past the end of a list can
    go unnoticed in a regular build."""
    tools = tmp_path / "tools"
    shutil.copytree(ROMS_ROOT / "Tools-Roms", tools / "Tools-Roms",
                    ignore=shutil.ignore_patterns("*.o", "*.mod", "*.fpp", "*.f", "particle_join"))
    (tools / "src").mkdir()
    shutil.copy(ROMS_ROOT / "src" / "Makedefs.inc", tools / "src")
    subprocess.run(f'{MAKE_CMD} particle_join USER_FFLAGS="{BOUNDS_CHECK_FFLAGS}"', cwd=tools / "Tools-Roms",
                   shell=True, check=True, stdout=subprocess.DEVNULL)
    particle_join = str(tools / "Tools-Roms" / "particle_join")
    tracks = {1: {0: 0, 1: 0, 2: 0, 3: 0}, 2: {0: 0, 1: 0, 2: 1, 3: 1}, 3: {0: 0, 1: 0},
              10: {0: 1, 1: 1}, 11: {0: 1, 1: 1, 2: 1, 3: 0}, 12: {1: 1, 2: 1, 3: 1}, 13: {3: 1},
              20: {0: 2, 1: 2, 2: 2, 3: 2}, 30: {0: 3, 1: 3, 2: 3, 3: 3}}
    _write_particle_set(tmp_path, "cross_part", (2, 2), tracks, 4)
    _write_particle_set(tmp_path, "one_part", (1, 1), {5: {0: 0, 1: 0}, 6: {0: 0}, 7: {1: 0}}, 2)
    pieces = [f"cross_part.{k}.nc" for k in range(4)]
    result = subprocess.run([particle_join, "one_part.0.nc"], cwd=tmp_path, check=False,
                            capture_output=True, text=True, timeout=60)
    assert result.returncode == 0, result.stdout[-2000:]
    result = subprocess.run([particle_join, *pieces, "one_part.0.nc"], cwd=tmp_path, check=False,
                            capture_output=True, text=True, timeout=60)
    assert result.returncode == 0, result.stdout[-2000:]
    assert _particle_join_problems(tmp_path / "cross_part.nc", [tmp_path / p for p in pieces]) == []
    assert _particle_join_problems(tmp_path / "one_part.nc", [tmp_path / "one_part.0.nc"]) == []
    with netCDF4.Dataset(tmp_path / "cross_part.nc") as ds:
        assert ds.dimensions["tag"].size == len(tracks)
        assert ds["particles"].getncattr("_FillValue") == PARTICLE_FILL   # xarray masks it

    runs = tmp_path / "runs"                               # -d: a good set, a set whose last tile
    runs.mkdir()                                           # has a record less, a set without particles
    _write_particle_set(runs, "cross_part", (2, 2), tracks, 4)
    _write_particle_set(runs, "short_part", (2, 2), tracks, 4)
    _write_particle_set(runs, "cut_part", (2, 2), tracks, 3)
    (runs / "cut_part.3.nc").replace(runs / "short_part.3.nc")
    _write_particle_set(runs, "empty_part", (2, 1), {}, 2)
    short, empty = [f"short_part.{k}.nc" for k in range(4)], ["empty_part.0.nc", "empty_part.1.nc"]
    result = subprocess.run([particle_join, "-d", *pieces, *short, *empty], cwd=runs, check=False,
                            capture_output=True, text=True, timeout=60)
    assert result.returncode == 1, result.stdout[-2000:]
    assert "has 3 records" in result.stdout, result.stdout[-2000:]
    assert "1 set(s) of partial files were not joined" in result.stdout, result.stdout[-2000:]
    assert [p for p in pieces + empty if (runs / p).exists()] == []
    assert all((runs / p).exists() for p in short)
    assert _particle_join_problems(runs / "cross_part.nc", [tmp_path / p for p in pieces]) == []
    with netCDF4.Dataset(runs / "empty_part.nc") as ds:
        assert ds.dimensions["tag"].size == 0 and list(ds["ocean_time"][:]) == [0.0, 60.0]

    for name, where in (("twice_part", (2, 2)), ("both_part", (2, 3))):   # one tile, two tiles
        _write_particle_set(tmp_path, name, (2, 2), {**tracks, 20: {0: 2, 1: 2, 2: where, 3: 2}}, 4)
        result = subprocess.run([particle_join, *(f"{name}.{k}.nc" for k in range(4))], cwd=tmp_path,
                                check=False, capture_output=True, text=True, timeout=60)
        assert result.returncode == 1, (name, result.stdout[-2000:])
        assert "particle 20 is in two places in record 3" in result.stdout, (name, result.stdout[-2000:])
    result = subprocess.run([particle_join], cwd=tmp_path, check=False, capture_output=True, text=True,
                            timeout=60)
    assert result.returncode == 1 and "Correct usage" in result.stdout, result.stdout[-1000:]


def test_particle_join_model_run(box_conf, box_cdr_file, input_dir, tmp_path):
    """particle_join joins the particle files of a run on 2x2 tiles: every particle of every record,
    under its tag. It took the particle count from the files' second dimension, which in ROMS's
    particle files is xi_rho."""
    nml = box_namelist(input_dir, box_cdr_file)
    nml["PARTICLES_SETTINGS"] = {"floats": True, "output_period_particles": 4 * DT, "nrpf_particles": 10}
    box_conf.run(nml, cwd=tmp_path)
    pieces = sorted(tmp_path.glob("*_part.*.nc"))
    assert len(pieces) == 4, sorted(p.name for p in tmp_path.iterdir())
    result = subprocess.run(["particle_join", *(p.name for p in pieces)], cwd=tmp_path, check=False,
                            capture_output=True, text=True, timeout=120)
    assert result.returncode == 0, result.stdout[-2000:]
    joined = tmp_path / (pieces[0].name.rsplit(".", 2)[0] + ".nc")
    assert _particle_join_problems(joined, pieces) == []


PERIODIC = {"ew": (True, False), "ns": (False, True), "both": (True, True)}


def periodic_namelist(input_dir, cdr_file, ew, ns, np_xi=2, np_eta=2) -> dict:
    nml = box_namelist(input_dir, cdr_file, np_xi, np_eta)
    nml["BOUNDARY_SETTINGS"].update({"ew_periodic": ew, "ns_periodic": ns})
    return nml


@pytest.mark.parametrize("case", PERIODIC)
def test_periodic_box(box_conf, box_cdr_file, input_dir, tmp_path, case):
    """In a periodic direction (BOUNDARY_SETTINGS) water flows through the seam and the
    boundary points are copies of the points at the other end; the other direction keeps
    its walls. The results do not depend on the tiles."""
    ew, ns = PERIODIC[case]
    runs = {}
    for np_xi, np_eta in ((2, 2), (1, 1), (3, 2)):
        run_dir = tmp_path / f"t{np_xi}x{np_eta}"
        run_dir.mkdir()
        box_conf.run(periodic_namelist(input_dir, box_cdr_file, ew, ns, np_xi, np_eta), cwd=run_dir)
        runs[(np_xi, np_eta)] = get_summary_value(run_dir, his_prefix(run_dir))
    differ = {tiles: sorted(k for k in v.variables if v.variables[k] != runs[(2, 2)].variables[k])
              for tiles, v in runs.items()}
    assert all(not d for d in differ.values()), f"variables differing from 2x2: {differ}"

    with xr.open_dataset(runs[(2, 2)].path, decode_times=False) as ds:
        ds = ds.isel(time=-1).load()
    for name in ("zeta", "rho", "u", "ubar", "v", "vbar"):
        assert np.isfinite(ds[name].values).all() and ds[name].any(), name
    for periodic, xi, u, ubar in ((ew, "xi", "u", "ubar"), (ns, "eta", "v", "vbar")):
        face = "xi_u" if xi == "xi" else "eta_v"
        for name in (u, ubar):
            first, last = ds[name].isel({face: 0}), ds[name].isel({face: -1})
            assert bool(first.any()) == periodic and bool(last.any()) == periodic, name
            if periodic:
                np.testing.assert_array_equal(first, last, err_msg=name)
        if periodic:
            for name in ("zeta", "rho"):
                var = ds[name]
                for ghost, inside in ((0, -2), (-1, 1)):
                    np.testing.assert_array_equal(
                        var.isel({f"{xi}_rho": ghost}), var.isel({f"{xi}_rho": inside}), err_msg=name
                    )


def test_periodic_box_is_translation_invariant(box_conf, input_dir, tmp_path):
    """Periodic in the west-east direction, with one release: moving the release along
    the channel, across the seam, moves the solution."""
    shift = 22
    runs = {}
    for label, cell in (("a", A_CELL), ("b", (A_CELL[0] + shift, A_CELL[1]))):
        run_dir = tmp_path / label
        run_dir.mkdir()
        cdr_file = _write_box_cdr_file(run_dir, cell, (A_VOLUME, 0.0))
        box_conf.run(periodic_namelist(input_dir, cdr_file, True, False), cwd=run_dir)
        path = join_output(run_dir, his_prefix(run_dir))
        with xr.open_dataset(path, decode_times=False) as ds:
            runs[label] = ds[["zeta", "u", "v", "rho"]].isel(time=-1).load()
    for name in ("zeta", "u", "v", "rho"):
        dim = "xi_u" if name == "u" else "xi_rho"
        a, b = (runs[k][name].isel({dim: slice(0 if name == "u" else 1, -1)}).values for k in "ab")
        assert a.shape[-1] == 32
        np.testing.assert_allclose(
            np.roll(a, shift, axis=-1), b, rtol=0, atol=1e-8 * np.abs(a).max(), err_msg=name
        )


def test_periodic_misspelled(box_conf, box_cdr_file, input_dir, tmp_path):
    """A key that BOUNDARY_SETTINGS does not have stops the run."""
    nml = box_namelist(input_dir, box_cdr_file)
    nml["BOUNDARY_SETTINGS"]["ew_period"] = True
    assert_run_rejected(box_conf, nml, tmp_path, ["could not read the BOUNDARY_SETTINGS section"])


# --------------------------------------------------------------------------
# Monthly restarts and CDR_LITE monthly averages
# --------------------------------------------------------------------------
# An analytical run starts at 2000-01-01, far from a month start, so these tests
# retime a seed restart: its two records are moved to Tm-(K+1)*DT and Tm-K*DT, with
# Tm the start of February 2000. Outputs are written at the end of a step, where
# the model time is that of the step's end.
K = 5                              # steps from the retimed start to the month start
TM = 31 * 86400.0                  # 2000-02-01 00:00:00 [s since the reference date]
RST_STAMP = "20000201000000"       # the monthly restart is named by Tm
HIS_STAMP_END = "20000201000500"   # Tm + K * DT
REF_2040 = datetime.datetime(2040, 1, 1)   # past 2**31 s since 1970 (2038-01-19)
CARBONATE_SENSITIVITY = {"ddic_dco2": 0.05, "ddic_dalk": 0.85}   # beta (> 0) and eta


def _write_sensitivity_pieces(directory, name="box_sens.nc"):
    """Constant carbonate sensitivities on the box's rho grid (34 x 34), records at
    -1 and 1000 days, cut into the 2x2 per-rank pieces ``<stem>.<rank>.nc`` with
    partit (float64 only: it garbles int64 and string variables)."""
    path = directory / name
    shape = (2, 34, 34)
    times = ("time",)
    ds = xr.Dataset(
        {
            **{v: (("time", "eta_rho", "xi_rho"), np.full(shape, c))
               for v, c in CARBONATE_SENSITIVITY.items()},
            **{f"{v}_time": (times, [-1.0, 1000.0], {"units": "days"})
               for v in CARBONATE_SENSITIVITY},
        }
    )
    ds.to_netcdf(path, format="NETCDF3_64BIT_DATA", engine="netcdf4")
    subprocess.run(f"partit 2 2 {path.name}", cwd=directory, shell=True, check=True)
    return path


def _monthly_namelist(input_dir, cdr_file, sens_file, ntimes) -> dict:
    """The box with one OAE tracer, its gas exchange forced by ``sens_file``,
    monthly restarts, and monthly CDR_LITE averages. History output every K steps
    (one record per file). With monthly restarts the restart period is not used; it
    is 0 so that the precheck, which wants the output periods to divide it, passes."""
    nml = box_namelist(input_dir, cdr_file)
    nml["FORCING_FILES"] = {"frcfiles": [str(cdr_file), str(sens_file)]}
    nml["TIME_STEPPING"]["ntimes"] = ntimes
    nml["PARAM_SETTINGS"]["nt_cdr_oae"] = 1
    nml["CDR_LITE_SETTINGS"]["cdr_online_carbonate_sensitivity"] = False
    nml["CDR_LITE_OUTPUT_SETTINGS"].update({
        "do_cdr_lite_output": True, "wrt_cdr_lite_avg": True,
        "cdr_lite_monthly_averages": True,
    })
    nml["BASIC_OUTPUT_SETTINGS"].update({
        "wrt_file_rst": True, "monthly_restarts": True, "output_period_rst": 0,
        "output_period_his": K * DT, "nrpf_his": 1,
    })
    return nml


def _retime(src_stem, dst_stem, last_time):
    """Copy the per-rank restart pieces ``<src_stem>.<rank>.nc`` to ``<dst_stem>.<rank>.nc``
    with ocean_time = [last_time - DT, last_time]."""
    for rank in range(4):
        dst = shutil.copyfile(f"{src_stem}.{rank}.nc", f"{dst_stem}.{rank}.nc")
        with netCDF4.Dataset(dst, "a") as ds:
            assert ds["ocean_time"].units.startswith("second")
            assert ds["ocean_time"].shape[0] == 2
            ds["ocean_time"][:] = [last_time - DT, last_time]


def _ocean_times(run_dir, stem) -> list:
    with netCDF4.Dataset(run_dir / f"{stem}.0.nc") as ds:
        return list(ds["ocean_time"][:])


def _cdr_lite_avg_records(run_dir) -> list:
    """(ocean_time, avg_begin_time) of every record of the CDR_LITE output of rank 0."""
    records = []
    for piece in sorted(run_dir.glob("roms_cdrtrc.*.0.nc")):
        with netCDF4.Dataset(piece) as ds:
            records += list(zip(ds["ocean_time"][:], ds["avg_begin_time"][:]))
    return records


@pytest.fixture(scope="module")
def monthly_runs(box_conf, input_dir, tmp_path_factory):
    """Runs from retimed restarts, all with monthly restarts and monthly CDR_LITE
    averages: ``straight`` (2K steps from Tm-K*DT), ``continued`` (K steps from the
    monthly restart of ``straight``, so from Tm), ``late`` (K steps from Tm-DT) and
    ``y2040`` (``straight`` with the reference date REF_2040)."""
    base = tmp_path_factory.mktemp("monthly_restarts")
    sens = _write_sensitivity_pieces(base)
    cdr_file = _write_box_cdr_file(base, n_tracers=4)   # T, S and the OAE ALK and DIC
    runs = {}

    seed = base / "seed"
    seed.mkdir()
    nml = _monthly_namelist(input_dir, cdr_file, sens, 3)
    nml["CDR_LITE_OUTPUT_SETTINGS"]["do_cdr_lite_output"] = False
    nml["BASIC_OUTPUT_SETTINGS"].update({
        "monthly_restarts": False, "output_period_rst": 3 * DT, "output_period_his": 3 * DT,
    })
    nml["SPONGE_TUNE_SETTINGS"].update({"output_period_sponge": 3 * DT, "nrpf_sponge": 1})
    box_conf.run(nml, cwd=seed)
    (rst,) = {p.name.rsplit(".", 2)[0] for p in seed.glob("roms_rst.*.0.nc")}
    assert len(_ocean_times(seed, rst)) == 2

    def start_from(label, last_time, ntimes, inifile=None, reference_date=None):
        run_dir = base / label
        run_dir.mkdir()
        if inifile is None:
            inifile = base / f"{label}_start.nc"
            _retime(seed / rst, base / f"{label}_start", last_time)
        nml = _monthly_namelist(input_dir, cdr_file, sens, ntimes)
        nml["INITIAL_CONDITIONS"]["inifile"] = str(inifile)
        if reference_date is not None:
            nml["TIME_STEPPING"]["reference_date"] = [reference_date.year, reference_date.month,
                                                      reference_date.day]
        box_conf.run(nml, cwd=run_dir)
        runs[label] = run_dir

    start_from("straight", TM - K * DT, 2 * K)
    # whichever restart the straight run wrote; test_monthly_restart_records checks which
    stems = sorted({p.name.rsplit(".", 2)[0] for p in runs["straight"].glob("roms_rst.*.0.nc")})
    start_from("continued", None, K, inifile=runs["straight"] / f"{stems[0]}.nc")
    start_from("late", TM - DT, K)
    start_from("y2040", TM - K * DT, 2 * K, reference_date=REF_2040)
    return runs


def test_monthly_restart_records(monthly_runs):
    """A run that crosses a month start writes one restart set, named by the month
    start Tm, with the last step of the month and the first of the next: ocean_time
    = [Tm - dt, Tm]."""
    run_dir = monthly_runs["straight"]
    stems = sorted({p.name.rsplit(".", 2)[0] for p in run_dir.glob("roms_rst.*.nc")})
    assert stems == [f"roms_rst.{RST_STAMP}"]
    assert _ocean_times(run_dir, stems[0]) == [TM - DT, TM]


def test_monthly_restart_continues_the_run(monthly_runs):
    """A run continued from the monthly restart starts at Tm and its state K steps
    later is that of the run that continued past Tm (history at Tm + K*dt)."""
    straight, continued = monthly_runs["straight"], monthly_runs["continued"]
    stamp = f"roms_his.{HIS_STAMP_END}"
    a = get_summary_value(straight, stamp, vars_to_exclude=["time_step"]).variables
    b = get_summary_value(continued, stamp, vars_to_exclude=["time_step"]).variables
    assert a == b
    assert _ocean_times(straight, f"roms_his.{HIS_STAMP_END}") == [TM + K * DT]
    assert not list(continued.glob("roms_rst.*"))


def test_no_monthly_output_from_the_step_before_a_month_start(monthly_runs):
    """A run that starts at Tm - dt (where a monthly restart of an earlier release
    starts) has no step that ends at Tm - dt and writes no restart for Tm, and its
    first step, which ends at Tm, opens the next CDR_LITE window instead of closing
    a one-step window."""
    assert not list(monthly_runs["late"].glob("roms_rst.*"))
    assert not _cdr_lite_avg_records(monthly_runs["late"])


def test_cdr_lite_monthly_average_window(monthly_runs):
    """The CDR_LITE monthly average closes at the step that ends at Tm: its record
    has ocean_time = Tm and avg_begin_time = the start of the run's window, and a
    run continued from the monthly restart (starting at Tm) writes no record."""
    assert _cdr_lite_avg_records(monthly_runs["straight"]) == [(TM, TM - K * DT)]
    assert not _cdr_lite_avg_records(monthly_runs["continued"])


def test_cdr_lite_average_is_the_mean_of_its_steps(box_conf, input_dir, tmp_path):
    """A CDR_LITE average is the mean of the step values in its window to double
    precision. Two runs differ only in output: one writes every step, the other
    averages over all N steps. (Float32 averaging weights were off by about 1e-8.)"""
    sens = _write_sensitivity_pieces(tmp_path)
    cdr_file = _write_box_cdr_file(tmp_path, n_tracers=4)   # T, S and the OAE ALK and DIC
    with netCDF4.Dataset(cdr_file, "a") as ds:
        ds["cdr_tracer"][:, 2, :] = 2000.0                   # both releases carry ALK
    n = 12
    variables = ("CDR_OAE_ALK1", "CDR_OAE_ALK1_source")   # changing and constant in time
    records = {}
    for label, averaged, period in (("steps", False, DT), ("average", True, n * DT)):
        run_dir = tmp_path / label
        run_dir.mkdir()
        nml = _monthly_namelist(input_dir, cdr_file, sens, n)
        nml["BASIC_OUTPUT_SETTINGS"].update({
            "wrt_file_rst": False, "monthly_restarts": False, "output_period_his": n * DT,
        })
        nml["CDR_LITE_OUTPUT_SETTINGS"].update({
            "wrt_cdr_lite_avg": averaged, "cdr_lite_monthly_averages": False,
            "output_period_cdr_lite": period, "nrpf_cdr_lite": n, "wrt_tracers": True,
            "wrt_sources": True,
        })
        box_conf.run(nml, cwd=run_dir)
        records[label] = []
        for rank in range(4):
            (piece,) = run_dir.glob(f"roms_cdrtrc.*.{rank}.nc")
            with netCDF4.Dataset(piece) as ds:
                records[label].append({v: np.asarray(ds[v][:], dtype=np.float64) for v in variables})
    for rank in range(4):
        for v in variables:
            steps, average = records["steps"][rank][v], records["average"][rank][v]
            assert steps.shape[0] == n and average.shape[0] == 1, (v, steps.shape, average.shape)
            scale = np.abs(steps).max()
            assert scale > 0, f"{v} on rank {rank} is zero"
            np.testing.assert_allclose(average[0], steps.mean(axis=0), rtol=0, atol=1e-13 * scale,
                                       err_msg=f"{v} on rank {rank}")


def test_dates_after_2038(monthly_runs):
    """With a reference date in 2040, whose seconds since 1970 overflow 32 bits, the
    monthly restart is still written at the month start and named by it, the
    CDR_LITE monthly average closes there, and the history files carry the 2040
    dates."""
    def stamp(seconds):
        return (REF_2040 + datetime.timedelta(seconds=seconds)).strftime("%Y%m%d%H%M%S")

    run_dir = monthly_runs["y2040"]
    stems = sorted({p.name.rsplit(".", 2)[0] for p in run_dir.glob("roms_rst.*.0.nc")})
    assert stems == [f"roms_rst.{stamp(TM)}"]          # roms_rst.20400201000000
    assert _ocean_times(run_dir, stems[0]) == [TM - DT, TM]
    his = sorted({p.name.rsplit(".", 2)[0] for p in run_dir.glob("roms_his.*.0.nc")})
    assert his[-1] == f"roms_his.{stamp(TM + K * DT)}"
    assert _cdr_lite_avg_records(run_dir) == [(TM, TM - K * DT)]
