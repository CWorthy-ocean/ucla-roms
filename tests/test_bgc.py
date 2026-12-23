"""Realistic BGC tests (BEC and MARBL).

The MARBL tests share one binary, built once per module, and each runs in its
own tmp_path. ``test_bgc_real_marbl`` is checked against the reference hashes;
``TestConstantFe`` reruns the same case with ``use_constant_Fe`` on and checks
what that option promises directly, so it needs no reference hashes.
``TestFileNames`` checks the limits on the file names and forcing-file list
the namelist gives ROMS, against the same case. ``TestRestoringFluxOutput``
checks the restoring-flux output (``wrt_rstflx``) on four runs of it, each
stepping every output once: surface-flux snapshots, surface-flux averages,
the restoring fluxes alone, and a control without surface-flux output. The
restoring fluxes must equal the fluxes the model applied, follow their formula,
and leave the model unchanged.
"""
import re
from pathlib import Path

import numpy as np
import pytest
import xarray as xr

from ._assertions import assert_output_matches_reference
from ._helpers import (
    ADDITIONAL_FILES,
    BGC_REALISTIC_CPP_KEYS,
    MARBL_CPP_KEYS,
    OCEAN_PHYSICS_CPP_KEYS,
    REALISTIC_CPP_KEYS,
    UNIVERSAL_CPP_KEYS,
    ROMSConfiguration,
    assert_run_rejected,
    create_test_namelist_dict,
    get_summary_value,
    join_output,
)


def _marbl_nml(input_dir) -> dict:
    """Namelist of the realistic MARBL case; a fresh dict on every call."""
    nml = create_test_namelist_dict(input_dir)
    nml["BASIC_OUTPUT_SETTINGS"]["output_period_his"] = 100
    nml["BGC_SETTINGS"]["output_period_bgc_his"] = 100
    nml["MARBL_BIOGEOCHEMISTRY_SETTINGS"]["marbl_config_file"] = str(
        ADDITIONAL_FILES / "marbl_in"
    )
    nml["MARBL_BIOGEOCHEMISTRY_SETTINGS"]["marbl_diagnostics_to_write"] = [
        "DCO2STAR_ALT_CO2", "graze_diat_zint", "FESEDFLUX",
    ]
    nml["MARBL_BIOGEOCHEMISTRY_SETTINGS"]["marbl_timestep"] = 20
    nml["TIME_STEPPING"].update({"dt": 20, "ntimes": 10})
    nml["TIDAL_FRC_SETTINGS"].update({"pot_tides": True, "ntides": 2})
    nml["PARAM_SETTINGS"]["nt_bgc"] = 32
    nml["SSS_CORRECTION"] = {"dSSSdt": 7.777}
    nml["DIC_ALK_CORRECTION"] = {"dCdt": 7.777}
    nml["FORCING_FILES"] = {
        "frcfiles": [
            str(input_dir / "example_input_boundary_forcing.nc"),
            str(input_dir / "example_input_surface_forcing.nc"),
            str(input_dir / "example_input_bgc_surface_forcing.nc"),
            str(input_dir / "example_input_restoring_sss.nc"),
            str(input_dir / "example_input_restoring_dic_alk.nc"),
            str(input_dir / "example_input_co2_surface_forcing.nc"),
            str(input_dir / "example_input_river_forcing.nc"),
            str(input_dir / "example_input_bgc_boundary_forcing.nc"),
            str(input_dir / "example_input_tides.nc"),
        ]
    }
    return nml


@pytest.fixture(scope="module")
def marbl_conf(tmp_path_factory) -> ROMSConfiguration:
    """Compile the realistic MARBL binary once for the whole module."""
    cpp_keys = (
        UNIVERSAL_CPP_KEYS + OCEAN_PHYSICS_CPP_KEYS
        + REALISTIC_CPP_KEYS + BGC_REALISTIC_CPP_KEYS
        + MARBL_CPP_KEYS + ["TIDES"] + ["SFLX_CORR", "CFLX_CORR"]
    )
    build_dir = tmp_path_factory.mktemp("marbl_build")
    conf = ROMSConfiguration(cpp_keys=cpp_keys, location=build_dir)
    conf.compile()
    return conf


def test_bgc_real_marbl(tmp_path, marbl_conf, input_dir, reference_results):
    marbl_conf.run(_marbl_nml(input_dir), cwd=tmp_path)

    pv = get_summary_value(tmp_path, prefix="roms_his.20100101000000")
    bv = get_summary_value(tmp_path, prefix="roms_bgc.20100101000000")
    assert_output_matches_reference(
        reference_results, "bgc_real_marbl", {"physics": pv, "bgc": bv}
    )


class TestConstantFe:
    """``use_constant_Fe`` on the realistic MARBL case."""

    def test_fe_held_at_value(self, tmp_path, marbl_conf, input_dir):
        """Fe is exactly ``constant_Fe_value`` at every wet point, level and record.

        Land stays 0. Fails if anything changes Fe after a step's last reset
        (roms_step's, after t3dmix), e.g. MARBL's tendency if that reset is lost.
        """
        fe_value = 5.0e-4  # not the default, and nowhere the initial value
        nml = _marbl_nml(input_dir)
        nml["MARBL_BIOGEOCHEMISTRY_SETTINGS"].update(
            {"use_constant_Fe": True, "constant_Fe_value": fe_value}
        )
        stdout = marbl_conf.run(nml, cwd=tmp_path, capture_output=True)
        assert "MARBL Fe held constant at" in stdout

        bgc_file = join_output(tmp_path, "roms_bgc.20100101000000")
        with xr.open_dataset(bgc_file, decode_times=False) as ds:
            fe = ds["Fe"].values  # (time, s_rho, eta_rho, xi_rho)
        with xr.open_dataset(input_dir / "example_input_grid.nc") as grid:
            mask = grid["mask_rho"].values
        assert fe.shape[0] > 1  # the initial record plus records after stepping
        np.testing.assert_array_equal(fe, np.broadcast_to(fe_value * mask, fe.shape))

    def test_negative_value_rejected(self, tmp_path, marbl_conf, input_dir):
        """A negative ``constant_Fe_value`` stops ROMS at startup, without the banner."""
        nml = _marbl_nml(input_dir)
        nml["MARBL_BIOGEOCHEMISTRY_SETTINGS"].update(
            {"use_constant_Fe": True, "constant_Fe_value": -1.0}
        )
        assert_run_rejected(
            marbl_conf, nml, tmp_path, ["constant_Fe_value must be non-negative"],
            label="constant_Fe_value", absent=["MARBL Fe held constant"],
        )


def _bgc_state(conf, nml, run_dir) -> dict:
    """The BGC history of a run in ``run_dir``, as variable hashes."""
    run_dir.mkdir()
    conf.run(nml, cwd=run_dir)
    return get_summary_value(run_dir, "roms_bgc.20100101000000").variables


FESED_LEVEL = 6  # the level (0 is the bottom) of _fesed_field's second, mid-water source


def _fesed_field(grid: xr.Dataset, nz: int = 10) -> np.ndarray:
    """An iron source (s_rho, eta_rho, xi_rho), mmol/m2/s, for the points of ``grid`` (all
    of the domain or one rank's piece): different at every point, and only in the bottom
    level and, a different amount, in ``FESED_LEVEL``."""
    pattern = 1.0 + grid["h"].values / 1000.0
    field = np.zeros((nz, *pattern.shape))
    field[0] = 2.0e-8 * pattern
    field[FESED_LEVEL] = 3.0e-9 * pattern**2
    return field


def _add_fesedflux(nml, input_dir, out: Path, nz: int = 10, units: str = "mmol/m^2/s", factor: float = 1.0) -> None:
    """Write the iron source as per-rank forcing files in ``out`` and add it to ``nml``."""
    for r in range(4):
        with xr.open_dataset(input_dir / f"example_input_grid.{r}.nc", decode_cf=False) as grid:
            ds = xr.Dataset(
                {"fesedflux": (("s_rho", "eta_rho", "xi_rho"), factor * _fesed_field(grid, nz), {"units": units})},
                attrs=grid.attrs,
            )
            ds.to_netcdf(out / f"fesedflux.{r}.nc")
    nml["FORCING_FILES"]["frcfiles"].append(str(out / "fesedflux.nc"))


class TestFeSedFlux:
    """``use_fesedflux`` on the realistic MARBL case."""

    def test_source_reaches_marbl(self, tmp_path, marbl_conf, input_dir):
        """MARBL gets the file's field times ``fesedflux_scale`` (its ``FESEDFLUX``
        diagnostic), each level in its place, and the log has the domain's total."""
        scale = 2.5
        nml = _marbl_nml(input_dir)
        nml["BGC_SETTINGS"].update({"wrt_bgc_dia_his": True, "output_period_bgc_his_dia": 100})
        nml["MARBL_BIOGEOCHEMISTRY_SETTINGS"].update({"use_fesedflux": True, "fesedflux_scale": scale})
        _add_fesedflux(nml, input_dir, tmp_path)
        stdout = marbl_conf.run(nml, cwd=tmp_path, capture_output=True)

        with xr.open_dataset(input_dir / "example_input_grid.nc") as grid:
            expected = scale * _fesed_field(grid) * grid["mask_rho"].values
            area = (1.0 / (grid["pm"] * grid["pn"])).values
        with xr.open_dataset(join_output(tmp_path, "roms_bgc_dia.20100101000000"), decode_times=False) as ds:
            got = ds["FESEDFLUX"].fillna(0.0).values  # (time, s_rho, eta_rho, xi_rho)
        assert got.shape[0] > 1  # the initial record plus records after stepping
        inner = (..., slice(1, -1), slice(1, -1))  # MARBL runs inside the boundary row
        np.testing.assert_allclose(got[inner], np.broadcast_to(expected, got.shape)[inner], rtol=1e-6)

        total = re.findall(r"\(fesedflux\), domain total:\s+([-+0-9.E]+) Gmol Fe/yr", stdout)
        assert len(total) == 1
        mol_per_s = (expected * area)[inner].sum() * 1e-3
        assert float(total[0]) == pytest.approx(mol_per_s * 365.25 * 86400 * 1e-9, rel=1e-6)

    def test_iron_gained_is_the_source(self, tmp_path, marbl_conf, input_dir):
        """In one step the source adds ``flux*dt/thickness`` of Fe to each cell that has
        one and nothing to the others, so a column gains the source's column total."""
        scale = 1.0e3  # so that the gain is far above the output's rounding
        nml = _marbl_nml(input_dir)
        nml["TIME_STEPPING"]["ntimes"] = 1
        nml["BASIC_OUTPUT_SETTINGS"]["output_period_his"] = 20
        nml["BGC_SETTINGS"]["output_period_bgc_his"] = 20
        nml["MARBL_BIOGEOCHEMISTRY_SETTINGS"].update({"use_fesedflux": True, "fesedflux_scale": scale})
        _add_fesedflux(nml, input_dir, tmp_path)
        fe = {}
        for on in (False, True):
            run_dir = tmp_path / str(on)
            run_dir.mkdir()
            nml["MARBL_BIOGEOCHEMISTRY_SETTINGS"]["use_fesedflux"] = on
            marbl_conf.run(nml, cwd=run_dir)
            with xr.open_dataset(join_output(run_dir, "roms_bgc.20100101000000"), decode_times=False) as ds:
                fe[on] = ds["Fe"].fillna(0.0).values.astype(float)
        with xr.open_dataset(join_output(tmp_path / "True", "roms_his.20100101000000"), decode_times=False) as ds:
            zeta = ds["zeta"].fillna(0.0).values[-1].astype(float)
            cs_w, hc = np.asarray(ds.attrs["Cs_w"], float), float(np.atleast_1d(ds.attrs["hc"])[0])
        with xr.open_dataset(input_dir / "example_input_grid.nc") as grid:
            h, mask, field = grid["h"].values, grid["mask_rho"].values, scale * _fesed_field(grid)
        nz = field.shape[0]
        sigma = ((np.arange(nz + 1) - nz) / nz)[:, None, None]
        z0 = (hc * sigma + h * cs_w[:, None, None]) / (hc + h)
        thickness = np.diff(zeta + (zeta + h) * z0, axis=0)

        assert fe[True].shape[0] == 2
        np.testing.assert_array_equal(fe[True][0], fe[False][0])
        gain = (fe[True][1] - fe[False][1]) * thickness
        inner = (..., slice(3, -3), slice(3, -3))  # clear of the boundary conditions
        want = field * mask * 20.0
        assert (want[inner] > 0).any()
        np.testing.assert_allclose(gain[inner], want[inner], rtol=2e-3, atol=2e-3 * want.max())
        np.testing.assert_allclose(gain.sum(0)[inner], want.sum(0)[inner], rtol=2e-3)

    def test_zero_scale_is_off(self, tmp_path, marbl_conf, input_dir):
        """With ``fesedflux_scale = 0`` the run is that of ``use_fesedflux`` off, whether or
        not the file is listed; with the default scale it is not."""
        nml = _marbl_nml(input_dir)
        off = _bgc_state(marbl_conf, nml, tmp_path / "off")
        _add_fesedflux(nml, input_dir, tmp_path, factor=100.0)
        assert _bgc_state(marbl_conf, nml, tmp_path / "listed") == off
        nml["MARBL_BIOGEOCHEMISTRY_SETTINGS"].update({"use_fesedflux": True, "fesedflux_scale": 0.0})
        assert _bgc_state(marbl_conf, nml, tmp_path / "zero") == off
        nml["MARBL_BIOGEOCHEMISTRY_SETTINGS"]["fesedflux_scale"] = 1.0
        assert _bgc_state(marbl_conf, nml, tmp_path / "on")["Fe"] != off["Fe"]

    def test_on_by_default(self, tmp_path, marbl_conf, input_dir):
        """TEST-ONLY BRANCH: a namelist without the new keys uses the source, and stops without the field."""
        nml = _marbl_nml(input_dir)
        for key in ("use_fesedflux", "fesedflux_scale"):
            nml["MARBL_BIOGEOCHEMISTRY_SETTINGS"].pop(key, None)
        assert_run_rejected(marbl_conf, nml, tmp_path, ["Could not find var: fesedflux in forcing files."], label="default on")
        _add_fesedflux(nml, input_dir, tmp_path, factor=100.0)
        default = _bgc_state(marbl_conf, nml, tmp_path / "default")
        nml["MARBL_BIOGEOCHEMISTRY_SETTINGS"].update({"use_fesedflux": True, "fesedflux_scale": 1.0})
        assert _bgc_state(marbl_conf, nml, tmp_path / "on") == default
        nml["MARBL_BIOGEOCHEMISTRY_SETTINGS"]["use_fesedflux"] = False
        assert _bgc_state(marbl_conf, nml, tmp_path / "off")["Fe"] != default["Fe"]

    @pytest.mark.parametrize(("file_args", "settings", "message"), [
        (None, {}, "Could not find var: fesedflux in forcing files."),
        ({"nz": 9}, {}, "fesedflux has s_rho = 9 levels, but the model has nz = 10"),
        ({"units": "umol/m^2/d"}, {}, "Units must be: mmol/m^2/s"),
        ({"factor": -1.0}, {}, "fesedflux must be from 0 to 1 mmol/m^2/s"),
        ({}, {"fesedflux_scale": -1.0}, "fesedflux_scale must be non-negative"),
    ], ids=["no_file", "levels", "units", "negative", "scale"])
    def test_bad_input_rejected(self, tmp_path, marbl_conf, input_dir, file_args, settings, message):
        """A missing or wrong field, or a negative scale, stops ROMS with a clear message."""
        nml = _marbl_nml(input_dir)
        nml["MARBL_BIOGEOCHEMISTRY_SETTINGS"].update({"use_fesedflux": True, **settings})
        if file_args is not None:
            _add_fesedflux(nml, input_dir, tmp_path, **file_args)
        assert_run_rejected(marbl_conf, nml, tmp_path, [message], label="fesedflux")


def _pieces_without(input_dir, out, name: str, drop: set[str]) -> Path:
    """Copy the four per-rank pieces of input ``name`` into ``out`` without
    the variables in ``drop``; returns the name to put in the namelist."""
    for r in range(4):
        with xr.open_dataset(input_dir / f"{name}.{r}.nc", decode_cf=False) as ds:
            ds = ds.load()
        ds.drop_vars([v for v in ds.data_vars if v in drop]).to_netcdf(out / f"{name}.{r}.nc")
    return out / f"{name}.nc"


def test_new_forcing_record(tmp_path, marbl_conf, input_dir):
    """A run that reads a new boundary record after BGC output runs to its end.

    The per-rank boundary pieces get a copy of their first record 0.002 days
    (about 9 steps) later, so ROMS reads the third record during the run. The
    BGC writers used to close their netCDF id again in steps without output.
    netCDF gives that id to the next file opened, and forcing files stay open
    across records, so the close could hit a forcing file, and its next record
    read stopped ROMS with "Not a valid ID".
    """
    name = "example_input_boundary_forcing"
    for r in range(4):
        with xr.open_dataset(input_dir / f"{name}.{r}.nc", decode_cf=False) as ds:
            ds = ds.load()
        t = ds["bry_time"].values
        ds = ds.isel(bry_time=[0, 0, 1])
        ds = ds.assign(bry_time=("bry_time", [t[0], t[0] + 0.002, t[1]], ds["bry_time"].attrs))
        ds.to_netcdf(tmp_path / f"{name}.{r}.nc")
    nml = _marbl_nml(input_dir)
    nml["TIME_STEPPING"]["ntimes"] = 20
    files = nml["FORCING_FILES"]["frcfiles"]
    files[files.index(str(input_dir / f"{name}.nc"))] = str(tmp_path / f"{name}.nc")
    stdout = marbl_conf.run(nml, cwd=tmp_path, capture_output=True)
    # the run read the third record (and did not stop at it)
    assert re.search(r"set_frc :: zeta_west\s+input time \(days\) =\s+3684\.00\s+rec =\s+3", stdout)


class TestRequiredBGCInputs:
    """A BGC tracer missing from the boundary or initial files stops ROMS with
    a message saying how to make the file. (Passive and CDR tracers may be
    missing and start at zero: test_extract.py and test_cdr.py run without
    them.)"""

    def test_missing_boundary_tracer_rejected(self, tmp_path, marbl_conf, input_dir):
        """Without DIC_<side> in the boundary files ROMS stops at the first
        boundary read; it used to run on with DIC = 0 at every open boundary."""
        name = "example_input_bgc_boundary_forcing"
        bry = _pieces_without(
            input_dir, tmp_path, name, {f"DIC_{s}" for s in ("south", "north", "east", "west")}
        )
        nml = _marbl_nml(input_dir)
        files = nml["FORCING_FILES"]["frcfiles"]
        files[files.index(str(input_dir / f"{name}.nc"))] = str(bry)
        assert_run_rejected(
            marbl_conf, nml, tmp_path,
            ["Could not find var: DIC_", "A BGC run needs every BGC tracer at each open boundary"],
            label="missing DIC boundary",
        )

    def test_missing_initial_tracer_rejected(self, tmp_path, marbl_conf, input_dir):
        """Without DIC in the initial file ROMS stops at startup; it used to
        start DIC at 0 everywhere."""
        nml = _marbl_nml(input_dir)
        nml["INITIAL_CONDITIONS"]["inifile"] = str(
            _pieces_without(input_dir, tmp_path, "example_input_bgc_initial_conditions", {"DIC"})
        )
        assert_run_rejected(
            marbl_conf, nml, tmp_path,
            ["Cannot find variable 'DIC'", "A BGC run needs every BGC tracer in the initial file"],
            label="missing DIC initial",
        )


class TestFileNames:
    """File names and the forcing-file list in the namelist."""

    def test_long_forcing_list(self, tmp_path, marbl_conf, input_dir):
        """More than the 360 forcing files ROMS used to hold are read, and
        repeating listed files changes nothing: the first file holding a
        record is used."""
        nml = _marbl_nml(input_dir)
        plain = tmp_path / "plain"
        plain.mkdir()
        marbl_conf.run(nml, cwd=plain)

        files = nml["FORCING_FILES"]["frcfiles"]
        nml["FORCING_FILES"]["frcfiles"] = files + [files[0]] * (400 - len(files))
        long_list = tmp_path / "long_list"
        long_list.mkdir()
        marbl_conf.run(nml, cwd=long_list)

        for prefix in ("roms_his.20100101000000", "roms_bgc.20100101000000"):
            assert (get_summary_value(long_list, prefix).variables
                    == get_summary_value(plain, prefix).variables), prefix

    def test_cut_off_path_rejected(self, tmp_path, marbl_conf, input_dir):
        """A path too long for its variable is cut off by the namelist read;
        ROMS stops instead of looking for the shortened path."""
        nml = _marbl_nml(input_dir)
        nml["INITIAL_CONDITIONS"]["inifile"] = str(tmp_path / ("x" * 300 + ".nc"))
        assert_run_rejected(marbl_conf, nml, tmp_path, [
            "INITIAL_CONDITIONS inifile is 256 characters or longer",
        ], label="inifile")

    def test_long_output_root_name_rejected(self, tmp_path, marbl_conf, input_dir):
        """An output_root_name that leaves no room for the suffix, date, rank
        and .nc of an output file name stops ROMS at startup."""
        nml = _marbl_nml(input_dir)
        nml["SIMULATION_NAME_SETTINGS"]["output_root_name"] = "r" * 230
        assert_run_rejected(marbl_conf, nml, tmp_path, [
            "SIMULATION_NAME_SETTINGS output_root_name is longer than 220 characters",
        ], label="output_root_name")

    def test_missing_marbl_config_file_rejected(self, tmp_path, marbl_conf, input_dir):
        """A MARBL settings file that does not exist stops ROMS, rather than
        running MARBL with its defaults (the open used to create it empty)."""
        missing = tmp_path / "no_such_marbl_in"
        nml = _marbl_nml(input_dir)
        nml["MARBL_BIOGEOCHEMISTRY_SETTINGS"]["marbl_config_file"] = str(missing)
        assert_run_rejected(marbl_conf, nml, tmp_path, [
            "could not open MARBL settings file",
        ], label="marbl_config_file")
        assert not missing.exists()

    def test_empty_marbl_config_file_uses_defaults(self, tmp_path, marbl_conf, input_dir):
        """``marbl_config_file = ""`` runs MARBL with its default settings."""
        nml = _marbl_nml(input_dir)
        nml["MARBL_BIOGEOCHEMISTRY_SETTINGS"]["marbl_config_file"] = ""
        stdout = marbl_conf.run(nml, cwd=tmp_path, capture_output=True)
        assert 'marbl_config_file = "": using default MARBL settings' in stdout


def _rstflx_nml(input_dir, **sflx) -> dict:
    """``_marbl_nml`` with the history, BGC history and averaged forcing output
    (``vflux_*``: the tracer fluxes applied in a step) once per step. ``sflx``
    turns the surface-flux output on: heat/salt flux, restoring and water flux
    snapshots once per step unless ``sflx`` overrides those settings."""
    nml = _marbl_nml(input_dir)
    steps, dt = nml["TIME_STEPPING"]["ntimes"], nml["TIME_STEPPING"]["dt"]
    nml["BASIC_OUTPUT_SETTINGS"].update(output_period_his=dt, nrpf_his=steps + 1)
    nml["BGC_SETTINGS"].update(output_period_bgc_his=dt, nrpf_bgc_his=steps + 1)
    nml["FRC_OUTPUT_SETTINGS"].update(
        wrt_frc=True, wrt_frc_avg=True, output_period_frc=dt, nrpf_frc=steps
    )
    if sflx:
        nml["SURF_FLX_OUTPUT_SETTINGS"].update(
            {"wrt_stflx": True, "wrt_rstflx": True, "wrt_swflx": True,
             "output_period_sflx": dt, "nrpf_sflx": steps, **sflx}
        )
    return nml


def _joined_dataset(run_dir, root) -> xr.Dataset:
    """The joined ``<root>.<date of its first record>.nc`` of a run, in memory."""
    (stem,) = {p.name.rsplit(".", 2)[0] for p in run_dir.glob(f"{root}.*.0.nc")}
    with xr.open_dataset(join_output(run_dir, stem), decode_times=False) as ds:
        return ds.load()


@pytest.fixture(scope="module")
def rstflx_runs(tmp_path_factory, marbl_conf, input_dir) -> dict:
    """The joined output of the four runs, as ``{run: {file root: dataset}}``."""
    dt = _marbl_nml(input_dir)["TIME_STEPPING"]["dt"]
    settings = {
        "snapshot": dict(sflx_avg=False),
        "average": dict(sflx_avg=True, output_period_sflx=5 * dt),
        "rstflx_only": dict(sflx_avg=False, wrt_stflx=False, wrt_swflx=False),
        "control": {},
    }
    runs = {}
    for name, sflx in settings.items():
        run_dir = tmp_path_factory.mktemp(f"rstflx_{name}")
        marbl_conf.run(_rstflx_nml(input_dir, **sflx), cwd=run_dir)
        roots = ["roms_his", "roms_bgc", "roms_frc"]
        if sflx:
            roots.append("roms_flx_avg" if sflx["sflx_avg"] else "roms_flx_his")
        runs[name] = {root: _joined_dataset(run_dir, root) for root in roots}
    return runs


class TestRestoringFluxOutput:
    """``wrt_rstflx`` on the realistic MARBL case (SFLX_CORR and CFLX_CORR).

    Output record ``k`` of the surface-flux and forcing files is step ``k + 1``
    (time ``k + 1`` steps), BGC record ``k`` is the state after ``k`` steps.
    """

    def test_ssflx_rst_equals_ssflx(self, rstflx_runs):
        """The salinity restoring flux is the salinity flux (``stflx``) itself."""
        flx = rstflx_runs["snapshot"]["roms_flx_his"]
        assert flx.sizes["time"] == 10
        assert np.abs(flx["ssflx_rst"].values).max() > 0
        np.testing.assert_array_equal(flx["ssflx_rst"].values, flx["ssflx"].values)

    def test_carbon_fluxes_are_the_applied_fluxes(self, rstflx_runs):
        """``dicflx_rst`` and ``alkflx_rst`` equal the ``vflux`` of DIC, ALK and
        their _ALT_CO2 twins, the fluxes the model applied, at every step, the
        first included. The surface-flux files hold single precision; the forcing
        file double.
        """
        run = rstflx_runs["snapshot"]
        flx, frc = run["roms_flx_his"], run["roms_frc"]
        for rst, vflux in [("dicflx_rst", "vflux_DIC"), ("dicflx_rst", "vflux_DIC_ALT_CO2"),
                           ("alkflx_rst", "vflux_ALK"), ("alkflx_rst", "vflux_ALK_ALT_CO2")]:
            assert np.abs(flx[rst].values[0]).max() > 0  # restoring applies at step 1
            assert np.abs(flx[rst].values[1:]).max() > 0
            np.testing.assert_array_equal(
                flx[rst].values, frc[vflux].values.astype(np.float32), err_msg=vflux
            )

    @pytest.mark.parametrize("flux, sname, tracer", [
        ("dicflx_rst", "sDIC", "DIC_ALT_CO2"), ("alkflx_rst", "sALK", "ALK_ALT_CO2"),
    ])
    def test_carbon_fluxes_follow_the_restoring_formula(
        self, rstflx_runs, input_dir, flux, sname, tracer
    ):
        """The flux is ``-dCdt * (tracer - sDIC) * rmask`` (resp. ALK), dCdt in m/s,
        with sDIC interpolated in time to n + 1/2 as ROMS does, at every step after the first.

        The restoring uses the surface tracer at n + 1/2: pre_step3d's time-centred
        predictor, ``(1/2 + AM3_crv) t(n) + (1/2 - AM3_crv) t(n-1)`` plus an advective
        increment, which no output holds. The check uses the output state at step n
        and allows for the difference with the largest one-step change of the surface
        tracer next to it, before or after step n. That is about 5e-5 of the flux
        (the tracer moves ~0.01 in ~150 from its restoring value), so a wrong sign,
        unit, mask, tracer or restoring field still fails by orders of magnitude; the
        measured difference is 0.1 to 0.6 of the allowance (growing with the step).
        """
        dt = _rstflx_nml(input_dir)["TIME_STEPPING"]["dt"]
        run = rstflx_runs["snapshot"]
        got = run["roms_flx_his"][flux].values.astype(np.float64)
        bgc = run["roms_bgc"]
        surface = bgc[tracer].values[:, -1]  # (time, eta_rho, xi_rho)
        times = bgc["ocean_time"].values  # s; record k is the state after k steps
        with xr.open_dataset(input_dir / "example_input_grid.nc") as grid:
            wet = grid["mask_rho"].values > 0
        with xr.open_dataset(input_dir / "example_input_restoring_dic_alk.nc",
                             decode_times=False) as ds:
            ftimes, fvalues = ds[f"{sname}_time"].values, ds[sname].values.astype(np.float64)
        dcdt = _rstflx_nml(input_dir)["DIC_ALK_CORRECTION"]["dCdt"] / (100 * 86400)  # m/s

        assert wet.any() and not got[:, ~wet].any()
        for n in range(1, got.shape[0]):  # step n + 1 starts from the state of record n
            tdays = (times[n] + dt / 2) / 86400
            i2 = np.searchsorted(ftimes, tdays)
            w1 = (ftimes[i2] - tdays) / (ftimes[i2] - ftimes[i2 - 1])
            w2 = (tdays - ftimes[i2 - 1]) / (ftimes[i2] - ftimes[i2 - 1])
            restoring = w1 * fvalues[i2 - 1] + w2 * fvalues[i2]
            formula = -dcdt * (surface[n] - restoring)
            one_step = max(np.abs(surface[n] - surface[n - 1])[wet].max(),
                           np.abs(surface[n + 1] - surface[n])[wet].max())
            allowance = dcdt * one_step
            assert got[n][wet].all()
            assert allowance < 1e-3 * np.abs(got[n]).max()  # a tight check
            assert np.abs(got[n] - formula)[wet].max() <= allowance, f"step {n + 1}"

    def test_rstflx_alone_writes_the_file(self, rstflx_runs):
        """With ``wrt_rstflx`` the only surface-flux output on, the file is still
        written, with the restoring fluxes alone (equal to the snapshot run's)."""
        flx = rstflx_runs["rstflx_only"]["roms_flx_his"]
        assert set(flx.data_vars) == {"ocean_time", "ssflx_rst", "dicflx_rst", "alkflx_rst"}
        snap = rstflx_runs["snapshot"]["roms_flx_his"]
        for name in ("ssflx_rst", "dicflx_rst", "alkflx_rst"):
            assert np.abs(flx[name].values[1:]).max() > 0
            np.testing.assert_array_equal(flx[name].values, snap[name].values)

    @pytest.mark.parametrize("run", ["snapshot", "average", "rstflx_only"])
    def test_output_does_not_change_the_model(self, rstflx_runs, run):
        """Every variable of the history and BGC history is bit-identical to the
        run without surface-flux output, at every record."""
        for root in ("roms_his", "roms_bgc"):
            out, control = rstflx_runs[run][root], rstflx_runs["control"][root]
            assert set(out.data_vars) == set(control.data_vars)
            assert out.sizes["time"] == 11
            for name in out.data_vars:
                np.testing.assert_array_equal(
                    out[name].values, control[name].values, err_msg=f"{root} {name}"
                )

    def test_averaged_fluxes(self, rstflx_runs):
        """Averages over 5 steps: ``ssflx_rst`` equals ``ssflx`` exactly; each
        restoring flux is finite, non-trivial and the mean of the snapshots of
        those steps (to the single precision of the files)."""
        avg = rstflx_runs["average"]["roms_flx_avg"]
        snap = rstflx_runs["snapshot"]["roms_flx_his"]
        assert avg.sizes["time"] == 2
        np.testing.assert_array_equal(avg["ssflx_rst"].values, avg["ssflx"].values)
        for name in ("ssflx_rst", "dicflx_rst", "alkflx_rst"):
            values = avg[name].values
            assert np.isfinite(values).all() and np.abs(values).max() > 0
            for rec in range(2):
                mean = snap[name].values[5 * rec:5 * rec + 5].astype(np.float64).mean(axis=0)
                np.testing.assert_allclose(
                    values[rec], mean, rtol=0, atol=1e-6 * np.abs(mean).max(),
                    err_msg=f"{name} record {rec}",
                )
