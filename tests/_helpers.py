"""Shared helpers for the ROMS pytest suite."""
import copy
import hashlib
import os
import subprocess
from dataclasses import dataclass
from pathlib import Path

import f90nml as nl
import numpy as np
import pytest
import xarray as xr

ROMS_ROOT = Path(os.environ["ROMS_ROOT"])
ADDITIONAL_FILES = ROMS_ROOT / "tests" / "additional_files"
# The suite's make command (ROMSConfiguration.compile, test_cdf_direct.py). CI's ifx job adds
# COMPILER=intel by rewriting the text "make BUILD_MODE=test" in this file, so keep that literal form.
MAKE_CMD = "make BUILD_MODE=test"
# USER_FFLAGS that turn on array bounds checking for the compiler MAKE_CMD selects (after that rewrite).
# gfortran also starts local integers far out of range, so that an index that is never set is caught.
BOUNDS_CHECK_FFLAGS = (
    "-check bounds" if "COMPILER=intel" in MAKE_CMD else "-fcheck=bounds -finit-integer=-99999"
)

# --------------------------------------------------------------------------
# Base namelist
# --------------------------------------------------------------------------
_BASE_NAMELIST = nl.read(ROMS_ROOT / "src/namelist.nml")

# BOUNDARY_SETTINGS (open sides) of a domain with walls on all sides
CLOSED_BOX = {"obc_west": False, "obc_east": False, "obc_south": False, "obc_north": False}


# Template values before 0.17 that differ from the code defaults the template shows now
_PRE_017_TEMPLATE_VALUES = {
    "SIMULATION_NAME_SETTINGS": {"title": "roms_run"},
    "BOUNDARY_SETTINGS": {"ubind": 0.1},
    "SURF_FRC_SETTINGS": {"interp_bulk_frc": True, "interp_flux_frc": True},
    "SURFACE_RESTORING_SETTINGS": {"dSSSdt": 7.777, "dSSTdt": 7.777, "dCdt": 7.777},
    "RIVER_FRC_SETTINGS": {"nriv": 1},
    "TIDAL_FRC_SETTINGS": {"ntides": 10},
    "PIPE_FRC_SETTINGS": {"npip": 1},
    "EOS_SETTINGS": {"Tcoef": 0.2, "T0": 1.0, "Scoef": 0.822, "S0": 1.0},
    "V_SPONGE_SETTINGS": {"v_sponge": 1.0},
    "TS_OUTPUT_SETTINGS": {"wrt_temp": False, "wrt_salt": False, "wrt_avg_temp": False, "wrt_avg_salt": False},
    "SPONGE_TUNE_SETTINGS": {"wrt_sponge": True},
    "EXTRACT_DATA_SETTINGS": {
        "output_period_extract": 1800.0, "nrpf_extract": 48, "N_chd": 90,
        "extract_root_name": "child",
    },
    "BASIC_OUTPUT_SETTINGS": {"output_period_rst": 2000},
    "FRC_OUTPUT_SETTINGS": {"output_period_frc": 3600.0, "nrpf_frc": 4},
    "DIAGNOSTICS_SETTINGS": {"output_period_diag": 3600, "nrpf_diag": 4},
    "ZSLICE_SETTINGS": {"ndep": 2, "vecdep": [-2.0, -15.0], "nt_zslice": 2, "trc2zsc": [1, 2]},
    "BGC_SETTINGS": {
        "output_period_bgc_his": 100, "nrpf_bgc_his": 10,
        "output_period_bgc_avg": 100, "nrpf_bgc_avg": 10,
        "output_period_bgc_dia_his": 100, "nrpf_bgc_dia_his": 10,
        "output_period_bgc_dia_avg": 100, "nrpf_bgc_dia_avg": 10,
    },
    "CDR_FRC_SETTINGS": {"cdr_ncdr_parm": 1},
    "CDR_OUTPUT_SETTINGS": {"wrt_cdr_avg": True},
    "CDR_LITE_OUTPUT_SETTINGS": {
        "wrt_cdr_lite_avg": True, "wrt_tracers": True, "wrt_vertical_integrals": True,
        "wrt_thickness_weighted": True, "wrt_sources": True,
    },
    "CDR_GAS_EXCH_OUTPUT_SETTINGS": {"wrt_cdr_gas_avg": True},
}


def create_test_namelist_dict(input_dir: Path) -> dict:
    """Return a fresh namelist dict pointed at the shared input directory."""
    this_nml = copy.deepcopy(_BASE_NAMELIST)
    # Values of the template before 0.17 that the reference outputs were made with. The template
    # now shows the code defaults, and the tests keep their namelists. (np_xi, np_eta, nt_bgc,
    # frcfiles, use_marbl, marbl_diagnostics_to_write and pflx_timescale are set below.)
    for group, pins in _PRE_017_TEMPLATE_VALUES.items():
        this_nml[group].update(pins)
    this_nml["TIME_STEPPING"]["ntimes"] = 20
    this_nml["TIME_STEPPING"]["dt"] = 40

    this_nml["GRID_SETTINGS"]["grdname"] = str(input_dir / "example_input_grid.nc")

    this_nml["S_COORD"]["theta_s"] = 6.0
    this_nml["S_COORD"]["theta_b"] = 6.0
    this_nml["S_COORD"]["hc"] = 25.0

    this_nml["PARAM_SETTINGS"]["NP_XI"] = 2
    this_nml["PARAM_SETTINGS"]["NP_ETA"] = 2
    this_nml["PARAM_SETTINGS"]["LLm"] = 39
    this_nml["PARAM_SETTINGS"]["MMm"] = 19
    this_nml["PARAM_SETTINGS"]["nz"] = 10
    this_nml["PARAM_SETTINGS"]["nt_bgc"] = 0  # BGC tests set 32 (MARBL) themselves
    this_nml["MARBL_BIOGEOCHEMISTRY_SETTINGS"]["use_marbl"] = False  # ... and use_marbl

    this_nml["INITIAL_CONDITIONS"]["inifile"] = str(
        input_dir / "example_input_bgc_initial_conditions.nc"
    )

    this_nml["FORCING_FILES"]["frcfiles"] = [
        str(input_dir / "example_input_boundary_forcing.nc"),
        str(input_dir / "example_input_surface_flux_forcing.nc"),
    ]
    # the fluxes of example_input_surface_flux_forcing.nc; tests with bulk forcing set "bulk"
    this_nml["SURF_FRC_SETTINGS"]["surf_frc_type"] = "flux"

    this_nml["CALC_PFLX_SETTINGS"]["calc_pflx"] = False
    this_nml["CALC_PFLX_SETTINGS"]["pflx_timescale"] = 0

    this_nml["BASIC_OUTPUT_SETTINGS"]["wrt_file_his"] = True
    this_nml["BASIC_OUTPUT_SETTINGS"]["output_period_his"] = 800

    this_nml["BGC_SETTINGS"]["wrt_bgc_his"] = True
    this_nml["MARBL_BIOGEOCHEMISTRY_SETTINGS"]["interp_bgc_frc"] = True
    this_nml["BGC_SETTINGS"]["output_period_bgc_his"] = 400

    this_nml["TIME_STEPPING"]["code_check_mode"] = True

    # MARBL with its default settings. The template names a "marbl_in" the
    # tests don't provide; ROMS used to create it empty and run on the
    # defaults, and now stops instead. test_bgc.py sets its own marbl_in.
    this_nml["MARBL_BIOGEOCHEMISTRY_SETTINGS"]["marbl_config_file"] = ""
    # Every MARBL diagnostic, which CDR output needs; the template's default
    # used to be read as one unrecognized name, which also wrote them all.
    this_nml["MARBL_BIOGEOCHEMISTRY_SETTINGS"]["marbl_diagnostics_to_write"] = ""

    return this_nml


# --------------------------------------------------------------------------
# Configuration (compile + run)
# --------------------------------------------------------------------------
class ROMSConfiguration:
    """A compiled ROMS executable + its source directory.

    Compilation happens once at construction time (via ``compile``).
    Each call to ``run`` writes a namelist into ``cwd`` (defaulting to
    ``self.location``) and launches mpirun there, so multiple tests can
    share one compiled binary while keeping their outputs separate.
    """

    def __init__(self, location: Path, marbl: bool = False, pio: bool = False):
        """``marbl`` builds with MARBL (``make MARBL=yes``); runs switch it on with
        ``use_marbl`` in ``MARBL_BIOGEOCHEMISTRY_SETTINGS``. ``pio`` builds with
        ParallelIO (``make PIO=yes``), which the build alone decides (the namelist
        has no setting for it). ROMS has no cpp keys: a case directory holds no
        ``cppdefs.opt``."""
        self.location = location
        self.marbl = marbl
        self.pio = pio

        self.location.mkdir(parents=True, exist_ok=True)
        (self.location / "Makefile").symlink_to(ROMS_ROOT / "Work/Makefile")

    def compile(self, make_args: str = ""):
        """Compile with the suite's make command; ``make_args`` are appended (e.g. USER_FFLAGS)."""
        subprocess.run(
            f"cd {self.location} && {MAKE_CMD}{' MARBL=yes' if self.marbl else ''}"
            f"{' PIO=yes' if self.pio else ''} {make_args}",
            shell=True, text=True, check=True,
        )

    def run(
        self, namelist_dict: dict, cwd: Path | None = None,
        capture_output: bool = False, edit_text=None,
    ) -> str:
        """Run the compiled binary against ``namelist_dict``.

        ``cwd`` is the directory where the namelist is written and the
        binary is invoked; output NetCDFs land here. Defaults to
        ``self.location`` (i.e. alongside the binary).

        With ``capture_output`` the combined stdout/stderr is returned (and
        printed, so it still reaches ``pytest -s`` and a failure report)
        instead of streaming to the terminal; otherwise the return value is
        an empty string.

        ``edit_text``, a function of the written namelist text, replaces that text before
        the run, for layouts f90nml does not write (such as a tab before "=").
        """
        if cwd is None:
            cwd = self.location

        nl.write(namelist_dict, cwd / "namelist.nml", force=True)
        if edit_text is not None:
            path = cwd / "namelist.nml"
            path.write_text(edit_text(path.read_text()))
        np_xi = namelist_dict["PARAM_SETTINGS"]["NP_XI"]
        np_eta = namelist_dict["PARAM_SETTINGS"]["NP_ETA"]
        ncpu = np_xi * np_eta

        # Resolve the binary against self.location so it works from any cwd.
        binary = (self.location / "roms").resolve()
        proc = subprocess.run(
            f"mpirun -n {ncpu} {binary} namelist.nml",
            cwd=cwd, shell=True, text=True,
            stdout=subprocess.PIPE if capture_output else None,
            stderr=subprocess.STDOUT if capture_output else None,
        )
        output = proc.stdout or ""
        if capture_output:
            print(output)  # printed before any raise, so a failed run still shows its log
        proc.check_returncode()
        return output


# --------------------------------------------------------------------------
# Output verification
# --------------------------------------------------------------------------
# Rejected settings
# --------------------------------------------------------------------------
# By default each rank prints its own errors and calls MPI_Abort (error_handling_mod,
# gather_errors_on_main_rank = .false.), so one rank's abort can take another's
# message with it: on gnu/MPICH, a rejected run has stopped with no message at
# all (PIO extract settings, and the averaging-period precheck). A
# rejected setting must stop ROMS on every attempt and name itself on at least one.
ABORT_ATTEMPTS = 5


def squeezed(text: str) -> str:
    """``text`` without whitespace: ROMS wraps long messages, even mid-word."""
    return "".join(text.split())


def assert_run_rejected(
    conf: "ROMSConfiguration", namelist_dict: dict, cwd: Path, messages, label: str = "",
    absent=(), edit_text=None,
) -> None:
    """Run ``namelist_dict``, which ROMS must refuse, up to ``ABORT_ATTEMPTS`` times.

    Every run must fail, and at least one must print all of ``messages``
    (compared without whitespace). No run may print any of ``absent``. ``edit_text`` is
    passed to ``ROMSConfiguration.run``.
    """
    for _ in range(ABORT_ATTEMPTS):
        with pytest.raises(subprocess.CalledProcessError) as excinfo:
            conf.run(namelist_dict, cwd=cwd, capture_output=True, edit_text=edit_text)
        output = squeezed(excinfo.value.output)
        for text in absent:
            assert squeezed(text) not in output, f"{label}: printed {text!r}"
        if all(squeezed(m) in output for m in messages):
            return
    pytest.fail(f"{label}: no run of {ABORT_ATTEMPTS} printed all of {list(messages)!r}")


# --------------------------------------------------------------------------
def join_output(test_dir: Path, prefix: str) -> Path:
    """Join the per-tile ``<prefix>.<rank>.nc`` files with ncjoin; return the joined file."""
    test_dir = test_dir.absolute()
    subprocess.run(
        f"ncjoin {prefix}.?.nc",
        cwd=test_dir, text=True, shell=True, check=True,
    )
    return test_dir / f"{prefix}.nc"


@dataclass(frozen=True)
class OutputSummary:
    """A joined output file with the hash and statistics of each of its data variables."""

    path: Path
    variables: dict[str, dict]  # {name: {"sha256": hex, <statistic>: float, ...}}


def _statistics(values: np.ndarray) -> dict[str, float]:
    """Min, max, mean and RMS of the finite values of ``values``, to 10 significant digits.

    Empty for anything that is not an integer or floating-point array (booleans,
    times, strings) and for an array with no finite value, so no NaN is ever
    returned. The rounding keeps last-bit differences in the float64 reductions
    (summation order varies between numpy builds) from showing up as a change.
    """
    # Not np.issubdtype(..., np.integer): numpy counts timedelta64 as an integer.
    if values.dtype.kind not in "iuf":
        return {}
    finite = np.asarray(values, dtype=np.float64)
    finite = finite[np.isfinite(finite)]
    if finite.size == 0:
        return {}
    statistics = {
        "min": finite.min(),
        "max": finite.max(),
        "mean": finite.mean(),
        "rms": np.sqrt(np.mean(finite**2)),
    }
    return {name: float(f"{value:.10g}") for name, value in statistics.items()}


def get_summary_value(test_dir: Path, prefix: str, vars_to_exclude: list = []) -> OutputSummary:
    """Join the per-tile output and summarize its data variables (see :func:`summarize_output`)."""
    return summarize_output(join_output(test_dir, prefix), vars_to_exclude)


def summarize_output(path: Path, vars_to_exclude: list = []) -> OutputSummary:
    """Summarize the data variables of a joined output file.

    For files that need no joining, such as PIO output. Each variable
    gets its SHA-256, so a hash mismatch names the variable that changed, and
    the statistics of :func:`_statistics` where it has any. The statistics are
    documentation, so a mismatch says by how much a variable moved; the
    comparison with a reference stays on the hash.
    """
    ds = xr.open_dataset(path)
    return summarize_values(
        path, {name: ds[name].values for name in ds.data_vars if name not in vars_to_exclude}
    )


def summarize_values(path: Path, values: "dict[str, np.ndarray]") -> OutputSummary:
    """Summarize arrays read from ``path`` as :func:`summarize_output` does a
    file's data variables: the SHA-256 and statistics of each, sorted by name.

    ``path`` only labels the output in a mismatch report, and
    ``compare_outputs.py`` can compare it with the base run only when it is
    a single file."""
    variables = {}
    for name in sorted(values):  # sort for determinism
        variables[name] = {
            "sha256": hashlib.sha256(values[name].tobytes()).hexdigest(),
            **_statistics(values[name]),
        }
    return OutputSummary(path=path, variables=variables)
