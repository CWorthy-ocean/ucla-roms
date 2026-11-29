#!/usr/bin/env python3
"""Convert an old case's cppdefs.opt into namelist settings, and check a case directory.

ROMS no longer has cpp keys: every key of cppdefs.opt was turned into a namelist setting
or a build option, or was retired with its code. This script carries a case over.

Convert (needs the Python package f90nml):

    convert_cppdefs.py cppdefs.opt namelist.nml [-o new.nml] [--force]

reads the case's old cppdefs.opt, from release 0.16.0 or earlier, and its namelist of that
release, and writes a new namelist (by default
<namelist>_converted.nml, never over the input) in which every setting that replaced a key
is set as the old build had it. That includes settings whose default is .true. for a key
the case did not define (for example eos = 'linear' without NONLIN_EOS, lmd_mixing = .false.
without LMD_MIXING). Comments and the other values of the namelist are kept. It reports each
key and what it became, and the build options to use (make MARBL=yes, make PIO=yes). A key
whose feature was retired stops the conversion (exit 1, no file written) unless --force,
and so does a case that looks newer than 0.16.0: one whose namelist already has settings that
replaced keys, or whose cppdefs.opt defines none of the keys every case had then (on such a
version a missing key no longer meant "off"; delete its cppdefs.opt instead of converting).

Check a case directory (used by the case Makefiles before every build; standard library only):

    convert_cppdefs.py --check-case DIR

stops (exit 1) when DIR still has a cppdefs.opt, or when the case's own *.h, *.F or *.F90
files, or its Makedefs.inc, still test or define a former cpp key (for example
#ifdef MASKING), or include "cppdefs.opt". Such a key is never defined now, so the code it
guards would silently drop out.
"""
import argparse
import re
import sys
import warnings
from collections import namedtuple
from pathlib import Path

# ---------------------------------------------------------------------------------------
# What became of each former cpp key
# ---------------------------------------------------------------------------------------


# A logical setting that is .true. exactly when the key was defined.
Switch = namedtuple("Switch", "group name")
# A key that gated a namelist switch: without the key the switch must be .false.; with it,
# the namelist's own value stands. old_names: a former name of the switch in the same group.
Partner = namedtuple("Partner", "group names old_names")
# A key that is a make option now, plus the run-time switch that goes with it.
BuildOption = namedtuple("BuildOption", "option group name")
# Defining the key has no effect now; nothing to set.
Noop = namedtuple("Noop", "reason")
# The key's feature was removed: the conversion cannot reproduce the old build.
Retired = namedtuple("Retired", "reason")


SWITCHES = {
    "SFLX_CORR": Switch("surf_frc_settings", "sflx_corr"),
    "QCORRECTION": Switch("surf_frc_settings", "qcorrection"),
    "CFLX_CORR": Switch("surf_frc_settings", "cflx_corr"),
    "SPONGE": Switch("v_sponge_settings", "use_boundary_sponge"),
    "OBC_WEST": Switch("open_boundary_settings", "obc_west"),
    "OBC_EAST": Switch("open_boundary_settings", "obc_east"),
    "OBC_SOUTH": Switch("open_boundary_settings", "obc_south"),
    "OBC_NORTH": Switch("open_boundary_settings", "obc_north"),
    "M3_FRC_BRY": Switch("open_boundary_settings", "use_m3_boundary_data"),
    "T_FRC_BRY": Switch("open_boundary_settings", "use_t_boundary_data"),
    "EW_PERIODIC": Switch("periodic_settings", "ew_periodic"),
    "NS_PERIODIC": Switch("periodic_settings", "ns_periodic"),
    "ANA_GRID": Switch("grid_settings", "ana_grid"),
    "ANA_INITIAL": Switch("initial_conditions", "ana_initial"),
    "ANA_VMIX": Switch("vertical_mixing_settings", "ana_vmix"),
    "LINEAR_DRAG_ONLY": Switch("bottom_drag_settings", "linear_drag"),
    "SALINITY": Switch("param_settings", "salinity"),
    "MPI_MASKING": Switch("param_settings", "mpi_masking"),
    "NHMG": Switch("nhmg_settings", "nhmg"),
    "ADV_ISONEUTRAL": Switch("numerics_settings", "adv_isoneutral"),
    "UPSTREAM_TS_LAND_CURV": Switch("numerics_settings", "upstream_ts_land_curv"),
    "PARABOLIC_SPLINES": Switch("numerics_settings", "parabolic_splines"),
    "UV_ADV": Switch("numerics_settings", "uv_adv"),
    "UV_COR": Switch("numerics_settings", "uv_cor"),
    "CURVGRID": Switch("grid_settings", "curvgrid"),
    "SPHERICAL": Switch("grid_settings", "spherical"),
    "LMD_MIXING": Switch("vertical_mixing_settings", "lmd_mixing"),
    "LMD_KPP": Switch("vertical_mixing_settings", "lmd_kpp"),
    "LMD_BKPP": Switch("vertical_mixing_settings", "lmd_bkpp"),
    "LMD_NONLOCAL": Switch("vertical_mixing_settings", "lmd_nonlocal"),
    "LMD_RIMIX": Switch("vertical_mixing_settings", "lmd_rimix"),
    "LMD_CONVEC": Switch("vertical_mixing_settings", "lmd_convec"),
}

# BGC_SETTINGS is read only with MARBL, so these are written only for a MARBL case
MARBL_SWITCHES = {
    "PCO2AIR_FORCING": Switch("bgc_settings", "use_xco2air_forcing"),
    "NOX_FORCING": Switch("bgc_settings", "use_nox_forcing"),
    "NHY_FORCING": Switch("bgc_settings", "use_nhy_forcing"),
}

PARTNERS = {
    "SPONGE_TUNE": Partner("sponge_tune_settings", ("apply_sponge_tune",), ("ub_tune",)),
    "DIAGNOSTICS": Partner("diagnostics_settings", ("diag_uv", "diag_trc"), ()),
    "CDR_FORCING": Partner("cdr_frc_settings", ("cdr_source",), ()),
    "UPSCALING": Partner("upscale_settings", ("do_upscale",), ()),
}

BUILD_OPTIONS = {
    "MARBL": BuildOption("MARBL=yes", "marbl_biogeochemistry_settings", "use_marbl"),
    "PARALLEL_IO": BuildOption("PIO=yes", "pio_settings", "parallel_io"),
}

# Keys handled by special rules in convert() (several keys behind one setting)
SPECIAL = {
    "NONLIN_EOS", "BULK_FRC", "ANA_SMFLUX", "ANA_STFLUX", "ANA_SSFLUX", "ANA_SRFLUX",
    "OBC_M2FLATHER", "OBC_M2SPECIFIED", "OBC_M3ORLANSKI", "OBC_TORLANSKI",
    "OBC_RAD_NORMAL", "OBC_RAD_NPO", "PACIFIC", "UV_VIS2", "TS_DIF2", "CDR_LITE",
    "MARBL_DIAGS",
}

NOOPS = {
    "SPLIT_EOS": Noop("eos = 'nonlinear' always uses the split form"),
    "MASKING": Noop("land masking is always on (a grid without land has masks of ones)"),
    "M2_FRC_BRY": Noop("obc_m2 decides which ubar and vbar boundary data are read"),
    "Z_FRC_BRY": Noop("obc_m2 = 'flather' reads the sea level boundary data"),
    "SOLVE3D": Noop("the model is always three-dimensional"),
    "TIDES": Noop("tides are set in TIDAL_FRC_SETTINGS"),
    "EXACT_RESTART": Noop("always on"),
    "CORR_COUPLED_MODE": Noop("always on"),
    "EXTRAP_BAR_FLUXES": Noop("always on"),
    "IMPLCT_NO_SLIP_BTTM_BC": Noop("always on"),
    "VAR_RHO_2D": Noop("always on"),
    "SEA_ICE_NOFLUX": Noop("always on"),
    "PARALLEL_FILES": Noop("always on"),
    "EXCHANGE": Noop("always on"),
    "MPI_SILENT_MODE": Noop("always on"),
    "MPI": Noop("always on"),
    "DBLEPREC": Noop("always on"),
    "AKIMA_V": Noop("it had no effect"),
    "BBL": Noop("it had no effect"),
    "ANA_PIPES": Noop("a case's ana_grid.h can always place pipes"),
    "ANA_RIVER_USWC": Noop("a case's ana_grid.h can always use LLm and MMm"),
}

RETIRED = {
    "TS_DIF4": Retired("biharmonic tracer diffusion"),
    "EASTERN_WALL": Retired("walls of TS_DIF4"),
    "WESTERN_WALL": Retired("walls of TS_DIF4"),
    "NORTHERN_WALL": Retired("walls of TS_DIF4"),
    "SOUTHERN_WALL": Retired("walls of TS_DIF4"),
    "MY25_MIXING": Retired("Mellor-Yamada vertical mixing"),
    "NON_TRADITIONAL": Retired("horizontal Coriolis terms"),
    "DIURNAL_SRFLUX": Retired("diurnal modulation of the shortwave radiation"),
    "ALLOW_SINGLE_BLOCK_MODE": Retired("single-block OpenMP mode"),
    "PRINT_TILE_RANGES": Retired("tile-range printout"),
    "BIO_1ST_USTREAM_TEST": Retired("first-order advection of the BGC tracers"),
    "OBC_M2ORLANSKI": Retired("Orlanski scheme of the barotropic velocity; use obc_m2 = 'flather' or 'specified'"),
    "OBC_M3SPECIFIED": Retired("specified baroclinic velocities at open boundaries; use obc_m3 = 'orlanski'"),
    "OBC_TSPECIFIED": Retired("specified tracers at open boundaries; use obc_t = 'orlanski'"),
    "LEGACY_ORLANSKI": Retired("Orlanski scheme of the tangential barotropic velocity"),
    "OBC_Z2ORLANSKI": Retired("Orlanski scheme of the sea level"),
    "OBC_WSPECIFIED": Retired("specified vertical velocity at open boundaries"),
    "W_FRC_BRY": Retired("vertical velocity boundary data"),
    "ANA_BRY": Retired("analytical boundary data"),
    "TAU_CORRECTION": Retired("wind-stress correction"),
    "TR": Retired("experimental barotropic-coupling flux weights"),
    "ISWAKE_XXX": Retired("constant-flux inflow at the western boundary"),
    "BULK_DIFFERENCE": Retired("broken: it skipped the KPP bulk Richardson number integral"),
    "INT_AT_W_POINTS": Retired("broken: it skipped the KPP bulk Richardson number integral"),
    "BIOLOGY_BEC2": Retired("the BEC2 biogeochemical model; use MARBL"),
    "BEC2_DIAG": Retired("BEC2 diagnostics; use MARBL"),
    "DAILYPAR_BEC": Retired("daily-averaged PAR in BEC2"),
    "DAILYPAR_PHOTOINHIBITION": Retired("daily-averaged PAR for BEC2 photoinhibition"),
    "NO3_RESTORE": Retired("nitrate restoring in BEC2"),
    "Ncycle_SY": Retired("nitrogen-cycle tracers of BEC2"),
    "TDEP_REMIN": Retired("temperature-dependent remineralization in BEC2"),
    "FILAMENT_IDEAL": Retired("it declared hd = 1000 for the filament case; declare hd in the case's ana_init.h"),
    "CONST_TRACERS": Retired("tracers held constant in time"),
    "CDR_TRACER": Retired("renamed CDR_LITE before it became a setting: set nt_cdr_oae or nt_cdr_dor above 0 "
                          "in PARAM_SETTINGS"),
    "AKIMA": Retired("Akima horizontal tracer advection in the predictor step"),
    "MERGE_OVERLAP": Retired("merging overlapping KPP surface and bottom boundary layers"),
    "LMD_DDMIX": Retired("double-diffusive mixing"),
    "NEUMANN_UV": Retired("Neumann top and bottom conditions of the spline vertical advection of u and v; "
                          "never in the template, and the default (Dirichlet) is the only form now"),
    "DIAGNOSTICS_NHMG": Retired("unfinished NHMG diagnostics"),
    "NHMGDIAG": Retired("unfinished NHMG diagnostics"),
}

# Keys that every case of release 0.16.0 had, or nearly: a cppdefs.opt that defines none of
# them comes from a later version, where the keys had become settings (and a missing key
# no longer meant "off").
CORE_KEYS = {"UV_ADV", "UV_COR", "MASKING", "NONLIN_EOS", "LMD_MIXING", "SPHERICAL", "CURVGRID", "SALINITY"}

# Names that ROMS still defines itself (set_global_definitions.h, from make options): a
# case's own files may keep testing them.
STILL_DEFINED = {"MPI", "SOLVE3D", "EXACT_RESTART", "DBLEPREC", "MARBL", "PARALLEL_IO",
                 "ROMS_BUILD_MARBL", "ROMS_BUILD_PIO"}

FORMER_KEYS = (set(SWITCHES) | set(MARBL_SWITCHES) | set(PARTNERS) | set(BUILD_OPTIONS)
               | SPECIAL | set(NOOPS) | set(RETIRED)) - STILL_DEFINED


def replacement_hint(key):
    """One line saying what replaced a former key."""
    if key == "MASKING":
        return ("land masking is always on: delete the #ifdef MASKING and #endif lines "
                "(and any #else branch) and keep the code inside")
    if key == "SALINITY":
        return "use if (salinity) (PARAM_SETTINGS salinity) instead of #ifdef SALINITY"
    if key in SWITCHES:
        s = SWITCHES[key]
        return f"it is {s.name} in {s.group.upper()} now: test that setting in the code"
    if key in MARBL_SWITCHES:
        s = MARBL_SWITCHES[key]
        return f"it is {s.name} in {s.group.upper()} now"
    if key in PARTNERS:
        p = PARTNERS[key]
        return f"it is {', '.join(p.names)} in {p.group.upper()} now"
    if key in NOOPS:
        return f"it is never defined now ({NOOPS[key].reason})"
    if key in RETIRED:
        return f"it was retired ({RETIRED[key].reason})"
    return "it is a namelist setting now (see docs/model_settings/compile_time_settings.md)"


# ---------------------------------------------------------------------------------------
# Reading cppdefs.opt
# ---------------------------------------------------------------------------------------

_DIRECTIVE = re.compile(r"^\s*#\s*(\w+)\s*(.*)$")


def _eval_condition(expr, defined, warn):
    """Evaluate a #if expression made of defined(X), defined X, !, &&, ||, parentheses
    and integer literals. Anything else: a warning, and the branch counts as taken."""
    e = re.sub(r"/\*.*?\*/", " ", expr)
    e = re.sub(r"\bdefined\s*\(\s*(\w+)\s*\)", lambda m: " 1 " if m.group(1) in defined else " 0 ", e)
    e = re.sub(r"\bdefined\s+(\w+)", lambda m: " 1 " if m.group(1) in defined else " 0 ", e)
    py = e.replace("&&", " and ").replace("||", " or ")
    py = re.sub(r"!(?!=)", " not ", py)
    # an identifier left over: a macro's value (0 if undefined, as cpp does)
    def ident(m):
        name = m.group(0)
        if name in ("and", "or", "not"):
            return name
        value = defined.get(name, "0").strip() or "1"
        return value if re.fullmatch(r"\d+", value) else "1"
    py = re.sub(r"[A-Za-z_]\w*", ident, py)
    tokens = re.findall(r"\d+|and|or|not|==|!=|<=|>=|<|>|[()]", py)
    if re.sub(r"\d+|and|or|not|==|!=|<=|>=|<|>|[()]", " ", py).strip() or not tokens:
        warn(f"could not evaluate '#if {expr.strip()}'; taking the branch")
        return True
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            return bool(eval(" ".join(tokens), {"__builtins__": {}}, {}))  # noqa: S307 - digits, and/or/not only
    except Exception:
        warn(f"could not evaluate '#if {expr.strip()}'; taking the branch")
        return True


def read_cppdefs(path, warn):
    """The macros an old cppdefs.opt defines once its conditionals are applied, as
    name -> value ("" for a plain #define). Reading stops at the include of
    set_global_definitions.h (what follows was ROMS's own); other includes next to the
    file are read in place."""
    defined = {}

    def read(p, depth=0):
        text = re.sub(r"/\*.*?\*/", lambda m: "\n" * m.group(0).count("\n"), p.read_text(), flags=re.S)
        stack = []   # [taking, already_taken] per open #if
        for raw in text.splitlines():
            m = _DIRECTIVE.match(raw)
            if not m:
                continue
            word, rest = m.group(1), m.group(2).split("//")[0].strip()
            active = all(level[0] for level in stack)
            if word in ("ifdef", "ifndef"):
                name = rest.split()[0] if rest else ""
                cond = (name in defined) if word == "ifdef" else (name not in defined)
                take = active and cond
                stack.append([take, take])
            elif word == "if":
                take = active and _eval_condition(rest, defined, warn)
                stack.append([take, take])
            elif word == "elif":
                if not stack:
                    warn(f"{p.name}: #elif without #if")
                    continue
                outer = all(level[0] for level in stack[:-1])
                if stack[-1][1]:
                    stack[-1][0] = False
                else:
                    take = outer and _eval_condition(rest, defined, warn)
                    stack[-1] = [take, take]
            elif word == "else":
                if not stack:
                    warn(f"{p.name}: #else without #if")
                    continue
                outer = all(level[0] for level in stack[:-1])
                stack[-1][0] = outer and not stack[-1][1]
                stack[-1][1] = True
            elif word == "endif":
                if stack:
                    stack.pop()
            elif not active:
                continue
            elif word == "define":
                parts = rest.split(None, 1)
                if parts:
                    defined[parts[0]] = parts[1] if len(parts) > 1 else ""
            elif word == "undef":
                if rest:
                    defined.pop(rest.split()[0], None)
            elif word == "include":
                name = rest.strip('"<> ')
                if name == "set_global_definitions.h":
                    return False
                inc = p.parent / name
                if inc.is_file() and depth < 8:
                    if not read(inc, depth + 1):
                        return False
                else:
                    warn(f"{p.name}: included file {name} not found next to it; skipped")
        return True

    read(path)
    return defined


# ---------------------------------------------------------------------------------------
# Conversion
# ---------------------------------------------------------------------------------------


class Result:
    """The settings of a conversion, and its report."""

    def __init__(self):
        self.settings = {}        # group -> name -> value
        self.remove = {}          # group -> old names to drop
        self.build_options = []
        self.lines = []           # report
        self.errors = []
        self.warnings = []

    def set(self, group, name, value):
        self.settings.setdefault(group, {})[name] = value


def _fmt(v):
    if isinstance(v, bool):
        return ".true." if v else ".false."
    if isinstance(v, str):
        return f"'{v}'"
    if isinstance(v, list):
        return ", ".join(_fmt(x) for x in v)
    return str(v)


def _nml_get(nml, group, name):
    try:
        return nml[group][name]
    except (KeyError, TypeError):
        return None


def convert(defined, nml):
    """The namelist settings that reproduce an old build with the macros `defined`, for a
    case whose namelist is `nml` (an f90nml Namelist, or a dict of dicts)."""
    r = Result()
    keys = set(defined)
    marbl = "MARBL" in keys

    def say(key, text):
        r.lines.append(f"{key:24s} {text}")

    for key, s in SWITCHES.items():
        on = key in keys
        r.set(s.group, s.name, on)
        say(key, f"{'defined' if on else 'not defined'}: {s.group.upper()} {s.name} = {_fmt(on)}")
    for key, s in MARBL_SWITCHES.items():
        if not marbl:
            continue
        on = key in keys
        r.set(s.group, s.name, on)
        say(key, f"{'defined' if on else 'not defined'}: {s.group.upper()} {s.name} = {_fmt(on)}")
    for key, p in PARTNERS.items():
        if key in keys:
            for name in p.names:
                value = _nml_get(nml, p.group, name)
                for old in p.old_names:
                    if value is None and _nml_get(nml, p.group, old) is not None:
                        value = _nml_get(nml, p.group, old)
                        r.remove.setdefault(p.group, []).append(old)
                        say(key, f"{p.group.upper()} {old} is now named {name}")
                if value is None:
                    say(key, f"defined: the namelist does not set {p.group.upper()} {name}, whose "
                        "default is .false.")
                    r.warnings.append(f"{key} was defined, but the namelist does not set {p.group.upper()} "
                                      f"{name}: set it to .true. if the case used the feature")
                else:
                    say(key, f"defined: {p.group.upper()} {name} = {_fmt(value)}, as the namelist had it")
                    r.set(p.group, name, bool(value))
        else:
            for name in p.names:
                r.set(p.group, name, False)
            for old in p.old_names:
                if _nml_get(nml, p.group, old) is not None:
                    r.remove.setdefault(p.group, []).append(old)
            say(key, f"not defined: {p.group.upper()} {' and '.join(n + ' = .false.' for n in p.names)}")
    for key, b in BUILD_OPTIONS.items():
        on = key in keys
        r.set(b.group, b.name, on)
        if on:
            r.build_options.append(b.option)
            say(key, f"defined: build with make {b.option}, and {b.group.upper()} {b.name} = .true.")
        else:
            say(key, f"not defined: {b.group.upper()} {b.name} = .false.")

    # The equation of state
    eos = "nonlinear" if "NONLIN_EOS" in keys else "linear"
    r.set("numerics_settings", "eos", eos)
    say("NONLIN_EOS", f"{'defined' if eos == 'nonlinear' else 'not defined'}: NUMERICS_SETTINGS eos = '{eos}'")
    if eos == "linear" and _nml_get(nml, "lin_rho_eos_settings", "tcoef") is None:
        r.warnings.append("eos = 'linear' needs the group LIN_RHO_EOS_SETTINGS (Tcoef, T0, Scoef, S0), "
                          "which the namelist does not have")

    # The surface forcing
    ana = sorted(k for k in ("ANA_SMFLUX", "ANA_STFLUX", "ANA_SSFLUX", "ANA_SRFLUX") if k in keys)
    if ana:
        frc = "none"
        if len(ana) < 4:
            r.warnings.append(f"only {', '.join(ana)} of the four ANA_*FLUX keys were defined: "
                              "surf_frc_type = 'none' sets all surface fluxes to zero")
    elif "BULK_FRC" in keys:
        frc = "bulk"
    else:
        frc = "flux"
    r.set("surf_frc_settings", "surf_frc_type", frc)
    say("BULK_FRC, ANA_*FLUX", f"SURF_FRC_SETTINGS surf_frc_type = '{frc}'")

    # The open-boundary schemes
    if "OBC_M2FLATHER" in keys and "OBC_M2SPECIFIED" in keys:
        r.errors.append("OBC_M2FLATHER and OBC_M2SPECIFIED are both defined; choose one obc_m2")
    m2 = "flather" if "OBC_M2FLATHER" in keys else "specified" if "OBC_M2SPECIFIED" in keys else "gradient"
    m3 = "orlanski" if "OBC_M3ORLANSKI" in keys else "gradient"
    tt = "orlanski" if "OBC_TORLANSKI" in keys else "gradient"
    if "OBC_RAD_NORMAL" in keys and "OBC_RAD_NPO" in keys:
        r.errors.append("OBC_RAD_NORMAL and OBC_RAD_NPO are both defined; choose one obc_rad")
    rad = "normal" if "OBC_RAD_NORMAL" in keys else "npo" if "OBC_RAD_NPO" in keys else "oblique"
    for name, value in (("obc_m2", m2), ("obc_m3", m3), ("obc_t", tt), ("obc_rad", rad)):
        r.set("open_boundary_settings", name, value)
    say("OBC_M2*, M3*, T*, RAD*", f"OPEN_BOUNDARY_SETTINGS obc_m2 = '{m2}', obc_m3 = '{m3}', "
        f"obc_t = '{tt}', obc_rad = '{rad}'")

    # The sponge profile
    profile = "cosine" if "PACIFIC" in keys else "linear"
    r.set("v_sponge_settings", "sponge_profile", profile)
    say("PACIFIC", f"V_SPONGE_SETTINGS sponge_profile = '{profile}'")

    # Lateral viscosity and diffusion
    if "UV_VIS2" not in keys:
        r.set("lateral_visc_settings", "visc2", 0.0)
        say("UV_VIS2", "not defined: LATERAL_VISC_SETTINGS visc2 = 0.0 (the boundary sponge still acts)")
    else:
        say("UV_VIS2", "defined: LATERAL_VISC_SETTINGS visc2 as the namelist has it")
    if "TS_DIF2" not in keys:
        tnu2 = _nml_get(nml, "tracer_diff2", "tnu2")
        if tnu2 is None:
            say("TS_DIF2", "not defined: the namelist sets no tnu2, whose default is 0")
        else:
            n = len(tnu2) if isinstance(tnu2, list) else 1
            r.set("tracer_diff2", "tnu2", [0.0] * n if n > 1 else 0.0)
            say("TS_DIF2", "not defined: TRACER_DIFF2 tnu2 = 0 for every tracer (the boundary sponge still acts)")
    else:
        say("TS_DIF2", "defined: TRACER_DIFF2 tnu2 as the namelist has it")

    # CDR_LITE tracers
    if "CDR_LITE" not in keys:
        for name in ("nt_cdr_oae", "nt_cdr_dor"):
            r.set("param_settings", name, 0)
        say("CDR_LITE", "not defined: PARAM_SETTINGS nt_cdr_oae = 0, nt_cdr_dor = 0")
    else:
        oae = _nml_get(nml, "param_settings", "nt_cdr_oae") or 0
        dor = _nml_get(nml, "param_settings", "nt_cdr_dor") or 0
        if not (oae or dor):
            r.warnings.append("CDR_LITE was defined, but PARAM_SETTINGS nt_cdr_oae and nt_cdr_dor are 0: "
                              "the CDR_LITE tracers are on only when one of them is above 0")
        say("CDR_LITE", "defined: PARAM_SETTINGS nt_cdr_oae and nt_cdr_dor as the namelist has them")

    # MARBL diagnostics
    if marbl and "MARBL_DIAGS" not in keys:
        for name in ("wrt_bgc_dia_his", "wrt_bgc_dia_avg"):
            r.set("bgc_settings", name, False)
        say("MARBL_DIAGS", "not defined: BGC_SETTINGS wrt_bgc_dia_his = wrt_bgc_dia_avg = .false.")
    elif marbl:
        say("MARBL_DIAGS", "defined: BGC_SETTINGS wrt_bgc_dia_his and wrt_bgc_dia_avg as the namelist has them")

    # Combinations the namelist checks
    if "ANA_VMIX" in keys and "LMD_MIXING" in keys:
        r.errors.append("ANA_VMIX and LMD_MIXING are both defined: ana_vmix needs lmd_mixing = .false.")

    # A case newer than release 0.16.0: its namelist already has settings that replaced keys
    # (the gated switches, the viscosity and diffusion coefficients, the CDR_LITE counts and
    # the BGC diagnostics switches were namelist keys at 0.16.0 already), or its cppdefs.opt
    # has none of the keys every case had then
    old_names = ({(p.group, n) for p in PARTNERS.values() for n in p.names}
                 | {("lateral_visc_settings", "visc2"), ("tracer_diff2", "tnu2"),
                    ("param_settings", "nt_cdr_oae"), ("param_settings", "nt_cdr_dor"),
                    ("bgc_settings", "wrt_bgc_dia_his"), ("bgc_settings", "wrt_bgc_dia_avg")})
    newer = sorted(f"{g.upper()} {n}" for g, vals in r.settings.items() for n in vals
                   if (g, n) not in old_names and _nml_get(nml, g, n) is not None)
    if newer:
        r.errors.append("the namelist already has settings that replaced cpp keys (" + ", ".join(newer)
                        + "): it was written for a ROMS newer than release 0.16.0, whose cppdefs.opt no "
                        "longer decided them. If so, do not convert: delete cppdefs.opt (the namelist "
                        "already holds the settings, and the defaults apply to the rest).")
    if not (keys & CORE_KEYS):
        r.errors.append("the cppdefs.opt defines none of " + ", ".join(sorted(CORE_KEYS)) + ", which every "
                        "case of release 0.16.0 had: it looks like the file of a later ROMS, whose keys had "
                        "already become settings. Converting it would switch these features off. If so, "
                        "delete cppdefs.opt instead.")

    # Keys with nothing to set, retired keys, and the rest
    for key in sorted(keys):
        if key in NOOPS:
            say(key, f"defined: nothing to set now ({NOOPS[key].reason})")
        elif key in RETIRED:
            r.errors.append(f"{key} was retired ({RETIRED[key].reason}); a build can no longer have it")
        elif key not in FORMER_KEYS | STILL_DEFINED:
            r.warnings.append(f"{key} is not a ROMS key: it had no effect on ROMS's own code (if the "
                              "case's own files test it, they need changing)")
    return r


def write_namelist(src, dst, result):
    """Patch `src` with the result's settings into `dst`, keeping comments and layout, and
    drop the old names of renamed switches."""
    try:
        import f90nml
    except ImportError:
        sys.exit("convert_cppdefs.py needs the Python package f90nml (conda install -c conda-forge f90nml)")
    f90nml.patch(str(src), result.settings, str(dst))
    if result.remove:
        text = dst.read_text()
        for group, names in result.remove.items():
            for name in names:
                pat = re.compile(r"(?ims)(^\s*&" + re.escape(group) + r"\b.*?)(^\s*" + re.escape(name)
                                 + r"\s*=[^\n]*\n)(.*?^\s*/)")
                text = pat.sub(lambda m: m.group(1) + m.group(3), text, count=1)
        dst.write_text(text)


# ---------------------------------------------------------------------------------------
# Checking a case directory
# ---------------------------------------------------------------------------------------

_TESTS = re.compile(r"^\s*#\s*(if|ifdef|ifndef|elif|define|undef)\b(.*)$")
_IDENT = re.compile(r"[A-Za-z_]\w*")


def check_case(case_dir):
    """Problems that stop the build of the case in `case_dir`: an old cppdefs.opt, and
    former cpp keys in the case's own files (which the case Makefile copies over src/)."""
    problems = []
    here = Path(__file__).resolve()
    if (case_dir / "cppdefs.opt").exists():
        problems.append(
            "cppdefs.opt is no longer used: ROMS has no cpp keys now. Convert it into namelist "
            f"settings with\n    {here} cppdefs.opt <your namelist>\nthen use the new "
            "namelist it writes, and delete cppdefs.opt.")
    files = sorted(p for pat in ("*.h", "*.F", "*.F90") for p in case_dir.glob(pat) if p.is_file())
    for p in files:
        try:
            lines = p.read_text(errors="replace").splitlines()
        except OSError:
            continue
        for n, line in enumerate(lines, 1):
            if re.match(r'^\s*#\s*include\s*"cppdefs\.opt"', line):
                problems.append(f'{p.name}:{n}: #include "cppdefs.opt": there is no cppdefs.opt now; '
                                'include "set_global_definitions.h" instead')
                continue
            m = _TESTS.match(line)
            if not m:
                continue
            body = re.sub(r"/\*.*?\*/", " ", m.group(2))
            for name in dict.fromkeys(_IDENT.findall(body)):
                if name in FORMER_KEYS:
                    problems.append(f"{p.name}:{n}: '{line.strip()}' uses {name}, which is never "
                                    f"defined now: {replacement_hint(name)}")
    mk = case_dir / "Makedefs.inc"
    if mk.is_file():
        for n, line in enumerate(mk.read_text(errors="replace").splitlines(), 1):
            for name in re.findall(r"-D\s*([A-Za-z_]\w*)", line.split("#")[0]):
                if name in FORMER_KEYS:
                    problems.append(f"Makedefs.inc:{n}: -D{name}: {name} is not a cpp key now: "
                                    f"{replacement_hint(name)}")
    return problems


# ---------------------------------------------------------------------------------------


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cppdefs", nargs="?", type=Path, help="the case's old cppdefs.opt")
    ap.add_argument("namelist", nargs="?", type=Path, help="the case's namelist")
    ap.add_argument("-o", "--output", type=Path, help="the new namelist (default: <namelist>_converted.nml)")
    ap.add_argument("--force", action="store_true",
                    help="write the new namelist even if a key cannot be converted")
    ap.add_argument("--overwrite", action="store_true", help="replace an existing output file")
    ap.add_argument("--check-case", type=Path, metavar="DIR",
                    help="check a case directory before a build (used by the case Makefiles)")
    a = ap.parse_args(argv)

    if a.check_case is not None:
        problems = check_case(a.check_case)
        for p in problems:
            print(f"ERROR: {p}", file=sys.stderr)
        return 1 if problems else 0

    if a.cppdefs is None or a.namelist is None:
        ap.error("give the old cppdefs.opt and the namelist (or --check-case DIR)")
    out = a.output or a.namelist.with_name(a.namelist.stem + "_converted.nml")
    if out.resolve() in (a.namelist.resolve(), a.cppdefs.resolve()):
        ap.error("the output must be a new file, not one of the inputs")
    if out.exists() and not a.overwrite:
        ap.error(f"{out} exists; give another -o, or --overwrite")

    warnings = []
    defined = read_cppdefs(a.cppdefs, warnings.append)
    try:
        import f90nml
    except ImportError:
        sys.exit("convert_cppdefs.py needs the Python package f90nml (conda install -c conda-forge f90nml)")
    nml = f90nml.read(str(a.namelist))
    result = convert(defined, nml)
    result.warnings[:0] = warnings

    print(f"Keys of {a.cppdefs} and the settings that replace them:")
    for line in result.lines:
        print("  " + line)
    for w in result.warnings:
        print(f"WARNING: {w}")
    for e in result.errors:
        print(f"ERROR: {e}", file=sys.stderr)
    if result.errors and not a.force:
        print("No namelist written: fix the errors above, or give --force.", file=sys.stderr)
        return 1
    write_namelist(a.namelist, out, result)
    print(f"Wrote {out}.")
    opts = " ".join(result.build_options)
    print(f"Build with: make{(' ' + opts) if opts else ''}   (and delete cppdefs.opt from the case directory)")
    return 1 if result.errors else 0


if __name__ == "__main__":
    sys.exit(main())
