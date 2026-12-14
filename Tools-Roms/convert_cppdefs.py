#!/usr/bin/env python3
"""Convert an old case's cppdefs.opt into namelist settings, and check a case directory.

ROMS no longer has cpp keys: every key of cppdefs.opt was turned into a namelist setting
or a build option, or was retired with its code. This script carries a case over.

Convert (needs the Python package f90nml):

    convert_cppdefs.py cppdefs.opt namelist.nml [-o new.nml] [--since REF] [--force]

reads the case's old cppdefs.opt and its namelist, and writes a new namelist (by default
<namelist>_converted.nml, never over the input) in which every setting that replaced a key
is set as the old build had it. That includes settings whose default is .true. for a key
the case did not define (for example eos = 'linear' without NONLIN_EOS, lmd_mixing = .false.
without LMD_MIXING). Comments and the other values of the namelist are kept. It reports each
key and what it became, and the build options to use (make MARBL=yes, make PIO=yes). A key
whose feature was retired stops the conversion (exit 1, no file written) unless --force.

By default the case is one of release 0.16.0 or earlier, on which every key decided and a
key missing from cppdefs.opt meant "off". A case set up on a later ROMS, between 0.16.0 and
#521, had some keys converted already: give that ROMS with --since, as a ucla-roms pull
request number (#513) or a commit, and only the keys converted after it are converted (the
table PRS below lists, for each pull request, the keys it converted or retired). Every
commit of main between 0.16.0 and #521 is in the table; another commit is placed by git
ancestry when the converter runs in a ucla-roms checkout, and must come after #521 (or
before 0.16.0): one from a pull-request branch is refused, and a pull request number asked
for instead. Without --since, a namelist that already holds settings that replaced keys stops
the conversion, asking for --since; so does a key defined that ROMS no longer accepted on
the --since version. When nothing is left to convert, the converter says that cppdefs.opt
can be deleted.

Besides the keys, release 0.17 moved and renamed namelist keys between groups (the boundary
settings into BOUNDARY_SETTINGS, the surface restoring switches and rates into
SURFACE_RESTORING_SETTINGS, the equation of state into EOS_SETTINGS, reference_date and
code_check_mode into TIME_STEPPING, visc2, tnu2 and gamma2 into HORIZONTAL_MIXING_SETTINGS, and
so on; the table MOVES
below has every one), and replaced some keys by one value (cdr_forcing_type, vmix_scheme,
v_sponge = 0 for use_boundary_sponge = .false.). The conversion applies that migration to the
namelist after the cpp keys. It goes by what is in the namelist, not by the version it came
from, so it serves a namelist of 0.16.0 and one written for a later main alike, and does
nothing for a key that is not there. Each key moves with its value and its comment; a group
that is needed is created where the first old group it replaces was, and an old group left
empty is deleted. When a key's new place holds a value already, the new value is kept and the
old key dropped: a warning if the values agree, an error if they differ (nothing is written
unless --force). A namelist that sets two cdr_forcing flags, or lmd_mixing and ana_vmix both
.true., is an error as well (ROMS refused it). The cpp-key tables write the new names
directly; a key that cppdefs.opt decided replaces the namelist's old setting.

A case without cppdefs.opt (set up after #521) may still have an older namelist:

    convert_cppdefs.py --namelist-only NAMELIST [-o new.nml] [--force]

runs only the migration, writes <NAMELIST>_converted.nml (never over the input), and prints
each move; when nothing in the namelist is old it says "Nothing to convert" and writes no file.
The group TIDES_SETTINGS (read by the GPU model only) is renamed TIDAL_FRC_SETTINGS the same way.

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
# A key that is a make option now, plus the run-time switch that goes with it (none: group
# and name are None, the build alone decides).
BuildOption = namedtuple("BuildOption", "option group name", defaults=(None, None))
# Defining the key has no effect now; nothing to set.
Noop = namedtuple("Noop", "reason")
# The key's feature was removed: the conversion cannot reproduce the old build.
Retired = namedtuple("Retired", "reason")


SWITCHES = {
    "SFLX_CORR": Switch("surface_restoring_settings", "restore_sss"),
    "QCORRECTION": Switch("surface_restoring_settings", "restore_sst"),
    "CFLX_CORR": Switch("surface_restoring_settings", "restore_dic_alk"),
    "OBC_WEST": Switch("boundary_settings", "obc_west"),
    "OBC_EAST": Switch("boundary_settings", "obc_east"),
    "OBC_SOUTH": Switch("boundary_settings", "obc_south"),
    "OBC_NORTH": Switch("boundary_settings", "obc_north"),
    "M3_FRC_BRY": Switch("boundary_settings", "use_m3_boundary_data"),
    "T_FRC_BRY": Switch("boundary_settings", "use_t_boundary_data"),
    "EW_PERIODIC": Switch("boundary_settings", "ew_periodic"),
    "NS_PERIODIC": Switch("boundary_settings", "ns_periodic"),
    "ANA_GRID": Switch("grid_settings", "ana_grid"),
    "ANA_INITIAL": Switch("initial_conditions", "ana_initial"),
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
    "LMD_KPP": Switch("vertical_mixing_settings", "lmd_kpp"),
    "LMD_BKPP": Switch("vertical_mixing_settings", "lmd_bkpp"),
    "LMD_NONLOCAL": Switch("vertical_mixing_settings", "lmd_nonlocal"),
    "LMD_RIMIX": Switch("vertical_mixing_settings", "lmd_rimix"),
    "LMD_CONVEC": Switch("vertical_mixing_settings", "lmd_convec"),
}

# These are settings of a MARBL case only, so they are written only for one
MARBL_SWITCHES = {
    "PCO2AIR_FORCING": Switch("marbl_biogeochemistry_settings", "use_xco2air_forcing"),
    "NOX_FORCING": Switch("marbl_biogeochemistry_settings", "use_nox_forcing"),
    "NHY_FORCING": Switch("marbl_biogeochemistry_settings", "use_nhy_forcing"),
}

PARTNERS = {
    "SPONGE_TUNE": Partner("sponge_tune_settings", ("apply_sponge_tune",), ("ub_tune",)),
    "DIAGNOSTICS": Partner("diagnostics_settings", ("diag_uv", "diag_trc"), ()),
    "CDR_FORCING": Partner("cdr_frc_settings", ("cdr_source",), ()),
    "UPSCALING": Partner("upscale_settings", ("do_upscale",), ()),
}

BUILD_OPTIONS = {
    "MARBL": BuildOption("MARBL=yes", "marbl_biogeochemistry_settings", "use_marbl"),
    "PARALLEL_IO": BuildOption("PIO=yes"),
}

# Keys handled by special rules in convert() (several keys behind one setting)
SPECIAL = {
    "NONLIN_EOS", "BULK_FRC", "ANA_SMFLUX", "ANA_STFLUX", "ANA_SSFLUX", "ANA_SRFLUX",
    "OBC_M2FLATHER", "OBC_M2SPECIFIED", "OBC_M3ORLANSKI", "OBC_TORLANSKI",
    "OBC_RAD_NORMAL", "OBC_RAD_NPO", "PACIFIC", "UV_VIS2", "TS_DIF2", "CDR_LITE",
    "MARBL_DIAGS", "SPONGE", "LMD_MIXING", "ANA_VMIX",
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


# ---------------------------------------------------------------------------------------
# When each key stopped being a key
# ---------------------------------------------------------------------------------------

# Release 0.16.0, the last release with cpp keys
RELEASE_0_16_0 = ("0.16.0", "f83d2ef6cbb0f7391e17dc6eda54673032859db1")

# Keys renamed or retired before 0.16.0: no build of 0.16.0 or later could have them
BEFORE_0_16_0 = ("CDR_TRACER",)

# Defining these never stopped a build, and has done nothing since #478: harmless on any version
HARMLESS = {"SOLVE3D", "TIDES", "EXACT_RESTART", "CORR_COUPLED_MODE", "EXTRAP_BAR_FLUXES",
            "IMPLCT_NO_SLIP_BTTM_BC", "VAR_RHO_2D", "SEA_ICE_NOFLUX", "PARALLEL_FILES",
            "EXCHANGE", "MPI_SILENT_MODE", "MPI", "DBLEPREC"}

# The pull requests to ucla-roms since 0.16.0, in merge order, per branch: (PR number, the
# branch's squash-merge commit, the keys it converted into settings or retired). From the
# merge on, ROMS stopped the build on each of these keys, so a case set up after it has
# the key's setting in its namelist (or its default) and the key no longer in cppdefs.opt.
# Every PR of the branch is listed, so that any of them can be given to --since; most
# have no keys. #521 removed cppdefs.opt itself. The dev branch's PRs are added here by
# the dev version of this file.
PRS = {
    "main": (
        (475, "8f690674a3e33a002e1f8b4591782cc6c69d6de1", ()),
        (476, "bf7b5f4d7c91b2bf58168f3166c653ee2c26dcdf", ()),
        (478, "e283da4d435312b0b20062a6858e279ca08e973a",
         ("TS_DIF4", "EASTERN_WALL", "WESTERN_WALL", "NORTHERN_WALL", "SOUTHERN_WALL", "MY25_MIXING",
          "NON_TRADITIONAL", "DIURNAL_SRFLUX", "ALLOW_SINGLE_BLOCK_MODE", "PRINT_TILE_RANGES",
          "BIO_1ST_USTREAM_TEST", "AKIMA_V", "BBL", "OBC_M2ORLANSKI", "OBC_M3SPECIFIED",
          "OBC_TSPECIFIED", "ANA_BRY", "TAU_CORRECTION", "TR", "ISWAKE_XXX", "BULK_DIFFERENCE",
          "INT_AT_W_POINTS", "BIOLOGY_BEC2", "BEC2_DIAG", "DAILYPAR_BEC", "DAILYPAR_PHOTOINHIBITION",
          "NO3_RESTORE", "Ncycle_SY", "TDEP_REMIN")),
        (479, "a98cbe46dfa1556cc8e97de7705d16a126f8da64", ("NHMG",)),
        (484, "87b6e403555349ed6220ec8e7ca639e0b4e3d751",
         ("SFLX_CORR", "QCORRECTION", "CFLX_CORR", "UV_VIS2", "TS_DIF2", "SPONGE")),
        (486, "1438200db1b89a98dd00d4d123e2c10e32569f9f",
         ("SPONGE_TUNE", "DIAGNOSTICS", "CDR_FORCING", "CDR_LITE", "UPSCALING")),
        (488, "1f80efdf217c8bef1a158176833b5e305ce088c8", ()),
        (489, "7c529f472238e80ce90e72188c9f2a9d671d5513",
         ("MARBL_DIAGS", "PCO2AIR_FORCING", "NOX_FORCING", "NHY_FORCING")),
        (492, "f1f22f42ca5212371128ec1104e72908b15b6e06", ()),
        (495, "018a971776950037198a10bb522728ca19b2395e",
         ("LEGACY_ORLANSKI", "OBC_Z2ORLANSKI", "OBC_WSPECIFIED", "W_FRC_BRY", "OBC_WEST", "OBC_EAST",
          "OBC_SOUTH", "OBC_NORTH", "OBC_M2FLATHER", "OBC_M2SPECIFIED", "OBC_M3ORLANSKI",
          "OBC_TORLANSKI", "OBC_RAD_NORMAL", "OBC_RAD_NPO", "M3_FRC_BRY", "T_FRC_BRY", "M2_FRC_BRY",
          "Z_FRC_BRY")),
        (497, "0b3df786ca8401747c62bf03024c38fff05ee96e", ("EW_PERIODIC", "NS_PERIODIC")),
        (499, "5e3167eea1558e319787da740ee19664885a1669",
         ("BULK_FRC", "ANA_SMFLUX", "ANA_STFLUX", "ANA_SSFLUX", "ANA_SRFLUX")),
        (501, "7f35c876e2bbcb208e976a20a551af85ed6b1b42",
         ("ANA_GRID", "ANA_INITIAL", "ANA_VMIX", "ANA_PIPES", "ANA_RIVER_USWC", "FILAMENT_IDEAL",
          "CONST_TRACERS", "PACIFIC", "LINEAR_DRAG_ONLY")),
        (503, "971d556110135d223a1fac0bc337cc4fd1e84d32", ("SALINITY", "MPI_MASKING")),
        (505, "7d07af7970f0cd1d5060015600aa2659a0455560", ("MARBL",)),
        (507, "36abfd6fba7cb6a72cdcaedda1917b108dcea167", ()),
        (509, "2ab419a7e8ad13611ff2905fb819eeeb04fd9bf3", ("PARALLEL_IO",)),
        (511, "bad2575e4f34bfb159a2cfa597881b636053dcf0",
         ("ADV_ISONEUTRAL", "UPSTREAM_TS_LAND_CURV", "PARABOLIC_SPLINES", "AKIMA", "MERGE_OVERLAP",
          "LMD_DDMIX", "DIAGNOSTICS_NHMG", "NHMGDIAG")),
        (513, "4227b0722a310accc767242f9c1775beed2c4949", ("NONLIN_EOS", "SPLIT_EOS")),
        (515, "e20ebfa97e4478ec37d6be3e997ba244bda87911",
         ("LMD_MIXING", "LMD_KPP", "LMD_BKPP", "LMD_NONLOCAL", "LMD_RIMIX", "LMD_CONVEC")),
        (517, "1d26b88ea36fc51cd04b242841ec4729e1d00505", ("UV_ADV", "UV_COR", "CURVGRID", "SPHERICAL")),
        (519, "b9d83b24c267d50905165192a4690d43d5fe9e09", ("MASKING",)),
        (521, "1e88748a4570cb56ff1263f71aa40ea58222b2b1", ("NEUMANN_UV",)),   # and cppdefs.opt itself
    ),
}
BRANCH = "main"

Since = namedtuple("Since", "label pos given")   # pos: index into PRS[BRANCH]; -1 is 0.16.0


def key_pr():
    """The PR of the branch that converted or retired each key: key -> (index, PR number)."""
    return {k: (i, n) for i, (n, _, ks) in enumerate(PRS[BRANCH]) for k in ks}


def _git(repo, *args):
    import subprocess
    try:
        p = subprocess.run(["git", "-C", str(repo), *args], capture_output=True, text=True)
    except OSError:
        return None
    return p


def resolve_since(value, repo=None):
    """--since as a Since, or a message saying why it cannot be placed. `value` is 0.16.0, a
    PR number (#513 or 513) of the branch, or a commit (full or short SHA), placed among the
    branch's PRs by the table or, in a ucla-roms checkout `repo`, by ancestry."""
    table = PRS[BRANCH]
    v = value.strip()
    if v.lstrip("v") == RELEASE_0_16_0[0]:
        return Since("release 0.16.0", -1, True), None
    m = re.fullmatch(r"#?(\d{1,4})", v)
    if m:
        n = int(m.group(1))
        for i, (num, _, _) in enumerate(table):
            if num == n:
                return Since(f"#{n}", i, True), None
        return None, (f"--since {value}: #{n} is not a pull request of ucla-roms {BRANCH} since 0.16.0 that "
                      f"this converter knows ({', '.join('#' + str(t[0]) for t in table)}); give the "
                      "commit your case was set up on instead")
    if not re.fullmatch(r"[0-9a-fA-F]{7,40}", v):
        return None, (f"--since {value}: give 0.16.0, a pull request number such as #513, or a "
                      "commit (a SHA of at least 7 characters)")
    sha = v.lower()
    if RELEASE_0_16_0[1].startswith(sha):
        return Since("release 0.16.0", -1, True), None
    for i, (num, commit, _) in enumerate(table):
        if commit.startswith(sha):
            return Since(f"#{num} ({commit[:8]})", i, True), None
    # A commit not in the table: place it by ancestry in a ucla-roms checkout
    ask = (f"--since {value}: commit {sha[:12]} is not in this converter's table of ucla-roms {BRANCH} "
           "pull requests, and it cannot be placed among them here")
    if repo is None:
        return None, ask + " (run the converter from a ucla-roms git checkout); give the number of the " \
                           "last pull request your case's ROMS included instead"
    p = _git(repo, "rev-parse", "--verify", "--quiet", sha + "^{commit}")
    if p is None or p.returncode != 0:
        return None, ask + f" ({repo} has no such commit); give the number of the last pull request " \
                           "your case's ROMS included instead"
    full = p.stdout.strip()
    def ancestor(a, b):
        q = _git(repo, "merge-base", "--is-ancestor", a, b)
        return q is not None and q.returncode == 0
    # Where the branch's table starts: the parent of its first pull request (0.16.0 on main;
    # dev's history does not contain 0.16.0)
    start = table[0][1] + "^"
    start_label = "0.16.0" if BRANCH == "main" else f"#{table[0][0]}'s base"
    if ancestor(full, start):
        return Since(f"{full[:8]} (before {start_label})", -1, True), None
    if not ancestor(start, full):
        return None, ask + f" (it is not on ucla-roms {BRANCH} after {start_label}); give the number of the " \
                           "last pull request your case's ROMS included instead"
    pos = -1
    for i, (_, commit, _) in enumerate(table):
        if ancestor(commit, full):
            pos = i
    if pos < len(table) - 1:
        # Every commit of the branch from 0.16.0 to the last pull request of the table is in
        # the table (squash merges), so this one is from a pull-request branch: its own pull
        # request's keys may already have become settings, which placing it after its base
        # would miss.
        after = f"#{table[pos][0]}" if pos >= 0 else start_label
        return None, (f"--since {value}: commit {full[:12]} is not on ucla-roms {BRANCH}: it comes after "
                      f"{after} on a pull-request branch, where some keys of that pull request may "
                      "already have been settings. Give a pull request number instead: the one whose "
                      "branch the case's ROMS was built from if it had that pull request's changes, "
                      f"else {after}")
    label = f"{full[:8]} (after #{table[pos][0]})" if pos >= 0 else f"{full[:8]} (after 0.16.0)"
    return Since(label, pos, True), None


def replacement_hint(key):
    """One line saying what replaced a former key."""
    if key == "MASKING":
        return ("land masking is always on: delete the #ifdef MASKING and #endif lines "
                "(and any #else branch) and keep the code inside")
    if key == "SALINITY":
        return "use if (salinity) (PARAM_SETTINGS salinity) instead of #ifdef SALINITY"
    if key in ("LMD_MIXING", "ANA_VMIX"):
        return "it is vmix_scheme in VERTICAL_MIXING_SETTINGS now ('lmd', 'background' or 'analytical')"
    if key == "SPONGE":
        return "the sponge is off when v_sponge = 0 and v_sponge_trc = 0 in V_SPONGE_SETTINGS"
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
# Namelist vocabulary of release 0.17: keys that moved to another group or got another name
# ---------------------------------------------------------------------------------------

# One row per key: (old group, old key) became (new group, new key), value and comment kept.
# The migration stage looks for each old key in the namelist, whatever ROMS wrote it (0.16.0,
# or a main between 0.16.0 and 0.17, which may hold intermediate names), and does nothing
# for a key that is not there. src/namelist_scan_mod.F90 (table `retired`) lists the same
# old keys, so that ROMS stops on them; a test compares the two.
Move = namedtuple("Move", "old_group old_key new_group new_key")


def _rows(old_group, new_group, keys):
    """Rows for keys that keep their name; a key given as (old, new) is renamed."""
    return [Move(old_group, k if isinstance(k, str) else k[0], new_group, k if isinstance(k, str) else k[1])
            for k in keys]


MOVES = (
    _rows("periodic_settings", "boundary_settings", ["ew_periodic", "ns_periodic"])
    + _rows("open_boundary_settings", "boundary_settings",
            ["obc_west", "obc_east", "obc_south", "obc_north", "obc_m2", "obc_m3", "obc_t", "obc_rad",
             "use_m3_boundary_data", "use_t_boundary_data"])
    + _rows("ubind_settings", "boundary_settings", ["ubind"])
    + _rows("surf_frc_settings", "surface_restoring_settings",
            [("sflx_corr", "restore_sss"), ("qcorrection", "restore_sst"), ("cflx_corr", "restore_dic_alk")])
    + _rows("sss_correction", "surface_restoring_settings", ["dSSSdt"])
    + _rows("sst_correction", "surface_restoring_settings", ["dSSTdt"])
    + _rows("dic_alk_correction", "surface_restoring_settings", ["dCdt"])
    + _rows("numerics_settings", "eos_settings", ["eos"])
    + _rows("rho0_settings", "eos_settings", ["rho0"])
    + _rows("lin_rho_eos_settings", "eos_settings", ["Tcoef", "T0", "Scoef", "S0"])
    + _rows("bgc_settings", "marbl_biogeochemistry_settings",
            ["use_xco2air_forcing", "use_nox_forcing", "use_nhy_forcing", "xco2air_default", "interp_bgc_frc"])
    + _rows("bgc_settings", "bgc_settings",
            [("output_period_bgc_his_dia", "output_period_bgc_dia_his"),
             ("nrpf_bgc_his_dia", "nrpf_bgc_dia_his"),
             ("output_period_bgc_avg_dia", "output_period_bgc_dia_avg"),
             ("nrpf_bgc_avg_dia", "nrpf_bgc_dia_avg")])
    + _rows("upscale_settings", "upscale_settings",
            [("output_period_uscl", "output_period_upscale"), ("nrpf_uscl", "nrpf_upscale")])
    + _rows("sponge_tune_settings", "sponge_tune_settings", [("ub_tune", "apply_sponge_tune")])
    + _rows("reference_date_settings", "time_stepping", ["reference_date"])
    + _rows("stdout_diag_settings", "time_stepping", ["code_check_mode"])
    + _rows("lateral_visc_settings", "horizontal_mixing_settings", ["visc2"])
    + _rows("tracer_diff2", "horizontal_mixing_settings", ["tnu2"])
    + _rows("gamma2_settings", "horizontal_mixing_settings", ["gamma2"])
)

# A group that took a new name whole: every key of it moves, whatever it is called
GROUP_RENAMES = {"tides_settings": "tidal_frc_settings"}   # TIDES_SETTINGS is read by the GPU model only

# The groups that are gone: one that a migration left without a setting is deleted
RETIRED_GROUPS = {"periodic_settings", "open_boundary_settings", "ubind_settings", "sss_correction",
                  "sst_correction", "dic_alk_correction", "rho0_settings", "lin_rho_eos_settings",
                  "tides_settings", "reference_date_settings", "stdout_diag_settings",
                  "lateral_visc_settings", "tracer_diff2", "gamma2_settings"}

# Settings that became one value (see _migrate_value_maps): the old keys, which ROMS stops on
VALUE_MAP_KEYS = (
    ("cdr_frc_settings", "cdr_forcing_parameterized"), ("cdr_frc_settings", "cdr_forcing_depth_profiles"),
    ("cdr_frc_settings", "cdr_forcing_3d"), ("vertical_mixing_settings", "lmd_mixing"),
    ("vertical_mixing_settings", "ana_vmix"), ("v_sponge_settings", "use_boundary_sponge"),
    ("pio_settings", "parallel_io"),
)

CDR_FORCING_FLAGS = (("cdr_forcing_parameterized", "parameterized"),
                     ("cdr_forcing_depth_profiles", "depth_profiles"), ("cdr_forcing_3d", "3d"))

# new (group, key) -> the old places a namelist may still hold it in
OLD_LOCATIONS = {}
for _m in MOVES:
    OLD_LOCATIONS.setdefault((_m.new_group, _m.new_key.lower()), []).append((_m.old_group, _m.old_key.lower()))


def old_pairs():
    """What the migration stage retires, for the test that compares it with ROMS: the set of
    (GROUP, KEY) pairs in upper case, and the set of groups retired whole."""
    pairs = {(m.old_group.upper(), m.old_key.upper()) for m in MOVES if (m.old_group, m.old_key) !=
             (m.new_group, m.new_key.lower())}
    pairs |= {(g.upper(), k.upper()) for g, k in VALUE_MAP_KEYS}
    return pairs, {g.upper() for g in RETIRED_GROUPS}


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
        text = re.sub(r"\\[ \t]*\n", " ", text)   # a directive continued with \ on the next line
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
        self.rename = {}          # group -> {old name: new name} of renamed switches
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
    """The value of `name` in `group`, or None; if the namelist does not have it there, the
    value from a place it had before release 0.17 (the input of the conversion is old)."""
    for g, n in [(group, name)] + OLD_LOCATIONS.get((group, name), []):
        try:
            return nml[g][n]
        except (KeyError, TypeError):
            continue
    return None


def _old_flag(nml, name, default):
    """A logical of VERTICAL_MIXING_SETTINGS in an old namelist, with its default."""
    v = _nml_get(nml, "vertical_mixing_settings", name)
    return default if v is None else bool(v)


def convert(defined, nml, since=None):
    """The namelist settings that reproduce an old build with the macros `defined`, for a
    case whose namelist is `nml` (an f90nml Namelist, or a dict of dicts). `since` (a Since)
    is the ROMS the case was set up on: only the keys converted after it are converted; by
    default, release 0.16.0, where every key still decided."""
    r = Result()
    keys = set(defined)
    if since is None:
        since = Since("release 0.16.0", -1, False)
    prs = key_pr()
    # The keys that still decided on the case's ROMS: those converted or retired after it
    active = {k for k, (i, _) in prs.items() if i > since.pos}
    if "MARBL" in active:
        marbl = "MARBL" in keys
    else:   # from #505 on, MARBL is a build option and use_marbl switches it on
        marbl = bool(_nml_get(nml, "marbl_biogeochemistry_settings", "use_marbl"))

    def say(key, text):
        r.lines.append(f"{key:24s} {text}")

    for key, s in SWITCHES.items():
        if key not in active:
            continue
        on = key in keys
        r.set(s.group, s.name, on)
        say(key, f"{'defined' if on else 'not defined'}: {s.group.upper()} {s.name} = {_fmt(on)}")
    # The vertical mixing scheme: the two keys (or, on a ROMS between #501 and #515, the
    # namelist's ana_vmix for ANA_VMIX) became one setting
    if {"LMD_MIXING", "ANA_VMIX"} & active:
        lmd = ("LMD_MIXING" in keys) if "LMD_MIXING" in active else _old_flag(nml, "lmd_mixing", True)
        ana = ("ANA_VMIX" in keys) if "ANA_VMIX" in active else _old_flag(nml, "ana_vmix", False)
        if lmd and ana:
            both = "ANA_VMIX and LMD_MIXING are both defined" if {"ANA_VMIX", "LMD_MIXING"} <= keys else \
                "ana_vmix and lmd_mixing are both .true."
            r.errors.append(f"{both}: ana_vmix needs lmd_mixing = .false.")
        else:
            scheme = "lmd" if lmd else "analytical" if ana else "background"
            r.set("vertical_mixing_settings", "vmix_scheme", scheme)
            say("LMD_MIXING, ANA_VMIX", f"VERTICAL_MIXING_SETTINGS vmix_scheme = '{scheme}'")
    if "LMD_CONVEC" in active and "LMD_CONVEC" in keys and not {"LMD_MIXING", "LMD_RIMIX"} <= keys:
        # lmd_vmix added the convective mixing where the Richardson number of LMD_RIMIX was
        # negative: without LMD_MIXING it never ran, and without LMD_RIMIX that number was
        # never computed. ROMS now stops on lmd_convec without lmd_mixing and lmd_rimix.
        r.set("vertical_mixing_settings", "lmd_convec", False)
        if "LMD_MIXING" in keys:
            r.warnings.append("LMD_CONVEC was defined with LMD_MIXING but without LMD_RIMIX: the old build "
                              "tested a Richardson number it never computed, so its effect is undefined. "
                              "lmd_convec = .false. here; set lmd_rimix and lmd_convec to .true. to keep "
                              "convective mixing")
            say("LMD_CONVEC", "defined without LMD_RIMIX: VERTICAL_MIXING_SETTINGS lmd_convec = .false.")
        else:
            say("LMD_CONVEC", "defined without LMD_MIXING, so it had no effect: VERTICAL_MIXING_SETTINGS "
                "lmd_convec = .false.")
    for key, s in MARBL_SWITCHES.items():
        if not marbl or key not in active:
            continue
        on = key in keys
        r.set(s.group, s.name, on)
        say(key, f"{'defined' if on else 'not defined'}: {s.group.upper()} {s.name} = {_fmt(on)}")
    for key, p in PARTNERS.items():
        if key not in active:
            continue
        if key in keys:
            olds = dict(zip(p.names, p.old_names))
            for name in p.names:
                value = _nml_get(nml, p.group, name)
                old = olds.get(name)
                if old is not None and _nml_get(nml, p.group, old) is not None:
                    r.rename.setdefault(p.group, {})[old] = name   # dropped if name is set too
                    if value is None:
                        value = _nml_get(nml, p.group, old)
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
            for old, name in zip(p.old_names, p.names):
                if _nml_get(nml, p.group, old) is not None:
                    r.rename.setdefault(p.group, {})[old] = name
            say(key, f"not defined: {p.group.upper()} {' and '.join(n + ' = .false.' for n in p.names)}")
    for key, b in BUILD_OPTIONS.items():
        if key not in active:
            continue
        on = key in keys
        if b.name is None:   # no namelist setting: the build decides
            if on:
                r.build_options.append(b.option)
                say(key, f"defined: build with make {b.option} (no namelist setting)")
            else:
                say(key, f"not defined: build without {b.option.split('=')[0]} (the default)")
            continue
        r.set(b.group, b.name, on)
        if on:
            r.build_options.append(b.option)
            say(key, f"defined: build with make {b.option}, and {b.group.upper()} {b.name} = .true.")
        else:
            say(key, f"not defined: {b.group.upper()} {b.name} = .false.")

    # The equation of state
    eos = "nonlinear" if "NONLIN_EOS" in keys else "linear"
    if "NONLIN_EOS" not in active:
        eos = None
    if eos is not None:
        r.set("eos_settings", "eos", eos)
        say("NONLIN_EOS", f"{'defined' if eos == 'nonlinear' else 'not defined'}: EOS_SETTINGS eos = '{eos}'")
    if eos == "linear" and _nml_get(nml, "eos_settings", "tcoef") is None:
        r.warnings.append("eos = 'linear' needs Tcoef, T0, Scoef and S0 in EOS_SETTINGS, "
                          "which the namelist does not have")

    # The surface forcing, as set_forces.F90 of 0.16.0 chose it. With BULK_FRC, set_bulk_frc
    # computed every flux each step, over what ANA_SMFLUX and ANA_SRFLUX had set, and
    # ANA_STFLUX and ANA_SSFLUX were not used. Without BULK_FRC, ANA_SMFLUX skipped
    # set_flux_frc, so every flux was zero (the analytical ones, and the others never set).
    # Without either, set_flux_frc read the fluxes from the forcing files, and then
    # ANA_STFLUX zeroed the heat flux and ANA_SRFLUX (with LMD_KPP) the shortwave radiation;
    # ANA_SSFLUX zeroed a salt flux that set_flux_frc left at zero (it applied E-P as swflx).
    if "BULK_FRC" in active:
        ana = [k for k in ("ANA_SMFLUX", "ANA_STFLUX", "ANA_SSFLUX", "ANA_SRFLUX") if k in keys]
        if "BULK_FRC" in keys:
            frc = "bulk"
            if ana:
                say(", ".join(ana), "defined with BULK_FRC, so it had no effect: the bulk formulae set every "
                    "surface flux")
        elif "ANA_SMFLUX" in keys:
            frc = "none"
        else:
            frc = "flux"
            partial = [k for k in ("ANA_STFLUX", "ANA_SRFLUX") if k in keys
                       and (k != "ANA_SRFLUX" or "LMD_KPP" in keys)]
            if partial:
                zeroed = " and ".join({"ANA_STFLUX": "the heat flux", "ANA_SRFLUX": "the shortwave radiation"}[k]
                                      for k in partial)
                r.errors.append(f"{' and '.join(partial)} without BULK_FRC and ANA_SMFLUX: the old build read "
                                f"the surface fluxes from the forcing files and then set {zeroed} to zero. No "
                                "surf_frc_type does that: use 'flux' with forcing files whose fields are zero "
                                "there, or 'none' (all fluxes zero)")
            idle = [k for k in ana if k not in partial]
            if idle:
                say(", ".join(idle), "defined without BULK_FRC and ANA_SMFLUX, so it had no effect")
        r.set("surf_frc_settings", "surf_frc_type", frc)
        say("BULK_FRC, ANA_*FLUX", f"SURF_FRC_SETTINGS surf_frc_type = '{frc}'")

    # The open-boundary schemes
    obc = "OBC_M2FLATHER" in active
    if obc and "OBC_M2FLATHER" in keys and "OBC_M2SPECIFIED" in keys:
        r.errors.append("OBC_M2FLATHER and OBC_M2SPECIFIED are both defined; choose one obc_m2")
    m2 = "flather" if "OBC_M2FLATHER" in keys else "specified" if "OBC_M2SPECIFIED" in keys else "gradient"
    m3 = "orlanski" if "OBC_M3ORLANSKI" in keys else "gradient"
    tt = "orlanski" if "OBC_TORLANSKI" in keys else "gradient"
    if obc and "OBC_RAD_NORMAL" in keys and "OBC_RAD_NPO" in keys:
        say("OBC_RAD_NPO", "defined with OBC_RAD_NORMAL, so it had no effect (OBC_RAD_NORMAL decided)")
    rad = "normal" if "OBC_RAD_NORMAL" in keys else "npo" if "OBC_RAD_NPO" in keys else "oblique"
    for name, value in (("obc_m2", m2), ("obc_m3", m3), ("obc_t", tt), ("obc_rad", rad)):
        if obc:
            r.set("boundary_settings", name, value)
    if obc:
        say("OBC_M2*, M3*, T*, RAD*", f"BOUNDARY_SETTINGS obc_m2 = '{m2}', obc_m3 = '{m3}', "
        f"obc_t = '{tt}', obc_rad = '{rad}'")

    # The sponge profile
    profile = "cosine" if "PACIFIC" in keys else "linear"
    if "PACIFIC" in active:
        r.set("v_sponge_settings", "sponge_profile", profile)
        say("PACIFIC", f"V_SPONGE_SETTINGS sponge_profile = '{profile}'")

    # Lateral viscosity and diffusion
    if "UV_VIS2" not in active:
        pass
    elif "UV_VIS2" not in keys:
        r.set("horizontal_mixing_settings", "visc2", 0.0)
        say("UV_VIS2", "not defined: HORIZONTAL_MIXING_SETTINGS visc2 = 0.0")
    else:
        say("UV_VIS2", "defined: HORIZONTAL_MIXING_SETTINGS visc2 as the namelist has it")
    if "TS_DIF2" not in active:
        pass
    elif "TS_DIF2" not in keys:
        tnu2 = _nml_get(nml, "horizontal_mixing_settings", "tnu2")
        if tnu2 is None:
            say("TS_DIF2", "not defined: the namelist sets no tnu2, whose default is 0")
        else:
            n = len(tnu2) if isinstance(tnu2, list) else 1
            r.set("horizontal_mixing_settings", "tnu2", [0.0] * n if n > 1 else 0.0)
            say("TS_DIF2", "not defined: HORIZONTAL_MIXING_SETTINGS tnu2 = 0 for every tracer")
    else:
        say("TS_DIF2", "defined: HORIZONTAL_MIXING_SETTINGS tnu2 as the namelist has it")

    # The boundary sponge: 0.16.0 added it to the viscosity only with UV_VIS2, and to the
    # tracer diffusivity only with TS_DIF2 (set_nudgcof_mod.F90); now it adds to both
    if "SPONGE" in active and "SPONGE" not in keys:
        r.set("v_sponge_settings", "v_sponge", 0.0)
        r.set("v_sponge_settings", "v_sponge_trc", 0.0)
        say("SPONGE", "not defined: V_SPONGE_SETTINGS v_sponge = 0.0, v_sponge_trc = 0.0 (no sponge)")
    if "SPONGE" in active and "SPONGE" in keys:
        vis, dif = "UV_VIS2" in keys, "TS_DIF2" in keys
        if not (vis or dif):
            r.set("v_sponge_settings", "v_sponge", 0.0)
            r.set("v_sponge_settings", "v_sponge_trc", 0.0)
            say("SPONGE", "defined without UV_VIS2 and TS_DIF2, so it had no effect: V_SPONGE_SETTINGS "
                "v_sponge = 0.0, v_sponge_trc = 0.0")
        elif not vis:
            v = _nml_get(nml, "v_sponge_settings", "v_sponge") or 0.0
            vt = _nml_get(nml, "v_sponge_settings", "v_sponge_trc")
            trc = float(v if vt is None or vt < 0 else vt)   # a negative v_sponge_trc meant v_sponge
            r.set("v_sponge_settings", "v_sponge", 0.0)
            r.set("v_sponge_settings", "v_sponge_trc", trc)
            say("SPONGE", f"defined without UV_VIS2, so it acted on the tracers only: V_SPONGE_SETTINGS "
                f"v_sponge = 0.0, v_sponge_trc = {trc}")
        elif not dif:
            r.set("v_sponge_settings", "v_sponge_trc", 0.0)
            say("SPONGE", "defined without TS_DIF2, so it acted on the momentum only: V_SPONGE_SETTINGS "
                "v_sponge_trc = 0.0")

    # CDR_LITE tracers
    if "CDR_LITE" not in active:
        pass
    elif "CDR_LITE" not in keys:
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
    if "MARBL_DIAGS" not in active:
        pass
    elif marbl and "MARBL_DIAGS" not in keys:
        for name in ("wrt_bgc_dia_his", "wrt_bgc_dia_avg"):
            r.set("bgc_settings", name, False)
        say("MARBL_DIAGS", "not defined: BGC_SETTINGS wrt_bgc_dia_his = wrt_bgc_dia_avg = .false.")
    elif marbl:
        say("MARBL_DIAGS", "defined: BGC_SETTINGS wrt_bgc_dia_his and wrt_bgc_dia_avg as the namelist has them")

    # Combinations the namelist checks
    if "MASKING" in active and "MASKING" not in keys:
        say("MASKING", "not defined: land masking is always on now (a build without MASKING no longer "
            "compiled on recent versions)")

    # A case newer than release 0.16.0: its namelist already has settings that replaced keys
    # (the gated switches, the viscosity and diffusion coefficients, the CDR_LITE counts and
    # the BGC diagnostics switches were namelist keys at 0.16.0 already), or its cppdefs.opt
    # has none of the keys every case had then
    old_names = ({(p.group, n) for p in PARTNERS.values() for n in p.names}
                 | {("horizontal_mixing_settings", "visc2"), ("horizontal_mixing_settings", "tnu2"),
                    ("v_sponge_settings", "v_sponge"), ("v_sponge_settings", "v_sponge_trc"),
                    ("param_settings", "nt_cdr_oae"), ("param_settings", "nt_cdr_dor"),
                    ("bgc_settings", "wrt_bgc_dia_his"), ("bgc_settings", "wrt_bgc_dia_avg")})
    # (vmix_scheme stands for two settings, and the sponge for the switch use_boundary_sponge)
    extra = [(g, n) for g, n, k in (("vertical_mixing_settings", "lmd_mixing", "LMD_MIXING"),
                                    ("vertical_mixing_settings", "ana_vmix", "ANA_VMIX"),
                                    ("v_sponge_settings", "use_boundary_sponge", "SPONGE"))
             if k in active and _nml_get(nml, g, n) is not None]
    if _nml_get(nml, "vertical_mixing_settings", "vmix_scheme") is not None and "LMD_MIXING" in active:
        extra.append(("vertical_mixing_settings", "vmix_scheme"))
    newer = sorted(f"{g.upper()} {n}" for g, n in extra) + sorted(
        f"{g.upper()} {n}" for g, vals in r.settings.items() for n in vals
        if (g, n) not in old_names and (g, n) != ("vertical_mixing_settings", "vmix_scheme")
        and _nml_get(nml, g, n) is not None)
    if newer and not since.given:
        r.errors.append("the namelist already has settings that replaced cpp keys (" + ", ".join(newer)
                        + "): the case was set up on a ROMS newer than release 0.16.0, on which some keys "
                        "of cppdefs.opt no longer decided. Give that ROMS with --since <the commit or the "
                        "number of the last pull request it included>, so that only the keys that still "
                        "decided are converted.")
    elif newer:
        r.errors.append("the namelist already has settings that replaced cpp keys after " + since.label
                        + " (" + ", ".join(newer) + "): the case was set up on a later ROMS than --since "
                        "says. Give a later --since.")
    core = CORE_KEYS & active
    if core and not (keys & core):
        r.errors.append("the cppdefs.opt defines none of " + ", ".join(sorted(core)) + ", which every case "
                        f"of {since.label} had: the case looks newer. Converting it would switch these "
                        "features off. Give the ROMS the case was set up on with --since <commit or pull "
                        "request>.")
    if since.pos >= 0 and since.pos >= len(PRS[BRANCH]) - 1:
        r.errors.append(f"a case set up after #{PRS[BRANCH][-1][0]} has no cppdefs.opt: there is nothing to "
                        "convert from cpp keys. Its namelist may still hold settings that were renamed or "
                        "moved later: convert_cppdefs.py --namelist-only NAMELIST migrates those")

    # Keys with nothing to set, retired keys, and the rest
    for key in sorted(keys):
        if key in prs and key not in active or key in BEFORE_0_16_0 and since.pos >= 0:
            when = f"#{prs[key][1]}" if key in prs else "before 0.16.0"
            r.errors.append(f"{key} is defined, but ROMS stopped the build on it from {when} on, so a case "
                            f"set up on {since.label} cannot have had it: is --since right?")
        elif key in NOOPS:
            say(key, f"defined: nothing to set now ({NOOPS[key].reason})")
        elif key in RETIRED:
            r.errors.append(f"{key} was retired ({RETIRED[key].reason}); a build can no longer have it")
        elif key not in FORMER_KEYS | STILL_DEFINED:
            r.warnings.append(f"{key} is not a ROMS key: it had no effect on ROMS's own code (if the "
                              "case's own files test it, they need changing)")
    return r


def _split_comment(line):
    """A namelist line as (code, comment): the comment starts at a ! outside quotes."""
    quote = None
    for i, c in enumerate(line):
        if quote:
            if c == quote:
                quote = None
        elif c in "'\"":
            quote = c
        elif c == "!":
            return line[:i], line[i:]
    return line, ""


# The end of a namelist group: "/", or "&end" / "$end" (which Fortran reads accept too)
_GROUP_END = re.compile(r"/|[&$]end\b", re.I)


def _group_lines(lines, group):
    """The indices of the lines of the namelist group `group` (from its &group (or $group)
    line to the line that ends it with /, &end or $end), or None."""
    start = None
    for i, line in enumerate(lines):
        code = _mask(_split_comment(line)[0])
        lo = 0
        if start is None:
            m = re.match(r"\s*[&$]" + re.escape(group) + r"\b", code, re.I)
            if not m:
                continue
            start, lo = i, m.end()
        if _GROUP_END.search(code, lo):
            return range(start, i + 1)
    return None


_ASSIGNED = re.compile(r"\b([A-Za-z_]\w*)\s*(?:\([^)]*\))?\s*=")


def _edit_text(text, result):
    """The renames, and the array-valued settings, done on the namelist text. f90nml.patch
    cannot do either: it has no rename, and it writes an array over a repeat count
    (37*0.0) as 0.0*0.0. Returns the new text and the settings left for f90nml.patch."""
    lines = text.splitlines(keepends=True)
    left = {g: dict(v) for g, v in result.settings.items()}
    for group, renames in result.rename.items():
        rows = _group_lines(lines, group)
        if rows is None:
            continue
        assigned = {m.lower() for i in rows for m in _ASSIGNED.findall(_split_comment(lines[i])[0])}
        for old, new in renames.items():
            item = re.compile(r"\b" + re.escape(old) + r"(\s*=)", re.I)
            for i in rows:
                code, comment = _split_comment(lines[i])
                if not item.search(code):
                    continue
                if new.lower() not in assigned:   # rename the item; f90nml.patch then sets it
                    code = item.sub(lambda m: new + m.group(1), code, count=1)
                    assigned.add(new.lower())
                else:   # the new name is there already: drop the old item (a logical value)
                    code = re.sub(r"\b" + re.escape(old) + r"\s*=\s*[^\s,/]+\s*,?[ \t]*", "", code,
                                  count=1, flags=re.I)
                    if not code.strip() and not comment.strip():
                        lines[i] = ""
                        continue
                    if not code.strip():   # keep the comment on a line of its own
                        code = re.match(r"\s*", lines[i]).group(0).rstrip("\n")
                lines[i] = code + comment
    for group, values in result.settings.items():
        for name, value in values.items():
            if not isinstance(value, list):
                continue
            rows = _group_lines(lines, group)
            if rows is None:
                continue
            first = None
            target = re.compile(r"^(\s*)" + re.escape(name) + r"\s*(\([^)]*\))?\s*=", re.I)
            for i in rows:
                code, comment = _split_comment(lines[i])
                m = target.match(code)
                if not m:
                    continue
                eol = "\n" if lines[i].endswith("\n") else ""
                if first is None:
                    first = i
                    new = (f"{len(value)}*{_fmt(value[0])}" if len(value) > 1 and len(set(value)) == 1
                           else _fmt(value))
                    lines[i] = f"{m.group(1)}{name} = {new}" + (" " + comment.rstrip("\n") if comment else "") + eol
                else:   # another element assignment of the same array
                    lines[i] = (m.group(1) + comment.rstrip("\n") + eol) if comment.strip() else ""
                # its continuation lines: values only, up to the next name =, a /, or a blank line
                for j in range(i + 1, rows[-1] + 1):
                    c, com = _split_comment(lines[j])
                    if not c.strip() or "=" in c or "/" in c:
                        break
                    lines[j] = (re.match(r"\s*", c).group(0) + com) if com.strip() else ""
            if first is not None:
                del left[group][name]
    return "".join(lines), {g: v for g, v in left.items() if v}


def _same(a, b):
    if isinstance(a, list) or isinstance(b, list):
        a, b = (a if isinstance(a, list) else [a]), (b if isinstance(b, list) else [b])
        return len(a) == len(b) and all(_same(x, y) for x, y in zip(a, b))
    if isinstance(a, str) and isinstance(b, str):
        return a.strip().lower() == b.strip().lower()
    return a == b


# ---------------------------------------------------------------------------------------
# The migration stage: namelist keys of release 0.17 that moved or changed form
# ---------------------------------------------------------------------------------------

_ITEM = re.compile(r"(?<![\w%])([A-Za-z_]\w*)\s*(?:\([^)]*\))?\s*=")


def _mask(code):
    """`code` with the inside of quoted strings blanked out (same length), so that a = or a /
    inside a string is not taken for syntax."""
    out, quote = [], None
    for c in code:
        if quote:
            out.append(c if c == quote else "x")
            if c == quote:
                quote = None
        else:
            out.append(c)
            if c in "'\"":
                quote = c
    return "".join(out)


def _items(lines, group):
    """The items of the namelist group `group` in `lines`: (rows, items, end). rows is the
    range of its lines, end the (line, column) of the / (or &end) that ends it, and every
    item a dict with name (lower case), line, col (where `name =` starts), stop (line, column where the
    next item or the / starts) and last (the last line with code of the item). None if the
    group is not there."""
    rows = _group_lines(lines, group)
    if rows is None:
        return None
    starts, end = [], None
    for i in rows:
        code, _ = _split_comment(lines[i])
        masked = _mask(code)
        lo = re.match(r"\s*[&$]\w+", masked).end() if i == rows[0] else 0
        hi = len(masked)
        m = _GROUP_END.search(masked, lo)
        if m:
            hi, end = m.start(), (i, m.start())
        starts += [(i, lo + m.start(1), m.group(1).lower()) for m in _ITEM.finditer(masked[lo:hi])]
        if end is not None:
            break
    items = []
    for k, (i, col, name) in enumerate(starts):
        stop = (starts[k + 1][0], starts[k + 1][1]) if k + 1 < len(starts) else end
        last = i
        for j in range(i, stop[0] + 1):
            if _split_comment(lines[j])[0][(col if j == i else 0):(stop[1] if j == stop[0] else None)].strip():
                last = j
        items.append({"name": name, "line": i, "col": col, "stop": stop, "last": last})
    return rows, items, end


def _cut_item(lines, item):
    """Remove `item` from `lines`; its text (the lines it spans, with the comment after its
    value, and without the comma that ended it) is returned as a list of lines."""
    i, col, (sl, sc), last = item["line"], item["col"], item["stop"], item["last"]
    same = sl == last   # the next item (or the /) starts on the last line of this one
    stop_col = sc if same else None
    if i == last:
        piece = [lines[i][col:stop_col]]
    else:
        piece = [lines[i][col:]] + lines[i + 1:last] + [lines[last][:stop_col]]
    tail = lines[last][sc:] if same else "\n"
    code, comment = _split_comment(piece[-1].rstrip("\n"))
    bare = code.rstrip()
    if bare.endswith(","):
        bare = bare[:-1].rstrip()
    # the comment stays where it was, after the same blanks
    piece[-1] = bare + (code[len(code.rstrip()):] + comment.rstrip() if comment.strip() else "")
    head = lines[i][:col] + tail
    lines[i:last + 1] = [head] if head.strip() else []
    return [p.rstrip("\n") for p in piece]


def _add_item(lines, group, text, after_group=None):
    """Add the item whose lines are `text` at the end of namelist group `group`, creating
    the group after the group `after_group` if it is not there."""
    found = _items(lines, group)
    if found is None:
        src = _group_lines(lines, after_group)
        at = (src[-1] + 1) if src is not None else len(lines)
        if lines and not lines[-1].endswith("\n"):
            lines[-1] += "\n"
        lines[at:at] = ["\n", f"&{group.upper()}\n", "/\n"]
        found = _items(lines, group)
    rows, items, (el, ec) = found
    indent = "  "
    if items and not lines[items[-1]["line"]][:items[-1]["col"]].strip():
        indent = lines[items[-1]["line"]][:items[-1]["col"]]
    new = [indent + text[0]] + text[1:]
    new = [x + "\n" for x in new]
    head = lines[el][:ec]
    if head.strip():   # the / shares its line with items: split it off
        lines[el:el + 1] = [head.rstrip() + "\n"] + new + [lines[el][ec:]]
    else:
        lines[el:el] = new


def _drop_empty_group(lines, group):
    rows = _group_lines(lines, group)
    if rows is None:
        return
    first, last = rows[0], rows[-1] + 1
    if last < len(lines) and not lines[last].strip() and (first == 0 or not lines[first - 1].strip()):
        last += 1   # not two blank lines in a row
    del lines[first:last]


class Migration:
    """What the migration stage did to a namelist text, and what is left to set."""

    def __init__(self, text):
        self.text = text
        self.settings = {}    # group -> name -> value: values of existing items, for f90nml.patch
        self.expected = {}    # group -> name -> value: every setting the stage made, to check
        self.removed = []     # (group, key) no longer in the text
        self.report = []
        self.warnings = []
        self.errors = []

    @property
    def changed(self):
        return bool(self.report)


def migrate(text, decided=(), only=None):
    """Bring the namelist `text` to the vocabulary of 0.17: each key of MOVES that is in the
    text goes to its new group under its new name, with its value and its comment; groups
    left empty are deleted; the settings that became one value are replaced (see
    _migrate_value_maps). Only what is present is touched. `decided` is the set of (group,
    key) that the cpp-key conversion sets already: the namelist's old key is dropped, the
    cppdefs.opt having decided. When the new place holds a value already, the new value is
    kept and the old key dropped, with a warning, or an error if the two values differ. With
    `only` (a predicate on a Move), just the rows it accepts are applied."""
    try:
        import f90nml
    except ImportError:
        sys.exit("convert_cppdefs.py needs the Python package f90nml (conda install -c conda-forge f90nml)")
    mig = Migration(text)
    try:
        before = f90nml.Parser().reads(text)
    except Exception as e:   # f90nml raises assertion and value errors on bad input
        mig.errors.append(f"the namelist cannot be read ({type(e).__name__}: {e})")
        return mig
    lines = text.splitlines(keepends=True)
    decided = {(g.lower(), n.lower()) for g, n in decided}
    touched = set()

    def present(group, key):
        found = _items(lines, group)
        return found is not None and any(it["name"] == key.lower() for it in found[1])

    def take(group, key):
        """Cut the item out of the text: its lines."""
        item = next(it for it in _items(lines, group)[1] if it["name"] == key.lower())
        return _cut_item(lines, item)

    # the rows to apply, in the file order of their old groups (a created group goes where the
    # first old group it replaces was)
    todo = list(MOVES)
    for old, new in GROUP_RENAMES.items():
        found = _items(lines, old)
        if found is not None:
            todo += [Move(old, it["name"], new, it["name"]) for it in found[1]]
    todo = [m for m in todo if present(m.old_group, m.old_key) and (only is None or only(m))]
    todo.sort(key=lambda m: _group_lines(lines, m.old_group)[0])
    for m in todo:
        og, ok, ng, nk = m.old_group, m.old_key.lower(), m.new_group, m.new_key
        value = before.get(og, {}).get(ok)
        where = (f"{og.upper()} {m.old_key} moved to {ng.upper()}" + (f" as {nk}" if nk.lower() != ok else "")
                 if og != ng else f"{og.upper()} {m.old_key} is now named {nk}")
        touched.add(og)
        nk_l = nk.lower()
        if (ng, nk_l) in decided:
            take(og, ok)
            mig.removed.append((og, ok))
            mig.report.append(f"{where}: dropped, cppdefs.opt decided {nk}")
        elif present(ng, nk_l):
            text_old = take(og, ok)
            mig.removed.append((og, ok))
            kept = before.get(ng, {}).get(nk_l)
            if _same(kept, value):
                mig.warnings.append(f"{where}, and the namelist has {nk} in {ng.upper()} already with the same "
                                    "value: the old key is dropped")
            else:
                mig.errors.append(f"{og.upper()} {ok} = {_fmt(value)} would be {nk} in {ng.upper()}, which "
                                  f"the namelist sets to {_fmt(kept)} already: the new one is kept and the "
                                  "old key dropped; choose the value you want")
            mig.report.append(f"{where}: dropped (the namelist has {nk} in {ng.upper()} already)")
        else:
            piece = take(og, ok)
            piece[0] = re.sub(r"^\w+", nk, piece[0], count=1)   # the new name as the table spells it
            _add_item(lines, ng, piece, after_group=og)
            mig.removed.append((og, ok))
            mig.report.append(where)
    if only is None:
        _migrate_value_maps(lines, before, decided, mig, touched)
    for g in sorted(touched):
        found = _items(lines, g)
        if g in RETIRED_GROUPS and found is not None:
            if not found[1]:
                _drop_empty_group(lines, g)
                mig.report.append(f"{g.upper()} is empty now: deleted")
            elif only is None:
                mig.warnings.append(f"{g.upper()} is gone, but still holds " + ", ".join(it["name"] for it in found[1])
                                    + ": ROMS does not know them")
    mig.text = "".join(lines)
    return mig


def _migrate_value_maps(lines, before, decided, mig, touched):
    """Settings replaced by one value: the three cdr_forcing flags by cdr_forcing_type,
    lmd_mixing and ana_vmix by vmix_scheme, use_boundary_sponge by v_sponge and v_sponge_trc;
    parallel_io is dropped."""
    def drop(group, keys):
        for k in keys:
            found = _items(lines, group)
            if found is not None and any(it["name"] == k for it in found[1]):
                _cut_item(lines, next(it for it in found[1] if it["name"] == k))
                mig.removed.append((group, k))
                touched.add(group)

    def have(group, keys):
        found = _items(lines, group)
        return [k for k in keys if found is not None and any(it["name"] == k for it in found[1])]

    def set_value(group, name, value):
        """Give an existing item its value (f90nml.patch does that), or add the item."""
        mig.expected.setdefault(group, {})[name] = value
        if have(group, [name]):
            mig.settings.setdefault(group, {})[name] = value
        else:
            _add_item(lines, group, [f"{name} = {_fmt(value)}"])

    def put(group, name, value, why):
        """Set group.name = value, unless the namelist or the cpp conversion sets it already."""
        if (group, name) in decided:
            mig.report.append(f"{why}: dropped, cppdefs.opt decided {name}")
            return
        kept = before.get(group, {}).get(name)
        if kept is not None:
            if not _same(kept, value):
                mig.errors.append(f"{why} would make {name} = {_fmt(value)} in {group.upper()}, which the "
                                  f"namelist sets to {_fmt(kept)} already: the new one is kept")
            else:
                mig.warnings.append(f"{why}, and the namelist has {name} in {group.upper()} already with "
                                    "the same value")
            mig.report.append(f"{why}: dropped (the namelist has {name} already)")
            return
        set_value(group, name, value)
        mig.report.append(f"{why}: {group.upper()} {name} = {_fmt(value)}")

    g = "cdr_frc_settings"
    flags = have(g, [f for f, _ in CDR_FORCING_FLAGS])
    if flags:
        on = [v for f, v in CDR_FORCING_FLAGS if before.get(g, {}).get(f) is True]
        why = ", ".join(flags)
        drop(g, flags)
        if len(on) > 1:
            mig.errors.append(f"{g.upper()}: more than one of cdr_forcing_parameterized, "
                              f"cdr_forcing_depth_profiles and cdr_forcing_3d is .true. ({', '.join(on)}): "
                              "cdr_forcing_type takes one value; choose one")
        elif on:
            put(g, "cdr_forcing_type", on[0], why)
        else:
            mig.report.append(f"{g.upper()} {why}: all .false., so cdr_forcing_type is left out")
    g = "vertical_mixing_settings"
    flags = have(g, ["lmd_mixing", "ana_vmix"])
    if flags:
        lmd, ana = before.get(g, {}).get("lmd_mixing"), before.get(g, {}).get("ana_vmix")
        lmd, ana = True if lmd is None else bool(lmd), bool(ana)   # defaults of the old keys
        drop(g, flags)
        if lmd and ana:
            mig.errors.append(f"{g.upper()}: lmd_mixing and ana_vmix are both .true.; ROMS refused that. "
                              "Set vmix_scheme to 'lmd' or 'analytical' yourself")
        else:
            put(g, "vmix_scheme", "lmd" if lmd else "analytical" if ana else "background",
                " and ".join(flags))
    g = "pio_settings"
    flags = have(g, ["parallel_io"])
    if flags:
        on = before.get(g, {}).get("parallel_io")
        drop(g, flags)
        mig.report.append(f"{g.upper()} parallel_io = {_fmt(on) if on is not None else 'absent'}: removed, "
                          "parallel I/O is decided by the build (make PIO=yes), not the namelist")
    g = "v_sponge_settings"
    flags = have(g, ["use_boundary_sponge"])
    if flags:
        on = before.get(g, {}).get("use_boundary_sponge")
        drop(g, flags)
        if on is False:
            if (g, "v_sponge") in decided or (g, "v_sponge_trc") in decided:
                mig.report.append(f"{g.upper()} use_boundary_sponge = .false.: dropped, cppdefs.opt decided the sponge")
            else:
                set_value(g, "v_sponge", 0.0)
                set_value(g, "v_sponge_trc", 0.0)
                mig.report.append(f"{g.upper()} use_boundary_sponge = .false.: v_sponge = 0.0, v_sponge_trc = 0.0")
        else:
            mig.report.append(f"{g.upper()} use_boundary_sponge = {_fmt(on) if on is not None else 'absent'}: "
                              "removed, v_sponge and v_sponge_trc as they are")


def plan_conversion(src_text, result):
    """The namelist text to write, and the settings left for f90nml.patch, when the cpp
    conversion `result` (an empty Result for --namelist-only) and then the migration stage
    are applied to `src_text`. Returns (text, patch, migration)."""
    # A setting the cpp keys decide, whose group is new in 0.17 and not in the text yet, is
    # edited where the old key was: that key moves first, keeping its comment and layout
    # (f90nml.patch would add the group at the end of the file, and write an array badly)
    absent = {g for g in result.settings if _group_lines(src_text.splitlines(keepends=True), g) is None}
    wanted = {(g, n.lower()) for g in absent for n in result.settings[g]}
    pre = migrate(src_text, only=lambda m: (m.new_group, m.new_key.lower()) in wanted)
    text, patch = _edit_text(pre.text, result)
    mig = migrate(text, {(g, n) for g, vals in result.settings.items() for n in vals})
    mig.report = pre.report + mig.report
    mig.removed = pre.removed + mig.removed
    mig.warnings = pre.warnings + mig.warnings
    mig.errors = pre.errors + mig.errors
    for group, values in mig.settings.items():
        patch.setdefault(group, {}).update(values)
    return mig.text, patch, mig


def write_namelist(src, dst, result, plan=None):
    """Write `src` with the result's settings into `dst`, keeping comments and layout, with
    renamed switches under their new names and the keys of release 0.17 migrated (`plan`:
    the return of plan_conversion, if the caller has it already). Returns the problems found
    when reading `dst` back: a setting that did not come out as converted, or an old name
    left behind."""
    try:
        import f90nml
    except ImportError:
        sys.exit("convert_cppdefs.py needs the Python package f90nml (conda install -c conda-forge f90nml)")
    import io
    text, patch, mig = plan or plan_conversion(src.read_text(), result)
    out = io.StringIO()
    f90nml.patch(io.StringIO(text), patch, out)
    dst.write_text(out.getvalue())
    try:
        new = f90nml.read(str(dst))
    except Exception as e:   # f90nml raises assertion and value errors on bad input
        return [f"{dst} cannot be read back as a namelist ({type(e).__name__}: {e})"]
    problems = []
    expected = {g: dict(v) for g, v in result.settings.items()}
    for group, values in mig.expected.items():
        expected.setdefault(group, {}).update(values)
    for group, values in expected.items():
        for name, value in values.items():
            got = new.get(group, {}).get(name)   # where it is now, not where it was
            if not _same(got, value):
                problems.append(f"{dst}: {group.upper()} {name} came out as {got!r}, not {_fmt(value)}")
    olds = [(g, o) for g, renames in result.rename.items() for o in renames] + mig.removed
    for group, old in olds:
        try:
            left = new[group][old] is not None
        except (KeyError, TypeError):
            left = False
        if left:
            problems.append(f"{dst}: {group.upper()} {old} is still there, and ROMS no longer reads it")
    return problems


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
            if "cppdefs.opt" in re.split(r"(?<!\\)#", line)[0]:   # make comments; \# is no comment
                problems.append(f"Makedefs.inc:{n}: the case's Makedefs.inc reads cppdefs.opt, so it is from "
                                "an older ROMS (the build options are make MARBL=yes and PIO=yes now): start "
                                "again from $(ROMS_ROOT)/src/Makedefs.inc and make your changes there")
            for name in re.findall(r"-D\s*([A-Za-z_]\w*)", line.split("#")[0]):
                if name in FORMER_KEYS:
                    problems.append(f"Makedefs.inc:{n}: -D{name}: {name} is not a cpp key now: "
                                    f"{replacement_hint(name)}")
    return problems


# ---------------------------------------------------------------------------------------


def namelist_only(a, ap):
    """--namelist-only: the migration stage alone, for a case without cppdefs.opt."""
    src = a.namelist_only
    out = a.output or src.with_name(src.stem + "_converted.nml")
    if out.resolve() == src.resolve():
        ap.error("the output must be a new file, not the input")
    if out.exists() and not a.overwrite:
        ap.error(f"{out} exists; give another -o, or --overwrite")
    plan = plan_conversion(src.read_text(), Result())
    mig = plan[2]
    print(f"Keys of {src} that changed place or name in release 0.17:")
    for line in mig.report:
        print("  " + line)
    for w in mig.warnings:
        print(f"WARNING: {w}")
    for e in mig.errors:
        print(f"ERROR: {e}", file=sys.stderr)
    if mig.errors and not a.force:
        print("No namelist written: fix the errors above, or give --force.", file=sys.stderr)
        return 1
    if not mig.changed:
        print(f"Nothing to convert: {src} has no key that changed place or name.")
        return 0
    problems = write_namelist(src, out, Result(), plan)
    print(f"Wrote {out}.")
    for p in problems:
        print(f"ERROR: {p}", file=sys.stderr)
    if problems:
        print("The new namelist did not come out as converted: please report this, with the namelist, "
              "at https://github.com/CWorthy-ocean/ucla-roms/issues", file=sys.stderr)
        return 1
    return 1 if mig.errors else 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cppdefs", nargs="?", type=Path, help="the case's old cppdefs.opt")
    ap.add_argument("namelist", nargs="?", type=Path, help="the case's namelist")
    ap.add_argument("-o", "--output", type=Path, help="the new namelist (default: <namelist>_converted.nml)")
    ap.add_argument("--force", action="store_true",
                    help="write the new namelist even if a key cannot be converted")
    ap.add_argument("--overwrite", action="store_true", help="replace an existing output file")
    ap.add_argument("--since", metavar="REF",
                    help="the ROMS the case was set up on, if newer than release 0.16.0: a pull request "
                         "number of ucla-roms (#513 or 513) or a commit; only the keys converted after it "
                         "are converted (default: 0.16.0)")
    ap.add_argument("--namelist-only", type=Path, metavar="NAMELIST",
                    help="a case without cppdefs.opt: only move the namelist keys that changed place or "
                         "name in release 0.17 (writes <NAMELIST>_converted.nml, or -o)")
    ap.add_argument("--check-case", type=Path, metavar="DIR",
                    help="check a case directory before a build (used by the case Makefiles)")
    a = ap.parse_args(argv)

    if a.check_case is not None:
        problems = check_case(a.check_case)
        for p in problems:
            print(f"ERROR: {p}", file=sys.stderr)
        return 1 if problems else 0

    if a.namelist_only is not None:
        if a.cppdefs is not None or a.namelist is not None or a.since is not None:
            ap.error("--namelist-only takes the namelist alone (no cppdefs.opt, no --since)")
        return namelist_only(a, ap)
    if a.cppdefs is None or a.namelist is None:
        ap.error("give the old cppdefs.opt and the namelist (or --namelist-only NAMELIST, or --check-case DIR)")
    out = a.output or a.namelist.with_name(a.namelist.stem + "_converted.nml")
    if out.resolve() in (a.namelist.resolve(), a.cppdefs.resolve()):
        ap.error("the output must be a new file, not one of the inputs")
    if out.exists() and not a.overwrite:
        ap.error(f"{out} exists; give another -o, or --overwrite")

    since = None
    if a.since is not None:
        repo = Path(__file__).resolve().parent.parent
        p = _git(repo, "rev-parse", "--is-inside-work-tree")
        since, problem = resolve_since(a.since, repo if p is not None and p.returncode == 0 else None)
        if problem:
            print(f"ERROR: {problem}", file=sys.stderr)
            return 1

    warnings = []
    defined = read_cppdefs(a.cppdefs, warnings.append)
    try:
        import f90nml
    except ImportError:
        sys.exit("convert_cppdefs.py needs the Python package f90nml (conda install -c conda-forge f90nml)")
    nml = f90nml.read(str(a.namelist))
    result = convert(defined, nml, since)
    result.warnings[:0] = warnings

    if since is not None:
        print(f"The case was set up on {since.label}: only the keys converted after it are converted.")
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
    plan = plan_conversion(a.namelist.read_text(), result)
    mig = plan[2]
    for line in mig.report:
        print("  " + line)
    for w in mig.warnings:
        print(f"WARNING: {w}")
    for e in mig.errors:
        print(f"ERROR: {e}", file=sys.stderr)
    result.errors += mig.errors
    if mig.errors and not a.force:
        print("No namelist written: fix the errors above, or give --force.", file=sys.stderr)
        return 1
    if not result.settings and not result.rename and not result.errors and not mig.changed:
        print(f"Nothing to convert: no key of {a.cppdefs} still decided anything on {since.label if since else 'release 0.16.0'}, so the "
              "namelist needs no change. Delete cppdefs.opt from the case directory.")
        return 0
    problems = write_namelist(a.namelist, out, result, plan)
    print(f"Wrote {out}.")
    for p in problems:
        print(f"ERROR: {p}", file=sys.stderr)
    if problems:
        print("The new namelist did not come out as converted: please report this, with the case's "
              "cppdefs.opt and namelist, at https://github.com/CWorthy-ocean/ucla-roms/issues", file=sys.stderr)
        return 1
    opts = " ".join(result.build_options)
    print(f"Build with: make{(' ' + opts) if opts else ''}   (and delete cppdefs.opt from the case directory)")
    return 1 if result.errors else 0


if __name__ == "__main__":
    sys.exit(main())
