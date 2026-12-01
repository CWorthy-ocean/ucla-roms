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
can be deleted. A case of the dev branch, which had the key IMEX_IGW (never in a release),
converts too: imex_igw in IMEX_IGW_SETTINGS is set as the key had it, and the group, which
every namelist needs now, is added when the namelist lacks it.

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
    "MARBL_DIAGS", "IMEX_IGW",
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

# Defining these never stopped a build, and has done nothing since #478 (#480 on dev): harmless on any version
HARMLESS = {"SOLVE3D", "TIDES", "EXACT_RESTART", "CORR_COUPLED_MODE", "EXTRAP_BAR_FLUXES",
            "IMPLCT_NO_SLIP_BTTM_BC", "VAR_RHO_2D", "SEA_ICE_NOFLUX", "PARALLEL_FILES",
            "EXCHANGE", "MPI_SILENT_MODE", "MPI", "DBLEPREC"}

# The pull requests to ucla-roms since 0.16.0, in merge order, per branch: (PR number, the
# branch's squash-merge commit, the keys it converted into settings or retired). From the
# merge on, ROMS stopped the build on each of these keys, so a case set up after it has
# the key's setting in its namelist (or its default) and the key no longer in cppdefs.opt.
# Every PR of the branch is listed, so that any of them can be given to --since; most
# have no keys. #521 removed cppdefs.opt itself. The dev branch has its own pull requests,
# the twins of main's, with their own numbers and commits (from its history: the keys each
# one added to the build's list of retired keys); it alone had IMEX_IGW (#433 to #512).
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
    "dev": (
        (428, "5bb27df4007687f4ca4a9bab6ede396a1c49bb16", ()),
        (430, "5c8034bf430e285125ea383a20d17ca8537ec78b", ()),
        (432, "88c25cc7ec89285f7ebb7b8b499150f361a42cf8", ()),
        (433, "c432b10e0b759b9eeb83a5f8336300807a05f130", ()),
        (434, "809aa24a0b4a79a7f4c67d53b86d4228c62ea49a", ()),
        (436, "218585f3edfa2a7a59aa5e0673213798de533586", ()),
        (438, "38385898f32c35ca63dca6e4c1627dd28a10afe9", ()),
        (439, "2d1c787d0dc0b953893dfff5f4042a8c01714245", ()),
        (442, "4706b49898b00c7eb17dcf7f5ff8497a975350f1", ()),
        (444, "c669a515f89db743bea4b9dc9149fc3a6e63f01c", ()),
        (445, "b93b0d5e906412f467d5ac28e5e315a41c456d52", ()),
        (446, "92299fb0390c0d8e9f0d7cd1a2edaecead7cb8b0", ()),
        (447, "2a3ea2e919e9c5193c5d955fd83fc4467d950a42", ()),
        (448, "56ce923d19c258c0ff3026f75ea5c04d85b72373", ()),
        (449, "b4ac3b5788bd862faaa46ddf71a29c0442e11f9b", ()),
        (451, "0b7a14035c55a861b65d0aa7d074ccf297886b07", ()),
        (452, "8186ad9ad20b65823d5daa2b0da66c957a25165f", ()),
        (453, "86995d3fb647b183248a63aa83d502d9d5425129", ()),
        (454, "96965c8b634988743a4a513be8c7329f3c107079", ()),
        (455, "55cf84e10e8636748b4b2663c6973c0b2a9ceaf1", ()),
        (456, "82847ed6c3990469df5641a00a5be23f3470144c", ()),
        (457, "6637ccfc80f3b3d143c7f4f264ea188b90ec681a", ()),
        (458, "fd53ad03febd1a7c4bab6b94120607473f679853", ()),
        (459, "14579d22e85c464725b4a1841fab698e1b681418", ()),
        (461, "f14318d6f69e23b9c9fe08450924d58271da0a88", ()),
        (463, "0801cb2261874141986c0cbd3af776027297f18f", ()),
        (464, "1824db276373e3bf2553364eeb508add8b5849b1", ()),
        (465, "2e5e1c8762e37d99bf56177869b5527b14c60c86", ()),
        (467, "e46019d6d8b4d4520839f029d3b7db554afe6d6f", ()),
        (469, "8fe1b857cc1acd1fd907907f2cb1cea56b722c2d", ()),
        (471, "6f9efa7e7acccf1842e23dca4cfdd8873d02c38f", ()),
        (477, "b70b1ffa41d1751db8f8fb820ded1305fdbae51e", ()),
        (482, "e2e9d3c6fd4496946576ade9768dace28247c0bb", ()),
        (480, "c4a421c4230f6478c92403ea4f84638806eda99e",
         ("AKIMA_V", "ALLOW_SINGLE_BLOCK_MODE", "ANA_BRY", "BBL", "BEC2_DIAG", "BIOLOGY_BEC2",
          "BIO_1ST_USTREAM_TEST", "BULK_DIFFERENCE", "DAILYPAR_BEC", "DAILYPAR_PHOTOINHIBITION",
          "DIURNAL_SRFLUX", "EASTERN_WALL", "INT_AT_W_POINTS", "ISWAKE_XXX", "MY25_MIXING", "NO3_RESTORE",
          "NON_TRADITIONAL", "NORTHERN_WALL", "Ncycle_SY", "OBC_M2ORLANSKI", "OBC_M3SPECIFIED",
          "OBC_TSPECIFIED", "PRINT_TILE_RANGES", "SOUTHERN_WALL", "TAU_CORRECTION", "TDEP_REMIN", "TR",
          "TS_DIF4", "WESTERN_WALL")),
        (481, "cac23ffc52bd35027c009cd512e841c962f963cd",
         ("NHMG",)),
        (483, "f6b79e93816e636615dd8bc0ab256b8903ff85b4", ()),
        (485, "e41b08192ccada61f5a45bbb8b202513b2116b74",
         ("CFLX_CORR", "QCORRECTION", "SFLX_CORR", "SPONGE", "TS_DIF2", "UV_VIS2")),
        (487, "d2872f07274594d42f96af80e8bb16f958e90418",
         ("CDR_FORCING", "CDR_LITE", "DIAGNOSTICS", "SPONGE_TUNE", "UPSCALING")),
        (490, "900dee0f1392966cdc8e1c9f3c521b1b33099c8f", ()),
        (491, "0c4d30625245134dd592903a49ccfb08c6e34bb2",
         ("MARBL_DIAGS", "NHY_FORCING", "NOX_FORCING", "PCO2AIR_FORCING")),
        (493, "31daf2a8141d715d5a9b88762c67720ef67af88b", ()),
        (494, "129eee8e97260c48a4b1cf7681e19511148ac1f1", ()),
        (496, "8437081d7ac0d5b56b32153e3749f2538444d9c0",
         ("LEGACY_ORLANSKI", "M2_FRC_BRY", "M3_FRC_BRY", "OBC_EAST", "OBC_M2FLATHER", "OBC_M2SPECIFIED",
          "OBC_M3ORLANSKI", "OBC_NORTH", "OBC_RAD_NORMAL", "OBC_RAD_NPO", "OBC_SOUTH", "OBC_TORLANSKI",
          "OBC_WEST", "OBC_WSPECIFIED", "OBC_Z2ORLANSKI", "T_FRC_BRY", "W_FRC_BRY", "Z_FRC_BRY")),
        (498, "502e5a3812970685ff4df5d180830a078137d630",
         ("EW_PERIODIC", "NS_PERIODIC")),
        (500, "894de50fb6e14ed30db996f6156b77a23290a02e",
         ("ANA_SMFLUX", "ANA_SRFLUX", "ANA_SSFLUX", "ANA_STFLUX", "BULK_FRC")),
        (502, "dc515dae33d3679ab88ddc467ea417b6c1ad450a",
         ("ANA_GRID", "ANA_INITIAL", "ANA_PIPES", "ANA_RIVER_USWC", "ANA_VMIX", "CONST_TRACERS",
          "FILAMENT_IDEAL", "LINEAR_DRAG_ONLY", "PACIFIC")),
        (504, "197cde8fe189aad305cb4e0f52dab52d1ab99ebf",
         ("MPI_MASKING", "SALINITY")),
        (506, "f142892043c9d8288f8f9dbdf1cf11000b93bc10",
         ("MARBL",)),
        (508, "a61e2a48297de178b8147b4db847aa2301e4b4ef", ()),
        (510, "8734093db8d85c803a81dac75768af7a11e9706d",
         ("PARALLEL_IO",)),
        (512, "7b5ad265f2051e4fd22b5e3d51442e632ff9bd27",
         ("ADV_ISONEUTRAL", "AKIMA", "DIAGNOSTICS_NHMG", "IMEX_IGW", "LMD_DDMIX", "MERGE_OVERLAP",
          "NHMGDIAG", "PARABOLIC_SPLINES", "UPSTREAM_TS_LAND_CURV")),
        (514, "d8276678756b4724e08af7de175e8769e538a655",
         ("NONLIN_EOS", "SPLIT_EOS")),
        (516, "24709be09b95878ba956eb2453d02a300e9c5a9c",
         ("LMD_BKPP", "LMD_CONVEC", "LMD_KPP", "LMD_MIXING", "LMD_NONLOCAL", "LMD_RIMIX")),
        (518, "5e93b35e8af5f505be83cd5121e3130f7343f4db",
         ("CURVGRID", "SPHERICAL", "UV_ADV", "UV_COR")),
        (520, "957f0237e9e47a2865c1b633a11daec26c160e93",
         ("MASKING",)),
        # The twin of main's #521, which removed cppdefs.opt itself: --since 521 names it too
        # (as on main); a case set up after it has no cppdefs.opt.
        (523, "cf3bf5917b2f60e5818b3ef7c78c052555bd04c5", ("NEUMANN_UV",)),
    ),
}
BRANCH = "dev"
# main's pull request that removed cppdefs.opt, whose number names the branch's twin in --since
MAIN_TWIN = {"dev": (521, 523)}

Since = namedtuple("Since", "label pos given")   # pos: index into PRS[BRANCH]; -1 is 0.16.0


def pr_label(i):
    """How the report names the table's entry i."""
    return f"#{PRS[BRANCH][i][0]}"


def key_pr():
    """The PR of the branch that converted or retired each key: key -> (index, its label)."""
    return {k: (i, pr_label(i)) for i, (n, _, ks) in enumerate(PRS[BRANCH]) for k in ks}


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
        main_n, twin = MAIN_TWIN.get(BRANCH, (None, None))
        if n == main_n:
            i = next(i for i, t in enumerate(table) if t[0] == twin)
            return Since(f"#{twin} (the {BRANCH} twin of #{main_n})", i, True), None
        return None, (f"--since {value}: #{n} is not a pull request of ucla-roms {BRANCH} since 0.16.0 that "
                      f"this converter knows ({', '.join('#' + str(t[0]) for t in table)}); give "
                      "the commit your case was set up on instead")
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
    try:
        return nml[group][name]
    except (KeyError, TypeError):
        return None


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
        r.set("numerics_settings", "eos", eos)
        say("NONLIN_EOS", f"{'defined' if eos == 'nonlinear' else 'not defined'}: NUMERICS_SETTINGS eos = '{eos}'")
    if eos == "linear" and _nml_get(nml, "lin_rho_eos_settings", "tcoef") is None:
        r.warnings.append("eos = 'linear' needs the group LIN_RHO_EOS_SETTINGS (Tcoef, T0, Scoef, S0), "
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
            r.set("open_boundary_settings", name, value)
    if obc:
        say("OBC_M2*, M3*, T*, RAD*", f"OPEN_BOUNDARY_SETTINGS obc_m2 = '{m2}', obc_m3 = '{m3}', "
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
        r.set("lateral_visc_settings", "visc2", 0.0)
        say("UV_VIS2", "not defined: LATERAL_VISC_SETTINGS visc2 = 0.0")
    else:
        say("UV_VIS2", "defined: LATERAL_VISC_SETTINGS visc2 as the namelist has it")
    if "TS_DIF2" not in active:
        pass
    elif "TS_DIF2" not in keys:
        tnu2 = _nml_get(nml, "tracer_diff2", "tnu2")
        if tnu2 is None:
            say("TS_DIF2", "not defined: the namelist sets no tnu2, whose default is 0")
        else:
            n = len(tnu2) if isinstance(tnu2, list) else 1
            r.set("tracer_diff2", "tnu2", [0.0] * n if n > 1 else 0.0)
            say("TS_DIF2", "not defined: TRACER_DIFF2 tnu2 = 0 for every tracer")
    else:
        say("TS_DIF2", "defined: TRACER_DIFF2 tnu2 as the namelist has it")

    # The boundary sponge: 0.16.0 added it to the viscosity only with UV_VIS2, and to the
    # tracer diffusivity only with TS_DIF2 (set_nudgcof_mod.F90); now it adds to both
    if "SPONGE" in active and "SPONGE" in keys:
        vis, dif = "UV_VIS2" in keys, "TS_DIF2" in keys
        if not (vis or dif):
            r.set("v_sponge_settings", "use_boundary_sponge", False)
            say("SPONGE", "defined without UV_VIS2 and TS_DIF2, so it had no effect: V_SPONGE_SETTINGS "
                "use_boundary_sponge = .false.")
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

    # The implicit internal-wave step (development versions only: IMEX_IGW was never in a
    # release). IMEX_IGW_SETTINGS is required in every namelist now; imex_igw alone decides.
    # Before its key was retired, the build needed IMEX_IGW and the namelist imex_igw to
    # agree (a namelist without imex_igw predates that switch and ran IMEX with the key).
    imex_nml = _nml_get(nml, "imex_igw_settings", "imex_igw")
    if "IMEX_IGW" not in active:
        pass   # converted already on the case's ROMS (#512): imex_igw is in its namelist
    elif "IMEX_IGW" in keys:
        if imex_nml is not None and not imex_nml:
            r.errors.append("IMEX_IGW is defined but IMEX_IGW_SETTINGS has imex_igw = .false.: that "
                            "build stopped at start-up; set imex_igw as the case intended")
        r.set("imex_igw_settings", "imex_igw", True)
        say("IMEX_IGW", "defined: IMEX_IGW_SETTINGS imex_igw = .true. (the IMEX step)")
    else:
        if imex_nml:
            r.errors.append("IMEX_IGW is not defined but IMEX_IGW_SETTINGS has imex_igw = .true.: that "
                            "build stopped at start-up; set imex_igw as the case intended")
        r.set("imex_igw_settings", "imex_igw", False)
        say("IMEX_IGW", "not defined: IMEX_IGW_SETTINGS imex_igw = .false. (the stock step; the "
            "group is required in every namelist)")

    # Combinations the namelist checks
    if "MASKING" in active and "MASKING" not in keys:
        say("MASKING", "not defined: land masking is always on now (a build without MASKING no longer "
            "compiled on recent versions)")
    if "ANA_VMIX" in keys and "LMD_MIXING" in keys and {"ANA_VMIX", "LMD_MIXING"} <= active:
        r.errors.append("ANA_VMIX and LMD_MIXING are both defined: ana_vmix needs lmd_mixing = .false.")

    # A case newer than release 0.16.0: its namelist already has settings that replaced keys
    # (the gated switches, the viscosity and diffusion coefficients, the CDR_LITE counts and
    # the BGC diagnostics switches were namelist keys at 0.16.0 already, and imex_igw was one
    # next to IMEX_IGW on the development versions that had it), or its cppdefs.opt
    # has none of the keys every case had then
    old_names = ({(p.group, n) for p in PARTNERS.values() for n in p.names}
                 | {("lateral_visc_settings", "visc2"), ("tracer_diff2", "tnu2"),
                    ("v_sponge_settings", "v_sponge"), ("v_sponge_settings", "v_sponge_trc"),
                    ("param_settings", "nt_cdr_oae"), ("param_settings", "nt_cdr_dor"),
                    ("bgc_settings", "wrt_bgc_dia_his"), ("bgc_settings", "wrt_bgc_dia_avg"),
                    ("imex_igw_settings", "imex_igw")})
    newer = sorted(f"{g.upper()} {n}" for g, vals in r.settings.items() for n in vals
                   if (g, n) not in old_names and _nml_get(nml, g, n) is not None)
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
        r.errors.append(f"a case set up after {pr_label(len(PRS[BRANCH]) - 1)} has no cppdefs.opt: there is nothing to "
                        "convert")

    # Keys with nothing to set, retired keys, and the rest
    for key in sorted(keys):
        if key in prs and key not in active or key in BEFORE_0_16_0 and since.pos >= 0:
            when = prs[key][1] if key in prs else "before 0.16.0"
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


def _group_lines(lines, group):
    """The indices of the lines of the namelist group `group` (from its &group line to the
    line that ends it with /), or None."""
    start = None
    for i, line in enumerate(lines):
        code, _ = _split_comment(line)
        if start is None:
            m = re.match(r"\s*&" + re.escape(group) + r"\b", code, re.I)
            if not m:
                continue
            start, code = i, code[m.end():]
        quote = None
        for c in code:
            if quote:
                if c == quote:
                    quote = None
            elif c in "'\"":
                quote = c
            elif c == "/":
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


def write_namelist(src, dst, result):
    """Write `src` with the result's settings into `dst`, keeping comments and layout, with
    renamed switches under their new names. Returns the problems found when reading `dst`
    back: a setting that did not come out as converted, or an old name left behind."""
    try:
        import f90nml
    except ImportError:
        sys.exit("convert_cppdefs.py needs the Python package f90nml (conda install -c conda-forge f90nml)")
    import io
    text, patch = _edit_text(src.read_text(), result)
    out = io.StringIO()
    f90nml.patch(io.StringIO(text), patch, out)
    dst.write_text(out.getvalue())
    try:
        new = f90nml.read(str(dst))
    except Exception as e:   # f90nml raises assertion and value errors on bad input
        return [f"{dst} cannot be read back as a namelist ({type(e).__name__}: {e})"]
    problems = []
    for group, values in result.settings.items():
        for name, value in values.items():
            got = _nml_get(new, group, name)
            if not _same(got, value):
                problems.append(f"{dst}: {group.upper()} {name} came out as {got!r}, not {_fmt(value)}")
    for group, renames in result.rename.items():
        for old in renames:
            if _nml_get(new, group, old) is not None:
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
    if not result.settings and not result.rename and not result.errors:
        print(f"Nothing to convert: no key of {a.cppdefs} still decided anything on {since.label if since else 'release 0.16.0'}, so the "
              "namelist needs no change. Delete cppdefs.opt from the case directory.")
        return 0
    problems = write_namelist(a.namelist, out, result)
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
