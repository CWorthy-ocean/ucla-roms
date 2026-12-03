# ROMS build options (compile-time)
ROMS settings are read at runtime from a namelist file (see [runtime settings](runtime_settings.md)). ROMS has no compile-time switches: the CPP keys that a case's `cppdefs.opt` used to set are namelist settings now, or were retired, and there is no `cppdefs.opt`. ROMS prints the settings that replaced the keys at start-up (`Settings: ...`) and writes them as the global attribute `settings` of its output files, in place of the attribute `CPPS`.

Two choices remain at compile time, the build options of `make` below. Each case still compiles in its own directory, because it may bring source files of its own (an analytical case's `ana_grid.h`, `ana_init.h` and so on): the build copies `src/` into the case's `Compile/` directory and overlays the case's own `*.h`, `*.F` and `*.F90` files.

### Biogeochemistry (MARBL)

The biogeochemical (BGC) model, MARBL, is a build option: build with `make MARBL=yes` (needs `MARBL_ROOT`; the default is `MARBL=no`) and set `use_marbl = .true.` in [`MARBL_BIOGEOCHEMISTRY_SETTINGS`](runtime_settings.md#marbl_biogeochemistry_settings). (The BEC2 model was retired; see [Retired keys](#retired-keys).)

### Parallel I/O

Parallel I/O is a build option: build with `make PIO=yes` (the default is `PIO=no`). `parallel_io` in [`PIO_SETTINGS`](runtime_settings.md#pio_settings) defaults to the build's value and can be left out; a value set there must match the build. With PIO, ROMS reads and writes NetCDF files with the ParallelIO library: input files are read whole, so skip `partit`, and output is written to joined files, so skip `ncjoin` (particle output is the exception: it stays one file per rank). Write input files in a classic NetCDF format (for example `NETCDF3_64BIT_OFFSET`): PIO reads input through PnetCDF, which cannot read NetCDF-4 files. Building needs `PIO_ROOT` and `PNETCDFHOME` (see [Installing ParallelIO](../installation/dependencies.md#installing-parallelio)).

### Converting a case that has a cppdefs.opt

`make` stops in a case directory that still has a `cppdefs.opt`. Convert the file into namelist settings with the converter that comes with ROMS (it needs the Python package `f90nml`):

```
$ROMS_ROOT/Tools-Roms/convert_cppdefs.py cppdefs.opt namelist.nml
```

It reads the case's `cppdefs.opt` (with its `#if`, `#ifdef`, `#else` and `#undef` lines, and files it includes next to it) and its namelist, and writes a new namelist, `namelist_converted.nml` (`-o` names another file; it never writes over its input). The new namelist keeps the comments and the other values of the old one, and sets every setting that replaced a key as the old build had it, including the settings whose default is `.true.` for a key the case did not define: a case built without `NONLIN_EOS` gets `eos = 'linear'`, one built without `LMD_MIXING` gets `vmix_scheme = 'background'`, one built without `OBC_WEST` gets `obc_west = .false.`, and so on (see the tables below). It lists each key and what it became, and the build options to use (`make MARBL=yes`, `make PIO=yes`). Where keys acted together, it writes what the old build did: with `BULK_FRC`, the `ANA_*FLUX` keys had no effect and the case gets `surf_frc_type = 'bulk'`; a `SPONGE` without `UV_VIS2` (or `TS_DIF2`) acted on the tracers (or the momentum) only, and gets `v_sponge = 0` (or `v_sponge_trc = 0`); a case without `SPONGE` gets both `v_sponge = 0` and `v_sponge_trc = 0`, which is no sponge. A combination that no setting reproduces, such as `ANA_STFLUX` in a flux-forced build without `ANA_SMFLUX`, stops the conversion. A key whose feature was retired also stops the conversion, and no namelist is written, unless you give `--force`. The converter reads the new namelist back and stops if a setting did not come out as converted. Then delete `cppdefs.opt`.

By default the converter takes the case to be one of release 0.16.0 or earlier, on which every key decided and a key missing from `cppdefs.opt` meant that its feature was off. A case set up on a development version of ROMS between 0.16.0 and pull request #521 (which removed `cppdefs.opt`) had some of its keys converted already, and its namelist holds those settings. Give that version with `--since`, as the number of the last ucla-roms pull request it included (`--since 513`, or `#513`) or as a commit of `main` (`--since 4227b072`). A commit after #521, or before 0.16.0, is placed by its git history when the converter runs in a ucla-roms checkout; a commit from a pull request's branch is refused, because that pull request may already have converted some of its keys: give a pull request number instead:

```
$ROMS_ROOT/Tools-Roms/convert_cppdefs.py cppdefs.opt namelist.nml --since 513
```

Only the keys converted after that version are then converted; the settings of the earlier ones in the namelist are left as they are. The converter holds the list of pull requests and the keys each converted or retired. Without `--since`, a namelist that already holds settings that replaced keys stops the conversion and asks for `--since`; so does a `cppdefs.opt` that lacks every key the case's version still had (`UV_ADV`, `MASKING`, ...). With `--since`, a key that ROMS already refused on that version cannot be in the case's `cppdefs.opt`, and stops the conversion. When no key is left to convert (a case set up after #519, for example), the converter writes nothing and says that `cppdefs.opt` can be deleted. Don't delete a `cppdefs.opt` without converting it: on a version between 0.16.0 and #521, a missing key still meant that its feature was off.

`make` also stops when the case's own source files still use a former key in a preprocessor line (`#ifdef MASKING`, `#if defined SALINITY`, ...), include `cppdefs.opt`, or pass a former key with `-D` in the case's own `Makedefs.inc`, and when that `Makedefs.inc` still reads `cppdefs.opt` (one copied from an older ROMS; start again from `src/Makedefs.inc`): ROMS defines none of the keys now, so the code they guard would silently drop out. The message names the file, the line and what to write instead: for `MASKING`, delete the `#ifdef MASKING` and `#endif` lines and keep the code between them; for `SALINITY`, write `if (salinity)`. ROMS still defines `MPI`, `SOLVE3D`, `EXACT_RESTART` and, with the build options, `MARBL` and `PARALLEL_IO`, so case files may keep testing those.

Release 0.17 also moved and renamed namelist settings (the boundary settings into `BOUNDARY_SETTINGS`, the surface restoring into `SURFACE_RESTORING_SETTINGS`, the equation of state into `EOS_SETTINGS`, and so on; see the [runtime settings](runtime_settings.md)), and ROMS stops on the old names. The converter applies these moves and renames to the namelist after the keys, by what it finds there, so it serves a namelist of release 0.16.0 and one of a development version alike, and leaves alone what is not old. It moves each setting with its value and comment, writes `vmix_scheme` for `lmd_mixing` and `ana_vmix`, `cdr_forcing_type` for the three `cdr_forcing_*` flags, and `v_sponge = 0` and `v_sponge_trc = 0` for `use_boundary_sponge = .false.`, and stops when two values for one new setting differ.

### Converting a namelist without a cppdefs.opt

A case that has no `cppdefs.opt` (set up after pull request #521) may still have a namelist of release 0.16.0 or of a development version, with settings that moved or were renamed in release 0.17. Convert only its namelist:

```
$ROMS_ROOT/Tools-Roms/convert_cppdefs.py --namelist-only namelist.nml
```

It writes `namelist_converted.nml` (`-o` names another file, `--overwrite` replaces an existing one, `--force` writes the file although a setting cannot be converted) and prints each setting it moved. When nothing in the namelist is old, it says so and writes no file. Use the new namelist in place of the old one.

### Retired keys

These keys were removed together with their code, so a case that defined one cannot be reproduced: most of them no longer compiled, `AKIMA_V` and `BBL` had no effect, `BULK_DIFFERENCE` and `INT_AT_W_POINTS` were broken, `TR` and `ISWAKE_XXX` were experiments that changed the results, the BEC2 biogeochemical model was retired in favour of `MARBL`, and `AKIMA`, `LMD_DDMIX`, `MERGE_OVERLAP`, `NEUMANN_UV`, `DIAGNOSTICS_NHMG` and `NHMGDIAG` were unused (the two NHMG diagnostics were unfinished: their arrays were never allocated, so ROMS stopped at start-up). The converter reports each of them, and writes no namelist unless you give `--force`.

| Switch | What it was |
|--------|-------------|
| `TS_DIF4` | Biharmonic tracer diffusion along sigma-surfaces |
| `EASTERN_WALL`, `WESTERN_WALL`, `NORTHERN_WALL`, `SOUTHERN_WALL` | Treat a boundary as a wall in the biharmonic diffusion of `TS_DIF4` |
| `MY25_MIXING` | Mellor-Yamada level 2.5 vertical mixing (only its arrays and the `akq_bak` namelist key existed) |
| `NON_TRADITIONAL` | Horizontal components of the Coriolis force |
| `DIURNAL_SRFLUX` | Diurnal modulation of daily-averaged shortwave radiation |
| `ALLOW_SINGLE_BLOCK_MODE` | Mixed tiled and single-block OpenMP execution |
| `PRINT_TILE_RANGES` | Print the subdomain bounds of each MPI rank |
| `BIO_1ST_USTREAM_TEST` | First-order upstream advection of the biogeochemical tracers |
| `AKIMA_V` | Unused (vertical tracer fluxes come from the `advection` module) |
| `BBL` | Unused (bottom boundary layer of the BEC sediment module) |
| `OBC_M2ORLANSKI` | Orlanski scheme for the normal barotropic velocity; use `obc_m2` in [`BOUNDARY_SETTINGS`](runtime_settings.md#boundary_settings) |
| `OBC_M3SPECIFIED` | Specified (clamped) baroclinic velocities at open boundaries; use `obc_m3` in [`BOUNDARY_SETTINGS`](runtime_settings.md#boundary_settings) |
| `OBC_TSPECIFIED` | Specified (clamped) tracers at open boundaries; use `obc_t` in [`BOUNDARY_SETTINGS`](runtime_settings.md#boundary_settings) |
| `LEGACY_ORLANSKI` | Orlanski scheme of the tangential barotropic velocity, instead of the upwind condition |
| `OBC_Z2ORLANSKI` | Orlanski scheme of the sea level |
| `W_FRC_BRY`, `OBC_WSPECIFIED` | Boundary data for the vertical velocity (NHMG) at the southern and northern boundaries |
| `ANA_BRY` | Analytical lateral boundary data |
| `TAU_CORRECTION` | Wind-stress correction toward observations from extra input fields |
| `TR` | Experimental weights of the fluxes that couple the baroclinic and barotropic velocities |
| `ISWAKE_XXX` | Constant-flux inflow condition for the barotropic velocity at the western boundary |
| `BULK_DIFFERENCE`, `INT_AT_W_POINTS` | Alternative forms of the KPP bulk Richardson number; no code was left for them, so defining one skipped the integral |
| `BIOLOGY_BEC2` | The BEC2 biogeochemical model; use `MARBL` |
| `BEC2_DIAG` | Diagnostics of BEC2; use `MARBL` and `wrt_bgc_dia_his` or `wrt_bgc_dia_avg` |
| `DAILYPAR_BEC` | Daily-averaged photosynthetically available radiation in BEC2 |
| `DAILYPAR_PHOTOINHIBITION` | Daily-averaged photosynthetically available radiation for the photoinhibition of nitrification in BEC2 |
| `NO3_RESTORE` | Nitrate restoring in BEC2 |
| `Ncycle_SY` | Nitrogen cycle with NO2, N2O and N2 tracers in BEC2 |
| `TDEP_REMIN` | Temperature-dependent particulate remineralization in BEC2 |
| `CONST_TRACERS` | Hold the tracers constant in time |
| `FILAMENT_IDEAL` | Declared the filament case's depth `hd = 1000` in `analytical.F90`; such a case's `ana_init.h` now declares it |
| `ANA_PIPES`, `ANA_RIVER_USWC` | Let an analytical grid (`ana_grid.h`) place pipes, or use `LLm` and `MMm`; a case's `ana_grid.h` can now always do both |
| `AKIMA` | Fourth-order Akima interpolation (harmonic averaging of the differences) for horizontal tracer advection in the predictor step |
| `LMD_DDMIX` | Double-diffusive mixing (Large et al., 1994) |
| `MERGE_OVERLAP` | Set the KPP surface and bottom boundary layers both to the whole water column where they overlap |
| `NEUMANN_UV` | Neumann conditions at the surface and the bottom for the spline vertical advection of `u` and `v` (`compute_vert_rhs_uv_terms.h`); never in the template `cppdefs.opt` |
| `DIAGNOSTICS_NHMG`, `NHMGDIAG` | Diagnostics of the non-hydrostatic vertical momentum equation (NHMG); not finished. NHMG itself is the namelist key `nhmg` |

### Keys that became settings

These keys are namelist settings now (or build options). The converter writes each setting as the old build had it.

| Switch | Namelist setting |
|--------|------------------|
| `SFLX_CORR`, `QCORRECTION`, `CFLX_CORR` | `restore_sss`, `restore_sst`, `restore_dic_alk` in [`SURFACE_RESTORING_SETTINGS`](runtime_settings.md#surface_restoring_settings) (default `.false.`), with the rates `dSSSdt`, `dSSTdt` and `dCdt` in the same group |
| `UV_VIS2` | `visc2` in [`LATERAL_VISC_SETTINGS`](runtime_settings.md#lateral_visc_settings) (`0` for none), and the boundary sponge |
| `TS_DIF2` | `tnu2` in [`TRACER_DIFF2`](runtime_settings.md#tracer_diff2) (`0` for none), and the boundary sponge |
| `SPONGE` | `v_sponge` and `v_sponge_trc` in [`V_SPONGE_SETTINGS`](runtime_settings.md#v_sponge_settings); no sponge is `v_sponge = 0` and `v_sponge_trc = 0`, which a case without the key must set. The sponge now acts on both the momentum and the tracers; the old build added it to the viscosity only with `UV_VIS2` and to the diffusivity only with `TS_DIF2`, so a case without one of those sets `v_sponge = 0` or `v_sponge_trc = 0` |
| `SPONGE_TUNE` | `apply_sponge_tune` in [`SPONGE_TUNE_SETTINGS`](runtime_settings.md#sponge_tune_settings) (default `.false.`) |
| `DIAGNOSTICS` | `diag_uv` and `diag_trc` in [`DIAGNOSTICS_SETTINGS`](runtime_settings.md#diagnostics_settings) (default `.false.`) |
| `CDR_FORCING` | `cdr_source` in [`CDR_FRC_SETTINGS`](runtime_settings.md#cdr_frc_settings) (default `.false.`), with `cdr_forcing_type` |
| `CDR_LITE` | `nt_cdr_oae` or `nt_cdr_dor` above 0 in [`PARAM_SETTINGS`](runtime_settings.md#param_settings) (default 0) |
| `UPSCALING` | `do_upscale` in [`UPSCALE_SETTINGS`](runtime_settings.md#upscale_settings) (default `.false.`) |
| `OBC_WEST`, `OBC_EAST`, `OBC_SOUTH`, `OBC_NORTH` | `obc_west`, `obc_east`, `obc_south`, `obc_north` in [`BOUNDARY_SETTINGS`](runtime_settings.md#boundary_settings) (default `.true.`) |
| `OBC_M2FLATHER`, `OBC_M2SPECIFIED` | `obc_m2 = 'flather'` (the default) or `'specified'` in [`BOUNDARY_SETTINGS`](runtime_settings.md#boundary_settings); neither key: `'gradient'` |
| `OBC_M3ORLANSKI` | `obc_m3 = 'orlanski'` (the default) in [`BOUNDARY_SETTINGS`](runtime_settings.md#boundary_settings); without the key: `'gradient'` |
| `OBC_TORLANSKI` | `obc_t = 'orlanski'` (the default) in [`BOUNDARY_SETTINGS`](runtime_settings.md#boundary_settings); without the key: `'gradient'` |
| `OBC_RAD_NORMAL`, `OBC_RAD_NPO` | `obc_rad = 'normal'` or `'npo'` in [`BOUNDARY_SETTINGS`](runtime_settings.md#boundary_settings) (default `'oblique'`); with both keys, `OBC_RAD_NORMAL` decided |
| `M3_FRC_BRY`, `T_FRC_BRY` | `use_m3_boundary_data`, `use_t_boundary_data` in [`BOUNDARY_SETTINGS`](runtime_settings.md#boundary_settings) (default `.true.`) |
| `M2_FRC_BRY`, `Z_FRC_BRY` | `obc_m2` in [`BOUNDARY_SETTINGS`](runtime_settings.md#boundary_settings) decides which data are read |
| `EW_PERIODIC`, `NS_PERIODIC` | `ew_periodic`, `ns_periodic` in [`BOUNDARY_SETTINGS`](runtime_settings.md#boundary_settings) (default `.false.`) |
| `BULK_FRC` | `surf_frc_type = 'bulk'` (the default) in [`SURF_FRC_SETTINGS`](runtime_settings.md#surf_frc_settings); without the key: `'flux'` |
| `ANA_SMFLUX`, `ANA_STFLUX`, `ANA_SSFLUX`, `ANA_SRFLUX` | `surf_frc_type = 'none'` in [`SURF_FRC_SETTINGS`](runtime_settings.md#surf_frc_settings) (all surface fluxes zero) for a case with `ANA_SMFLUX` and without `BULK_FRC`. With `BULK_FRC` these keys had no effect (`'bulk'`); without `BULK_FRC` and `ANA_SMFLUX`, `ANA_SSFLUX` had none (`'flux'`), and `ANA_STFLUX` or `ANA_SRFLUX` zeroed one of the fluxes read from the files, which no setting reproduces |
| `ANA_GRID` | `ana_grid` in [`GRID_SETTINGS`](runtime_settings.md#grid_settings) (default `.false.`): the grid from the case's `ana_grid.h` |
| `ANA_INITIAL` | `ana_initial` in [`INITIAL_CONDITIONS`](runtime_settings.md#initial_conditions) (default `.false.`): the initial state from the case's `ana_init.h` |
| `ANA_VMIX` | `vmix_scheme = 'analytical'` in [`VERTICAL_MIXING_SETTINGS`](runtime_settings.md#vertical_mixing_settings): `Akv` and `Akt` from the case's `ana_vmix.h` |
| `PACIFIC` | `sponge_profile = 'cosine'` in [`V_SPONGE_SETTINGS`](runtime_settings.md#v_sponge_settings) (default `'linear'`) |
| `LINEAR_DRAG_ONLY` | `linear_drag` in [`BOTTOM_DRAG_SETTINGS`](runtime_settings.md#bottom_drag_settings) (default `.false.`) |
| `SALINITY` | `salinity` in [`PARAM_SETTINGS`](runtime_settings.md#param_settings) (default `.true.`; `.false.` for a temperature-only case). In a case's own `ana_*.h`, write `if (salinity)` where it had `#ifdef SALINITY` |
| `MPI_MASKING` | `mpi_masking` in [`PARAM_SETTINGS`](runtime_settings.md#param_settings) (default `.false.`); needs `parallel_io = .true.` |
| `MARBL` | The build option `make MARBL=yes`, and `use_marbl` in [`MARBL_BIOGEOCHEMISTRY_SETTINGS`](runtime_settings.md#marbl_biogeochemistry_settings) (default `.false.`) |
| `PCO2AIR_FORCING`, `NOX_FORCING`, `NHY_FORCING` | `use_xco2air_forcing`, `use_nox_forcing`, `use_nhy_forcing` in [`MARBL_BIOGEOCHEMISTRY_SETTINGS`](runtime_settings.md#marbl_biogeochemistry_settings) (default `.true.`); a MARBL case built without a key must now set the matching setting to `.false.` |
| `MARBL_DIAGS` | `wrt_bgc_dia_his` and `wrt_bgc_dia_avg` in [`BGC_SETTINGS`](runtime_settings.md#bgc_settings) (default `.false.`) |
| `PARALLEL_IO` | The build option `make PIO=yes`, and `parallel_io` in [`PIO_SETTINGS`](runtime_settings.md#pio_settings) (default: the build's) |
| `ADV_ISONEUTRAL` | `adv_isoneutral` in [`NUMERICS_SETTINGS`](runtime_settings.md#numerics_settings) (default `.false.`) |
| `UPSTREAM_TS_LAND_CURV` | `upstream_ts_land_curv` in [`NUMERICS_SETTINGS`](runtime_settings.md#numerics_settings) (default `.false.`) |
| `PARABOLIC_SPLINES` | `parabolic_splines` in [`NUMERICS_SETTINGS`](runtime_settings.md#numerics_settings) (default `.false.`) |
| `NONLIN_EOS` | `eos = 'nonlinear'` (the default) in [`EOS_SETTINGS`](runtime_settings.md#eos_settings); without the key: `eos = 'linear'`, which a case built without it must now set |
| `SPLIT_EOS` | None: `eos = 'nonlinear'` always uses the split form, as every build with `NONLIN_EOS` did |
| `LMD_MIXING` | `vmix_scheme = 'lmd'` (the default) in [`VERTICAL_MIXING_SETTINGS`](runtime_settings.md#vertical_mixing_settings); a case built without the key must now set `vmix_scheme = 'background'` (or `'analytical'` with `ANA_VMIX`) |
| `LMD_KPP` | `lmd_kpp` in [`VERTICAL_MIXING_SETTINGS`](runtime_settings.md#vertical_mixing_settings) (default `.true.`); a case built without the key must now set `lmd_kpp = .false.` |
| `LMD_BKPP` | `lmd_bkpp` in [`VERTICAL_MIXING_SETTINGS`](runtime_settings.md#vertical_mixing_settings) (default `.true.`); a case built without the key must now set `lmd_bkpp = .false.` |
| `LMD_NONLOCAL` | `lmd_nonlocal` in [`VERTICAL_MIXING_SETTINGS`](runtime_settings.md#vertical_mixing_settings) (default `.true.`); a case built without the key must now set `lmd_nonlocal = .false.` |
| `LMD_RIMIX` | `lmd_rimix` in [`VERTICAL_MIXING_SETTINGS`](runtime_settings.md#vertical_mixing_settings) (default `.true.`); a case built without the key must now set `lmd_rimix = .false.` |
| `LMD_CONVEC` | `lmd_convec` in [`VERTICAL_MIXING_SETTINGS`](runtime_settings.md#vertical_mixing_settings) (default `.false.`); it needs `vmix_scheme = 'lmd'` and `lmd_rimix`, without which the key had no effect |
| `UV_ADV` | `uv_adv` in [`NUMERICS_SETTINGS`](runtime_settings.md#numerics_settings) (default `.true.`); a case built without the key must now set `uv_adv = .false.` |
| `UV_COR` | `uv_cor` in [`NUMERICS_SETTINGS`](runtime_settings.md#numerics_settings) (default `.true.`); a case built without the key must now set `uv_cor = .false.` |
| `CURVGRID` | `curvgrid` in [`GRID_SETTINGS`](runtime_settings.md#grid_settings) (default `.true.`); a case built without the key must now set `curvgrid = .false.` |
| `SPHERICAL` | `spherical` in [`GRID_SETTINGS`](runtime_settings.md#grid_settings) (default `.true.`); a case built without the key must now set `spherical = .false.` |
| `MASKING` | None: land masking is always on (a grid without land has masks of ones). A case's own `ana_*.h` must lose its `#ifdef MASKING` and `#endif` lines (keep the code between them): `make` stops otherwise |

`NHMG` is no longer a key either, but its code stays: the non-hydrostatic solver (the NHMG library in `NHMG/src`) is now compiled and linked into every build, and the namelist key `nhmg` in the optional group [`NHMG_SETTINGS`](runtime_settings.md#nhmg_settings) switches it on at run time. The library is no longer built separately with `make nhmg`.

### Keys with no effect now

`SOLVE3D` (the model is always three-dimensional), `TIDES` (set in `TIDAL_FRC_SETTINGS`), `EXACT_RESTART`, `CORR_COUPLED_MODE`, `EXTRAP_BAR_FLUXES`, `IMPLCT_NO_SLIP_BTTM_BC`, `VAR_RHO_2D`, `SEA_ICE_NOFLUX`, `PARALLEL_FILES`, `EXCHANGE`, `MPI_SILENT_MODE`, `MPI` and `DBLEPREC` are always on; `SPLIT_EOS`, `M2_FRC_BRY` and `Z_FRC_BRY` are decided by `eos` and `obc_m2`; `AKIMA_V` and `BBL` had no effect, and an analytical grid can always place pipes and use `LLm` and `MMm` (`ANA_PIPES`, `ANA_RIVER_USWC`). The converter drops these. Any other name a `cppdefs.opt` defines had no effect on ROMS's own code either; the converter warns about it.
