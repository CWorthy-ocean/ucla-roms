# ROMS simulation settings (runtime)

ROMS settings are read at runtime from a namelist file. ROMS has no compile-time switches (CPP keys) now: the only compile-time choices are the build options `make MARBL=yes` and `make PIO=yes`, and a case that still has a `cppdefs.opt` can be converted into namelist settings (see [compile-time settings](compile_time_settings.md)). ROMS prints the settings that replaced the CPP keys at start-up (`Settings: ...`) and writes them as the global attribute `settings` of its output files, as `key=value` pairs separated by blanks, for example `MARBL=yes PIO=no salinity=.true. ... eos='nonlinear' ... vmix_scheme='lmd' ...`.

Pass the namelist file to the ROMS executable as its first argument:

```
mpirun -n 64 ./roms my_namelist.nml
```

With the standard tiling (no tiles skipped over land, as `mpi_masking` does), the number of MPI processes must equal `NP_XI * NP_ETA` from `PARAM_SETTINGS`.

Start from `$ROMS_ROOT/src/namelist.nml`, which contains the groups below. Every setting has a default in the code, listed with it below (a few settings of the required groups, such as `dt`, have none: ROMS stops with a message naming one that is left out), so a namelist needs only what differs from the defaults. Most `IMPLICIT_FS` solver settings are described below but left out of the template, so their defaults apply.

- **Required groups:** `PARAM_SETTINGS`, `GRID_SETTINGS`, `S_COORD`, `TIME_STEPPING`, `INITIAL_CONDITIONS`, `SIMULATION_NAME_SETTINGS`, `EOS_SETTINGS` and `BOTTOM_DRAG_SETTINGS`. ROMS stops at start-up when one is missing.
- **Every other group is optional.** A group that is left out (or a setting left out of a group) has its defaults. Without `SURF_FRC_SETTINGS` there is no surface forcing (`surf_frc_type = 'none'`; with the group present the default is `'bulk'`), and without `FORCING_FILES` there are no forcing files. A group that ROMS used to read only under some condition (the wall slipperiness `gamma2`, the restoring settings, the linear equation of state, `BGC_SETTINGS`) is read whenever it is present, and its settings are used where they apply.
- **Start-up check.** Before it reads the groups, ROMS scans the namelist file for names it does not know. It stops on a group or setting that a release retired, with a message that names the replacement and points to the converter `Tools-Roms/convert_cppdefs.py` (see [compile-time settings](compile_time_settings.md#converting-a-case-that-has-a-cppdefsopt)), and on a group name that no part of ROMS reads, which is a misspelling that would otherwise be skipped without a word. `TILE_SETTINGS` and `PASSIVE_TRACERS` (read by the GPU model only) and `ERROR_HANDLING_SETTINGS` are accepted. A misspelled setting inside a known group stops ROMS when the group is read.

The sections follow the order of the template: the run (`SIMULATION_NAME_SETTINGS`, `TIME_STEPPING`), the domain (`PARAM_SETTINGS`, `GRID_SETTINGS`, `S_COORD`, `BOUNDARY_SETTINGS`), the files (`INITIAL_CONDITIONS`, `FORCING_FILES`, `PIO_SETTINGS`), the forcing (`SURF_FRC_SETTINGS`, `SURFACE_RESTORING_SETTINGS`, `RIVER_FRC_SETTINGS`, `TIDAL_FRC_SETTINGS`, `PIPE_FRC_SETTINGS`), the physics (`EOS_SETTINGS` to `NHMG_SETTINGS`), the biogeochemistry and CDR (`MARBL_BIOGEOCHEMISTRY_SETTINGS`, `CDR_FRC_SETTINGS`, `CDR_LITE_SETTINGS`), nesting (`EXTRACT_DATA_SETTINGS`, `UPSCALE_SETTINGS`) and the output settings.

### `SIMULATION_NAME_SETTINGS`
(read by module `roms_read_write.F90`)

Required.

|  Setting      | Description   |
| ------------- | ------------- |
| `output_root_name` | output file prefix (e.g. `roms_bgc.20120101120000.nc`) (default `"roms"`) |
| `title` |  title used in output metadata (default `"my roms run"`) |

### `TIME_STEPPING`
(read by module `scalars.F90`)

Required.

|  Setting      | Description   |
| ------------- | ------------- |
| `ntimes` | Number of time steps in this run (required: the run stops without it) |
| `dt` | Time step (seconds) (required: the run stops without it) |
| `ndtfast` | Mode-splitting ratio. Number of "fast" time-steps (for 2D equations) per "slow" timestep (`dt`). Not used with `fs_mode = 'implicit'` (`IMPLICIT_FS`) or `offline = .true.` (`OFFLINE_SETTINGS`), where it may be left out; required with the split free surface: the run stops without it |
| `ninfo` | Number of steps between runtime diagnostics printed to standard output (default 1) |
| `code_check_mode` | Format the runtime diagnostics in standard output for code testing (default `.false.`) |
| `reference_date` | Calendar date (year, month, day) of model time zero (default `2000, 1, 1`). It sets the dates in output file names and the reference date in the description (`long_name`) of the output time variable. Use the reference date the input files were made with (roms-tools' `model_reference_date`, by default 2000-01-01) |

### `PARAM_SETTINGS`
(read by module `param.F90`)

Required.

These settings specify the grid size, MPI decomposition, and number of tracers.

| Setting | Description |
|--------|-------------|
| `NP_XI` | Number of MPI processors in XI (~x) direction (default `1`) |
| `NP_ETA` | Number of MPI processors in ETA (~y) direction (default `1`) |
| `LLm` | Number of grid points in XI direction (required: the run stops without it) |
| `MMm` | Number of grid points in ETA direction (required: the run stops without it) |
| `nz` | Number of vertical levels (required: the run stops without it) |
| `nt_passive` | Number of passive tracers (`passive_tracer<n>`). They are in the history file unless `wrt_passive` is `.false.` (default `0`) |
| `nt_cdr_oae` | Number of OAE `CDR_LITE` tracer pairs. Each pair is an ALK-mimicking and a DIC-mimicking passive tracer (`CDR_OAE_ALK<n>`, `CDR_OAE_DIC<n>`), so it adds two tracers. Their air-sea CO2 exchange is computed whenever there are `CDR_LITE` tracers. (default `0`) |
| `nt_cdr_dor` | Number of DOR (DIC-mimicking) `CDR_LITE` tracers (`CDR_DOR_DIC<n>`). The `CDR_LITE` tracers are in the history file unless `wrt_passive` is `.false.` (default `0`) |
| `nt_bgc` | Number of biogeochemical tracers: MARBL's tracer count (32 with its defaults) with `use_marbl = .true.`, else 0. ROMS stops on any other value |
| `salinity` | `.true.` (default): the model carries salinity, the second tracer. `.false.`: temperature is the only active tracer (passive and CDR_LITE tracers then start at the second tracer), the linear equation of state has no salt term, the nonlinear one uses a salinity of 34.5, and no salt, `AKs` or forcing-output `ssflx` is written. Replaces the cpp key `SALINITY`. ROMS stops with `salinity = .false.` and `restore_sss`, or with `use_marbl = .true.` (MARBL and its CDR outputs read salinity) |
| `mpi_masking` | `.true.`: choose the MPI tiling at start-up from the land mask, without the tiles that are entirely land (default `.false.`). `NP_XI` and `NP_ETA` are then overwritten; launch with at least as many ranks as the selected tiling needs, and extra ranks exit at start-up. No `partit` step is needed. Needs a build with PIO (`make PIO=yes`) and a joined grid file (ROMS stops otherwise), and not with `ana_grid`. Replaces the cpp key `MPI_MASKING` |

### `GRID_SETTINGS`
(read by module `dimensions.F90`)

Required.

| Setting | Description |
|--------|-------------|
| `grdname` | Grid file path (NetCDF) defining model domain; not used with `ana_grid = .true.` (default `"roms_grid.nc"`) |
| `ana_grid` | `.true.`: an analytical grid, set by the case's `ana_grid.h` (default `.false.`). Not with `mpi_masking` |
| `spherical` | A spherical grid (default `.true.`): ROMS reads `lon_rho` and `lat_rho` from the grid file (or `lonr`, `latr` from `ana_grid.h`), computes the Coriolis parameter `f` from the latitude, and writes `lon_rho`, `lat_rho` to its output. With `.false.`, a Cartesian grid: `x_rho`, `y_rho`, `f` and the domain lengths `xl`, `el`. A grid file whose variable `spherical` is `'T'` stops a run with `spherical = .false.`, and so does an analytical grid whose `ana_grid.h` does not set the coordinates of the setting (`lonr`, `latr` or `xr`, `yr`). Parameterized and depth-profile CDR releases and upscaling output need `.true.`. Replaces the cpp key `SPHERICAL` |
| `curvgrid` | An orthogonal curvilinear grid (default `.true.`): ROMS reads the grid angle `angle` (used by the extraction output) and writes it to its output, and with `uv_adv` ([`NUMERICS_SETTINGS`](#numerics_settings)) adds the curvilinear metric terms to momentum advection. Replaces the cpp key `CURVGRID` |

ROMS prints `spherical` and `curvgrid` at start-up. A case built without the former cpp key `SPHERICAL` or `CURVGRID` must set the matching setting to `.false.`, since they default to `.true.`.

### `S_COORD`
(read by module `scoord.F90`)

Required.

These settings control the vertical sigma co-ordinate system. For more information, see [this documentation page](https://roms-tools.readthedocs.io/en/latest/methods.html#vertical-coordinate-system).

| Setting | Description |
|--------|-------------|
| `theta_s` | S-coordinate surface stretching parameter (required: the run stops without it) |
| `theta_b` | S-coordinate bottom stretching parameter (required: the run stops without it) |
| `hc` | Critical depth (m) controlling vertical stretching transition (required: the run stops without it) |

### `BOUNDARY_SETTINGS`
(read by module `open_boundary_mod.F90`)

Optional: without the group no direction is periodic and all four sides are open, with the defaults below. A side that is not open is closed (a wall), and its boundary data are not read. Sides in a periodic direction are never open: `obc_west` and `obc_east`, or `obc_south` and `obc_north`, are then ignored, with a line at start-up. Input and output files of a periodic domain have the same dimensions as those of any other (`LLm+2` by `MMm+2` rho points); the first and last points in a periodic direction are copies of the points at the other end.

| Setting | Description |
|--------|-------------|
| `ew_periodic` | The domain is periodic in the west-east direction (default `.false.`) |
| `ns_periodic` | The domain is periodic in the south-north direction (default `.false.`) |
| `obc_west`, `obc_east`, `obc_south`, `obc_north` | That side is open (default `.true.` for each). West is the side of the MPI ranks in column 0, east column `NP_XI-1`, south row 0, north row `NP_ETA-1` |
| `obc_m2` | Scheme of the sea level and the barotropic velocities: `'flather'` (the default; reads `zeta`, `ubar` and `vbar`), `'specified'` (clamped to the data; reads `ubar` and `vbar`) or `'gradient'` (zero gradient; reads no data) |
| `obc_m3` | Scheme of `u` and `v` (and `w`, if non-hydrostatic): `'orlanski'` (radiation, the default) or `'gradient'` (zero gradient) |
| `obc_t` | Scheme of the tracers: `'orlanski'` (the default) or `'gradient'` |
| `obc_rad` | Phase speed of the Orlanski scheme of `u` and `v`: `'oblique'` (the default), `'normal'` (from the normal gradient only) or `'npo'` (the phase speed of `'oblique'`, with no propagation along the boundary) |
| `use_m3_boundary_data` | Relax `u` and `v` toward boundary data while water flows in (default `.true.`; reads `u` and `v`). Non-hydrostatic runs (`nhmg`) also relax `w` toward 0 at the western and eastern sides; no `w` data are read. No effect with `obc_m3 = 'gradient'` |
| `use_t_boundary_data` | Relax the tracers toward boundary data while water flows in (default `.true.`; reads every tracer). No effect with `obc_t = 'gradient'` |
| `ubind` | Binding velocity (m/s) of the open boundaries with Orlanski radiation (default `0`). Used only with an open side, `obc_m3 = 'orlanski'` and `use_m3_boundary_data = .true.`; the output files have the attribute `ubind` only then |

Boundary data that are read must be in the forcing files for every open side (the tracers of the biogeochemical model have their own rules for missing variables); the run stops if a variable is missing. An unknown value of `obc_m2`, `obc_m3`, `obc_t` or `obc_rad` stops the run.

Tracer advection through an open-boundary face is upwind on inflow: the corrector step uses the ghost-cell value, which the tracer boundary condition relaxes toward the boundary data while water flows in. Outflow faces use the interior advection scheme. This needs no setting and applies to every tracer on every open side.

### `INITIAL_CONDITIONS`
(read by module `roms_read_write.F90`)

Required.

| Setting | Description |
|--------|-------------|
| `inifile` | Initial conditions NetCDF file path. With `ana_initial = .true.` it may be empty; a file named here (for example a restart file) is read over the analytical state (default empty) |
| `ana_initial` | `.true.`: start from the analytical state set by the case's `ana_init.h` (default `.false.`) |

### `FORCING_FILES`
(read by module `roms_read_write.F90`)

Optional: without the group there are no forcing files.

| Setting | Description |
|--------|-------------|
| `frcfiles` | Comma-separated list of strings of forcing NetCDF file paths (boundary, surface, river, etc.) (default empty: no forcing files) |

### `PIO_SETTINGS`
(read by module `pio_roms.F90`)

Read in every build. Whether ROMS uses parallel I/O (PIO) is decided when the model is compiled, not by the namelist: a build made with `make PIO=yes` reads and writes joined NetCDF files with the ParallelIO library, and a build without PIO reads and writes one file per rank (`partit` the inputs, `ncjoin` the output). There is no setting for it here (it replaces the cpp key `PARALLEL_IO`), and a namelist that sets `parallel_io` stops the run. `pio_stride` and `pio_direct_read` are used by a PIO build only.

| Setting | Description |
|--------|-------------|
| `pio_stride` | PIO build only. Stride between the MPI ranks that do parallel I/O: ROMS uses `max(1, ranks / pio_stride)` I/O tasks. The default, `1`, makes every rank an I/O task. |
| `pio_direct_read` | How the grid file and the initial or restart file are read at start-up. `'on'` (default): ROMS reads them itself with O_DIRECT, instead of through PIO, when they are classic netCDF (CDF-1, CDF-2 or CDF-5). The results are the same bit for bit, and start-up is much faster on Lustre: on 2 Derecho CPU nodes (Pacific MARBL case, measured on `main`), the grid and a 118-GB restart are read in 32 s instead of 75-78 s. A netCDF-4 file, or a variable that cannot be read this way, is read through PIO as before, and rank 0 says why. `'off'`: read through PIO, as before. Use it on a file system that rejects or slows down O_DIRECT reads (the direct reads were tuned on Lustre), or to rule them out while debugging. `'verify'`: read every variable both ways, report how many values differ (there should be none), and run on PIO's values; for checking a new system. Forcing files and all output always go through PIO. |

### `SURF_FRC_SETTINGS`
(read by module `bulk_frc.F90`)

Optional: without the group there is no surface forcing (`surf_frc_type = 'none'`). With the group present and `surf_frc_type` left out, the default is `'bulk'`.

| Setting | Description |
|--------|-------------|
| `surf_frc_type` | The surface fluxes: `'bulk'` (bulk formulae from the atmospheric fields `uwnd`, `vwnd`, `Tair`, `qair`, `rain`, `lwrad` and `swrad` of the forcing files, the default), `'flux'` (the fluxes `sustr`, `svstr`, `shflux`, `swflux` and `swrad` read from the forcing files) or `'none'` (all surface fluxes zero, as in idealized cases). Default `'bulk'` with the group present, `'none'` without it |
| `interp_bulk_frc` | Interpolate bulk forcing from a 2x coarser input grid if .true. (default `.false.`) |
| `check_bulk_frc_units` | Perform a check that bulk input files have expected units if .true. (default `.false.`) |
| `interp_flux_frc` | Interpolate flux forcing from a 2x coarser input grid if .true. (default `.false.`) |
| `bulk_tair_height` | Height, in m, of the input air temperature `Tair` (default `2.0`, the height in surface forcing from roms-tools: ERA5's `t2m`, CONUS404's `T2`). Set `10.0` for forcing with temperature at 10 m (JRA55-do, CORE) or to reproduce a run made before 2 m became the default. Must be between 0.5 and 100 |
| `bulk_qair_height` | Height, in m, of the input specific humidity `qair` (default `2.0`, the height in surface forcing from roms-tools: humidity from the 2 m dewpoint of ERA5 or CONUS404). Set `10.0` for forcing with humidity at 10 m or to reproduce a run made before 2 m became the default. Must be between 0.5 and 100 |

`uwnd` and `vwnd` must be 10 m winds (as in ERA5 and CONUS404 forcing from roms-tools). The bulk formulae, MARBL's `u10_sqr`, CDR_LITE's gas exchange and the current-feedback stress all take them as 10 m winds.

The restoring of surface salinity, temperature, DIC and ALK is set in [`SURFACE_RESTORING_SETTINGS`](#surface_restoring_settings).

### `SURFACE_RESTORING_SETTINGS`
(read by module `surf_flux.F90`)

Optional: without the group no surface restoring is applied. Each restoring has a switch and a rate: a switch that is `.true.` without its rate stops ROMS, and a rate whose switch is `.false.` is not used (so it may be left out). The rates are piston velocities in cm/day, and the restoring terms need `surf_frc_type = 'bulk'` ([`SURF_FRC_SETTINGS`](#surf_frc_settings)): ROMS stops if a switch is `.true.` with another type.

| Setting | Description |
|--------|-------------|
| `restore_sss` | Restore surface salinity toward `sss` from the forcing files (default `.false.`). Needs the rate `dSSSdt` and `salinity = .true.`: ROMS stops otherwise |
| `dSSSdt` | Sea surface salinity restoring rate as piston velocity (cm/day). Needed with `restore_sss` (no default) |
| `restore_sst` | Restore surface temperature toward `sst` from the forcing files (default `.false.`). Needs the rate `dSSTdt` |
| `dSSTdt` | Sea surface temperature restoring rate as piston velocity (cm/day). Needed with `restore_sst` (no default) |
| `restore_dic_alk` | Restore surface DIC and ALK toward `sDIC` and `sALK` from the forcing files (default `.false.`). Needs the rate `dCdt` and MARBL (`use_marbl = .true.`); ROMS stops if a tracer it needs (`DIC`, `DIC_ALT_CO2`, `ALK`, `ALK_ALT_CO2`) is missing |
| `dCdt` | Restoring rate of surface DIC and ALK as piston velocity (cm/day). The restoring flux is computed from `DIC_ALT_CO2` and `ALK_ALT_CO2` and applied equally to them and to `DIC` and `ALK`, so it does not damp a CDR perturbation. Needed with `restore_dic_alk` (no default) |

`wrt_rstflx` in [`SURF_FLX_OUTPUT_SETTINGS`](#surf_flx_output_settings) writes the restoring fluxes.

### `RIVER_FRC_SETTINGS`
(read by module `river_frc.F90`)

| Setting | Description |
|--------|-------------|
| `river_source` | Enable river forcing if `.true.` (default `.false.`) |
| `river_analytical` | Use analytical river forcing if `.true` (default `.false.`) |
| `nriv` | Number of rivers (default `0`) |

### `TIDAL_FRC_SETTINGS`
(read by module `tides.F90`)

| Setting | Description |
|--------|-------------|
| `bry_tides` | Include barotropic tidal forcing at boundaries if `.true.` (default `.false.`) |
| `pot_tides` | Include surface potential tides if `.true.` (default `.false.`) |
| `ana_tides` | Use analytical tidal forcing if `.true.` (default `.false.`) |
| `ntides` | Number of tidal constituents (default `0`) |

### `PIPE_FRC_SETTINGS`
(read by module `pipe_frc.F90`)

These settings control "pipe forcing", i.e. the input of water and tracers at a single-cell inflow point in the surface layer.

| Setting | Description |
|--------|-------------|
| `pipe_source` | Apply "pipe forcing" if `.true.` (default `.false.`) |
| `p_analytical` | Specify pipe locations/properties analytically if `.true.` or via netCDF if `.false.` (default `.false.`) |
| `npip` | Number of pipes (default `0`) |

### `EOS_SETTINGS`
(read by module `eos_vars.F90`)

Required. The equation of state and the Boussinesq reference density.

| Setting | Description |
|--------|-------------|
| `eos` | Equation of state: `'nonlinear'` (default), Jackett and McDougall (1995) in the split form rho1(T,S) + qp1(T,S) \|z\|, so that increasing density with depth is stable stratification in the pressure gradient; or `'linear'`, rho = Tcoef (T0 - T) + Scoef (S - S0), the density minus `rho0`. Any other value stops the run. Replaces the cpp keys `NONLIN_EOS` and `SPLIT_EOS`: a case built without `NONLIN_EOS` must set `eos = 'linear'` |
| `rho0` | Boussinesq reference density (kg/m3) (required: the run stops without it) |
| `Tcoef` | Thermal expansion coefficient (kg/m3/K). Needed with `eos = 'linear'` (no default) |
| `T0` | Reference temperature (*C). Needed with `eos = 'linear'` (no default) |
| `Scoef` | Saline contraction coefficient (kg/m3/psu). Needed with `eos = 'linear'` and `salinity` (no default) |
| `S0` | Reference salinity (psu). Needed with `eos = 'linear'` and `salinity` (no default) |

`Tcoef`, `T0`, `Scoef` and `S0` are not used with `eos = 'nonlinear'` (nor `Scoef` and `S0` without `salinity`) and may be left out then. ROMS stops with a message naming a missing setting.

### `NUMERICS_SETTINGS`
(read by module `numerics_settings_mod.F90`)

Optional: without the group (or a key) every setting keeps its default. By default, horizontal tracer advection is fourth-order centred (C4) in the predictor step and third-order upstream (U3) in the corrector step, vertical tracer advection is thickness-aware C4 in the predictor and thickness-aware U3 in the corrector and the momentum equations have advection and the Coriolis force. ROMS prints the settings at start-up.

| Setting | Description |
|--------|-------------|
| `adv_isoneutral` | Isoneutral (rotated) biharmonic tracer hyperdiffusion, with C4 instead of U3 horizontal tracer advection in the corrector step (default `.false.`). Replaces the cpp key `ADV_ISONEUTRAL` |
| `upstream_ts_land_curv` | Drop the curvature (third-order) term of U3 horizontal tracer advection at faces whose stencil touches land, so those faces are second-order centred (default `.false.`). Masked differences are zero, which otherwise inflates the curvature at the first wet point and can produce large overshoots. It is ignored (with a line at start-up) with `adv_isoneutral`. Replaces the cpp key `UPSTREAM_TS_LAND_CURV` |
| `parabolic_splines` | Vertical tracer advection with parabolic splines in both steps for every tracer, the scheme before thickness-aware U3 (default `.false.`). Replaces the cpp key `PARABOLIC_SPLINES`. To choose the vertical scheme of the active tracers (temperature and salinity) and of the passive tracers separately, use `active_vertical` and `passive_vertical` in [`TRACER_ADVECTION_SETTINGS`](#tracer_advection_settings) instead |
| `uv_adv` | Advection of momentum, horizontal and vertical, in the 3-D momentum equations (and in the `w` equation with `nhmg`); with `curvgrid` ([`GRID_SETTINGS`](#grid_settings)) also the curvilinear metric terms (default `.true.`). Replaces the cpp key `UV_ADV`: a case built without it must set `uv_adv = .false.` |
| `uv_cor` | The Coriolis force in the 3-D momentum equations (default `.true.`). Replaces the cpp key `UV_COR`: a case built without it must set `uv_cor = .false.` |

### `TRACER_ADVECTION_SETTINGS`
(read by module `tracer_adv_mod.F90`)

Optional: without the group, or with its defaults, every tracer is advected as without it, bit for bit. The settings choose the advection scheme of two blocks of tracers. **Active** tracers change the density: temperature and salinity (`active_*`). **Passive** tracers are every other tracer (`passive_*`), which means the `passive_tracer<n>` dye tracers, the CDR_LITE tracers and the MARBL tracers; `nt_passive` ([`PARAM_SETTINGS`](#param_settings)) counts only the dye tracers. The MARBL tracers exchange mass with each other, so all passive tracers share one treatment. `passive_posdef_limit` adds a limiter that keeps the passive tracers non-negative; it is not offered for temperature, which can be negative. HSIMT, MPDATA and the limiter add work per time step. The limiter also adds one halo exchange of its limiting factor per limited tracer and time step, plus one more with lateral diffusion, so its cost grows with the number of passive tracers and of MPI ranks. On one node (CCS 16 km, 64 ranks, 32 tracers), measured with an earlier per-tracer form of this code based on 0.16, the limiter on the passive tracers made the tracer time step about 10% slower, HSIMT about 7% slower, and MPDATA about twice as slow, which doubled the run time. The vertical choices `c4` and `spline` cost about the same as `u3`.

ROMS stops at start-up on a value not in the lists below, on `mpdata_iters` below 1, on `passive_posdef_limit` or `passive_horizontal = 'mpdata'` together with CDR_LITE tracers (`nt_cdr_oae` or `nt_cdr_dor` above 0 in [`PARAM_SETTINGS`](#param_settings)), which are signed anomalies, on a `*_vertical` other than `default` together with `hsimt` or `mpdata` (they advect vertically themselves), on `u3` or `c4` vertically together with `parabolic_splines = .true.` ([`NUMERICS_SETTINGS`](#numerics_settings)), and on `hsimt`, `mpdata` or the limiter together with `adv_isoneutral` ([`NUMERICS_SETTINGS`](#numerics_settings)), `diag_trc` ([`DIAGNOSTICS_SETTINGS`](#diagnostics_settings)) or `do_upscale` ([`UPSCALE_SETTINGS`](#upscale_settings)), whose code paths they do not take. ROMS prints each block's schemes at start-up.

| Setting | Description |
|--------|-------------|
| `active_horizontal`, `passive_horizontal` | `'u3'`: third-order upstream (default; C4 with `adv_isoneutral`). `'hsimt'`: HSIMT (Wu and Zhu 2010), horizontally and vertically together: third order and monotone (TVD), so it trims extrema. `'mpdata'`: MPDATA (Smolarkiewicz), horizontally and vertically together: positive definite, with third-order terms and a non-oscillatory (beta-ratio) limiter on the antidiffusive passes; the most diffusive and most expensive option. MPDATA assumes non-negative tracers: it is for `passive_horizontal` only, because temperature in degrees C can be below zero (ROMS stops at start-up on `active_horizontal = 'mpdata'`), and ROMS stops if CDR_LITE tracers are present. With CDR_LITE tracers, `'u3'` and `'hsimt'` advect them with the same scheme as DIC; `'u3'` is linear, so a CDR_LITE tracer moves exactly as the difference of two DIC fields would, while `'hsimt'` is nonlinear, so it is only approximately that difference (see [CDR-LiTE](cdr_lite.md)) |
| `active_vertical`, `passive_vertical` | Vertical advection with `'u3'` horizontally. `'default'` (default): `'u3'`, or `'spline'` with `parabolic_splines = .true.`. `'u3'`: thickness-aware C4 on the predictor and U3 on the corrector. `'c4'`: thickness-aware C4 on both, with no upwind (numerical) diffusion. `'spline'`: parabolic splines on both |
| `passive_posdef_limit` | `.true.`: the fluxes of the passive tracers are limited so that no cell goes below zero (Skamarock 2006): each cell's outgoing advection and lateral diffusion fluxes (`tnu2` in `HORIZONTAL_MIXING_SETTINGS`, and the sponge) are scaled by the share of its content they may remove. Exactly conservative, and not monotone (it does not bound the tracer from above). Works with every scheme. It does not stop the biogeochemistry (MARBL) from making a tracer negative. It assumes non-negative tracers: ROMS stops if CDR_LITE tracers are present (default `.false.`) |
| `mpdata_iters` | Antidiffusive passes of MPDATA, at least 1 (default `1`) |
| `mpdata_plain` | `.true.`: MPDATA without the third-order terms and the beta-ratio limiter, which is cheaper and still positive definite, but not monotone (default `.false.`) |
| `posdef_report` | `.true.`: once a model day, the log reports per limited tracer, separately for advection and lateral diffusion, the cells the limiter scaled (by thirds of the vertical levels), how many of them were already empty, the content withheld and the smallest factor. Needs `passive_posdef_limit` (default `.false.`) |

HSIMT and MPDATA use the explicit vertical velocity only; the implicit part (adaptive implicit vertical advection) is solved together with vertical mixing, as for every other tracer. Their predictor step keeps the block's `default` vertical scheme. `upstream_ts_land_curv` applies only to `'u3'` horizontally.

### `BOTTOM_DRAG_SETTINGS`
(read by module `scalars.F90`)

Required.

| Setting | Description |
|--------|-------------|
| `rdrg` | Linear bottom drag coefficient (m/s) (required: the run stops without it) |
| `rdrg2` | Quadratic bottom drag coefficient (dimensionless) (required: the run stops without it) |
| `zob` | Bottom roughness height (m) (required: the run stops without it) |
| `linear_drag` | `.true.`: the linear drag `rdrg` only, with no quadratic or log-layer drag (default `.false.`) |

### `VERTICAL_MIXING_SETTINGS`
(read by module `scalars.F90`)

Optional: without the group the defaults apply (the vertical mixing of Large, McWilliams and Doney, with zero background values).

| Setting | Description |
|--------|-------------|
| `akv_bak` | Background vertical viscosity (m2/s) (default `0`) |
| `akt_bak` | List of background vertical diffusivities (m2/s), one for each tracer. Values beyond the number of tracers are ignored (default `0` for every tracer) |
| `vmix_scheme` | The vertical mixing scheme: `'lmd'` (default), the mixing of Large, McWilliams and Doney (1994): interior mixing by internal waves, plus the parts below; `'background'`: `Akv` and `Akt` are `akv_bak` and `akt_bak`; or `'analytical'`: `Akv` and `Akt` from the case's `ana_vmix.h`, set once at start-up. Any other value stops the run. With a value other than `'lmd'` the `lmd_*` settings are not used. Replaces the cpp keys `LMD_MIXING` and `ANA_VMIX`: a case built without `LMD_MIXING` must set `'background'` (or `'analytical'`) |
| `lmd_kpp` | With `vmix_scheme = 'lmd'`, the KPP surface boundary layer, with shortwave radiation absorbed below the surface (default `.true.`). Replaces the cpp key `LMD_KPP` |
| `lmd_bkpp` | With `vmix_scheme = 'lmd'`, the KPP bottom boundary layer (default `.true.`). Replaces the cpp key `LMD_BKPP` |
| `lmd_nonlocal` | With `lmd_kpp`, the nonlocal flux of heat and salt in the surface boundary layer (default `.true.`; not used without `lmd_kpp`). Replaces the cpp key `LMD_NONLOCAL` |
| `lmd_rimix` | With `vmix_scheme = 'lmd'`, interior mixing by shear instability, from the gradient Richardson number (default `.true.`). Replaces the cpp key `LMD_RIMIX` |
| `lmd_convec` | Convective adjustment where the Richardson number is negative (default `.false.`). Needs `vmix_scheme = 'lmd'` and `lmd_rimix`: the run stops otherwise. Replaces the cpp key `LMD_CONVEC` |
| `lmd_vsmooth` | With `vmix_scheme = 'lmd'`, a vertical 1-2-1 filter of the interior viscosity and diffusivities, before the KPP boundary layers are added (default `.true.`, the behaviour of earlier releases). `.false.` leaves them unfiltered: the filter spreads interior mixing by shear instability onto the levels above and below, also below the boundary layer. The background values `akv_bak` and `akt_bak` are added once either way |

ROMS prints the settings at start-up, with a line naming those not used. A case built without one of the former cpp keys `LMD_KPP`, `LMD_BKPP`, `LMD_NONLOCAL` or `LMD_RIMIX` must set the matching setting to `.false.`, and one built without `LMD_MIXING` must set `vmix_scheme = 'background'`, since the defaults are on; the `hbls` and `hbbl` output and restart variables exist only with `lmd_kpp` and `lmd_bkpp`.

### `HORIZONTAL_MIXING_SETTINGS`
(read by module `scalars.F90`)

Optional: without the group every setting has its default.

| Setting | Description |
|--------|-------------|
| `visc2` | Horizontal Laplacian kinematic viscosity (m2/s; `0` for none) (default `0`) |
| `tnu2` | List of horizontal Laplacian diffusion (m2/s) for each tracer (`0` for none). Values beyond the number of tracers are ignored (default `0` for every tracer) |
| `gamma2` | Wall slipperiness (free slip = +1, no slip = -1) (default `1`). Not used when the domain is periodic in both directions ([`BOUNDARY_SETTINGS`](#boundary_settings)) |

### `V_SPONGE_SETTINGS`
(read by module `scalars.F90`)

Optional: without the group `v_sponge` is 0, so there is no sponge. There is no switch: the sponge, which increases the viscosity and the tracer diffusivity near the open boundaries, is on when `v_sponge` or `v_sponge_trc` is not 0, so no sponge is `v_sponge = 0` and `v_sponge_trc = 0`.

| Setting | Description |
|--------|-------------|
| `v_sponge` | Maximum viscosity in sponge layer (m2/s), not negative; also the tracer diffusivity unless `v_sponge_trc` is set (default `0`) |
| `v_sponge_trc` | Maximum tracer diffusivity in sponge layer (m2/s). `0` gives a sponge on currents only; negative (the default is `-1`) or absent means the same as `v_sponge`. With `v_sponge = 0`, a positive value gives a sponge on the tracers only |
| `sponge_profile` | How the sponge falls off from the boundary across its width: `'linear'` (the default) or `'cosine'` (half a cosine) |

The output files have the attributes `v_sponge` and `v_sponge_trc` (the value used) only when the sponge is on.

### `SPONGE_TUNE_SETTINGS`
(read by module `sponge_tune.F90`)

Optional: without the group there is no tuning. Sponge tuning tunes the sponge values near the boundaries to attempt to match the incoming baroclinic wave flux from the parent.

| Setting | Description |
|--------|-------------|
| `apply_sponge_tune` | Tune boundary sponge layer if `.true.` (default `.false.`). Needs `calc_pflx = .true.` (`CALC_PFLX_SETTINGS`) and `sponge_timescale` > 0: ROMS stops otherwise. Named `ub_tune` up to version 0.16.0 |
| `sponge_timescale` | Filtering timescale (s) (default `86400`) |
| `wrt_sponge` | Output sponge tuning fields if `.true.` (default `.false.`) |
| `sponge_avg` | Sponge tuning output averaged if `.true.` or instantaneous if `.false.` (default `.true.`) |
| `nrpf_sponge` | Number of records per sponge file (default `7`) |
| `output_period_sponge` | Output period of the sponge tuning file (s) (default `86400`) |

### `IMPLICIT_FS`
(read by module `implicit_fs_mod.F90`)

Optional: if the group is absent, `fs_mode = 'split'`. Selects the time stepping of the barotropic mode: the split-explicit fast loop (`'split'`, the default, `ndtfast` fast steps per `dt`) or implicit steps (`'implicit'`; two sub-steps per `dt` by default), each of which solves an elliptic equation for the free surface. The other settings are read only with `fs_mode = 'implicit'`, except `fs_verbose` (its `FS_SRC` line is also written in split mode). The scheme, its options and its limitations are described in [Implicit free surface](implicit_free_surface.md).

Settings (the keys of the namelist template):

| Setting | Default | Description |
|--------|---------|-------------|
| `fs_mode` | `'split'` | `'split'`: split-explicit fast loop (`step2d`); `'implicit'`: implicit free surface |
| `fs_nsub` | `2` | Implicit sub-steps of `dt/fs_nsub` per baroclinic step (1 to 4). More accurate tides (phase and amplitude errors about `1/fs_nsub^2`) for one elliptic solve per sub-step; moves the time of the tidal potential (`fs_pot_time = 'af'`) and of the boundary tidal harmonics (see [sub-steps](implicit_free_surface.md#sub-steps-fs_nsub)) |
| `fs_rho_inf` | `0.5` | Spectral radius of the generalized-alpha step at infinite frequency, `0 <= fs_rho_inf < 1`. 0 damps fast barotropic modes most (L-stable). 0.5 with the default sub-steps and `fs_pg_rho` gives the most accurate tides; above 0.6 the gain is small and the stability margin shrinks. Values below 1 are stable; 1 (Crank-Nicolson, no damping) is resonant with a 2 dt forcing and stops ROMS at the namelist read. Where the configuration runs at its internal-wave stability limit any value fails eventually and larger values fail sooner: shorten dt |
| `fs_tol` | `1.0e-8` | Relative residual at which the elliptic solve stops (the volume budget is exact regardless) |
| `fs_verbose` | `0` | 1: `FS_SOLVE` line per step and the `FS_COST`, `FS_MGLEV` cost tables at the end of the run; 2: also `FS_VOL` (volume budget), `FS_SRC` (source volumes) and `FS_WALL` lines |

Solver and development settings. They can be added to the group and keep their defaults when omitted; the defaults are the recommended settings (see [the defaults](implicit_free_surface.md#defaults)). These keys may change between versions, and C-Star and Forge do not expose them.

| Setting | Default | Description |
|--------|---------|-------------|
| `fs_pg_rho` | `.true.` | `.true.`: the implicit pressure-gradient operator carries the density weighting of the depth-integrated 3-D pressure gradient (`rhoS`, `rhoA`, as the split loop's 2-D pressure gradient does). Without it a fraction `rhoS` (about 0.027 with `rho0 = 1000`) of the barotropic pressure gradient stays explicit, which amplifies tides slightly and makes `fs_rho_inf > 0.6` (or sub-steps with `fs_rho_inf > 0.3`) unstable on large basins. No extra cost |
| `fs_flather_zghost` | `.true.` | Open (Flather) boundary faces: `.true.`: the sea level of the condition is the mean of the first interior and the boundary point, as in the split loop, so that tides forced through the open boundaries agree with the split loop's as `dt` goes to zero; `.false.`: the first interior value (the boundary-forced tide is then later by about `dx/(2 sqrt(g h))`, see [the Flather sea level](implicit_free_surface.md#sea-level-of-the-flather-condition-fs_flather_zghost)). No extra cost |
| `fs_theta`, `fs_theta_div` | `0.5`, `0.5` | Extra off-centring (0.5 to 1) of the free-surface pressure gradient and of the divergence; 0.5 = none |
| `fs_maxit` | `1000` | Iteration cap of the solve. A solve that reaches it without meeting `fs_tol` stops the run with an error naming the step, the sub-step, the iterations and the relative residual (the run is unstable, or `fs_tol` is below what rounding allows) |
| `fs_precond` | `'mg'` | Preconditioner: `'mg'` multigrid V-cycle, `'jacobi'` diagonal |
| `fs_warm` | `1` | Start of the solve: 1 the previous step's increment, 0 zero |
| `fs_pot_time` | `'af'` | Tidal potential at `n+alpha_f` (`'af'`, where the scheme takes its forcing; with `fs_nsub > 1` the mean of the sub-steps' forcing times) or at `n+1/2` (`'mid'`) |
| `fs_cor_metric` | `.true.` | Include the curvilinear metric terms in the Coriolis estimate that is kept out of the generalized-alpha memory (`curvgrid` and `uv_adv` only) |
| `fs_tang_nudge` | `1.0` | Factor on the inflow nudging rate of the tangential barotropic velocity on open edges |
| `fs_drag_implicit` | `.false.` | Treat the linear bottom-drag increment implicitly |
| `fs_selftest` | `0` | 1: solver test with the first step's operator at startup (`FS_TEST` lines) |

Multigrid settings (`fs_precond = 'mg'`; solver settings as above):

| Setting | Default | Description |
|--------|---------|-------------|
| `fs_mg_levels` | `0` | 0: automatic; else the maximum number of distributed coarse levels |
| `fs_mg_nu` | `2` | Smoothing sweeps before and after each coarse-grid correction |
| `fs_mg_smoother` | `'rbgs'` | `'rbgs'` red-black Gauss-Seidel, `'jacobi'` damped Jacobi |
| `fs_mg_lag` | `1` | Rebuild the coarse operators every `fs_mg_lag` steps |
| `fs_mg_gather` | `1024` | Gather the distributed levels into one global grid at the first level whose global grid has at most this many cells; 0: when a tile would fall below 4 x 4 cells |
| `fs_mg_global_on` | `'node'` | Ranks that solve the global levels: `'node'` one per node, `'all'` every rank, `'one'` rank 0 (same results) |
| `fs_mg_faces` | `'width'` | Coarse face coefficients scaled by the aggregates' widths (`'width'`) or by 0.5 (`'half'`) |
| `fs_exch_thin` | `.true.` | One-cell halo exchanges without corners in the solver (same results) |

### `NHMG_SETTINGS`
(read by module `nhmg_settings_mod.F90`)

Optional: if the group is absent, `nhmg = .false.`. Switches on the non-hydrostatic solver (the NHMG library in `NHMG/src`, which every build compiles and links), which solves prognostically for the vertical velocity. WARNING: untested and unmaintained by [C]Worthy; it may break important features such as exact restarts, may need extra inputs, and roughly doubles the cost of the model. With `nhmg = .false.` none of its code runs and none of its arrays is allocated.

| Setting | Default | Description |
|--------|---------|-------------|
| `nhmg` | `.false.` | Non-hydrostatic solver on (`.true.`) or off (`.false.`) |

With `nhmg = .true.`, the solver's own settings (tolerance, iterations, relaxation method, surface condition, periodicity, ...) are read from the optional file `nhmg_namelist` in the run directory (group `&nhparam`, see `NHMG/src/mg_namelist.f90`); without the file they keep their defaults. ROMS stops at startup if `nhmg = .true.` is combined with `fs_mode = 'implicit'` (`IMPLICIT_FS`) or with `mpi_masking = .true.` (NHMG needs an MPI rank for every tile).

### `MARBL_BIOGEOCHEMISTRY_SETTINGS`
(read by module `marbl_driver.F90`)

Optional, and read in every build: without the group, `use_marbl` is `.false.`. The other settings are used only with `use_marbl = .true.`. [`BGC_SETTINGS`](#bgc_settings) holds the output settings of the BGC model.

| Setting | Description |
|--------|-------------|
| `use_marbl` | Run MARBL (default `.false.`). Needs a build made with `make MARBL=yes`, and `nt_bgc` in `PARAM_SETTINGS` must then be MARBL's tracer count; with `.false.`, `nt_bgc` must be 0, and a MARBL build runs as one without MARBL. ROMS stops otherwise, and with `.true.` and `salinity = .false.`. `do_cdr_output`, `do_cdr_gas_exch_output`, `restore_dic_alk`, `cdr_forcing_type = '3d'` and BGC extraction need it |
| `marbl_config_file` | MARBL settings file (default `"marbl_in"`; `""` runs MARBL with its own defaults). It must be in mks units: ROMS starts MARBL with `unit_system_opt = 'mks'`, and MARBL uses the values in the file as given, with no unit conversion. Generate it with `python $MARBL_ROOT/MARBL_tools/MARBL_generate_settings_file.py -u mks -o marbl_in` (the generator's default is `-u cgs`), or start from `src/marbl_in`. ROMS stops if any of `parm_POC_diss`, `parm_SiO2_diss`, `parm_CaCO3_diss`, `particulate_flux_ref_depth`, `caco3_bury_thres_depth`, `parm_scalelen_z(1)` and `parm_scalelen_z(4)` is far above its mks value (about 20 times; 6000 m for `particulate_flux_ref_depth`, which only sets a diagnostic depth), which means a file in cgs units |
| `marbl_tracers_to_write` | Comma-separated (string) list of MARBL tracers to include in BGC output (default empty: every tracer) |
| `marbl_diagnostics_to_write` | Comma-separated (string) list of MARBL diagnostics to include in BGC diagnostics output (default empty: none) |
| `marbl_timestep` | Desired MARBL timestep (seconds). ROMS solves BGC every `max(1, int(marbl_timestep/dt))` model steps (rounding `marbl_timestep` to that whole multiple of `dt`, max 10800 s); on other steps BGC tracers are advected/diffused but not updated by MARBL. Set `= dt` to update every step. Default `3600.0` |
| `use_constant_Fe` | Hold MARBL's dissolved iron (`Fe`) at `constant_Fe_value` at every wet point, from the initial conditions on. MARBL computes with that value, and each step's changes to Fe (MARBL's sources and sinks, iron deposition, transport, boundary and river inputs) are discarded. Default `.false.` |
| `constant_Fe_value` | Fe concentration imposed when `use_constant_Fe` is on, in Fe's units (mmol/m^3; 1 nM = 1e-3 mmol/m^3). Must be non-negative. Default `3.0e-3` |
| `marbl_tendency_limit` | Positivity scaling of MARBL's interior tendencies, for tracers that MARBL's own sources and sinks would make negative in one MARBL step. `'none'` (default): applied as computed. `'count'`: applied as computed, plus the daily log line. `'cell'`: each cell's tendencies are scaled by that cell's own factor (as PISCES does), working down the column; the particle export a scaled cell no longer makes is taken out of the remineralization below it, following the sinking flux down, and what would have reached the seafloor is not buried. Each cell above the bottom takes out the share of the arriving flux that MARBL remineralizes there, `remin*dz/(flux_in + prod*dz/2)` with the pool's own production (`*_PROD`); the bottom cell uses MARBL's average burial fraction rather than the marginal one, so it takes out slightly too much there and books slightly too little as not buried. The column's C, N, P, Si, Fe and alkalinity are conserved. `'count'` and `'cell'` write a log block starting `MARBL tendency limit` once a model day and at the end of the run: the scaled columns and cells, the smallest factor, the limiting tracers and, for `'cell'`, the largest conservation error of each element; with `code_check_mode` (`TIME_STEPPING`), `'cell'` also reports the export taken out, where it was taken out and the burial no longer made. Surface fluxes (gas exchange, deposition) are never scaled, and MARBL's diagnostics are not adjusted. Tracers that arrive non-positive from transport do not set the factor. The scaling acts on MARBL's update: lateral and sponge diffusion later in the same step can still leave roundoff-size negatives. A missing MARBL tracer or diagnostic stops ROMS at startup, and so does `'cell'` with MARBL's carbon isotope tracers (`ciso_on` in the MARBL settings file), whose export it does not follow. |
| `use_xco2air_forcing` | Read the atmospheric xCO2 (`xco2_air` and `xco2_air_alt`) from the forcing files. Default `.true.`: ROMS stops if one is in no file. If `.false.`, MARBL uses `xco2air_default` for both and does not read them |
| `xco2air_default` | Atmospheric xCO2 (ppm) that MARBL uses with `use_xco2air_forcing = .false.`. Default `284.7` (pre-industrial) |
| `use_nox_forcing` | Read the NOx deposition (`nox`) from the forcing files. Default `.true.`: ROMS stops if it is in no file. If `.false.`, there is none |
| `use_nhy_forcing` | Read the NHy deposition (`nhy`) from the forcing files. Default `.true.`: ROMS stops if it is in no file. If `.false.`, there is none |
| `interp_bgc_frc` | Interpolate the BGC forcing from a coarser input grid if `.true.` (default `.false.`; always `.false.` without `use_marbl`) |

`dust` and `iron` are always read.

### `CDR_FRC_SETTINGS`
(read by module `cdr_frc.F90`)

Optional: without the group there is no CDR forcing. Switches left out are `.false.`; `cdr_forcing_type` has no default and is required with `cdr_source = .true.`.

Settings controlling Carbon Dioxide Removal (CDR) forcing: tracer releases read from `cdr_file`. Parameterized releases can target any tracer (passive, `CDR_LITE` or BGC) and work with or without MARBL; 3D forcing supplies ALK and DIC and needs MARBL.

| Setting | Description |
|--------|-------------|
| `cdr_source` | Apply CDR perturbation if `.true.` (default `.false.`; needs `cdr_forcing_type`) |
| `cdr_file` | Path to netCDF file containing CDR perturbation (default `"cdr_release.nc"`) |
| `cdr_ncdr_parm` | Number of CDR releases (with `'3d'` or `'parameterized'`) (default `0`) |
| `cdr_nz_chd` | Number of vertical levels in a depth-profile CDR forcing file; `0` takes it from the file's `s_rho` (a nonzero value must match it) (default `0`) |
| `cdr_forcing_type` | The kind of CDR forcing in `cdr_file`: `'parameterized'` (Gaussian parameters), `'depth_profiles'` (a depth profile per release: each column of `cdr_trcflx_profile` goes to the tracer named in `cdr_trc_name`, columns for tracers the run lacks are skipped; files without `cdr_trc_name` have two columns, ALK and DIC, which need MARBL; the flux of each profile is conserved when it is remapped onto the local layers) or `'3d'` (a fully 3D distribution of ALK and DIC; needs MARBL). Default empty (unset): it is required when `cdr_source = .true.`, and any other value stops the run |
| `cdr_time_interpolation` | Interpolate linearly between CDR forcing records if `.true.` (default `.false.`) |
| `cdr_relocate_to_wet_pts` | Relocate CDR perturbation to nearest ocean point if on land. Use it with depth profiles from upscaling, so profiles from child-boundary points that fall on parent land go to the nearest wet parent point (default `.false.`) |
| `cdr_volume` | Read in volume flux/tracer concentration; only with `cdr_forcing_type = 'parameterized'` (default `.false.`) |

### `CDR_LITE_SETTINGS`
(read by module `surf_flux.F90`)

Optional: if the group is missing, the defaults apply. Used only with `CDR_LITE` tracers (`nt_cdr_oae` or `nt_cdr_dor` > 0 in `PARAM_SETTINGS`).

These settings control the carbonate sensitivities (beta = dDIC/dCO2, eta = dDIC/dALK) used in the linearized air-sea CO2 flux of the `CDR_LITE` DIC tracers. The [CDR-LiTE](cdr_lite.md) page explains the method, which is that of {cite:t}`loose2026`.

| Setting | Description |
|--------|-------------|
| `cdr_online_carbonate_sensitivity` | If `.true.`, compute the sensitivities every step from the model's ALT_CO2 (no-CDR) surface state; this needs MARBL, and with `use_xco2air_forcing` the forcing files' `xco2_air_alt` must equal `xco2_air`. If `.false.` (default), read `ddic_dco2` and `ddic_dalk` from `frcfiles` (for example a `CDR_GAS_EXCH_OUTPUT_SETTINGS` file from another run). |
| `cdr_carbonate_sensitivity_time_interpolation` | For sensitivities read from `frcfiles`: interpolate linearly in time between records if `.true.` (default), or hold each record until the next one starts if `.false.`. A record with `ddic_dco2` <= 0 at a cell (the 0 that `CDR_GAS_EXCH_OUTPUT_SETTINGS` files hold where the carbonate solve failed) means no gas exchange there; next to such a record the flux coefficients 1/beta and eta/beta are interpolated with 0 for it (beta = beta/w and eta of the other record, w its weight), so the gas flux ramps linearly to zero |

The surface-flux variables `CDR_OAE_DIC<n>_flx` and `CDR_DOR_DIC<n>_flx` in the forcing files are optional: without them, a tracer's only surface flux is the air-sea gas exchange.

### `EXTRACT_DATA_SETTINGS`
(read by module `extract_data.F90`)

These settings control "data extraction", typically used for generating boundary conditions for child domains nested within the current simulation.

Boundary data can be extracted for up to 8 child domains in one run. `extract_file`, `N_chd`, `theta_s_chd`, `theta_b_chd`, `hc_chd` and `extract_root_name` are arrays with one entry per child, in the same order (e.g. `extract_file = "a.nc", "b.nc"`, `N_chd = 90, 50`); a single value sets child 1 only, so existing namelists are unchanged. Only child 1 has defaults for `theta_s_chd`, `theta_b_chd` and `hc_chd`; ROMS stops at startup if any other child lacks its own entry. All children share `output_period_extract` and `nrpf_extract`. Each child's grid size is read from its nesting file's `<prefix>_xi_rho` and `<prefix>_eta_rho` dimensions, `<prefix>` being the variable prefix given to roms-tools' `make_nesting_info`; ROMS takes it as the text before the first `_` of the variable names, so the prefix must not contain `_`, and it can be at most 20 characters long (C-Star's cap on child names); ROMS stops on a longer one, when boundary extraction starts, at the end of the first step. In a build with PIO, each child is written to its own file, `<extract_root_name>_bry.<date>.nc`, so with several children each needs its own `extract_root_name`. In a build without PIO, all children share the per-rank `_ext` files that `extract_data_join` splits by prefix, so each nesting file needs its own prefix and all children the same `N_chd`.

Every point of a nesting file needs parent water around it to interpolate from. If a point has only parent land there, ROMS stops when boundary extraction starts, at the end of the first step, and names the object and the point; move such points to nearby parent water.

| Setting | Description |
|--------|-------------|
| `do_extract` | Enable nested boundary extraction if `.true.` (default `.false.`) |
| `output_period_extract` | Output period (s) (default `0`) |
| `nrpf_extract` | Records per extraction file (default `0`) |
| `extract_file` | Nesting configuration file, one per child (default empty) |
| `N_chd` | Vertical levels in child grid, one per child (default `0`) |
| `theta_s_chd` | Child grid surface stretching parameter, one per child (default `5.0` for child 1; none for the others) |
| `theta_b_chd` | Child grid bottom stretching parameter, one per child (default `2.0` for child 1; none for the others) |
| `hc_chd` | Child grid critical depth, one per child (default `250.0` for child 1; none for the others) |
| `extract_root_name` | Output file root (PIO build), one per child (default empty) |

### `UPSCALE_SETTINGS`
(read by module `upscale_output.F90`)

Optional: without the group there is no such output. ROMS stops on `do_upscale = .true.` unless the run has MARBL tracers (`use_marbl = .true.`) or `CDR_LITE` tracers (`nt_cdr_oae` or `nt_cdr_dor` > 0), and with `spherical = .false.` ([`GRID_SETTINGS`](#grid_settings)). The ALK and DIC fluxes are written only with the MARBL tracers, the `CDR_LITE` fluxes with or without them. With `offline = .true.` ([`OFFLINE_SETTINGS`](#offline_settings)) the run has no MARBL tracers, so the file holds the `CDR_LITE` fluxes, which the offline step computes as the online step does.

Settings controlling CDR upscaling: recording the fluxes of CDR-relevant tracers through the open boundaries of a child domain, so that its parent domain can be re-run with them as CDR forcing to follow their further propagation. The fluxes cover advection and horizontal mixing, for the ALK and DIC perturbations (relative to their ALT_CO2 analogues) and for any `CDR_LITE` tracers.

| Setting | Description |
|--------|-------------|
| `do_upscale` | Record CDR tracer fluxes at domain boundaries if `.true.` (default `.false.`) |
| `nrpf_upscale` | Number of records per file (default `48`) |
| `output_period_upscale` | Length of each averaging window (s) (default `100`) |

Each record of the `_uscl` files is the average of the boundary fluxes over one window of `output_period_upscale` seconds, labelled by `avg_begin_time` and `avg_end_time` (in seconds, like `ocean_time`, which is the window end). The windows follow each other from the start of the run; if the run length is not a multiple of `output_period_upscale`, the last window is partial and ends with the run. There is no record at the start of the run. A new file opens at the start of its first window and is named after that time. `Tools-Roms/uscl_to_cdr.py` turns each window into a CDR forcing record at the window's start, closed by a zero-flux record at the end of the last window.

### `BASIC_OUTPUT_SETTINGS`
(read by module `basic_output.F90`)

Controls setting specifying the output of the basic physical model state (not including diagnostics, customized fields, or biogeochemistry)

#### Instantaneous (history) output

| Setting | Description |
|--------|-------------|
| `wrt_file_his` | Write instantaneous fields (default `.false.`) |
| `output_period_his` | History output interval (s) (default `100`) |
| `nrpf_his` | Records per history file (default `20`) |
| `wrt_Z` | Output sea surface height (default `.true.`) |
| `wrt_Ub` | Output barotropic U velocity (default `.true.`) |
| `wrt_Vb` | Output barotropic V velocity (default `.true.`) |
| `wrt_U` | Output 3D U velocity (default `.true.`) |
| `wrt_V` | Output 3D V velocity (default `.true.`) |
| `wrt_R` | Output density (default `.true.`) |
| `wrt_O` | Output vertical velocity (default `.true.`) |
| `wrt_W` | Output w velocity (default `.true.`) |
| `wrt_Akv` | Output vertical viscosity (default `.true.`) |
| `wrt_Akt` | Output vertical tracer diffusivity (default `.true.`) |
| `wrt_Aks` | Output salinity diffusivity (default `.true.`) |
| `wrt_Hbls` | Output surface boundary layer depth (default `.true.`) |
| `wrt_Hbbl` | Output bottom boundary layer depth (default `.true.`) |

#### Averaged output

| Setting | Description |
|--------|-------------|
| `wrt_file_avg` | Enable averaged output (default `.false.`) |
| `output_period_avg` | Averaging interval (s) (default `100`) |
| `nrpf_avg` | Records per average file (default `20`) |
| `wrt_avg_*` | Averaged versions of fields above (default `.true.`) |

Each record of the `_avg` files averages the model state at the end of every step of one window, the states that a history file written every step would hold at the times after `avg_begin_time` up to and including `avg_end_time`. The windows follow each other from the start of the run (or of a restarted run); the start-up state is in none. `avg_begin_time` and `avg_end_time` are in the units of `ocean_time` (seconds since the reference date in its `long_name`). The `_avg` `ocean_time` is not the window end: it is the mean of the times of the window's steps, the window's midpoint plus half a time step (`avg_begin_time + 0.5*(output_period_avg + dt)`). The averaged BGC files (`_bgc_avg`, `_bgc_dia_avg`, see `BGC_SETTINGS`) have the same windows and the same two variables, but their `ocean_time` is the window end, `avg_end_time`.

#### Restart files

| Setting | Description |
|--------|-------------|
| `wrt_file_rst` | Enable restart file output (capturing full model state to be used as initial conditions for subsequent runs) if `.true.` (default `.false.`) |
| `monthly_restarts` | Output restarts at the beginning of each calendar month if `.true.`. Like a periodic restart, the file holds two steps, here the last step of the month and the month start, and is named by the month start, where a run continued from it begins (default `.false.`) |
| `output_period_rst` | Restart interval (s) (if not `monthly_restarts`). With restarts on, each output's `nrpf` times its period must divide it, so no file is cut short at a restart; with `monthly_restarts` this is not checked (default `100`) |

### `TS_OUTPUT_SETTINGS`
(read by module `tracers.F90`)

| Setting | Description |
|--------|-------------|
| `wrt_temp` | Include `temp` in history files if `.true.` (default `.true.`) |
| `wrt_salt` | Include `salt` in history files if `.true.` (default `.true.`) |
| `wrt_avg_temp` | Include `temp` in averages files if `.true.` (needs `wrt_file_avg`) (default `.true.`) |
| `wrt_avg_salt` | Include `salt` in averages files if `.true.` (needs `wrt_file_avg`) (default `.true.`) |
| `wrt_temp_dia` | Include the temperature terms in the diagnostics file if `.true.` (needs `diag_trc`) (default `.false.`) |
| `wrt_salt_dia` | Include the salinity terms in the diagnostics file if `.true.` (needs `diag_trc`) (default `.false.`) |
| `wrt_passive` | Include the passive and `CDR_LITE` tracers in history files if `.true.` (default), whatever `marbl_tracers_to_write` names. The averages (`_avg`) have them only with MARBL, when that list is empty or names them |

With `MARBL`, naming `temp` or `salt` in `marbl_tracers_to_write` also adds it to both the history and averages files, and an empty `marbl_tracers_to_write` adds every tracer to both, whatever these settings say.

### `FRC_OUTPUT_SETTINGS`
(read by module `frc_output.F90`)

| Setting | Description |
|--------|-------------|
| `wrt_frc` | Write model forcing fields if `.true.` (default `.false.`) |
| `wrt_frc_avg` | Averaged forcing output if `.true.` (default `.false.`) |
| `output_period_frc` | Forcing output interval (s) (default `0`) |
| `nrpf_frc` | Records per forcing file (default `0`) |

### `OFFLINE_STEP_OUTPUT_SETTINGS`
(read by module `offline_step_output.F90`; optional, an absent group means `wrt_offline_step = .false.`)

Online run: writes, every step, the layer fluxes, the salinity diffusivity and the rain minus evaporation the tracer step uses, for an exact [offline replay](offline_tracers.md#8-exact-replay-at-any-physics-cadence) of passive tracers (not of the surface gas exchange of CDR_LITE tracers) (`offline_read_step_fields` in [`OFFLINE_SETTINGS`](#offline_settings)). Off, nothing is allocated, copied or written, and the run and its other output files are unchanged.

| Setting | Description |
|--------|-------------|
| `wrt_offline_step` | Write one record per step, in files `<root>_offstep.<date>[.<rank>].nc`, with `FlxU_pred`, `FlxV_pred`, `AKs_pred` (before `pre_step3d`) and `FlxU_corr`, `FlxV_corr`, `AKs_corr` (before `step3d_t`), and `swflx_pred`, `swflx_corr` (rain minus evaporation, m/s, as set for each stage), stamped with the start of the step (`offstep_time`, seconds), if `.true.` (default `.false.`). Costs three 3-D arrays and one 2-D array per rank. A file with a record is not written to the log each step; ROMS prints one line when it creates a file. ROMS stops at start-up if `offline = .true.` as well |
| `nrpf_offline_step` | Records per file, at least `1` (default `10`: about 18 GB a file at 962 x 642 x 60 points). A restarted run starts a new file |

### `SURF_FLX_OUTPUT_SETTINGS`
(read by module `surf_flux.F90`)

Controls the output of model surface fluxes.

| Setting | Description |
|--------|-------------|
| `wrt_smflx` | Output surface momentum flux if `.true.` (default `.false.`) |
| `wrt_stflx` | Output surface tracer flux if `.true.` (default `.false.`) |
| `wrt_rstflx` | Output the surface restoring fluxes of the restoring terms that are on if `.true.` (`shflx_rst` with `restore_sst`, `ssflx_rst` with `restore_sss`, `dicflx_rst` and `alkflx_rst` with `restore_dic_alk`). ROMS stops at startup if none is on (default `.false.`) |
| `wrt_swflx` | Output surface water flux (P-E) if `.true.` (default `.false.`) |
| `sflx_avg` | Output average (if `.true`) or instantaneous (if `.false`) fields (default `.false.`) |
| `output_period_sflx` | Period of surface flux output (s) (default `120`) |
| `nrpf_sflx` | Number of records per surface flux file (default `10`) |

### `DIAGNOSTICS_SETTINGS`
(read by module `diagnostics.F90`)

Optional: without the group there are no diagnostics. Switches left out are `.false.`.

Controls output of diagnostics concerning the physical ocean state.

| Setting | Description |
|--------|-------------|
| `diag_avg` | Output physics diagnostics as averages if `.true.` or snapshots if `.false.` (default `.false.`) |
| `diag_uv` | Output momentum diagnostics (default `.false.`) |
| `diag_trc` | Output tracer diagnostics (default `.false.`) |
| `output_period_diag` | Output period (s) (default `0`) |
| `nrpf_diag` | Number of records per output file (default `0`) |

### `RANDOM_OUTPUT_SETTINGS`
(read by module `random_output.F90`)

Controls output of user-specified custom fields defined in `random_output.F90`

| Setting | Description |
|--------|-------------|
| `do_random` | Output user-specified custom output fields if `.true.` (default `.false.`) |
| `output_period_random` | Period of custom output (s) (default `3600`) |
| `nrpf_random` | Number of records per output file (default `10`) |

### `CALC_PFLX_SETTINGS`
(read by module `calc_pflx_mod.F90`)

These settings control the calculation of baroclinic pressure fluxes, e.g. at nested domain boundaries.

| Setting | Description |
|--------|-------------|
| `calc_pflx` | Enable baroclinic pressure flux calculation. Needed only by a parent whose children extract `up`/`vp`, and by `apply_sponge_tune`; both stop if it is off. It costs time every step, so leave it off otherwise (the template does) (default `.false.`) |
| `pflx_timescale` |  Timescale for filtering pressure fluxes (s); must be > 0 when `calc_pflx` is `.true.` (default `0`) |

### `ZSLICE_SETTINGS`
(read by module `zslice_output.F90`)

These settings control "Z-slice" output, i.e. the output of certain fields vertically remapped online onto a z-level grid, which may be preferable for analysis over output on sigma co-ordinates.

| Setting | Description |
|--------|-------------|
| `do_zslice` | Enable z-level output (default `.false.`) |
| `zslice_avg` | Averaged output (T) or instantaneous (F) (default `.false.`) |
| `wrt_T_zslice` | Output tracers on z-levels (default `.false.`) |
| `wrt_U_zslice` | Output zonal velocity (default `.false.`) |
| `wrt_V_zslice` | Output meridional velocity (default `.false.`) |
| `output_period_zslice` | Z-slice output interval (s) (default `1200`) |
| `nrpf_zslice` | Number of time records per file (default `72`) |
| `ndep` | Number of depth levels on which to remap outputs (1 to 20) (default `0`) |
| `vecdep` | Depth values for slices: exactly `ndep` comma separated values (unset by default) |
| `nt_zslice` | Number of tracers to write to output (1 to 10) (default `0`) |
| `trc2zsc` | Indices of tracers to include, with `wrt_T_zslice`: exactly `nt_zslice` values, each 1 to the number of tracers (unset by default) |

### `BGC_SETTINGS`
(read by module `bgc_shared_vars.F90`)

Optional: without the group there is no BGC output. The group holds the output settings of the BGC model (the forcing settings are in [`MARBL_BIOGEOCHEMISTRY_SETTINGS`](#marbl_biogeochemistry_settings)). It is read whenever it is present, and used only with `use_marbl = .true.`; without it the group is read only to stop on a misspelled setting, and its outputs stay off.

| Setting | Description |
|--------|-------------|
| `wrt_bgc_his` | Write instantaneous BGC tracers to output (default `.false.`) |
| `output_period_bgc_his` | Period of instantaneous BGC output (s) (default `0`) |
| `nrpf_bgc_his` | Number of time records per BGC output file (default `0`) |
| `wrt_bgc_avg` | Write averaged BGC tracers to output (default `.false.`) |
| `output_period_bgc_avg` | Averaging and output period (s). Each record averages the model steps of the period ending at its `ocean_time`, which is also its `avg_end_time`; `avg_begin_time` is the period's start (default `0`) |
| `nrpf_bgc_avg` | Number of time records per BGC average file (default `0`) |
| `wrt_bgc_dia_his` | Write instantaneous BGC diagnostics to output (default `.false.`) |
| `output_period_bgc_dia_his` | Period of diagnostics output (s) (default `0`) |
| `nrpf_bgc_dia_his` | Number of time records per BGC diagnostics file (default `0`) |
| `wrt_bgc_dia_avg` | Write averaged BGC diagnostics to output (default `.false.`) |
| `output_period_bgc_dia_avg` | Averaging and output period of diagnostics (s). Each record averages the model steps of the period ending at its `ocean_time`, which is also its `avg_end_time`; `avg_begin_time` is the period's start. With MARBL it must be a whole multiple of the MARBL timestep ROMS uses (`marbl_timestep` rounded down to a multiple of `dt`), or ROMS stops at startup: each window then ends on a MARBL step, averages the diagnostics of the MARBL steps within it, and a restarted run's records match an uninterrupted run's bit for bit (default `0`) |
| `nrpf_bgc_dia_avg` | Number of time records per BGC diagnostics file (default `0`) |

An output stream that is on needs its period and its `nrpf_*` above 0, or ROMS stops. ROMS keeps MARBL's diagnostics (those in `marbl_diagnostics_to_write`) only if an output uses them: `wrt_bgc_dia_his`, `wrt_bgc_dia_avg` or `do_cdr_output` (`CDR_OUTPUT_SETTINGS`).

### `CDR_OUTPUT_SETTINGS`
(read by module `cdr_output.F90`)

Optional: without the group there is no such output. Needs `MARBL`: without it, ROMS stops if it sets `do_cdr_output = .true.` Switches left out are `.false.`.

Write an output file containing CDR-relevant fields.

| Setting | Description |
|--------|-------------|
| `do_cdr_output` | Write output file for CDR-relevant fields if `.true.` (default `.false.`) |
| `wrt_cdr_avg` | Write averaged (if `.true.`) or instantaneous (if `.false.`) output (default `.false.`) |
| `cdr_monthly_averages` | Write averaged outputs per calendar month if `.true.`: each window ends with the step that ends at the month start, the last record of a monthly restart (`monthly_restarts`) (default `.false.`) |
| `output_period_cdr` | Period of CDR-relevant output (s). With averaging on (and `cdr_monthly_averages` off) it must be a whole multiple of the MARBL timestep ROMS uses (`marbl_timestep` rounded down to a multiple of `dt`), or ROMS stops at startup: each window then ends on a MARBL step, averages the MARBL fields (`FG_CO2`, `pCO2SURF`, carbonate) MARBL applied within it, and a restarted run's records match an uninterrupted run's bit for bit (default `3600`) |
| `nrpf_cdr` | Time records per output file (default `4`) |

### `CDR_LITE_OUTPUT_SETTINGS`
(read by module `cdr_lite_output.F90`)

Output of the `CDR_LITE` tracers (`CDR_OAE_ALK<n>`, `CDR_OAE_DIC<n>`, `CDR_DOR_DIC<n>`), which need `nt_cdr_oae` or `nt_cdr_dor` > 0 in `PARAM_SETTINGS`. Optional: without the group there is no such output. Switches left out are `.false.`, except `wrt_alk` and `wrt_dic` (`.true.`).

| Setting | Description |
|--------|-------------|
| `do_cdr_lite_output` | Write the `CDR_LITE` output file if `.true.` (default `.false.`) |
| `wrt_cdr_lite_avg` | Write averaged (if `.true.`) or instantaneous (if `.false.`) output (default `.false.`) |
| `cdr_lite_monthly_averages` | Write averaged outputs per calendar month if `.true.`: each window ends with the step that ends at the month start, the last record of a monthly restart (`monthly_restarts`) (default `.false.`) |
| `output_period_cdr_lite` | Output period (s) (default `3600`) |
| `nrpf_cdr_lite` | Time records per output file (default `4`) |
| `wrt_tracers` | Write the tracer concentrations (default `.false.`) |
| `wrt_vertical_integrals` | Write vertical integrals (`int_z_*` fields) (default `.false.`) |
| `wrt_thickness_weighted` | Write layer-thickness-weighted fields (`h*`, `h*_avg`) (default `.false.`) |
| `wrt_sources` | Write the CDR source fields (`*_source`); needs `cdr_source` (default `.false.`) |
| `wrt_alk` | Write `CDR_OAE_ALK` and its variants (default `.true.`) |
| `wrt_dic` | Write `CDR_OAE_DIC`, `CDR_DOR_DIC` and their variants (default `.true.`) |
| `wrt_gas_exchange` | Write `FG_CDR_*_DIC`, the air-sea CO2 flux into each `CDR_LITE` DIC tracer (mmol/m^2/s, positive into the ocean) (default `.false.`) |

### `CDR_GAS_EXCH_OUTPUT_SETTINGS`
(read by module `cdr_gas_exch_output.F90`)

Optional: without the group there is no such output. Needs `MARBL`: without it, ROMS stops if it sets `do_cdr_gas_exch_output = .true.` Switches left out are `.false.`.

Output of the carbonate sensitivities `ddic_dco2` (beta) and `ddic_dalk` (eta), in a form a `CDR_LITE` run can read from its `frcfiles` (with `cdr_online_carbonate_sensitivity = .false.`). Each run writes an instantaneous record at its start and end time, in addition to the `nrpf_cdr_gas` regular records, so each chunk of a chain of restarted runs is self-contained. Averaged records average 1/beta and eta/beta, as the gas exchange uses them, and are stamped at the window midpoint. The run that reads them must use the same `reference_date` and start at or after the first record.

| Setting | Description |
|--------|-------------|
| `do_cdr_gas_exch_output` | Write the gas-exchange sensitivity file if `.true.` (default `.false.`) |
| `wrt_cdr_gas_avg` | Write averaged (if `.true.`) or instantaneous (if `.false.`) output (default `.false.`) |
| `cdr_gas_monthly_averages` | Write averaged outputs per calendar month if `.true.`: each window ends with the step that ends at the month start, the last record of a monthly restart (`monthly_restarts`) (default `.false.`) |
| `output_period_cdr_gas` | Output period (s) (default `3600`) |
| `nrpf_cdr_gas` | Time records per output file (default `4`) |

### `PARTICLES_SETTINGS`
(read by module `particles.F90`)

| Setting | Description |
|--------|-------------|
| `floats` | Enable Lagrangian particle release if `.true.` (default `.false.`) |
| `np` | Local number of particles (default `50`) |
| `extra_space_fac` | Buffer space to receive extra exchanged particles (default `1.5`) |
| `exchange_facx` | Maximum number of particles for transfer in N-S (default `0.1`) |
| `exchange_facy` | Maximum number of particles for transfer in E-W (default `0.1`) |
| `exchange_facc` | Maximum number of particles for transfer in corners (default `0.01`) |
| `output_period_particles` | Output period (s) (default `400`) |
| `nrpf_particles` | Number of records per file (default `100`) |
| `ppm3` | Target particles per cubic meter (default `1e-6`) |
| `full_seed` | `.true.`: seed particles at the constant density `ppm3`; `.false.` (default): `np` particles at random |
| `pmin` | Minimum of allocated space for particle array (default `200`) |

When the particle output comes as one `_part` file per rank, `Tools-Roms/particle_join` joins each set into one file (`particle_join roms_part.*.nc`; `-d` deletes the partial files of each set it joins). The joined file lists every particle once, by tag: `ptag`, `ocean_time`, and `particles(time, tag, six)` with x, y, z, u, v and w as in the partial files. A record in which a particle was not in the domain holds the fill value, and a set without particles (all have left the domain) gives an empty `tag` dimension. It exits 1 when a set is not joined, also when a tag is in two places in one record.

### `OFFLINE_SETTINGS`
(read by module `offline_settings_mod.F90`; optional, an absent group means `offline = .false.`)

Offline tracer mode: ROMS advances only the passive and CDR_LITE tracers (temperature and salinity are not stepped), using the saved physics of a completed run (zeta, ubar, vbar, u, v, AKs, and temp for the surface temperature) read from `frcfiles`.

| Setting | Description |
|--------|-------------|
| `offline` | Run in offline tracer mode if `.true.` (default `.false.`) |
| `offline_zeta_mode` | `'diagnose'` (default, the saved zeta), `'carry'` (the zeta the previous step diagnosed) or `'read'` (the saved zeta, without the budget; for comparison only) |
| `offline_relax_zeta` | Relaxation rate (1/s, must be `>= 0` and `dt*offline_relax_zeta < 1`, else the run stops: a rate in 1/day would overshoot every step) of the diagnosed free surface toward the saved one (default `0`) |
| `offline_bulk_frc` | Recompute rain and evaporation with the bulk formulas every half step if `.true.` (default); needs `surf_frc_type = 'bulk'`. The diagnosed free surface includes the freshwater flux (`dt*(P-E)` per step), as the online `step2d` does, and the OFF-VOL budget counts it (`pe_vol`). With `.false.` the freshwater flux is zero, or the saved one with `offline_read_swflx` |
| `offline_read_swflx` | Read the saved rain minus evaporation (`swflx`, m/s, positive for rain, units `m/s` or `m s-1`) from `frcfiles` if `.true.` (default `.false.`), linear in time at `n` and `n+1/2`, instead of recomputing it or setting it to zero; the online run must have saved it at the physics cadence (`wrt_swflx` in `SURF_FLX_OUTPUT_SETTINGS`). Not with `offline_bulk_frc = .true.`. The files holding `swflx` must cover the run as those holding `zeta` do; the online `wrt_swflx` file's first record is one output period after the online start, so an offline run reading it starts at or after that record |
| `offline_diagnostics` | Print the OFF-VOL and OFF-INV budgets every `ninfo` steps if `.true.` (default). OFF-VOL: `colres_max` (column volume residual, at roundoff in `'diagnose'` and `'carry'`), `vol` and `vol_resid` (domain volume against the net inflow through the open boundaries and rivers and the rain minus evaporation volume: at roundoff in `'carry'`; in `'diagnose'` the reset to the saved surface each step leaks by design, in `'read'` it measures how far the saved surface is from the transports and P - E), `zeta_dmax` and `zeta_drms` (diagnosed minus saved surface) and `pe_vol`, the cumulative rain minus evaporation volume (m3, positive for rain). OFF-INV: one line per tracer |
| `offline_flux_cor` | Add the barotropic flux correction `du_cor0` read from `frcfiles` if `.true.` (default `.false.`); needs `offline_zeta_mode = 'carry'` and `offline_bulk_frc = .false.`: the correction is made for the rain and evaporation the driver uses, the saved one (`offline_read_swflx = .true.`) or none, never the bulk recomputation. The correction file's global attribute `swflx_source` must be `none` (made for no P - E) with `offline_read_swflx = .false.`, or `saved:NAME` with `.true.`; any other value stops the run, and a file without the attribute is not checked |
| `offline_reuse_physics` | Take the physics at `n` from the previous step's `n+1` instead of reading it again if `.true.` (default; the same result, bit for bit) |
| `offline_read_step_fields` | Read the online run's per-step fluxes, `AKs` and rain minus evaporation (`wrt_offline_step` in [`OFFLINE_STEP_OUTPUT_SETTINGS`](#offline_step_output_settings)) from `frcfiles`, one record per step by its time with no interpolation, in place of the fluxes and `AKs` rebuilt from the saved physics, if `.true.` (default `.false.`): the replay of passive tracers is exact at any physics cadence (not with `obc_t = 'orlanski'`, the default, whose boundary values differ and are carried inward; nor is the surface gas exchange of CDR_LITE tracers, see [the limit](offline_tracers.md#8-exact-replay-at-any-physics-cadence)). Needs `offline_zeta_mode = 'carry'`; not with `offline_flux_cor`, `offline_read_swflx` (the record supplies P - E) or `offline_relax_zeta > 0`. `offline_bulk_frc` may stay `.true.` (it still supplies the wind for CDR-LiTE gas exchange) but its P - E is replaced. List the files in time order; where they overlap, the earlier file's records are used (after a crash, leave out the crashed segment's records after the restart time). The files must hold the eight fields, have been written with this run's `dt` (global attribute `dt`), be listed in `frcfiles` in time order (each file starting after the one before it) and hold a record at the start of the first and of the last step, else the run stops at start-up; a missing record in between stops it at that step. See [Offline tracers](offline_tracers.md#8-exact-replay-at-any-physics-cadence) |
| `offline_read_ts` | Also read the saved salt each step, which the output files then carry, if `.true.` (default `.false.`) |
| `offline_time_name` | Time variable of the saved physics, in seconds or days (default `'ocean_time'`) |
| `offline_ubar_from_u` | The physics files hold no ubar, vbar: the barotropic flux is the vertical integral of u, v if `.true.` (default `.false.`) |
| `offline_skip_zero_tracers` | Leave out of the step each passive, `CDR_OAE` or `CDR_DOR` tracer that is zero in every time slot on every rank and has no input yet (release, surface flux, river values, boundary data in the files), if `.true.` (default; the results are identical, only the cost changes). A tracer is stepped from the first step an input is nonzero, the two tracers of a `CDR_OAE` pair together; a tracer present in the boundary files is always stepped, its values zero or not; see [Offline tracers](offline_tracers.md) |
| `offline_substeps` | Prototype, off by default. In a zone of fast columns (horizontal outflow Courant number of the step's transports above `offline_substep_courant`, grown by 2 cells, never on land, within 2 cells of an open boundary or on a wet cell next to a river face) advance the tracers `N` times with `dt/N` while the cells outside hold; the faces between the zone and the outside carry the flux summed over the sub-steps, which the ordinary step then applies. `N` is `ceil(cmax/0.8)` of the zone's largest Courant number (with a forced box, the cells within 2 cells of the box that may join the zone count too), at least 2, at most 16 (more stops the run: lower `dt`). The inner pass runs only on each rank's box around the zone (its cells plus one, columns aligned in pairs) and exchanges only zone cells, so a step costs `N` times the tracer step over the bounding rectangle of each rank's zone (with its margin), plus a cost that does not grow with `N`: finding the zone (one global reduction per step, which overlaps the vertical-velocity calculation, and two more on the steps that log) and a copy of the transports and `AKs` at `n` every step; the vertical velocity is computed per stage on each rank's box only, and a rank without zone cells computes only the transports at `n+1`. Rank 0 logs `N` and the zone's column count every `ninfo` steps, and, on the same cadence and on the first step it happens, the number of fast columns left out of the zone (open-boundary band or river cell; these are stepped at `dt`) and their largest Courant number. Needs `offline = .true.`, `passive_horizontal = 'u3'`, `do_upscale = .false.`, `offline_read_step_fields = .false.`; the zone never includes a wet cell next to a river face |
| `offline_substep_courant` | The horizontal outflow Courant number above which a column is fast, and so sub-stepped by `offline_substeps` (default `0.3`; must be above 0, else the run stops). A lower value sub-steps more columns: closer to a plain `dt/N` run, at more cost; a high value such as `0.9` sub-steps only the columns near the long step's stability limit |
| `offline_substep_n` | Testing: use this `N` whenever a zone exists, instead of the one from the Courant number: `0` (default, from the Courant number) or 2 to 16; 1 and more than 16 stop the run |
| `offline_substep_box` | Testing: four ROMS interior indices `i0 i1 j0 j1` (`1..nx`, `1..ny`; the 0-based index of the grid file's rho points, whose first point is the boundary ring) of a box forced into the zone, even where the Courant number is low (default `0, 0, 0, 0`: none) |

With `offline = .true.`, ROMS stops at start-up (each message starts `OFFLINE_SETTINGS: offline = .true.`) for:

- `use_marbl = .true.` (MARBL builds): offline advances passive and CDR_LITE tracers only.
- `fs_mode = 'implicit'` (`IMPLICIT_FS`), `nhmg = .true.` (`NHMG_SETTINGS`), `adv_isoneutral = .true.` (`NUMERICS_SETTINGS`).
- `do_extract = .true.` (`EXTRACT_DATA_SETTINGS`), `pipe_source = .true.` (`PIPE_FRC_SETTINGS`), `apply_sponge_tune = .true.`, `diag_uv = .true.` or `diag_trc = .true.`.
- `cdr_volume = .true.` (`CDR_FRC_SETTINGS`): offline zeta is diagnosed from the saved barotropic flux, which has no source volume.
- `wrt_Akt` or `wrt_avg_Akt` `.true.` (both default `.true.`): offline keeps one Akt slot; set both to `.false.`.
- `vmix_scheme = 'analytical'`: `ana_vmix` would overwrite the saved Akt.
- `offline_bulk_frc = .true.` without `surf_frc_type = 'bulk'`: set `offline_bulk_frc = .false.`.
- `offline_read_swflx = .true.` with `offline_bulk_frc = .true.`: both would set the rain and evaporation; set `offline_bulk_frc = .false.`.
- `offline_read_ts = .true.` without `salinity = .true.` (`PARAM_SETTINGS`): salt would go to a passive tracer slot.
- `passive_horizontal = 'mpdata'` or `passive_posdef_limit = .true.` (`TRACER_ADVECTION_SETTINGS`): their fluxes bypass the budget the offline run reads.
- `offline_substeps = .true.` with `passive_horizontal` other than `'u3'` or with `do_upscale = .true.`; `offline_substeps = .true.` with `offline_read_step_fields = .true.`; `offline_substep_courant` of 0 or below; `offline_substep_n` below 0, equal to 1 or above 16; `offline_substep_box` with `i0 > i1` or `j0 > j1` (all zero is none).
- no passive or CDR_LITE tracer (`nt_passive`, `nt_cdr_oae`, `nt_cdr_dor` all zero).
- `offline_read_step_fields = .true.` without `offline_zeta_mode = 'carry'` or with `offline_flux_cor = .true.`, `offline_read_swflx = .true.` or `offline_relax_zeta > 0`, and `wrt_offline_step = .true.` (`OFFLINE_STEP_OUTPUT_SETTINGS`): an offline run has no online fluxes to save.
- `offline_zeta_mode` not one of the three choices, `offline_flux_cor` without `'carry'` or with `offline_bulk_frc = .true.` (the correction is made for the saved rain and evaporation or none, not for the bulk recomputation), or an `offline_relax_zeta` that is negative or has `dt*offline_relax_zeta >= 1`.

During the run, `'diagnose'` and `'carry'` stop when the free surface they compute leaves a column with less than 1 % of its depth `h` as water, naming the step and the column.

`ndtfast` (`TIME_STEPPING`) is not required offline, since the barotropic mode is not stepped.

Offline, temperature, salinity and density are not stepped: the output and restart files carry `temp` as read at start-up (the surface temperature that CDR_LITE tracers and `offline_bulk_frc = .true.` read each step is kept out of it), `salt` as read at start-up, or each step with `offline_read_ts = .true.` (then the output carries the saved salt), and `rho` from start-up. After a restart of an `offline_read_ts` run, `rho` comes from the restart file's salt.

Offline, ROMS does not allocate `Hz_u` and `Hz_v` and computes no transports at start-up, so the initial history record has `omega` = 0 and a `w` computed from zero transports (and the start-up `diag` line reports zero Courant numbers); every later record has them from the step.
