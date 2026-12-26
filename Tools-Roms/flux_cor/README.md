# flux_cor: barotropic flux correction for the offline driver (`offline_flux_cor`)

`make_flux_cor.py` writes the barotropic flux-correction file that an offline tracer run reads when
`offline_flux_cor = .true.` in `OFFLINE_SETTINGS` (the reader is `init_offline_flux_cor` / `set_offline_flux_cor` in
`src/offline_frc.F90`). The correction makes the free surface the offline driver carries from step to step follow the saved
free surface of the online run. `thin_physics.py` makes the matching thinned physics file when the offline run reads fewer
physics records than the online run saved (see Times, cadence and the thinned physics).

The tool is plain Python (numpy, scipy, netCDF4 and dask; no ROMS build is needed) and is run by path, for example
`python $ROMS_ROOT/Tools-Roms/flux_cor/make_flux_cor.py --help`. Its tests are in `tests/` next to this file (see Tests).

## What the driver does (the contract the tool must reproduce, step by step)

One step n -> n+1 in 'carry' mode with `offline_flux_cor = .true.` (`src/offline_step_mod.F90`, `roms_step_offline`):

1. DU(t_n), DU(t_n+1) are rebuilt from the physics interpolated linearly in time to t_n and t_n+1 (zeta, and u,v or ubar,vbar).
   Geometry: Hz(k) = (zeta+h) * sig(k), sig(k) = g(k) - g(k-1), g(k) = (hc*(k-N)/N + Cs_w(k)*h) / (h+hc), Cs_w from
   `theta_s`, `theta_b` (`set_scoord_mod.F90`, `CSF`).
   * `flux-from u` (driver `offline_ubar_from_u = .true.`): DU_i = sum_k 0.5*(Hz_i + Hz_i-1) * dn_u * u_k
     = 0.5*dn_u*(P_i*Ap + P_i-1*Am), P = zeta+h, Ap = sum_k sig_k(i)*u_k, Am = sum_k sig_k(i-1)*u_k (same for v).
   * `flux-from ubar` (`offline_ubar_from_u = .false.`, the driver default): DU_i = ubar_i * sum_k 0.5*(Hz_i + Hz_i-1)*dn_u
     = 0.5*dn_u*(P_i+P_i-1)*ubar_i (sum_k sig_k = 1). The same code with Ap = Am = ubar.
   In both cases DU(t) is exactly quadratic in time between two physics records.
2. du_h = (DU(t_n)+DU(t_n+1))/2; at river faces du_h = river volume flux at the step midpoint n+1/2 (river volume linear in time
   between river records; cyclic if the river time axis has `cycle_length`); then du_h += du_cor.
3. zeta(n+1) = zeta(n) - dt*pm*pn*div(du_h) + dt*swflx(n+1/2).
   swflx(n+1/2) is the saved online P - E, m/s, positive for rain, linear in time between the records of ITS OWN time axis (read at
   the step midpoint, `frc_time = '1/2 fwd'`). zeta(first step n) is the saved zeta at the run start.

The correction makes the carried zeta follow the linearly interpolated saved zeta at every step. Between breakpoints
(physics records, river records, swflx records, run start, run end) the correction is c(s) = c0 + c1*s + c2*s^2 with
s = (m+1/2)/M for the m-th of the interval's M steps. Notation per sub-interval [ts,te] inside the physics interval [tA,tB]
(T = tB-tA, tau = te-ts, alpha = (ts-tA)/T, beta = tau/T, dz = zeta_B - zeta_A, area = 1/(pm*pn)):

    F(s) = F0 + F1 s + F2 s^2     the driver's du_h before the correction (river faces: F0 = Q(ts), F1 = Q(te)-Q(ts), F2 = 0)
    sw(s) = sw0 + sw1 s            sw0 = swflx(ts), sw1 = swflx(te) - swflx(ts)     (m/s; zero without swflx)
    div(c0) = -div(F0) - area*(dz/T - sw0)
    div(c1) = -div(F1) + area*sw1
    div(c2) = -div(F2)

swflx(t) is the swflx series interpolated linearly in time between ITS records (so the correction is cut at every swflx record
inside the run, exactly as at river records). When swflx is saved with the physics it is the series of the physics records
used; then sw0 = swA + alpha*(swB-swA), sw1 = beta*(swB-swA).
Each c_k is a potential flow c = w*grad(phi), w = h_face*dn/dm (minimum depth-weighted kinetic energy), phi = 0 on the wet
ghost cells of the OPEN sides, no flux through land, river or closed-side faces. One sparse LU of the constant operator,
then flux-based iterative refinement to a zeta-equivalent residual < 1e-12 m. The saved zeta already holds the online P - E, so
a correction built on the saved surface change alone would count P - E twice once the driver adds dt*swflx itself: the sw terms
subtract it from the correction.

## Output (exactly what `offline_frc.F90` reads)

CDF-5 file: `cor_time` (unlimited, double, units `second`), `du_cor0/1/2` (cor_time, eta_rho, xi_u) and `dv_cor0/1/2`
(cor_time, eta_v, xi_rho), double, m3/s; global attribute `dt` (must equal the run's dt). `cor_time` is in seconds on the time
axis of the physics time variable, i.e. from ITS epoch (the `since` date of its units, or whatever the model run used): that is
not necessarily 2000-01-01 (only the YYYY-MM-DD forms of `--start`/`--end` assume it). One record per sub-interval, at its start
time; a last all-zero record at the run end closes the last interval. The reader reads without time interpolation and stops
unless every step lies inside one interval holding a whole number of steps, so every interval is a whole number of steps of dt.

Extra global attributes record how the file was made: `tool_version`, `dt`, `start_time`, `end_time`, `open_sides`, `flux_from`,
`swflx_source` (`none` or `saved:NAME`), `swflx_files`, `cadence_s` (0 = every physics record), `physics_files`, `river_file`,
`title`, and, with `--namelist`, `namelist_offline_bulk_frc` and `namelist_offline_read_swflx` (`true`/`false`; an absent key is
the driver default, `true` and `false`). `swflx_source` is exactly `none` or `saved:NAME` (see The swflx contract).
File lists of more than 20 entries are abbreviated (first, last, count).

The file is written as `OUT.partial` and renamed to `OUT` only when it is complete (closing record written, file closed, and the
`--check` replay, if asked for, run); the `.json` sidecar is written after that. A run that fails leaves no `OUT.partial`, no
new `OUT` and no `.json` (an earlier `OUT` stays as it was).

### The json sidecar (`OUT` with `.json`)

Everything the run decided and measured: `settings` (every setting that changes the result, with its value and where it came
from), `time_snap_max_s` (largest move of a physics / river / swflx time onto the step grid), `intervals_by_cause` (see
Intervals and output size), `estimated_output_bytes` and `output_bytes`, one row per interval in `intervals` (`t0`, `t1`, `steps`, `mismatch_rms_m`, `mismatch_max_m`, `solve_resid`,
`refine`, `cor_courant_max`), and the run's `solve_resid_max`, `mismatch_max_m`, `cor_courant_max`, `records`, `check` (with
`--check`), `elapsed_s`, `peak_rss_mb`.

## Interface

    python Tools-Roms/flux_cor/make_flux_cor.py --grid GRID.nc --phys 'GLOB' [--phys 'GLOB' ...] --out COR.nc \
        (--flux-from u|ubar | --namelist NL) [--dt SECONDS | --namelist NL] \
        [--start T] [--end T] [--cadence native|6h|1d|SECONDS] [--time-name ocean_time] [--time-units second|hour|day] \
        [--time-tol 0.001] [--river RIVER.nc|none] [--open WESN|none|auto] \
        [--swflx NAME|none] [--swflx-from 'GLOB' ...] [--swflx-time-name NAME] [--swflx-time-units second|hour|day] \
        [--swflx-units m/s|cm/day] [--hc H] [--theta-s S] [--theta-b B] [--k-chunk 10] [--workers 2] [--check] [--no-disk-check]

See `python Tools-Roms/flux_cor/make_flux_cor.py --help`.

| option | meaning |
| --- | --- |
| `--grid` | grid file: `h`, `pm`, `pn`, `mask_rho`; `hc`, `theta_s`, `theta_b` as global attributes (or `--hc` ...) |
| `--phys` | physics file(s) or glob(s), repeatable; the records of all files are merged by time (files may differ in time dimension name and units) |
| `--start`, `--end` | run start / end: seconds on the physics time axis or `YYYY-MM-DD[THH:MM:SS]` (counted from 2000-01-01); default first record / last used record |
| `--cadence` | physics records used: `native` (all, the default) or an interval counted from the last record at or before `--start`; those records must exist |
| `--time-name`, `--time-units` | time variable of the physics (default `ocean_time`); `--time-units` supplies or overrides the units attribute (it must start with second, hour or day) |
| `--time-tol` | seconds within which a record time counts as on the step grid or as a duplicate; default **0.001** (see Times) |
| `--out` | correction file; an existing file is replaced only when the new one is complete; never an input file |
| `--dt` | the run's time step; optional with `--namelist`; if both give a dt they must agree |
| `--flux-from` | `u` or `ubar`: **required unless `--namelist` is given** (`offline_ubar_from_u = .true.` is u, `.false.` or absent is ubar); with both, they must agree |
| `--namelist` | the run's namelist: `&TIME_STEPPING dt`, `&OFFLINE_SETTINGS offline_ubar_from_u`, `offline_bulk_frc`, `offline_read_swflx`, `&BOUNDARY_SETTINGS obc_*`; periodic domains (`ew_periodic`/`ns_periodic = .true.`) are refused |
| `--open` | open sides `WESN` letters, `none` or `auto`; default from the namelist, else `auto` (a side is open iff the saved flow crosses its boundary faces). With `--namelist`, a value that disagrees with its `obc_west/east/south/north` is an error (like `--dt`), and `auto` is an error if the saved flow crosses a side the namelist closes |
| `--river` | river file (`river_index`, `river_fraction`, `river_volume`, `river_time`) or `none` (the default: no river flux). With a namelist that has `river_source = .true.` and no `--river` at all, the log carries a WARNING that the river is treated as none; `--river none` says so on purpose and silences it; `river_time` without units is taken as days and the log says so |
| `--swflx NAME`, `none` | P - E variable (default name `swflx`) or `none`; see Rain and evaporation |
| `--swflx-from` | files holding swflx with a time axis of their own (repeatable); `--swflx-time-name` (default `--time-name`), `--swflx-time-units`, `--swflx-units` (`m/s` or `cm/day`) |
| `--hc`, `--theta-s`, `--theta-b` | vertical coordinate; default the grid file's attributes, else the first physics file's; a global `Cs_w` attribute of a physics file is checked against them |
| `--k-chunk`, `--workers` | vertical levels read per block (default 10) and dask threads for the vertical sums (default 2); they change memory and speed, not the result |
| `--no-disk-check` | skip the free-disk check (see Intervals and output size); also an option of `thin_physics.py` |
| `--check` | replay the driver's carry steps with the file written and report the largest deviation from the saved zeta. It only reports: a large deviation still renames the file into place and exits 0, so it is not a gate (read `check.dz_all` in the log or the `.json`). It re-reads every physics record once more, so it adds the read path again (0.2 to 0.4 s per record on a 962 x 642 x 60 grid) and about 26 ms per step |

### Settings that change the result are never silent

Every one of them is either given on the command line or logged, once, in a block before the heavy work (and stored in the json
as `settings`) with where it came from: `dt` (command line | namelist), `flux-from` (command line | namelist), `open sides`
(command line | namelist | auto-detected; a namelist that lacks some or all of `obc_west/east/south/north` is logged as
`default (.true.)` for those keys, the driver's default, never as the namelist's own), `swflx` (none | saved:NAME and in which files), `cadence`, `start` / `end` (given |
default), `river`, `time-tol`. Two sources that disagree (`--dt` against the namelist's dt, `--flux-from` against
`offline_ubar_from_u`, `--open` against `obc_west/east/south/north`) are an error naming both, never a silent choice.

### Rain and evaporation (swflx)

* In real runs the online swflx is written by ucla-roms with the surface-flux output (`frc_output.F90`), in files of their own with
  their own time axis; the physics history files hold none. Pass them with `--swflx-from 'GLOB'` (variable `swflx`, or
  `--swflx NAME`). P - E is piecewise linear in time on THEIR records; the correction is cut at each record inside the run, so
  those records must lie on the step grid (like river records), and they must cover the run (first record <= start, last >= end).
  Records outside the run may be at any time. Only two 2-D records are held in memory at a time.
* swflx may also be saved with the physics (`--swflx NAME`, no `--swflx-from`): then it is the series of the physics records
  USED (so with a `--cadence` it is linear between the thinned records, as the offline run will see it).
* The choice is explicit whenever swflx data exists: physics files holding a variable `swflx` without `--swflx` /
  `--swflx-from` are an error ("pass --swflx swflx to subtract it or --swflx none to ignore it"); a variable held by some of the
  files only is an error naming both groups; with no swflx anywhere and no flag P - E = 0 (logged); `--swflx none` ignores it.
* Units: m/s (`meter second-1` and the like) or cm/day (converted). A units attribute that is neither, or missing, is an error
  naming the file and the variable unless `--swflx-units m/s|cm/day` is given (which also overrides a file's attribute).
* With `--namelist` the tool reads `offline_bulk_frc` (driver default `.true.`) and `offline_read_swflx` (default `.false.`) from
  `&OFFLINE_SETTINGS`, logs both with their source in the settings block, stores them as `namelist_offline_bulk_frc` /
  `namelist_offline_read_swflx`, and logs a WARNING (never an error) for each combination the driver does not honour or stops on:
  a saved swflx is subtracted but `offline_read_swflx` is `.false.` or absent (the driver does not add the saved P - E: set it
  `.true.`); no swflx is subtracted (`swflx_source` `none`) but `offline_read_swflx = .true.` (the driver stops at start-up);
  `offline_bulk_frc` `.true.` or absent together with `offline_flux_cor` (the driver stops: set `.false.`); and
  `offline_read_swflx = .true.` together with `offline_bulk_frc` `.true.` or absent (the driver stops).

The driver defaults and stops quoted in this README (`offline_bulk_frc` default `.true.`, `offline_read_swflx` default `.false.`,
the stops on `offline_bulk_frc`, the `swflx_source` rule, the fixed variable name `swflx`, the first-record rule) are those of
the offline driver in this repository (`src/offline_settings_mod.F90`, `src/namelist_read_mod.F90`, `src/offline_frc.F90`). If
the driver changes, change the tool, the namelist checks in `fluxcor/namelist.py` and this text with it.

**The swflx contract.** A correction made with a saved swflx is consistent with the driver reading that same saved swflx
(`offline_read_swflx = .true.`: m/s, linear in time between its records, at the step midpoint, added as dt*swflx to zeta). The
driver enforces, at start-up:
* the correction file's global attribute `swflx_source` must be `none` for `offline_read_swflx = .false.` and `saved:NAME` for
  `.true.`; any other value (`None`, `saved`, a leading blank) stops the run, and a missing attribute runs with a note (the tool
  always writes it);
* `offline_flux_cor` and `offline_read_swflx` both stop with `offline_bulk_frc = .true.` (the driver default): set it `.false.`.
  `offline_read_swflx = .true.` is what lets a correction made with a saved swflx run;
* the swflx files the offline run reads must hold the variable under the fixed name `swflx` (the tool's `--swflx NAME` may use
  another name for its own reading, and then warns when `offline_read_swflx = .true.`: rename or copy the variable in the files
  the offline run reads), in m/s (or m s-1; the tool alone also converts cm/day, which the driver does not)
  and cover the run like zeta's;
* an online `wrt_swflx` file has no record at the online start, its first record is one output period later: the offline run
  (and `--start`) must start at or after that record. The tool's coverage check says the same (first swflx record <= `--start`,
  last >= `--end`) and its error suggests a later `--start`.

### Times, cadence and the thinned physics

All times are seconds on the physics time axis (the time variable converted with its units attribute, whatever its epoch). The
driver steps at start + n*dt, and every breakpoint (physics, river and swflx records, run start and end) must lie on that grid,
within `--time-tol` (default 1 ms: file times are rounded at about 1e-6 s, so anything larger is a real offset and a tolerance of
a second would hide it). Times within the tolerance are moved onto the grid; the log gives the largest move per kind and warns
above 1e-5 s. A record 0.5 s off the grid is refused by default and accepted with `--time-tol 1`.

`--cadence` selects every n-th physics record (`t0 + n*cadence`, t0 the last record at or before `--start`; they must exist).
**The offline run must read exactly the records the correction was made from**, because the driver interpolates the physics
between the records it is given. This also holds for swflx saved with the physics: with `--cadence` it is the series of the
thinned records, linear between them, so the online P - E between the records used is not seen (hourly swflx thinned to 6 h
drifts 4.1 mm in 12 h in one regional test case). The tool logs a WARNING when `--cadence` skips physics records that hold the swflx it
subtracts; `--swflx-from` with the unthinned swflx keeps it, at the cost of more intervals. Make that physics with `thin_physics.py`, with the same `--phys`, `--start`, `--end` and
`--cadence` as `make_flux_cor.py`:

    python Tools-Roms/flux_cor/thin_physics.py --phys 'GLOB' --start T --end T --cadence 6h --out thin.nc [--vars zeta,ubar,vbar,u,v,AKs,temp,salt,swflx]

**Run length.** The records used run from the last one at or before `--start` to the first one at or after `--end`. The driver
(`check_offline_time_coverage`) wants a physics record strictly AFTER `start + ntimes*dt` (file times in days are rounded), so a
physics file whose last record is exactly the run end only supports `ntimes` one step shorter. To run the full length, thin with
an `--end` a second later (`--end T+1`, which keeps the next record) and give `make_flux_cor.py` the real run end: the extra
record is not used by the correction, and the correction file is bit-identical (checked on a 2-day case: 10 records thinned with
`--end 378864001`, `make_flux_cor.py --end 378864000`, maximum difference 0.0).

It copies the selected records of the variables to ONE new NETCDF4 file (variable and global attributes and the time units kept;
an existing `--out` is never overwritten). The product is written as `OUT.partial` and given the name `OUT` when it is complete, by a hard
link that fails if `OUT` has appeared meanwhile (it is never replaced; a rename is used only on a filesystem without hard links,
after checking that `OUT` is not there): a failed run removes the `.partial` it wrote, a `.partial` left by a killed run is simply written over by the next run, and nothing
else is ever deleted. `zeta` is always needed, and so is a flow pair, `u` and `v` or `ubar` and `vbar` (a product with none, or with half a pair only, is
refused, naming what is missing);
the default variables are those listed, of which the ones every file holds are copied. A variable held by some of the files only is
an error. Like `make_flux_cor.py` it refuses to start when its estimated size exceeds free disk (see below).

### Worked example (thinned to 6 h, flux from ubar)

    python Tools-Roms/flux_cor/thin_physics.py --phys 'phys.*.nc' --start 378691200 --end 378864000 \
        --cadence 6h --out phys6h.nc
    python Tools-Roms/flux_cor/make_flux_cor.py --grid grid.nc --phys phys6h.nc --river river.nc \
        --dt 900 --flux-from ubar --start 378691200 --end 378864000 --out cor6h_ubar.nc --check

A 2-day run thinned to 6 h gives 8 intervals of 24 steps; the replay deviation (`dz_all`) is about 1e-12 m (`--flux-from u`
the same). With physics from a spin-up the first interval can have a very large mismatch (131 m in one case): that is the
physics, not a bug. In the offline namelist set `offline_zeta_mode = 'carry'`, `offline_flux_cor = .true.`,
`offline_bulk_frc = .false.` and list the correction file in `frcfiles` next to the (thinned) physics.

### Expected numbers

* The replay (`--check`) and the driver's own carried-versus-saved zeta (`zeta_dmax`) should agree to about 1e-11 m: what is left
  is the rounding of the physics file times (a day count in double precision is good to about 1e-7 s) and of the Poisson solve
  (<= 1e-12 m per interval). Anything clearly larger points at an input that does not match the run (cadence, swflx,
  `--flux-from`, open sides, dt).
* The driver itself has an error the tool cannot see: ROMS computes the physics time weights from `tdays` in days, so at these
  dates the weight `s` is off by about 1e-12 and the driver's carried zeta differs from the replay by about 3e-12 x (the
  uncorrected mismatch of the interval) (3.2e-10 m after a 131 m first-interval mismatch in one regional case; 3.8e-11 m when the run
  starts after that interval). It is the driver's, not the correction's, and it grows only where the mismatch is large.
* `cor_courant_max` (per interval and for the run): the largest |c(s)|/(h_face*width) * dt / dx over the faces at s = 0, 1/2, 1,
  with h_face the still-water depth. Above 1 the correction moves water more than a cell per step and the log warns. It is a
  warning, not a bound: c(s) is quadratic in s so it can peak between the three samples, and the real water column is deeper or
  shallower than the still-water depth by zeta.

### Intervals and output size

The run is cut into correction intervals at every physics record used, every river record and every swflx record of a separate
swflx file inside it, so a swflx series finer than the physics multiplies the intervals (`--cadence 6h` with 15-minute swflx: 48
intervals, not 2) and the output with them. The log and the json (`intervals_by_cause`) count them by cause, each cut once, in
this order: the physics records used, then the river records, then the swflx records not already cuts. `--cadence` thins only the
physics: when swflx records make most of the intervals, thin the swflx series (`--swflx-from` a coarser file, or save swflx less
often).

* Size of the output: (intervals + 1) records of 3 u and 3 v fields in double precision, estimated and printed before the work
  starts and stored in the json; a WARNING above 5 GB whose advice follows the main cause (swflx, river or physics records).
* Free disk: before any work the tool compares that estimate with the free space of the filesystem of `OUT`'s directory
  (`shutil.disk_usage`) and refuses if it exceeds 90 % of it, with a message giving both figures. A previous `OUT` is not counted
  as free, since it stays until the new file is complete (old and new must fit together; `make_flux_cor.py` replaces an existing
  `OUT` on purpose, unlike `thin_physics.py`). The figure ignores per-user quotas and macOS purgeable space, and a stale
  `OUT.partial` counts as used: `--no-disk-check` skips the check when it is wrong. `thin_physics.py` does the same for its
  product.

### Measured at 962 x 642 rho points, 60 levels

Measured once with a synthetic benchmark of that size (not part of the repository); it ran the tool with swflx at the physics
records and with swflx every 30 min, finer than the physics, to show the extra intervals:

* Read path: 1.1 GB peak RSS and 0.6 s per physics record at `--k-chunk 10 --workers 2` (1.9 GB at `--k-chunk 60`); the
  benchmark measured 0.2 to 0.4 s per record.
* The sparse LU of the Poisson operator: 614k unknowns 2 s and 1.1 GB (41.6M nonzeros in the factors); 528k unknowns with 3
  records: 1.6 GB peak RSS for the whole run.
* Output: 29.6 MB per interval, about 20 GB for hourly intervals over 4 weeks (use `--cadence` to thin).
* `--check`: 26 ms per step.

## Tests

    python -m pytest Tools-Roms/flux_cor/tests -q -p no:cacheprovider

About 105 tests, about 20 s; they need numpy, scipy, netCDF4, dask and pytest, and no ROMS build, data download or MPI. The
inputs are built by `tests/synthetic_data.py` in a temporary directory (an 82 x 102 grid with a land edge and an island, 39
rivers, hourly physics and three files of 90 s records); nothing is read from outside the repository and nothing is written
into it. The tests include an independent replay (`test_independent_replay.py`) that rebuilds the driver's carry steps from
the raw physics file and the correction file with plain numpy, sharing no code with the tool's reduction, flux or replay.
