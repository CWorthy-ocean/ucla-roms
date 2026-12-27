# Offline tracers

In an offline run ROMS advances only the passive and [CDR-LiTE](cdr_lite.md) tracers. It does not step temperature, salinity, momentum or the free surface: it reads them from the history (or averages) files of a run you have already made, the online run, and moves the tracers with that circulation. There is no pressure gradient, momentum step or barotropic loop, so a step costs a small fraction of an online step.

It pays when you want many tracer experiments on one circulation, for example many CDR interventions in the same ocean, or a long tracer integration after a circulation run that is already done. It does not replace the online run: the circulation cannot respond to the tracers, and MARBL cannot run offline (CDR-LiTE can, given the carbonate sensitivities from a MARBL control run, see [CDR-LiTE](cdr_lite.md)).

The settings are in [`OFFLINE_SETTINGS`](runtime_settings.md#offline_settings); this page tells you how to use them.

## 1. The online run

Write a history file (or an averages file) that holds, on the same grid as the offline run:

| Variable | Setting in [`BASIC_OUTPUT_SETTINGS`](runtime_settings.md#basic_output_settings) |
|---|---|
| `zeta` | `wrt_Z` |
| `ubar`, `vbar` | `wrt_Ub`, `wrt_Vb` |
| `u`, `v` | `wrt_U`, `wrt_V` |
| `AKs` | `wrt_Aks` (written only with `salinity = .true.`) |
| `temp` | `wrt_temp` in [`TS_OUTPUT_SETTINGS`](runtime_settings.md#ts_output_settings) |
| `swflx` (only with `offline_read_swflx = .true.`) | `wrt_swflx` in [`SURF_FLX_OUTPUT_SETTINGS`](runtime_settings.md#surf_flx_output_settings), in its own file, at the cadence of the physics records (time variable `ocean_time`) |

All of these are on by default except that you must switch on the file itself (`wrt_file_his`). Only `temp` is used as a surface field, for the gas transfer velocity of CDR-LiTE tracers and for evaporation. Without `ubar` and `vbar` set `offline_ubar_from_u = .true.`; the barotropic flux is then taken from `u` and `v`, and the diagnosed free surface differs a little more from the saved one.

How often to save is the choice that matters most. Offline ROMS interpolates the saved fields linearly in time between records and rebuilds the barotropic flux from them. The saved free surface and the flux then agree only when the records are close together. With records hours or days apart, `'diagnose'` leaks tracer at every step and `'carry'` drifts away from the saved surface (section 3). Save every step of the online run if you can, or at least every few steps. The offline `dt` need not equal the online one. For an exact replay at any cadence, see section 8.

Two more points:

- The saved records must cover the offline run plus one record: the first record at or before the start time, and at least one record strictly after `start_time + ntimes*dt`. ROMS checks this at start-up and stops if it is not so.

## 2. The offline namelist

Start from the online namelist. Offline stops at start-up on settings it cannot serve (NHMG, `diag_uv`/`diag_trc`, extraction, sponge tuning, CDR volume sources, isoneutral advection, analytical vertical mixing, ...), and each message names the key to change; the list is under [`OFFLINE_SETTINGS`](runtime_settings.md#offline_settings).

List the physics file in `frcfiles`, next to the usual boundary and surface forcing files, and add the group:

```fortran
&FORCING_FILES
  frcfiles = 'boundary_forcing.nc', 'surface_forcing.nc', 'roms_his.20120101.nc'
/

&PARAM_SETTINGS
  nt_passive = 2
/

&SURF_FRC_SETTINGS
  surf_frc_type = 'bulk'
/

&OFFLINE_SETTINGS
  offline           = .true.
  offline_zeta_mode = 'carry'
  offline_bulk_frc  = .true.
/

&BASIC_OUTPUT_SETTINGS
  wrt_Akt     = .false.
  wrt_avg_Akt = .false.
/
```

(The excerpt shows only what is specific to offline; the other groups are as in any run.) ROMS finds the saved fields by their history names. If the time variable of the physics file is not `ocean_time`, name it with `offline_time_name`. A time variable in days or in seconds both work.

What has to match the online run, because the offline run recomputes it:

- Everything that acts on the tracers: the tracer advection ([`TRACER_ADVECTION_SETTINGS`](runtime_settings.md#tracer_advection_settings)), horizontal mixing (`tnu2`) and the sponge, the vertical mixing scheme (`'lmd'` or `'background'`; `AKs` is read, not computed), the grid, rivers and the open-boundary conditions.
- With `offline_bulk_frc = .true.` (the default), the bulk forcing: `surf_frc_type = 'bulk'` and the same `bulk_tair_height` and `bulk_qair_height` as the online run, so that rain and evaporation come out the same. The surface forcing files must hold `swrad`, `lwrad`, `uwnd`, `vwnd`, `Tair`, `qair` and `rain`. With `offline_bulk_frc = .false.` there is no rain or evaporation (unless `offline_read_swflx = .true.`, below), and only the wind is read, and only with CDR-LiTE tracers.

Rain and evaporation can also be read instead of recomputed. With `offline_read_swflx = .true.` (and `offline_bulk_frc = .false.`) the driver reads the online run's `swflx` (m/s, positive for rain) from the files in `frcfiles` that hold it, linear in time, at `n` and `n+1/2` of each step; it needs no bulk forcing files. The online run must have saved it at the physics cadence (`wrt_swflx`), and its records must cover the run as those of `zeta` do (checked at start-up). Each record is taken as the value at its time and interpolated linearly between records, snapshots and averages alike, as `make_flux_cor.py` assumes. A run with a flux correction (`offline_flux_cor`) that has rain and evaporation needs this. `wrt_swflx` writes its first record one output period after the online start, never at it, so an offline run reading that file must start at or after that first record (take the start from the online history, which has a record there), not at the online start.

`wrt_Akt` and `wrt_avg_Akt` default to `.true.` and must be `.false.`. `ndtfast` is not needed.

Run it as any other case: `mpirun -n <np> ./roms namelist.nml`. Without PIO ROMS reads the physics file of each rank, `<name>.<rank>.nc`: list the history file in `frcfiles` without the rank number, and run offline on the online run's `NP_XI` by `NP_ETA`. With `make PIO=yes` the name is read as written, so a joined file works. Tracer initial values, boundary values and river concentrations are read as in an online run; a tracer missing from the boundary file has the boundary value 0.

## 3. Which free surface the tracers carry

`offline_zeta_mode` sets the free surface that the layer thicknesses are built on. In every mode the barotropic flux is rebuilt from the saved `ubar`, `vbar` and `zeta`. In `'diagnose'` and `'carry'` the new free surface is then computed from its divergence, so a uniform tracer stays uniform (to roundoff); `'read'` uses the saved surface instead.

| Mode | What it does | Use it |
|---|---|---|
| `'diagnose'` (default) | Each step starts from the saved free surface. The free surface never drifts from the file, but the tracer content jumps by the difference between the diagnosed and the saved surface from one step to the next, so the tracer inventory is not conserved to roundoff. | When the saved records are close together and a small inventory error is acceptable. |
| `'carry'` | Each step starts from the surface the previous step diagnosed. The tracer inventory and the volume are both exact. The surface can drift from the saved one (OFF-VOL `zeta_dmax`); `offline_relax_zeta` (1/s) pulls it back at the cost of a small continuity residual. | For budgets and CDR accounting, and when you restart runs. This is what the test suite uses. |
| `'read'` | The saved surface, without the budget. A uniform tracer does not stay uniform. | Only to compare with the other two. |

With physics saved hours apart, `'carry'` drifts from the saved surface. Watch OFF-VOL `zeta_dmax`: if the drift lowers the surface below the bottom of a shallow column, the run need not stop and the budget lines still close, but from then on the tracers in and around that column, and wherever the flow carries them, are wrong. A barotropic flux correction keeps it on the saved surface: `Tools-Roms/flux_cor/make_flux_cor.py` makes the correction file from the saved physics before the offline run, and `offline_flux_cor = .true.` reads it (its [README](https://github.com/CWorthy-ocean/ucla-roms/blob/main/Tools-Roms/flux_cor/README.md) gives the steps, the options and the limits).

## 4. Reading the budget lines

Every `ninfo` steps (`TIME_STEPPING`) the log gets one `OFF-VOL` line and one `OFF-INV` line per tracer, unless `offline_diagnostics = .false.`:

```
OFF-VOL iic= ... tdays= ... vol= ... vol_resid= ... colres_max= ... zeta_dmax= ... zeta_drms= ... pe_vol= ...
OFF-INV iic= ... tdays= ... trc=<name> inv= ... inv0= ... surf= ... gas= ... bry= ... src= ... resid= ... rel= ...
```

`OFF-VOL`:

- `vol` is the volume of the domain and `colres_max` the largest residual of the column volume budget. It is at roundoff in `'diagnose'` and `'carry'`.
- `vol_resid` is `vol` minus the starting volume, the net inflow through the open boundaries and rivers, and `pe_vol`. It is at roundoff only in `'carry'`. In `'diagnose'` the reset to the saved surface each step leaks volume by design; in `'read'` it measures how far the saved surface is from the saved transports and from rain minus evaporation.
- `zeta_dmax` and `zeta_drms` are the largest and rms difference between the diagnosed and the saved free surface.
- `pe_vol` is the cumulative volume of rain minus evaporation since the start (m3, positive for rain). It is nonzero only with `offline_bulk_frc = .true.` or `offline_read_swflx = .true.`, which make the diagnosed free surface include `dt*(P - E)` as the online run does.

`OFF-INV`, for each tracer: `inv` is the domain inventory and `inv0` its value at the start; `surf` is the cumulative surface flux, of which `gas` is the CDR-LiTE gas exchange; `bry` the cumulative advective inflow through open boundaries and rivers; `src` the cumulative CDR release. `resid` is `inv - inv0 - (surf + bry + src)` and `rel` that residual relative to the largest of the terms. A healthy `'carry'` run has `rel` at roundoff (the test suite requires 1e-12 or less) at every step.

## 5. Restarts, output and the upscaling export

**Restarts.** With `offline_zeta_mode = 'carry'` a restarted run is bit for bit the continuous run, because restart files hold the carried free surface; in `'diagnose'` and `'read'` it is not guaranteed. Start the second run with the restart file as `inifile` and the physics file (and, with `offline_read_swflx = .true.`, the swflx files) still in `frcfiles`. The one exception is `rho` with `offline_read_ts = .true.`: the start-up density of the restarted run is computed from the salt in the restart file, not the start-up salt.

**Output.** `temp` and `salt` are not stepped. The history, averages and restart files hold their start-up values in every record. With `offline_read_ts = .true.` (needs `salinity = .true.`) the saved salt is read every step and the files carry it. The surface temperature read for CDR-LiTE or evaporation is not written to `temp`. In the first history record `omega` is 0, and `w` is computed from zero transports; every later record is computed by the step.

**Upscaling export.** `do_upscale = .true.` in [`UPSCALE_SETTINGS`](runtime_settings.md#upscale_settings) writes the CDR-LiTE edge fluxes (`<tracer>_add_<side>` in the `_uscl` files) from an offline run just as an online run does, so that the parent grid can be run with them. It needs CDR-LiTE tracers (`nt_cdr_oae` or `nt_cdr_dor`), since there is no MARBL offline.

## 6. What does not run offline

ROMS stops at start-up, with a message that starts `OFFLINE_SETTINGS: offline = .true.`, on settings the offline step cannot serve. The full list is on the [runtime settings](runtime_settings.md#offline_settings) page. The ones you are likely to meet:

- MARBL (`use_marbl`): offline advances passive and CDR-LiTE tracers only.
- `fs_mode = 'implicit'` ([Implicit free surface](implicit_free_surface.md)): set the split free surface. The online run may have used either; this restriction is about the offline run only.
- `passive_horizontal = 'mpdata'` and `passive_posdef_limit = .true.`: their fluxes are not part of the budget the offline run reads.
- `offline_read_swflx = .true.` together with `offline_bulk_frc = .true.`: both would set the rain and evaporation.
- `offline_flux_cor = .true.` together with `offline_bulk_frc = .true.`: the correction is made for the P - E the driver uses, the saved one (`offline_read_swflx = .true.`) or none, never the bulk recomputation. A correction file made with a saved `swflx` states it in its global attribute `swflx_source` (`saved:NAME`, or `none` when it subtracted none), and ROMS stops if that does not agree with `offline_read_swflx`; see the [settings table](runtime_settings.md#offline_settings).

## 7. Tracers that are skipped

With `offline_skip_zero_tracers = .true.` (default) the step leaves out each passive, `CDR_OAE` or `CDR_DOR` tracer that is zero and has no input yet, which saves its whole tracer step; temperature, salinity and MARBL tracers are never left out. The results are identical, bit for bit, to those of a run that steps every tracer (`.false.`).

- A tracer is a candidate if it is zero in every time slot on every rank at start-up, in the initial file or the restart file.
- A tracer in the boundary files (on any open side) is always stepped, even when its boundary values are zero; one that is absent from them can be skipped.
- A skipped tracer is stepped from the first step any of these is nonzero, and for the rest of the run: its river values, its `CDR` release (parameterized or depth profiles), its surface flux (`_flx` file, or the gas exchange of a `CDR_OAE` DIC tracer).
- The two tracers of a `CDR_OAE` pair (`ALK<n>`, `DIC<n>`) are skipped, and start, together.
- No restart variable is needed: a restarted run decides again from the restart file's contents.
- At several ranks, the `OFF-INV` inventory of a tracer whose per-rank sums nearly cancel can differ in its last digits from that of a run stepping every tracer, because the ranks' sums are added in another order. The fields are the same.
- Rank 0 logs `OFFLINE skip:` lines: at start-up how many tracers are zero, before the first predictor how many are skipped (`tracers skipped from the first step on`), and `tracer stepped from now on` with the step number and the tracer name as each one starts.

## 8. Exact replay at any physics cadence

With physics saved every few steps or less often, the offline fluxes are rebuilt from interpolated fields and the tracers differ from the online ones, most on fast tidal flow. The online run can instead save, at every step, the fluxes, vertical diffusivities and rain minus evaporation its tracer step used, and the offline run can read them.

**Online.** Set `wrt_offline_step = .true.` in [`OFFLINE_STEP_OUTPUT_SETTINGS`](runtime_settings.md#offline_step_output_settings). Each step the run writes one record, stamped with the start of the step, of eight fields: `FlxU_pred`, `FlxV_pred` and `AKs_pred`, as they are just before the predictor (`pre_step3d`), and `FlxU_corr`, `FlxV_corr` and `AKs_corr`, as they are just before the corrector (`step3d_t`), and `swflx_pred` and `swflx_corr`, the rain minus evaporation (m/s) set for each stage (it is set at `n` and again at `n+1/2`). The files are `<root>_offstep.<date>.nc` (per rank without PIO), a new one every `nrpf_offline_step` records and at each restart; ROMS logs one line when it creates a file, not one per step. The online results and its other output files are unchanged.

**Offline.** List the `_offstep` files in `frcfiles`, next to the physics files, and set `offline_read_step_fields = .true.` with `offline_zeta_mode = 'carry'` (and no `offline_flux_cor`, `offline_read_swflx` or `offline_relax_zeta > 0`: the record supplies the rain and evaporation, and the relaxation would pull the carried surface off the online one; `offline_bulk_frc` may stay on for the wind, but its rain and evaporation are replaced). List the files in time order, earliest first: ROMS reads them in `frcfiles` order, and stops at start-up if one starts at or before the time the one listed before it starts. Where files overlap (a run restarted before the end of the previous segment repeats records), the earlier file's records are used, so after a crash leave out the crashed segment's records after the restart time: its last record may hold the time but not the fields. Each step reads its record by the step's start time, with no interpolation: the predictor takes `FlxU`, `FlxV`, `AKs` and the rain minus evaporation from the `_pred` fields, the corrector from the `_corr` fields (the rain and evaporation after the corrector's forcing reads, so that both `omega` calls, the free-surface budget and `pe_vol` use the online value), and the barotropic flux that advances the free surface is the column sum of the corrector's flux. The physics files are still read (zeta, u, v, the surface fields and the boundary values), so they may be saved as rarely as you like. ROMS stops at start-up unless the eight fields are in `frcfiles`, the files were written with this run's `dt`, and records exist at the start of the first and of the last step; a record missing in between stops the run at that step.

On a fast tidal channel (600 m cells, an M2 tide, 12 h, `dt = 120 s`, `obc_t = 'orlanski'` with the dye far from the open boundary), the replayed dye equals the online dye to 2e-9 ppm of its mass, rms over the cells (the largest difference is 1e-14), with the physics saved every 20 min, 1 h or 3 h. Without the per-step fields the dye mass differs by up to 2 %, 20 % and 52 %. The test suite replays a small box with bulk rain and evaporation and the physics saved every third step, per rank and with PIO, to 1e-12 (with `obc_t = 'gradient'`, see the limit below). OFF-VOL `zeta_dmax` still compares the carried surface with the saved one interpolated between records, so with the read it shows that interpolation error, not a drift.

**Cost.** A record is six 3-D double fields and two 2-D ones: about 1.8 GB per step at 962 x 642 x 60 points, 64 GB per model hour at `dt = 100 s`, and three more 3-D arrays per rank in the online run. This cost has not been verified at production scale, nor have the write time and the read time.

**Limit.** With `obc_t = 'gradient'` passive tracers are replayed exactly; two things are not. The surface gas exchange of CDR_LITE tracers is computed offline from the SST interpolated from the saved physics (and the wind of the forcing files), while the online run used its own temperature, so CDR_LITE tracers with gas exchange are not replayed exactly. Tracer boundary values with radiation conditions (`obc_t = 'orlanski'`, the default) still use the half-step velocity of the interpolated physics, not the online one; they differ at the open boundaries and the flow carries the difference inward, so a run with them is not exact; in the small test box the replay then differs from the online tracers by 5e-4 (measured without rain and evaporation) where the same run without the read differs by 7e-3.

## 9. Local sub-steps (prototype)

With `offline_substeps = .true.` the step advances a zone of fast columns with `N` sub-steps of `dt/N` while the cells outside the zone hold, so a few fast passes need not cap the time step of the whole run. A column is fast when its horizontal outflow Courant number, `max over levels of dt*pm*pn*(outflow of FlxU, FlxV)/Hz`, exceeds `offline_substep_courant` (default 0.3; a lower value sub-steps more columns, a high one such as 0.9 only those near the long step's stability limit). The zone is the fast columns grown by 2 cells; `N = ceil(cmax/0.8)` with `cmax` the zone's largest Courant number (with a forced box, the cells within 2 cells of the box that may join the zone count too), at least 2 (a run needing more than 16 stops: lower `dt`). Wider growth, 4 or 6 cells, cut the dye error on the fast strait below by 1 to 10 % for 8 to 51 % more time, so the zone grows by 2. Without a fast column the step is the ordinary one, bit for bit.

- Each sub-step is the ordinary predictor and corrector. The physics moves in time across the sub-steps, as in a plain `dt/N` run: the transports `FlxU`, `FlxV` take an offset linear in time that carries them from their value at `n` to their value at `n+1` (the offsets average to zero over the sub-steps, so the faces to the outside still pass on the step's transport); the layer thickness moves linearly from `Hz(n)` to `Hz(n+1)`, plus, in the zone, the surface the changing barotropic transport adds, so a uniform tracer stays uniform; the vertical diffusivity `AKs` moves linearly from `n` to `n+1` and is taken at the end of each sub-step; and the vertical velocity is recomputed at each stage of each sub-step, on each rank's box only, from that stage's transports and thickness, with the stage's `dt/N`. The faces between the zone and the cells outside carry the flux summed over the sub-steps (the corrector's own flux of each sub-step, on the zone's value at the sub-step's `n+1/2` and the held outside value), which the ordinary step then applies to the outside cells, so the inventory and the `OFF-INV` budget close as without sub-steps. Without rain and evaporation (P - E) uniform tracers stay uniform.
- Keys (`OFFLINE_SETTINGS`): `offline_substeps` (default `.false.`), `offline_substep_courant` (the Courant number above which a column is fast; default `0.3`, must be above 0), and for testing `offline_substep_n` (force `N`: `0` for the Courant number, or 2 to 16) and `offline_substep_box` (`i0 i1 j0 j1`, ROMS interior indices `1..nx`, `1..ny`, which are the 0-based index of the grid file's rho points; forced into the zone).
- Rank 0 logs `OFFLINE substeps: step <n> N <N> zone columns <count> zone max Courant <c>` every `ninfo` steps (`N 0` without a zone). On the same cadence (every `ninfo` steps and the last step), and on the first step it ever happens, a step in which a fast column is left out of the zone (open-boundary band or river cell, which are stepped at `dt`) logs `OFFLINE substeps: step <n> <count> fast columns left out (open-boundary band or river), max Courant <c>`; the run goes on.
- Cost: the inner pass runs the ordinary predictor and corrector on each rank's box around the zone (the zone's interior cells plus one cell, its columns aligned to pairs: where the compiler vectorizes two reals at a time, as gfortran does on arm64, each zone cell rounds exactly as in a whole-tile call; with wider vectors, as on x86 with the default `-march=x86-64-v3`, the results differ by roundoff), saves and restores only a region 2 cells around it, and exchanges zone cells only, between the ranks whose shared edge the zone crosses. On a zone step every rank computes the transports at `n+1` once; a rank without zone cells does nothing else of the sub-steps. Finding the zone makes one global reduction per step, which overlaps the vertical-velocity calculation, and two more on the steps that log (the zone line, or the first fast column left out); every step copies the transports and `AKs` at `n` (three full 3-D arrays), zone or not. The box is the bounding rectangle of each rank's zone, so a zone scattered across a tile costs nearly as much as the whole tile, and the ranks that hold the zone carry its cost while the others wait for them at the zone exchanges. On a synthetic fast strait (100 x 60 x 16 on 4 ranks, 141 steps of 1200 s, a zone of 5 to 6 % of the columns, `N` 3 to 5) a run took 3.5 to 3.9 s, against 2.8 to 3.0 s without sub-steps (2.9 to 3.3 s with the sub-steps on and no fast column) and 9.6 s for a plain run at 240 s; most of the extra time is spent waiting at the zone exchanges. On a 100 x 80 x 20 Gulf of Mexico grid on 2 ranks, with a box of 7 % of the columns forced into the zone, the tracer step took 0.27 s over 48 steps of 3600 s with `N = 2` (0.33 s with `N = 4`), against 0.16 s without sub-steps, 0.28 s for a plain run at 1800 s and 0.54 s at 900 s. Timed on a laptop with mixed core types, so these numbers are rough.
- Limits: `passive_horizontal = 'u3'` only; no `do_upscale`; not with `offline_read_step_fields` (that replay is exact at the online `dt`, and sub-steps would make it inexact); the zone never includes land, a cell within 2 cells of an open boundary or a wet cell next to a river face; the outside cells are held at the step's own `n+1/2` value during the sub-steps (the value the ordinary corrector reads at the edge faces). Accuracy on the fast strait above (47 h, rms dye error against the online run): a plain run at 1200 s grows without bound; with sub-steps at the default threshold the error is 1.0 to 1.2 times that of a plain run at 240 s, and with a threshold of 0.9 it is 2.1 to 2.3 times, because more of the cells around the strait take the long step. With the zone forced over the whole interior, the run differs from a plain run at `dt/N` by an amount that falls as `N` grows. Sub-steps help only where the time-step error sits in the fast columns: on the Gulf of Mexico grid at 3600 s the natural zone cut the error of the CDR tracers (against a plain run at 900 s) by 35 % for alkalinity and 7 % for DIC, while a plain run at 1800 s cut it by two thirds. Unverified at scale (hundreds of ranks). Storage per rank: four full 3-D arrays (`Hz`, `AKs` and the transports at `n`), and over the region around the zone four arrays per stepped tracer and eight more, grown when the region leaves their bounds or the number of stepped tracers changes (they keep the bounding rectangle of the regions so far, up to the whole tile).
