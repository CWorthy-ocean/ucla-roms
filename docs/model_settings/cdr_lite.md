# CDR-LiTE

CDR-LiTE (CDR Linear Tracer Estimation) follows a carbon dioxide removal (CDR) intervention with a few passive tracers instead of a full biogeochemical model. It is this model's implementation of the CDR tracer method of {cite:t}`loose2026`, who describe the method and test it against explicit calculations. The namelist and the output files spell it `CDR_LITE`.

Use it when you want the CO2 uptake an intervention causes and do not need its effect on the rest of the biogeochemistry. One run can carry many interventions, each with its own tracers. MARBL is needed only once, in a control run that supplies the carbonate sensitivities.

## The tracers

Each tracer is an anomaly: the difference the intervention makes to the ocean. The tracers start at zero unless the initial file holds them, are advected and mixed like any other tracer, and do not affect the circulation or MARBL.

The tracers are passive tracers in [`TRACER_ADVECTION_SETTINGS`](runtime_settings.md#tracer_advection_settings), so they use the same advection as DIC. With the default `passive_horizontal = 'u3'`, which is linear, a tracer moves exactly as the difference of two DIC fields, one with and one without the intervention, would. `'hsimt'` is nonlinear (its limiter depends on the field), so a tracer is then only approximately that difference. The anomalies can be negative, a DOR tracer by design, so ROMS stops at start-up on `passive_posdef_limit = .true.` or `passive_horizontal = 'mpdata'` together with CDR-LiTE tracers: both assume non-negative tracers. It also stops on `u3_fade_monotone = .true.` with CDR-LiTE tracers: its limiter is nonlinear, so they would no longer move as differences of DIC.

| Intervention | Setting in [`PARAM_SETTINGS`](runtime_settings.md#param_settings) | Tracers |
|--------|--------|-------------|
| Ocean alkalinity enhancement (OAE) | `nt_cdr_oae` | `CDR_OAE_ALK<n>`, the added alkalinity, and `CDR_OAE_DIC<n>`, the DIC the ocean has gained in response |
| Direct ocean removal (DOR) | `nt_cdr_dor` | `CDR_DOR_DIC<n>`, the DIC anomaly, negative where DIC was removed |

## The linearized gas exchange

A full biogeochemical model solves the carbonate system to find how much an intervention changes the dissolved CO2 at the surface, and so the air-sea CO2 flux. CDR-LiTE takes that change to be linear in the anomalies. Each DIC tracer exchanges CO2 with the atmosphere at the rate

$$
F = -\frac{k}{\beta} \left( \mathrm{DIC}' - \eta \, \mathrm{ALK}' \right)
$$

- $F$ is the flux into the ocean.
- $\mathrm{DIC}'$ and $\mathrm{ALK}'$ are the surface values of the DIC tracer and of its paired alkalinity tracer. A DOR tracer has no pair, so $\mathrm{ALK}' = 0$.
- $k$ is the gas transfer velocity, from the wind speed and the surface temperature. It is zero where the surface is colder than -1.8 °C, which the model takes to be ice-covered.
- $\beta = \partial \mathrm{DIC} / \partial \mathrm{CO_2}$ at constant alkalinity and $\eta = \partial \mathrm{DIC} / \partial \mathrm{ALK}$ at constant dissolved CO2 are the carbonate sensitivities of the surface water without the intervention.

The alkalinity tracer has no surface flux. An OAE pair therefore takes up CO2 wherever its surface DIC tracer is below $\eta \, \mathrm{ALK}'$, and a DOR tracer wherever it is below zero.

## Where the carbonate sensitivities come from

`cdr_online_carbonate_sensitivity` in [`CDR_LITE_SETTINGS`](runtime_settings.md#cdr_lite_settings) chooses between two sources.

**From files (the default).** Run the domain once with MARBL, the control run, and have it write the sensitivities with [`CDR_GAS_EXCH_OUTPUT_SETTINGS`](runtime_settings.md#cdr_gas_exch_output_settings). Then list its `_cdrgas` files in the `frcfiles` of the CDR-LiTE run, which needs no MARBL. The control run must cover the whole period of the CDR-LiTE run and use the same physical forcing; one control run serves any number of CDR-LiTE runs. A build without PIO writes the files one per MPI rank: join them with `ncjoin` first, and then treat them like any other forcing file.

**Online.** A run with MARBL can carry CDR-LiTE tracers and compute the sensitivities every step from its `ALT_CO2` carbon system, which the CDR forcing never touches. Use this to compare CDR-LiTE with MARBL's own answer in one run. [`CDR_LITE_SETTINGS`](runtime_settings.md#cdr_lite_settings) gives the condition on the atmospheric CO2 forcing.

## Setting up a run

The control run with MARBL writes the sensitivities, here as daily averages:

```fortran
&CDR_GAS_EXCH_OUTPUT_SETTINGS
do_cdr_gas_exch_output = .true.
wrt_cdr_gas_avg = .true.
output_period_cdr_gas = 86400
nrpf_cdr_gas = 30
/
```

The CDR-LiTE run, here without MARBL and with one OAE release:

```fortran
&PARAM_SETTINGS
nt_cdr_oae = 1
nt_bgc = 0
/

&MARBL_BIOGEOCHEMISTRY_SETTINGS
use_marbl = .false.
/

&FORCING_FILES
frcfiles =
'surface_forcing.nc',
'roms_cdrgas.20120101000000.nc',
/

&CDR_FRC_SETTINGS
cdr_source = .true.
cdr_file = 'cdr_release.nc'
cdr_ncdr_parm = 1
cdr_forcing_type = 'parameterized'
/

&CDR_LITE_OUTPUT_SETTINGS
do_cdr_lite_output = .true.
wrt_gas_exchange = .true.
/
```

Each group above shows only the lines that CDR-LiTE needs; keep the rest of your namelist as it is. The `_cdrgas` file is named for the control run's `output_root_name` and the time of its first record. [roms-tools](https://roms-tools.readthedocs.io) writes the release file: a release with `tracer_set="cdr_lite"` is given the next free tracer, or pair of tracers. [C-Star](https://c-star.readthedocs.io) sets up both runs for you.

The run writes `_cdrtrc` files with the tracers and, with `wrt_gas_exchange`, the flux `FG_CDR_*_DIC` into each DIC tracer. That flux, summed over area and time, is the CO2 uptake the intervention has caused; divided by the alkalinity added (OAE) or the DIC removed (DOR), it is the CDR efficiency. Adding the tracers to the DIC and alkalinity of the control run gives the carbonate state with the intervention, from which a carbonate solver such as PyCO2SYS gives pH.

## How accurate it is

{cite:t}`loose2026` compare the method with explicit MARBL calculations in a 12 km ROMS configuration of the Pacific. CDR-LiTE overestimates the CDR efficiency, because it does not see the change that the intervention itself makes to $\beta$ and $\eta$. The error is largest in the weeks after a release and was below 1% by the end of their two-year runs. Its peak stayed below 1% for releases of plausible size and reached 2 to 8% for deliberately extreme ones.

Those figures are for daily sensitivities from a control run of the same configuration. Monthly averages did as well. A time mean, or sensitivities from another model or an observational product, gave much larger errors.

Local values are less reliable than the total. Where an extreme release accumulated in a narrow coastal passage, the DIC tracer was too large by up to a factor of two, and a pH computed from it is off accordingly. The releases in the paper are spread over large areas: concentrated point releases, and feedbacks of the intervention on the biogeochemistry, are not covered.
