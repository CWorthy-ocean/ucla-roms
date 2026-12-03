The new ``TRACER_ADVECTION_SETTINGS`` namelist group selects, per tracer by name, the HSIMT or MPDATA advection scheme or a positivity-only flux limiter to keep tracers non-negative.
- ``hsimt_tracers``, ``mpdata_tracers`` and ``posdef_limit_tracers`` take tracer names or ``ALL_BGC``; unlisted tracers, and namelists without the group, run exactly as before.
- The limiter also covers the lateral diffusion fluxes (``TS_DIF2``, e.g. the boundary sponge) of the listed tracers; ``mpdata_plain`` selects a cheaper MPDATA without the third-order terms and the non-oscillatory limiter, and ``mpdata_iters`` sets its number of corrections.
- An unknown name, a tracer listed for both schemes, or a listed tracer with ``ADV_ISONEUTRAL``, ``DIAGNOSTICS`` or ``UPSCALING`` stops the run at startup.
