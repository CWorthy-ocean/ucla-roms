The new ``TRACER_ADVECTION_SETTINGS`` namelist group selects, per tracer by name, the HSIMT or MPDATA advection scheme or a positivity-only flux limiter to keep tracers non-negative.
- ``hsimt_tracers``, ``mpdata_tracers`` and ``posdef_limit_tracers`` take tracer names or ``ALL_BGC``; unlisted tracers, and namelists without the group, run exactly as before.
- An unknown name, a tracer listed for both schemes, or a listed tracer with ``ADV_ISONEUTRAL``, ``DIAGNOSTICS`` or ``UPSCALING`` stops the run at startup.
- MPDATA on all BGC tracers about doubles the run time; ``mpdata_iters`` sets its number of corrections.
