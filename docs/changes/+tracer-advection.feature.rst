The new ``TRACER_ADVECTION_SETTINGS`` namelist group selects, per tracer by name, the HSIMT or MPDATA advection scheme or a positivity-only flux limiter to keep tracers non-negative.
- ``hsimt_tracers``, ``mpdata_tracers`` and ``posdef_limit_tracers`` take tracer names or ``ALL_BGC``; unlisted tracers, and namelists without the group, run exactly as before.
- The limiter also covers the lateral diffusion fluxes (``tnu2`` in ``HORIZONTAL_MIXING_SETTINGS`` and the sponge) of the listed tracers; ``mpdata_plain`` selects a cheaper MPDATA, and ``mpdata_iters`` sets its number of corrections.
- An unknown name, a tracer listed for both schemes, or a listed tracer with ``adv_isoneutral``, ``diag_trc`` or ``do_upscale`` stops the run at startup.
