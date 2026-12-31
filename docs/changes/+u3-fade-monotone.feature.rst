``u3_fade_monotone`` in ``TRACER_ADVECTION_SETTINGS`` fades the upwind part of the third-order upstream horizontal tracer advection where model levels cross density surfaces, and adds a monotone, exactly conservative flux limiter for every tracer.
- It reduces the spurious conversion of dense deep water to lighter water over sloping bottoms, and the advection no longer makes new extrema or negative values.
- Off by default; a namelist without it runs as before, bit for bit. It stops the run together with ``adv_isoneutral``, ``hsimt`` or ``mpdata``, ``do_upscale``, or CDR_LITE tracers.
- ``u3_fade_monotone_check`` (default ``0``) prints a check of the limiter's bounds to the log every that many steps.
