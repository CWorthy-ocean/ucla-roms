Offline runs (``offline = .true.``) no longer step a passive or ``CDR_LITE`` tracer that is zero and has no input yet, with ``offline_skip_zero_tracers = .true.`` (default); the results are identical.
- A tracer is stepped from the first step its release, surface flux, river values or boundary data are nonzero, the two tracers of a ``CDR_OAE`` pair together; ``.false.`` steps every tracer.
