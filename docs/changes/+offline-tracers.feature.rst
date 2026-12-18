``offline = .true.`` in the new ``OFFLINE_SETTINGS`` group advances only the passive and ``CDR_LITE`` tracers, on the saved physics of a completed run read from ``frcfiles``.
- The saved physics is ``zeta``, ``ubar``, ``vbar``, ``u``, ``v``, ``AKs`` and ``temp``; ``offline_zeta_mode`` diagnoses the free surface from the transports, with rain and evaporation under ``offline_bulk_frc = .true.``, or reads it.
- Each step prints volume and tracer budgets (``OFF-VOL`` and ``OFF-INV`` lines), and restarts are exact.
- Give the offline run the online run's physics settings, ``bulk_tair_height`` and ``bulk_qair_height`` included; settings offline mode cannot serve, such as MARBL or the implicit free surface, stop at start-up.
- With ``do_upscale = .true.`` an offline run writes the ``_uscl`` export of its ``CDR_LITE`` tracers (``<tracer>_add_<side>``), as an online run does.
- Offline runs leave out the arrays and start-up transports only the momentum step needs (``Hz_u``, ``Hz_v``); the initial history record then has ``omega`` = 0 and a ``w`` computed from zero transports.
