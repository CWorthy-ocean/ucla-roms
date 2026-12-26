``wrt_offline_step = .true.`` in the new ``OFFLINE_STEP_OUTPUT_SETTINGS`` group saves, every step, the fluxes, vertical diffusivity and rain minus evaporation of the tracer step, and ``offline_read_step_fields = .true.`` replays them offline, exactly for passive tracers, however often the physics was saved.
- The replay needs ``offline_zeta_mode = 'carry'``; with ``obc_t = 'orlanski'`` (the default) the replay is not exact, nor is the surface gas exchange of ``CDR_LITE`` tracers.
- A record is six 3-D fields and the rain minus evaporation every step, about 1.8 GB at 962 x 642 x 60 points.
