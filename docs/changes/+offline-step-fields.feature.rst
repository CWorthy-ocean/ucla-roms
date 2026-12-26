``wrt_offline_step = .true.`` in the new ``OFFLINE_STEP_OUTPUT_SETTINGS`` group saves, every step, the fluxes and vertical diffusivity of the tracer step, and ``offline_read_step_fields = .true.`` replays them offline exactly, however often the physics was saved.
- The replay needs ``offline_zeta_mode = 'carry'``; tracer boundary values with ``obc_t = 'orlanski'`` are not replayed exactly.
- A record is six 3-D fields every step, about 1.8 GB at 962 x 642 x 60 points.
