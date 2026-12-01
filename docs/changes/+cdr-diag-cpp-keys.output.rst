``wrt_sponge = .true.`` stops a run whose ``_spn`` period does not divide the restart period only if ``apply_sponge_tune`` is on; before, also when no ``_spn`` file was written.
- Without ``CDR_LITE`` tracers, ``ddic_dco2`` and ``ddic_dalk`` are no longer read from the forcing files.
