ROMS now stops at start-up, with a message naming the switch, when ``do_cdr_output`` or ``do_cdr_gas_exch_output`` is ``.true.`` without ``use_marbl = .true.``; before, a build without MARBL silently ignored the switch.
- These groups are now read in every build: a missing group is still fine, but an unknown or misspelled key in one now stops the run.
- ROMS also stops when ``calc_pflx = .true.`` and ``pflx_timescale`` <= 0, and on an unreadable ``REFERENCE_DATE_SETTINGS`` group (such as a misspelled key); a missing ``REFERENCE_DATE_SETTINGS`` group still means 2000-01-01.
