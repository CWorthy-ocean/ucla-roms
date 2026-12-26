With ``make PIO=yes``, a run that reads no boundary data no longer segfaults when a surface forcing field takes a new record after river or CDR release forcing was read.
- Fields that could hit it: the CDR_LITE carbonate sensitivity read from a file, flux forcing, surface restoring and MARBL surface forcing.
