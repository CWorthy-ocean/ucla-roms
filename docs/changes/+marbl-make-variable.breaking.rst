MARBL is now a build option and a namelist setting instead of the CPP key ``MARBL``. **Every MARBL case must change:**

- Build with ``make MARBL=yes`` (the default is ``MARBL=no``, without MARBL). Changing ``MARBL`` recompiles everything.
- Set ``use_marbl = .true.`` in ``MARBL_BIOGEOCHEMISTRY_SETTINGS`` (default ``.false.``). ROMS now reads that group in every build; without it, ``use_marbl`` is ``.false.``.

ROMS stops when ``use_marbl = .true.`` in a build without MARBL, when ``nt_bgc`` is not MARBL's tracer count with ``use_marbl = .true.``, and when ``nt_bgc > 0`` with ``use_marbl = .false.``. A build with ``MARBL=yes`` and ``use_marbl = .false.`` runs as a build without MARBL. ``BGC_SETTINGS`` is used only with ``use_marbl = .true.``. ``do_cdr_output``, ``do_cdr_gas_exch_output``, ``restore_dic_alk``, ``cdr_forcing_type = '3d'``, BGC extraction and the online carbonate sensitivity now need ``use_marbl = .true.``, and the stops name it.
