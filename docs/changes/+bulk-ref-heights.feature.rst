``bulk_wind_height``, ``bulk_tair_height`` and ``bulk_qair_height`` in ``SURF_FRC_SETTINGS`` set the heights (m) of the input wind, air temperature and humidity used by the bulk formulae.
- All three default to 10 m, as before, so a namelist without them runs unchanged.
- Forcing from ERA5's 2 m temperature and dewpoint should set ``bulk_tair_height = 2.0`` and ``bulk_qair_height = 2.0``.
