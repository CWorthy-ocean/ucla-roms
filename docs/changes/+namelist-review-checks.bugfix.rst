Namelist checks that missed settings ROMS cannot run with:
- ``ZSLICE_SETTINGS`` now stops on ``ndep`` above 20, ``nt_zslice`` above 10, or a ``trc2zsc`` entry that is not a tracer index; before, they overran fixed-size arrays.
- With ``monthly_restarts``, the start-up check that each output's records per file times its period divides ``output_period_rst`` is skipped, since monthly restarts do not use ``output_period_rst``.
- ``rho0`` is printed at start-up again; the line only ran when its group could not be read.
