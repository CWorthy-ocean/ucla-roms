ROMS settings
===============
Most ROMS settings are read at runtime from a namelist file, described :doc:`here <runtime_settings>`; start from the template at ``$ROMS_ROOT/src/namelist.nml``. Every feature of the model is set there too: ROMS has no compile-time switches (``cppdefs.opt``) now, only the build options ``make MARBL=yes`` and ``make PIO=yes``. The :doc:`compile-time settings <compile_time_settings>` page describes them and tells you how to convert a case that still has a ``cppdefs.opt``.

.. toctree::
   :maxdepth: 1

   runtime_settings
   compile_time_settings
   implicit_free_surface
   bgc_subcycling
   implicit_internal_waves
   swept_volume_advection
