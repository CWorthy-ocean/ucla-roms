MARBL runs that use ``src/marbl_in``, or a settings file of their own converted from cgs to mks, have different BGC results: particles now sink, remineralize and dissolve over the intended depths and iron is scavenged at the intended rates.
- ``parm_POC_diss``, ``parm_SiO2_diss``, ``parm_CaCO3_diss``, ``parm_scalelen_z``, ``particulate_flux_ref_depth`` and ``caco3_bury_thres_depth`` are now 100 times shorter (``parm_POC_diss`` is 100 m, not 10 km).
- ``parm_Fe_desorption_rate0`` and ``parm_Fe_scavenge_rate0``, ``parm_Lig_scavenge_rate0`` and ``parm_FeLig_scavenge_rate0`` are now 100 times larger.
- Runs with ``marbl_config_file = ""`` (MARBL's own defaults) are unchanged.
- Every MARBL run made with the shipped file (or C-Star's bundled copy) has the old values. A run continued from such a restart with the mks file starts with a transient (deep particle delivery and the iron inventory adjust), not just different results.
