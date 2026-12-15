``lmd_vsmooth`` in ``VERTICAL_MIXING_SETTINGS`` switches the vertical 1-2-1 smoothing of the interior viscosity and diffusivities of ``vmix_scheme = 'lmd'``; ``.false.`` leaves them unfiltered.
- The default, ``.true.``, keeps the previous behaviour, and a namelist without the key runs as before.
- One reason to turn it off: the filter spreads interior mixing by shear instability onto the levels above and below, also below the surface boundary layer, where it can erode a sharp halocline.
- An older release stops on a namelist that sets ``lmd_vsmooth``, so C-Star needs a new namelist tier to write it.
