``use_fesedflux`` in ``MARBL_BIOGEOCHEMISTRY_SETTINGS`` gives MARBL an iron source from sediments and hydrothermal vents, read from a static ``fesedflux`` field in the forcing files.
- It is off by default, and a namelist without it runs as before: MARBL then gets no iron from the sea floor.
- ``fesedflux_scale`` (default 1) multiplies the field.
- ``fesedflux_fe_ceiling`` (default 0: off) reduces the source as a cell's dissolved iron rises, to none at the value given.
