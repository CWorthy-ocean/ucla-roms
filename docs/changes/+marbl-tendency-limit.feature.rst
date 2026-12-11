``marbl_tendency_limit`` in ``MARBL_BIOGEOCHEMISTRY_SETTINGS`` scales MARBL's interior tendencies where they would make a tracer negative in one MARBL step.
- ``'cell'`` scales each cell on its own and takes the export a scaled cell no longer makes out of the remineralization below it, conserving the column's C, N, P, Si, Fe and alkalinity; ``'column'`` scales the whole column; ``'count'`` only reports.
- The default, ``'none'``, applies MARBL's tendencies as before.
