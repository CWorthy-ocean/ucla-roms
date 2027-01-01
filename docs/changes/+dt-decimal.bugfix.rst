A ``dt`` that is not exact in binary (such as ``7.2``) is accepted when the output periods are whole numbers of steps; ROMS refused it, and an output could come a step late.
- also when records per file times an output period divides ``output_period_rst``
