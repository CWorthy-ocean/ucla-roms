Boundary data extraction no longer writes NaN for a nesting-file point that would be interpolated only from parent land; ROMS now stops when extraction starts, naming the object and the point.
- This happened, for example, to ``u`` at a coastal point whose parent cells to the west are land, when the child has its own vertical grid. Move such points to nearby parent water.
