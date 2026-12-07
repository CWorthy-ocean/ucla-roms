In a build without PIO, the parent run now writes the full names of a child whose nesting-file prefix has 13 to 20 characters to its ``_ext`` files, so ``extract_data_join`` gives the child's ``<prefix>_bry`` file the right dimensions.
- ``_ext`` files from earlier runs keep the cut names; rerun the parent to get a correct boundary file.
- A prefix can be at most 20 characters long.
