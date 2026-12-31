``ncjoin`` and ``ncjoin_mpi`` exit with status 1 when a set of partial files could not be joined; they printed the error but exited 0, so a script went on without the joined file.
