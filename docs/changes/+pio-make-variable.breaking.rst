Parallel I/O is now the build option ``make PIO=yes`` (the default is ``PIO=no``) instead of the CPP key ``PARALLEL_IO``. A build with PIO reads and writes joined files; a build without it, one file per rank. The namelist has no setting for it: the build decides.
- ``mpi_masking = .true.`` needs a build with PIO (``make PIO=yes``).
