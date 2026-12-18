With ParallelIO (``make PIO=yes``), a run killed while it writes a restart record no longer leaves that record with a valid time over fields that read zero: the record's time is now written last.
- Until then the record's ``ocean_time`` holds the netCDF fill value, so an unfinished record can be told from a finished one.
