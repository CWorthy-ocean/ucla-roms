``ncjoin_mpi`` copies byte, short and int variables that are split across ranks; it wrote them without values and exited 0, and it now exits 1 on other types, such as ``int64``.
