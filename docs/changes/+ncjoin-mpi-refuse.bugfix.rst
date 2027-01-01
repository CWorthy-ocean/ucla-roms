``ncjoin_mpi`` stops with exit 1 and a message in two cases it got wrong:
- boundary arrays such as ``ubar_south``, which it joined wrongly with exit 0 (join those sets with ``ncjoin``)
- a process layout with too few points along x or y for its processes, where it hung
