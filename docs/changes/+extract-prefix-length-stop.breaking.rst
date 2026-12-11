A nesting file whose prefix (child name) is longer than 20 characters now stops ROMS when boundary extraction starts, at the end of the first step, in every build, including ParallelIO builds, where a 21- or 22-character prefix used to work.
- Use child names of at most 20 characters, C-Star's cap, in ``make_nesting_info``.
