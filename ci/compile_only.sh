#!/usr/bin/env bash
# Compile-only check: build a ROMS binary with the given build options without
# running it. Used by CI to keep compile coverage on code paths the pytest
# suite never builds (e.g. make PIO=yes). Also runnable locally:
#
#   ROMS_ROOT=/path/to/ucla-roms ci/compile_only.sh /tmp/build [MARBL] [PARALLEL_IO]
#
# MARBL builds with make MARBL=yes and PARALLEL_IO with make PIO=yes. ROMS has
# no cpp keys: any other argument stops the script.
#
# Requires the usual build environment: mpc on PATH (via Tools-Roms), MPIHOME,
# NETCDFHOME; MARBL_ROOT with MARBL; PIO_ROOT and PNETCDFHOME with PARALLEL_IO.
set -euo pipefail

if [ $# -lt 1 ]; then
    echo "usage: $0 BUILD_DIR [MARBL] [PARALLEL_IO]" >&2
    exit 1
fi

: "${ROMS_ROOT:?set ROMS_ROOT to the repo root}"
build_dir="$1"; shift

marbl=no
pio=no
for opt in "$@"; do
    case "$opt" in
        MARBL) marbl=yes ;;
        PARALLEL_IO) pio=yes ;;
        *) echo "$0: $opt is not a build option (MARBL or PARALLEL_IO): ROMS has no cpp keys;" \
               "set the feature in the namelist" >&2
           exit 1 ;;
    esac
done
mkdir -p "$build_dir"
ln -sf "$ROMS_ROOT/Work/Makefile" "$build_dir/Makefile"

# An exported COMPILER (gnu|intel) is passed through; otherwise Makedefs.inc's
# default (gnu) applies.
make -C "$build_dir" BUILD_MODE=test MARBL="$marbl" PIO="$pio" ${COMPILER:+COMPILER="$COMPILER"}
test -x "$build_dir/roms"
echo "OK: compiled roms with: ${*:-no build options}"
