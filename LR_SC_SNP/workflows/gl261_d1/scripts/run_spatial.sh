#!/usr/bin/env bash
# Full all-allele family at 8 µm with a fixed budget and resumable permutations.
set -euo pipefail
out=$(cd -- "$(dirname -- "$0")/.." && pwd)
dest="$out/spatial/perm9999"
py=/home/andreyp/miniconda3/envs/splisofind/bin/python
mkdir -p "$dest" "$out/cache/numba" "$out/cache/matplotlib"
export NUMBA_CACHE_DIR="$out/cache/numba" MPLCONFIGDIR="$out/cache/matplotlib"
export PYTHONNOUSERSITE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
exec 9>"$dest/run.lock"
if ! flock -n 9; then
    echo "The 9,999-permutation run is already active. See $dest/permutations.log"
    exit 0
fi
flock -x "$dest/screen.lock" "$py" -Bu "$out/scripts/spatial_screen.py" >> "$dest/screen.log" 2>&1
"$py" -Bu "$out/scripts/spatial_permutations.py" >> "$dest/permutations.log" 2>&1
