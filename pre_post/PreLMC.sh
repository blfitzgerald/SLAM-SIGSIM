#!/bin/bash

# Cap numeric-library threading: PRE/POST scripts run on the submit node, where
# OpenBLAS/OMP default to one thread per core (512). Under heavy node load this
# deadlocks in futex waits. These scripts are I/O-bound - 1 thread is enough.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 DASK_SCHEDULER=synchronous
# PreLMC.sh - Runs before LMC. Moves AM files into AMs/<dur>/, combines them
# into a single Maxima file, then generates LMCInput.*.txt (the per-job
# transfer list that HTCondor queues from).
#
# On retry (signalled by a .retry flag file written by PostLMC), skips the
# CombineAM and LMCInput generation steps since PostLMC already updated
# LMCInput with just the missing chunks.
#
# Usage: PreLMC.sh <base_dir> <precip> <res> <huc> <amkey> <dur> <durunits> \
#                  <overwrite 0|1>
#
# overwrite=1 queues every chunk even if its LMCol mean+median outputs exist.

set -e

FOLDER=$1
PRECIP=$2
RES=$3
HUC=$4
AM=$5
DUR=$6
TS=$7
OVERWRITE=${8:-0}

CODE_DIR="$(cd "$(dirname "$(readlink -f "$0")")" && pwd)"
HUC_DIR="${FOLDER}${PRECIP}-${RES}/${HUC}"

INPUT_FILE="${HUC_DIR}/LMCInput.${PRECIP}.${RES}.${HUC}.${DUR}${TS}.${AM}.txt"
RETRY_FLAG="${HUC_DIR}/.lmc_retry.${PRECIP}.${RES}.${HUC}.${DUR}${TS}.${AM}"

cd "$HUC_DIR"

if [ -f "$RETRY_FLAG" ]; then
    # Retry path: PostLMC already wrote the missing chunks into LMCInput.
    # Skip CombineAM and LMCInput generation.
    echo "PreLMC: retry flag detected, skipping CombineAM and LMCInput generation"
    rm -f "$RETRY_FLAG"
else
    # First run: move AM files, combine into Maxima file, generate LMCInput

    # Move per-year AM files into the duration subdirectory
    mkdir -p "AMs/${DUR}"
    mv ${AM}Maximum.*.${PRECIP}.${RES}.${HUC}.${DUR}${TS}.nc4 AMs/${DUR}/ 2>/dev/null || true

    cd "${HUC_DIR}/AMs/${DUR}/"

    # Remove any stale combined Maxima file - 2p.CombineAM.py can hit
    # NetCDF HDF / PermissionError when overwriting an existing output.
    rm -f ${AM}Maxima.${PRECIP}.${RES}.${HUC}.${DUR}${TS}.nc4

    # Combine all years into a single Maxima file
    python3 "$CODE_DIR/2p.CombineAM.py" "${AM}" "${PRECIP}.${RES}.${HUC}.${DUR}${TS}"

    # Generate LMCInput file (one line per longitude chunk = one HTCondor job)
    python3 "$CODE_DIR/3a.LMS.py" "${HUC_DIR}/" "${AM}" "${PRECIP}.${RES}.${HUC}.${DUR}${TS}" "${DUR}"

    if [ ! -f "$INPUT_FILE" ]; then
        echo "ERROR: LMCInput file was not created: $INPUT_FILE"
        exit 1
    fi

    if [ "$OVERWRITE" = "1" ]; then
        echo "PreLMC: overwrite=1, queueing all $(wc -l < $INPUT_FILE) chunk(s)"
    else
        # Skip-existing: drop chunks whose LMCol mean+median outputs already
        # live in LMs/<dur>/.
        FILTER_PY=$(mktemp /tmp/filter_lmc_XXXXXX.py)
        cat > "$FILTER_PY" << 'PYEOF'
import sys, os, glob

huc_dir, dur, ts, rainkey, amkey = sys.argv[1:6]
input_file = os.path.join(huc_dir, f'LMCInput.{rainkey}.{dur}{ts}.{amkey}.txt')
lms_dir    = os.path.join(huc_dir, 'LMs', dur)

lines = open(input_file).readlines()
missing, skipped = [], 0
for line in lines:
    if not line.strip():
        continue
    chunk_id    = line.split('\t')[0].strip()
    mean_file   = os.path.join(lms_dir, f'LMCol.{chunk_id}.{rainkey}.{dur}{ts}.{amkey}.mean.nc')
    median_file = os.path.join(lms_dir, f'LMCol.{chunk_id}.{rainkey}.{dur}{ts}.{amkey}.median.nc')
    if os.path.exists(mean_file) and os.path.exists(median_file):
        skipped += 1
    else:
        missing.append(line)

open(input_file, 'w').writelines(missing)
print(f"PreLMC filter: {skipped} chunk(s) already complete, {len(missing)} remaining")
PYEOF
        python3 "$FILTER_PY" "$HUC_DIR" "$DUR" "$TS" "${PRECIP}.${RES}.${HUC}" "$AM"
        rm -f "$FILTER_PY"
    fi
fi

if [ ! -s "$INPUT_FILE" ]; then
    echo "PreLMC: all chunks already complete for $HUC dur=${DUR}${TS}, nothing to submit"
    exit 0
fi

echo "PreLMC: Submitting $(wc -l < $INPUT_FILE) LMC chunk(s) for $HUC dur=${DUR}${TS}"
