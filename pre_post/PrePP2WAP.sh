#!/bin/bash

# Cap numeric-library threading: PRE/POST scripts run on the submit node, where
# OpenBLAS/OMP default to one thread per core (512). Under heavy node load this
# deadlocks in futex waits. These scripts are I/O-bound - 1 thread is enough.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 DASK_SCHEDULER=synchronous
# PrePP2WAP.sh - Runs before PP2WAP. Generates PP2WAP_Input.txt (the per-day
# file list HTCondor queues from). On retry (flag written by PostPP2WAP), skips
# regeneration so only the missing days HTCondor needs to re-run are left.
#
# Usage: PrePP2WAP.sh <base_dir> <ds_key> <huc> <startDate MMDDYYYY> \
#                     <endDate MMDDYYYY> <overwrite 0|1>
#
# overwrite=1 forces every precip file in the date range into PP2WAP_Input.txt
# even if a matching WAP.YYYYMMDD.*.nc4 already exists in WAPs/.

set -e

BASE_DIR=$1
DS_KEY=$2
HUC=$3
START_DATE=$4
END_DATE=$5
OVERWRITE=${6:-0}

CODE_DIR="$(cd "$(dirname "$(readlink -f "$0")")" && pwd)"
# The dataset folder is PRECIPPATH from the dataset config next to this code
# (input_files/<DS_KEY>-input.txt, the file the DAG's RunFile names), so PP2WAP and
# LMC read the same files. DS_KEY is "<PRECIP>-<RES>" (e.g. AORC-16km).
RUN_FILE="${CODE_DIR}/../input_files/${DS_KEY}-input.txt"
DATASET_DIR=$(sed -n 's/^[[:space:]]*PRECIPPATH[[:space:]]*=[[:space:]]*//p' "$RUN_FILE" | sed 's/[[:space:]]*$//' | head -1)
if [ -z "$DATASET_DIR" ] || [ ! -d "$DATASET_DIR" ]; then
    echo "ERROR: PRECIPPATH '$DATASET_DIR' from $RUN_FILE is not a directory"
    exit 1
fi
echo "PrePP2WAP: precipitation from $DATASET_DIR ($RUN_FILE)"
HUC_DIR="${BASE_DIR}${DS_KEY}/${HUC}"
INPUT_FILE="${HUC_DIR}/PP2WAP_Input.txt"
RETRY_FLAG="${HUC_DIR}/.pp2wap_retry"

if [ -f "$RETRY_FLAG" ]; then
    echo "PrePP2WAP: retry flag detected, reusing filtered $INPUT_FILE"
    rm -f "$RETRY_FLAG"
    if [ ! -s "$INPUT_FILE" ]; then
        echo "PrePP2WAP: no days remaining in input, nothing to submit"
        exit 0
    fi
    echo "PrePP2WAP: $(wc -l < $INPUT_FILE) line(s) queued"
    exit 0
fi

python3 "$CODE_DIR/SetupPP2WAP.py" "$DATASET_DIR" "$INPUT_FILE" "$START_DATE" "$END_DATE"

if [ ! -f "$INPUT_FILE" ]; then
    echo "ERROR: PP2WAP_Input.txt was not created at $INPUT_FILE"
    exit 1
fi

FULL_COUNT=$(wc -l < "$INPUT_FILE")

if [ "$OVERWRITE" = "1" ]; then
    echo "PrePP2WAP: overwrite=1, queueing all $FULL_COUNT line(s) in PP2WAP_Input.txt"
    exit 0
fi

# Skip-existing: drop lines where every referenced YYYYMMDD already has a
# WAP.YYYYMMDD.*.nc4 in WAPs/. Partial lines are kept as-is (slight waste,
# but keeps line granularity stable for HTCondor).
FILTER_PY=$(mktemp /tmp/pre_pp2wap_XXXXXX.py)
cat > "$FILTER_PY" << 'PYEOF'
import sys, os, re, glob

input_file, wap_dir = sys.argv[1], sys.argv[2]
date_re = re.compile(r'(\d{8})')

kept, skipped_lines = [], 0
with open(input_file) as fh:
    for line in fh:
        if not line.strip():
            continue
        days = set(date_re.findall(line))
        if not days:
            kept.append(line); continue
        all_done = True
        for d in days:
            if not glob.glob(os.path.join(wap_dir, f'WAP.{d}.*.nc4')):
                all_done = False; break
        if all_done:
            skipped_lines += 1
        else:
            kept.append(line)

with open(input_file, 'w') as fh:
    fh.writelines(kept)
print(f"PrePP2WAP filter: {skipped_lines} line(s) already complete, "
      f"{len(kept)} remaining")
PYEOF
python3 "$FILTER_PY" "$INPUT_FILE" "${HUC_DIR}/WAPs"
rm -f "$FILTER_PY"

if [ ! -s "$INPUT_FILE" ]; then
    echo "PrePP2WAP: all days already have WAP outputs, nothing to submit"
    exit 0
fi
echo "PrePP2WAP: $(wc -l < $INPUT_FILE) line(s) queued"
