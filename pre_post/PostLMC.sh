#!/bin/bash

# Cap numeric-library threading: PRE/POST scripts run on the submit node, where
# OpenBLAS/OMP default to one thread per core (512). Under heavy node load this
# deadlocks in futex waits. These scripts are I/O-bound - 1 thread is enough.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 DASK_SCHEDULER=synchronous
# PostLMC.sh - Runs after all LMC jobs complete for a HUC/duration.
# Moves LMCol output files into LMs/<dur>/, checks all expected chunks are
# present, then generates LMs.*.nc (mean + median) via CombineLMs.py.
# If chunks are missing the LMCInput file is updated to only those missing
# rows and the script exits 1 so the DAG node retries.
#
# Usage: PostLMC.sh <huc_path> <amkey> <file_key> <dur> <durunits>
#   huc_path  - full path to HUC directory e.g. /path/AORC-16km/1101
#   amkey     - annual maxima key e.g. annual
#   file_key  - PRECIP.RES.HUC e.g. AORC.16km.1101
#   dur       - duration integer e.g. 24
#   durunits  - duration units e.g. hr

set -e

HUCLOC=$1
AM=$2
FileStr=$3
dur=$4
TS=$5

CODE_DIR="$(cd "$(dirname "$(readlink -f "$0")")" && pwd)"
RETRY_FLAG="${HUCLOC}/.lmc_retry.${FileStr}.${dur}${TS}.${AM}"

cd "$HUCLOC"

# Move per-chunk LMCol files into the duration subdirectory.
# LMC.py outputs: LMCol.<process>.<PRECIP>.<RES>.<HUC>.<DUR><TS>.<AMKEY>.<comp>.nc
# Pattern: LMCol.*.<FileStr>.<dur><TS>.<AM>.*.nc
mkdir -p "LMs/$dur"
mv LMCol.*."$FileStr"."$dur$TS"."$AM".*.nc "LMs/$dur/" 2>/dev/null || true

# Move wsarray outputs (WS.<HUC>.<PRECIP>.<RES>.LMC.chunk*.nc) to Results/WSArrays/
mkdir -p Results/WSArrays
mv WS.*.LMC.chunk*.nc Results/WSArrays/ 2>/dev/null || true

# Check that all expected LMCol chunks are present.
# Reads LMCInput.txt for the submitted chunk IDs, looks for matching LMCol
# files in LMs/<dur>/, and if any are missing rewrites LMCInput.txt with
# only those rows then exits 1 so the DAG node retries.
CHECK_PY=$(mktemp /tmp/check_lmc_XXXXXX.py)
cat > "$CHECK_PY" << 'PYEOF'
import sys, os, glob

hucloc, dur, ts, filestr, amkey = sys.argv[1:6]
lms_dir    = os.path.join(hucloc, 'LMs', dur)
input_file = os.path.join(hucloc, f'LMCInput.{filestr}.{dur}{ts}.{amkey}.txt')

if not os.path.exists(input_file):
    print(f"PostLMC check: LMCInput file not found ({input_file}), cannot verify chunks")
    sys.exit(0)

lines = [l for l in open(input_file).readlines() if l.strip()]
missing, present = [], 0
for line in lines:
    chunk_id    = line.split('\t')[0].strip()
    mean_file   = os.path.join(lms_dir, f'LMCol.{chunk_id}.{filestr}.{dur}{ts}.{amkey}.mean.nc')
    median_file = os.path.join(lms_dir, f'LMCol.{chunk_id}.{filestr}.{dur}{ts}.{amkey}.median.nc')
    if os.path.exists(mean_file) and os.path.exists(median_file):
        present += 1
    else:
        missing.append(line)

print(f"PostLMC check: {present} chunk(s) complete, {len(missing)} missing")
if missing:
    open(input_file, 'w').writelines(missing)
    retry_flag = sys.argv[6]
    open(retry_flag, 'w').close()
    print(f"PostLMC: rewrote {input_file} with {len(missing)} missing chunk(s) - node will retry")
    sys.exit(1)
PYEOF

python3 "$CHECK_PY" "$HUCLOC" "$dur" "$TS" "$FileStr" "$AM" "$RETRY_FLAG"
CHECK_STATUS=$?
rm -f "$CHECK_PY"

if [ "$CHECK_STATUS" -ne 0 ]; then
    exit 1
fi

# All chunks present - remove any stale combined LM files before merging
rm -f "LMs/$dur"/LMs.*.nc 2>/dev/null || true

# Combine chunks into full-domain LMs.*.nc (one for mean, one for median)
python3 "$CODE_DIR/3bp.CombineLMs.py" "$HUCLOC" "$AM" "$FileStr.$dur$TS" mean "$dur"
python3 "$CODE_DIR/3bp.CombineLMs.py" "$HUCLOC" "$AM" "$FileStr.$dur$TS" median "$dur"

# Validate outputs
MEAN_COUNT=$(ls "LMs/$dur/LMs.${FileStr}.${dur}${TS}.${AM}.mean.nc" 2>/dev/null | wc -l)
MEDIAN_COUNT=$(ls "LMs/$dur/LMs.${FileStr}.${dur}${TS}.${AM}.median.nc" 2>/dev/null | wc -l)

if [ "$MEAN_COUNT" -eq 0 ] || [ "$MEDIAN_COUNT" -eq 0 ]; then
    echo "ERROR: CombineLMs.py did not produce expected LMs.${FileStr}.${dur}${TS}.${AM}.{mean,median}.nc in LMs/$dur/"
    exit 1
fi

echo "PostLMC complete for $(basename $HUCLOC) dur=$dur (mean + median LMs written)"
