#!/bin/bash

# Cap numeric-library threading: PRE/POST scripts run on the submit node, where
# OpenBLAS/OMP default to one thread per core (512). Under heavy node load this
# deadlocks in futex waits. These scripts are I/O-bound - 1 thread is enough.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 DASK_SCHEDULER=synchronous
# PostPP2WAP.sh - Runs after PP2WAP completes.
# Moves WAP files to WAPs/, creates yearly tar archives, and validates that
# every calendar day in the requested date range has a WAP file. If any are
# missing, rewrites PP2WAP_Input.txt to only lines containing a missing day,
# drops the retry flag, and exits 1 so the DAG node retries.
#
# Usage: PostPP2WAP.sh <huc_path> <startDate MMDDYYYY> <endDate MMDDYYYY> <file_key>

set -e

HUC_PATH=$1
START_DATE=$2
END_DATE=$3
FILE_KEY=$4

START_YEAR=${START_DATE:4:4}
END_YEAR=${END_DATE:4:4}

cd "$HUC_PATH"

mkdir -p WAPs
mv WAP.*.nc4 WAPs/ 2>/dev/null || true

# Move the watershed mask file produced by PP2WAP into Results/WSArrays/ alongside
# the LMC and CLMPV chunk masks, so all stages' wsarrays live in one canonical place.
# Multiple PP2WAP jobs produce identical masks for the same HUC; keep one and drop dupes.
mkdir -p Results/WSArrays
shopt -s nullglob
for f in WS.*.PP2WAP.nc; do
    target="Results/WSArrays/$f"
    if [ -e "$target" ]; then
        rm -f "$f"
    else
        mv "$f" "$target"
    fi
done
shopt -u nullglob

INPUT_FILE="${HUC_PATH}/PP2WAP_Input.txt"
RETRY_FLAG="${HUC_PATH}/.pp2wap_retry"

CHECK_PY=$(mktemp /tmp/check_wap_XXXXXX.py)
cat > "$CHECK_PY" << 'PYEOF'
import sys, os, re
from datetime import datetime, timedelta

huc_path, start_mdY, end_mdY, file_key, input_file, retry_flag = sys.argv[1:7]
wap_dir = os.path.join(huc_path, 'WAPs')
start = datetime.strptime(start_mdY, "%m%d%Y")
end   = datetime.strptime(end_mdY,   "%m%d%Y")

# Which days are missing WAP output?
missing = set()
day = start
while day <= end:
    ymd = day.strftime("%Y%m%d")
    if not os.path.exists(os.path.join(wap_dir, f"WAP.{ymd}.{file_key}.nc4")):
        missing.add(ymd)
    day += timedelta(days=1)

total = (end - start).days + 1
print(f"PostPP2WAP check: {total - len(missing)}/{total} daily WAP files present")

if not missing:
    sys.exit(0)

sample = ", ".join(sorted(missing)[:10])
suffix = " ..." if len(missing) > 10 else ""
print(f"  {len(missing)} day(s) missing: {sample}{suffix}")

# Rebuild PP2WAP_Input.txt with only the missing days' precip files, packed
# into groups of up to 15. This consolidates e.g. 3 missing files across
# different years into 1 job instead of 3 × 15-file jobs.
date_re = re.compile(r'(\d{8})')
if not os.path.exists(input_file):
    print(f"  WARNING: {input_file} not found; cannot rebuild queue")
else:
    # Extract the HTCondor macro suffix from any existing line (everything after
    # the last precip .nc path, starting with the WS shapefile macro).
    suffix_re = re.compile(r'(,\s*\$\(SHAPEFILEDIR\).*)')
    line_suffix = ''
    with open(input_file) as fh:
        for line in fh:
            m = suffix_re.search(line)
            if m:
                line_suffix = m.group(1).rstrip('\n')
                break

    # Build a mapping: date string -> precip file path (from existing lines)
    date_to_path = {}
    with open(input_file) as fh:
        for line in fh:
            # Split on commas; each token before the macro suffix is a file path
            tokens = [t.strip() for t in line.split(',')]
            for tok in tokens:
                if not tok.startswith('/'):
                    break
                m = date_re.search(tok)
                if m:
                    date_to_path[m.group(1)] = tok

    # Collect only the missing days' paths (sorted for determinism)
    missing_paths = [date_to_path[d] for d in sorted(missing) if d in date_to_path]
    not_found = [d for d in sorted(missing) if d not in date_to_path]
    if not_found:
        print(f"  WARNING: no source path found for {len(not_found)} missing day(s): "
              f"{', '.join(not_found[:5])}{'...' if len(not_found) > 5 else ''}")

    # Pack into groups of up to 15 and write new input file
    files_per_line = 15
    new_lines = []
    for i in range(0, len(missing_paths), files_per_line):
        batch = missing_paths[i:i + files_per_line]
        new_lines.append(', '.join(batch) + line_suffix + '\n')

    with open(input_file, 'w') as fh:
        fh.writelines(new_lines)
    print(f"  Rebuilt {input_file}: {len(missing_paths)} missing file(s) -> "
          f"{len(new_lines)} job line(s)")

open(retry_flag, 'w').close()
sys.exit(1)
PYEOF

python3 "$CHECK_PY" "$HUC_PATH" "$START_DATE" "$END_DATE" "$FILE_KEY" \
    "$INPUT_FILE" "$RETRY_FLAG"
CHECK_STATUS=$?
rm -f "$CHECK_PY"
if [ "$CHECK_STATUS" -ne 0 ]; then
    exit 1
fi

# All days present - remove stale tars and build per-year archives
cd WAPs
rm -f WAPs.*.$FILE_KEY.tar.gz
for i in $(seq "$START_YEAR" "$END_YEAR"); do
    files=$(ls WAP.${i}*.$FILE_KEY.nc4 2>/dev/null || true)
    if [ -n "$files" ]; then
        tar cfz WAPs.$i.$FILE_KEY.tar.gz WAP.${i}*.$FILE_KEY.nc4 &
    fi
done
wait

echo "PostPP2WAP complete: WAP files validated & archived for $START_DATE..$END_DATE"
