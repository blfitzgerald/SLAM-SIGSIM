#!/bin/bash

# Cap numeric-library threading: PRE/POST scripts run on the submit node, where
# OpenBLAS/OMP default to one thread per core (512). Under heavy node load this
# deadlocks in futex waits. These scripts are I/O-bound - 1 thread is enough.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 DASK_SCHEDULER=synchronous
# PreCLMPV.sh - Validates LMC outputs, packages inputs for the CLMPV job,
# and generates / filters the per-mode values file that drives 4.CLMPV.py.
#
# Creates slam_inputs_<key>.tar.gz in the HUC directory containing:
#   - LMs/<dur>/LMs.*.nc  (combined L-moment grid)
#   - WSAM.*<dur>hr*.nc   (watershed annual maxima)
#   - WS.shp + sidecars   (for in-process watershed mask)
#
# Creates/updates CLMPVInput.<mode>.<file_key>.<dur><ts>.<amkey>.<comp>.txt:
#   - First run: writes one value per line from <values_csv>, dropping any
#     whose TD shapefile already exists in Results/<dur>/.
#   - Retry: if PostCLMPV left the retry flag, reuses the already-shrunken file.
#
# Usage: PreCLMPV.sh <huc_path> <dur> <durunits> <precip> <res> <amkey> \
#                    <comp> <mode> <values_csv> <overwrite 0|1>
#
# overwrite=1 queues every value in <values_csv> even if its TD shapefile
# already exists in Results/<dur>/.

set -e

HUC_PATH=$1
DUR=$2
DURUNITS=$3
PRECIP=$4
RES=$5
AMKEY=$6
COMP=$7
MODE=$8
VALUES_CSV="${9//\"/}"
OVERWRITE=${10:-0}

HUC=$(basename "$HUC_PATH")
FILE_KEY="${PRECIP}.${RES}.${HUC}"
LM_DIR="$HUC_PATH/LMs/$DUR"
RESULTS_DIR="$HUC_PATH/Results/$DUR"

VALUES_FILE="$HUC_PATH/CLMPVInput.${MODE}.${FILE_KEY}.${DUR}${DURUNITS}.${AMKEY}.${COMP}.txt"
RETRY_FLAG="$HUC_PATH/.clmpv_retry.${MODE}.${FILE_KEY}.${DUR}${DURUNITS}.${AMKEY}.${COMP}"

# --- Validate LM files ---
LM_COUNT=$(ls "$LM_DIR"/LMs.*.nc 2>/dev/null | wc -l)
if [ "$LM_COUNT" -eq 0 ]; then
    echo "ERROR: No combined LM files found in $LM_DIR"
    echo "  LMC may not have completed. Check LMC logs."
    exit 1
fi
LM_FILE=$(ls "$LM_DIR"/LMs.*.nc | head -1)
echo "PreCLMPV: $HUC dur=$DUR mode=$MODE"
echo "  Found $LM_COUNT LM file(s) in $LM_DIR"

# --- Validate WSAM file ---
WSAM_FILE=$(ls "$HUC_PATH"/WSAM.*${DUR}hr*.nc 2>/dev/null | head -1)
if [ -z "$WSAM_FILE" ]; then
    WSAM_FILE=$(ls "$LM_DIR"/WSAM.*${DUR}hr*.nc 2>/dev/null | head -1)
    if [ -n "$WSAM_FILE" ]; then
        mv "$WSAM_FILE" "$HUC_PATH/"
        WSAM_FILE="$HUC_PATH/$(basename $WSAM_FILE)"
        echo "  Moved WSAM from LMs/$DUR/ to HUC root"
    else
        echo "ERROR: No WSAM.*${DUR}hr*.nc found in $HUC_PATH or $LM_DIR"
        exit 1
    fi
fi
echo "  WSAM: $(basename $WSAM_FILE)"

# --- Build the input tar ---
LM_BASENAME=$(basename "$LM_FILE" .nc)
TAR_KEY="${LM_BASENAME#LMs.}"
TAR_NAME="slam_inputs_${TAR_KEY}.tar.gz"

cd "$HUC_PATH"
rm -f "$TAR_NAME"
TAR_ARGS=(
    -C "$LM_DIR"   "$(basename $LM_FILE)"
    -C "$HUC_PATH" "$(basename $WSAM_FILE)"
)
for ext in .shp .shx .dbf .prj .cpg; do
    [ -f "WS${ext}" ] && TAR_ARGS+=(-C "$HUC_PATH" "WS${ext}")
done
tar czf "$TAR_NAME" "${TAR_ARGS[@]}"
echo "  Created: $TAR_NAME"

# --- Generate / filter the values file ---
if [ -f "$RETRY_FLAG" ]; then
    echo "  retry flag detected, reusing shrunken $VALUES_FILE"
    rm -f "$RETRY_FLAG"
    if [ ! -s "$VALUES_FILE" ]; then
        echo "  no values remaining, nothing to submit"
        exit 0
    fi
    echo "  $(wc -l < $VALUES_FILE) value(s) queued"
    exit 0
fi

TD_STEM="TD.${FILE_KEY}.${DUR}${DURUNITS}.${AMKEY}.${COMP}.${MODE}"
: > "$VALUES_FILE"
SKIPPED=0
IFS=',' read -ra VALS <<< "$VALUES_CSV"
for v in "${VALS[@]}"; do
    v="${v// /}"
    [ -z "$v" ] && continue
    if [ "$OVERWRITE" != "1" ] && [ -f "$RESULTS_DIR/${TD_STEM}.${v}.shp" ]; then
        SKIPPED=$((SKIPPED + 1))
    else
        echo "$v" >> "$VALUES_FILE"
    fi
done
REMAINING=$(wc -l < "$VALUES_FILE")
if [ "$OVERWRITE" = "1" ]; then
    echo "  overwrite=1, queueing all $REMAINING value(s)"
else
    echo "  $SKIPPED value(s) already complete, $REMAINING remaining to submit"
fi
echo "PreCLMPV complete for $HUC dur=$DUR mode=$MODE"
