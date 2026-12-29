#!/bin/bash

# Cap numeric-library threading: PRE/POST scripts run on the submit node, where
# OpenBLAS/OMP default to one thread per core (512). Under heavy node load this
# deadlocks in futex waits. These scripts are I/O-bound - 1 thread is enough.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 DASK_SCHEDULER=synchronous
# PostAMC.sh - Validates that annualMaximum files exist for every year in
# [first_year, last_year]. If any are missing, rewrites the yearlist to just
# the missing years, writes the retry flag, and exits 1 so the DAG node retries.
#
# AM files land in HUC root first; PreLMC later moves them into AMs/<dur>/,
# so this check accepts either location.
#
# Usage: PostAMC.sh <huc_path> <first_year> <last_year> <file_key> <dur> <durunits> <amkey>

set -e

HUC_PATH=$1
FIRST_YEAR=$2
LAST_YEAR=$3
FILE_KEY=$4
DUR=$5
TS=$6
AMKEY=$7

AM_DIR="${HUC_PATH}/AMs/${DUR}"
YEARLIST="${HUC_PATH}/AMCInput.${FILE_KEY}.${DUR}${TS}.${AMKEY}.txt"
RETRY_FLAG="${HUC_PATH}/.amc_retry.${FILE_KEY}.${DUR}${TS}.${AMKEY}"

MISSING=()
for yr in $(seq "$FIRST_YEAR" "$LAST_YEAR"); do
    ROOT_FILE="${HUC_PATH}/${AMKEY}Maximum.${yr}.${FILE_KEY}.${DUR}${TS}.nc4"
    AM_FILE="${AM_DIR}/${AMKEY}Maximum.${yr}.${FILE_KEY}.${DUR}${TS}.nc4"
    if [ ! -f "$ROOT_FILE" ] && [ ! -f "$AM_FILE" ]; then
        MISSING+=("$yr")
    fi
done

TOTAL=$((LAST_YEAR - FIRST_YEAR + 1))
PRESENT=$((TOTAL - ${#MISSING[@]}))
echo "PostAMC check: $PRESENT/$TOTAL annualMaximum files present for $(basename $HUC_PATH) dur=${DUR}${TS}"

if [ ${#MISSING[@]} -eq 0 ]; then
    echo "PostAMC complete: all years $FIRST_YEAR..$LAST_YEAR present"
    exit 0
fi

SAMPLE="${MISSING[@]:0:10}"
if [ ${#MISSING[@]} -gt 10 ]; then SAMPLE="$SAMPLE ..."; fi
echo "  ${#MISSING[@]} year(s) missing: $SAMPLE"

: > "$YEARLIST"
for yr in "${MISSING[@]}"; do
    echo "$yr" >> "$YEARLIST"
done
echo "  Rewrote $YEARLIST with ${#MISSING[@]} year(s) - node will retry"
touch "$RETRY_FLAG"
exit 1
