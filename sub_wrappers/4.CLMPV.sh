#!/bin/bash
# 4.CLMPV.sh - Shell wrapper for CLMPV + Domain Drawing
set -e

# Cap BLAS/dask threads: request_cpus=1, but NumPy's BLAS and dask's pool
# otherwise spawn dozens of threads inside the 1-CPU slot, oversubscribing it
# and stretching the 10k-trial bootstrap past the 72hr execute cap. Same fix
# applied to the pre_post Pre*/Post* scripts on 2026-06-12.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 DASK_SCHEDULER=synchronous

ENVNAME=$1
ENVDIR=$ENVNAME

export PATH
mkdir $ENVDIR
tar -xzf $ENVNAME.tar.gz -C $ENVDIR
. $ENVDIR/bin/activate

# Untar the LM/WSAM files packaged by PreCLMPV.sh.
# Record the list of extracted files so we can delete them afterward —
# HTCondor transfers back every file that didn't exist at job start,
# which would otherwise ship the LM file back into the HUC root.
INPUTS_TAR=$(ls slam_inputs_*.tar.gz | head -1)
EXTRACTED=$(tar tzf "$INPUTS_TAR")
tar xzf "$INPUTS_TAR"

# $2=HUC, $3=DUR, $4=comp, $5=PRECIP, $6=RES, $7=MODE, $8=VALUES_FILE (one value/line)
python3 4.CLMPV.py "$2" "$3" "$4" "$5" "$6" "$7" "$8"

# Clean up extracted inputs so only genuine outputs get transferred back
for f in $EXTRACTED; do
    rm -f "$f"
done
