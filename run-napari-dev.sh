#!/bin/bash
#SBATCH --job-name=napari-dev
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --partition=short
#SBATCH --output=napari_dev_%j.log
# ----------------------------------------------------------------------
# DEV napari box. Fully isolated from the prod napari job:
#   job-name napari-dev | port 9877 | own .sif | napari_dev_* files
# Connect from your laptop, then open http://localhost:9877 in Chrome.
# ----------------------------------------------------------------------
DEV=/data/user/$USER/napari-dev
DATA=/data/project/pmigroup

export SINGULARITY_CACHEDIR=/data/user/$USER/.singularity/cache
export SINGULARITY_TMPDIR=/data/user/$USER/.singularity/tmp
unset LD_PRELOAD
unset DISPLAY
# Per-job runtime dir so a dev job never collides with prod's shared one.
export XDG_RUNTIME_DIR=$SINGULARITY_TMPDIR/run-$SLURM_JOB_ID
mkdir -p "$XDG_RUNTIME_DIR"; chmod 700 "$XDG_RUNTIME_DIR"

# The container site-packages is a read-only squashfs, so numba can't write its
# default __pycache__ cache and recompiles napari's label colormap (an LLVM
# codegen that blocks the Qt loop for ~tens of s — the "freeze" on first
# "Show masks") on EVERY job start. A writable, persistent cache dir makes it
# compile once, ever. See the load-perf design note in Obsidian.
export NUMBA_CACHE_DIR=/data/user/$USER/napari-dev/.numba_cache
export SINGULARITYENV_NUMBA_CACHE_DIR=$NUMBA_CACHE_DIR   # ensure it reaches inside the container
mkdir -p "$NUMBA_CACHE_DIR"

module load Singularity/3.5.2-GCC-5.4.0-2.26

# Stage the container onto node-local disk. Reading the squashfs .sif over GPFS
# makes napari/Qt startup crawl (~16 MB/s, page-cache thrashing -> the GUI window
# can take 10+ min to appear). Copying to /local (node SSD) once makes container
# reads local. Falls back to the GPFS .sif if staging fails.
SIF=$DEV/napari-xpra-dev.sif
LOCAL_DIR=/local/$USER
if mkdir -p "$LOCAL_DIR" 2>/dev/null && cp "$SIF" "$LOCAL_DIR/napari-dev-$SLURM_JOB_ID.sif" 2>/dev/null; then
  SIF=$LOCAL_DIR/napari-dev-$SLURM_JOB_ID.sif
  trap 'rm -f "$SIF"' EXIT
  echo "Staged container to $SIF (node-local)"
else
  echo "WARN: could not stage to /local; reading .sif from GPFS (slow startup)"
fi

NODE=$(hostname)
CONNECT_FILE=$DEV/napari_dev_connect_${SLURM_JOB_ID}.txt
cat > "$CONNECT_FILE" << EOF
============================================================
 napari DEV on node: $NODE   (job $SLURM_JOB_ID)   port 9877

 STEP 1 - On your LAPTOP:
   ssh -L 9877:${NODE}:9877 ${USER}@cheaha.rc.uab.edu
 Jump-host form if that refuses:
   ssh -L 9877:localhost:9877 -J cheaha ${USER}@${NODE}

 STEP 2 - Open in Chrome:
   http://localhost:9877

 To stop:  scancel $SLURM_JOB_ID
============================================================
EOF
cat "$CONNECT_FILE"

# What to launch inside xpra. Default: the sync viewer. Set VIEWER=napari for a
# bare napari, or point VIEWER at another script.
VIEWER=${VIEWER:-$DEV/code/sync_viewer.py}
if [ "$VIEWER" = "napari" ]; then
  CMD="python3 -u -m napari"
else
  CMD="python3 -u $VIEWER"
fi

singularity exec   -B /data/user/$USER:/data/user/$USER   -B $DATA:$DATA   $SIF   xpra start     --bind-tcp=0.0.0.0:9877     --html=on     --exit-with-client=no     --exit-with-children=no     --daemon=no     --resize-display=no     --dpi=96     --start="$CMD"
