#!/bin/bash
#SBATCH --job-name=napari-dev
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --partition=short
#SBATCH --output=napari_dev_%j.log
# ----------------------------------------------------------------------
# napari viewer under SLURM + Singularity/Apptainer (Cheaha and any
# similar cluster). Edit the #SBATCH lines above for your site (partition, time),
# or override them on the sbatch command line.
#
# Site values come from ~/.config/napari-ops/viewer.env (or NAPARI_OPS_ENV);
# see datasets/example.env. Required: NAPARI_DIR, NAPARI_SIF, BRIEFLOW_OUTPUT.
#   NAPARI_DIR       work dir: connect files, numba cache, default viewer at code/sync_viewer.py
#   NAPARI_SIF       the napari-xpra .sif image
#   NAPARI_BINDS     comma list of host paths bind-mounted into the container
#   NAPARI_MODULES   module(s) to load for singularity, e.g. Singularity/3.5.2-GCC-5.4.0-2.26
#   NAPARI_LOGIN_HOST login host printed in the tunnel line
#
# Isolation from any other napari job: own job name, port, connect file, runtime dir.
# A staging viewer next to the everyday one (a branch before it merges):
#   DATASET=big1 PORT=9880 LOCAL_PORT=9880 VIEWER=/path/to/code-staging/sync_viewer.py \
#     sbatch --job-name=napari-staging --output=napari_staging_%j.log run-napari-dev.sh
# Access control (opt-in): XPRA_BIND=127.0.0.1 binds the session to the node's
# loopback (tunnel to localhost on the node); XPRA_PASSWORD_FILE=<file> makes the
# browser ask for the password in that file. The default 0.0.0.0, no password, is
# reachable by any user who can reach the node.
# ----------------------------------------------------------------------

# >>> config (same rules in run-napari-gcp.sh; tests: test_dataset_profiles.py)
# Precedence: the environment > the DATASET profile > the user config file
# (NAPARI_OPS_ENV, default ~/.config/napari-ops/viewer.env) > built-in defaults.
# Files are sourced with allexport; restoring the snapshot of the environment after
# each file is what lets a variable set on the command line win.
_ENV_SNAPSHOT=$(export -p)
_CFG=${NAPARI_OPS_ENV:-$HOME/.config/napari-ops/viewer.env}
if [ -f "$_CFG" ]; then
  set -a; . "$_CFG"; set +a; eval "$_ENV_SNAPSHOT"
elif [ -n "${NAPARI_OPS_ENV:-}" ]; then
  echo "run-napari-dev.sh: NAPARI_OPS_ENV=$NAPARI_OPS_ENV does not exist" >&2; exit 1
fi
need() { [ -n "${!1:-}" ] || { echo "run-napari-dev.sh: $1 is not set; $2" >&2; exit 1; }; }
need NAPARI_DIR "set it in ~/.config/napari-ops/viewer.env (work dir for connect files and caches)"
# The repo's own profiles sit next to the viewer (sbatch runs a spooled copy of this
# script, so $0 does not point into the checkout).
VIEWER=${VIEWER:-$NAPARI_DIR/code/sync_viewer.py}
REPO_DATASETS=$(dirname "$VIEWER")/datasets
# DATASET: a path (contains / or ends in .env), else ~/.config/napari-ops/datasets/<name>.env,
# else the repo's datasets/<name>.env.
if [ -n "${DATASET:-}" ]; then
  case "$DATASET" in
    */*|*.env) PROFILE=$DATASET ;;
    *) PROFILE=$HOME/.config/napari-ops/datasets/$DATASET.env
       [ -f "$PROFILE" ] || PROFILE=$REPO_DATASETS/$DATASET.env ;;
  esac
  [ -f "$PROFILE" ] || { echo "run-napari-dev.sh: no dataset profile for DATASET=$DATASET (tried a path, ~/.config/napari-ops/datasets/, $REPO_DATASETS/)" >&2; exit 1; }
  set -a; . "$PROFILE"; set +a; eval "$_ENV_SNAPSHOT"
fi
unset _ENV_SNAPSHOT _CFG
# <<< config

need NAPARI_SIF "set it in ~/.config/napari-ops/viewer.env (path to the napari-xpra .sif)"
need BRIEFLOW_OUTPUT "set it in ~/.config/napari-ops/viewer.env, a DATASET profile, or the environment"
PORT=${PORT:-9877}
# Laptop side of the printed tunnel; set it when PORT is already taken locally (e.g. by a VM tunnel).
LOCAL_PORT=${LOCAL_PORT:-$PORT}
XPRA_BIND=${XPRA_BIND:-0.0.0.0}

# Thread caps: numpy/OpenBLAS otherwise start one thread per node core, ignoring
# --cpus-per-task. One viewer process, so the cap is the whole allocation.
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-${SLURM_CPUS_PER_TASK:-8}}
export MKL_NUM_THREADS=${MKL_NUM_THREADS:-$OMP_NUM_THREADS}
export OPENBLAS_NUM_THREADS=${OPENBLAS_NUM_THREADS:-$OMP_NUM_THREADS}
export NUMEXPR_MAX_THREADS=${NUMEXPR_MAX_THREADS:-$OMP_NUM_THREADS}
# Version shown in the viewer's log and window title: the checkout the viewer runs
# from (cd first: git 1.8 on some clusters has no -C). A VIEWER that exists only
# inside the image (VIEWER=/workspace/sync_viewer.py) keeps the image's own
# NAPARI_OPS_VERSION, the release tag it was built from.
if [ -z "${NAPARI_OPS_VERSION:-}" ] && [ -d "$(dirname "$VIEWER")" ]; then
  NAPARI_OPS_VERSION=$(cd "$(dirname "$VIEWER")" 2>/dev/null && git describe --always --dirty --match 'v*' 2>/dev/null)
  export NAPARI_OPS_VERSION=${NAPARI_OPS_VERSION:-unknown}
fi
export PYTHONNOUSERSITE=1 SINGULARITYENV_PYTHONNOUSERSITE=1   # $HOME is bind-mounted: keep ~/.local packages out of the image's Python
# Singularity passes the host environment through; mirror as SINGULARITYENV_ too so
# a --cleanenv or a future image cannot drop them.
for v in BRIEFLOW_OUTPUT PLATE WELL PHE_CHANNEL_LABELS PHE_ZARR SBS_ZARR MERGE_PARQUET \
         OMP_NUM_THREADS MKL_NUM_THREADS OPENBLAS_NUM_THREADS NUMEXPR_MAX_THREADS NAPARI_OPS_VERSION; do
  [ -n "${!v:-}" ] && export "$v" "SINGULARITYENV_$v=${!v}"
done

export SINGULARITY_CACHEDIR=${SINGULARITY_CACHEDIR:-$NAPARI_DIR/.singularity/cache}
export SINGULARITY_TMPDIR=${SINGULARITY_TMPDIR:-$NAPARI_DIR/.singularity/tmp}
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
export NUMBA_CACHE_DIR=$NAPARI_DIR/.numba_cache
export SINGULARITYENV_NUMBA_CACHE_DIR=$NUMBA_CACHE_DIR   # ensure it reaches inside the container
mkdir -p "$NUMBA_CACHE_DIR"

for m in ${NAPARI_MODULES//,/ }; do module load "$m"; done
command -v singularity >/dev/null || { echo "run-napari-dev.sh: singularity not found; set NAPARI_MODULES in ~/.config/napari-ops/viewer.env" >&2; exit 1; }

# Stage the container onto node-local disk. Reading the squashfs .sif over GPFS
# makes napari/Qt startup crawl (~16 MB/s, page-cache thrashing -> the GUI window
# can take 10+ min to appear). Copying to /local (node SSD) once makes container
# reads local. Falls back to the GPFS .sif if staging fails.
SIF=$NAPARI_SIF
LOCAL_DIR=/local/$USER
if mkdir -p "$LOCAL_DIR" 2>/dev/null && cp "$SIF" "$LOCAL_DIR/napari-dev-$SLURM_JOB_ID.sif" 2>/dev/null; then
  SIF=$LOCAL_DIR/napari-dev-$SLURM_JOB_ID.sif
  trap 'rm -f "$SIF"' EXIT
  echo "Staged container to $SIF (node-local)"
else
  echo "WARN: could not stage to /local; reading .sif from GPFS (slow startup)"
fi

BINDS=()
for b in ${NAPARI_BINDS//,/ }; do BINDS+=(-B "$b:$b"); done
AUTH=()
if [ -n "${XPRA_PASSWORD_FILE:-}" ]; then
  [ -r "$XPRA_PASSWORD_FILE" ] || { echo "run-napari-dev.sh: XPRA_PASSWORD_FILE=$XPRA_PASSWORD_FILE is not readable" >&2; exit 1; }
  AUTH=(--tcp-auth="file:filename=$XPRA_PASSWORD_FILE")   # xpra 3.x-6.x syntax
fi

NODE=$(hostname)
LOGIN=${NAPARI_LOGIN_HOST:-<login-host>}
if [ "$XPRA_BIND" = "0.0.0.0" ]; then TUNNEL="ssh -L ${LOCAL_PORT}:${NODE}:${PORT} ${USER}@${LOGIN}"
else TUNNEL="ssh -L ${LOCAL_PORT}:localhost:${PORT} -J ${USER}@${LOGIN} ${USER}@${NODE}"; fi
CONNECT_FILE=$NAPARI_DIR/${SLURM_JOB_NAME//-/_}_connect_${SLURM_JOB_ID}.txt   # napari_dev_connect_<id> for the everyday viewer
cat > "$CONNECT_FILE" << EOF
============================================================
 napari ${SLURM_JOB_NAME} on node: $NODE   (job $SLURM_JOB_ID)   port $PORT   dataset ${DATASET:-default}
 napari-ops-visualizer ${NAPARI_OPS_VERSION:-(version from the image)}${XPRA_PASSWORD_FILE:+   (password required)}

 STEP 1 - On your LAPTOP:
   ${TUNNEL}
 Jump-host form if that refuses:
   ssh -L ${LOCAL_PORT}:localhost:${PORT} -J ${USER}@${LOGIN} ${USER}@${NODE}

 STEP 2 - Open in Chrome:
   http://localhost:${LOCAL_PORT}

 To stop:  scancel $SLURM_JOB_ID
============================================================
EOF
cat "$CONNECT_FILE"

# What to launch inside xpra. Default: the sync viewer (VIEWER, set above). Set
# VIEWER=napari for a bare napari, or point VIEWER at another script.
# -X faulthandler (#219, as run-napari-gcp.sh since 2026-11-04): a native crash
# (seen: Mesa swrast segfaults) kills napari with no Python traceback; the fault
# handler prints every thread's Python stack to this job's log at the signal.
if [ "$VIEWER" = "napari" ]; then
  CMD="python3 -X faulthandler -u -m napari"
else
  CMD="python3 -X faulthandler -u $VIEWER"
fi

singularity exec "${BINDS[@]}" "$SIF" xpra start --bind-tcp="$XPRA_BIND:$PORT" "${AUTH[@]}" --html=on --exit-with-client=no --exit-with-children=no --daemon=no --resize-display=no --dpi=96 --start="$CMD"
