#!/usr/bin/env bash
# Launch the brieflow napari viewer in Docker on a GCP VM (or any Docker host).
# Docker analogue of the SLURM run-napari-dev.sh: no Singularity/SIF-staging/
# module-load (Docker's image cache replaces them), but keeps the persistent numba
# cache so napari's label colormap JIT-compiles once (else "Show masks" freezes on
# every start). Reads gs:// zarr through the VM's attached service account.
#
# Build once:   docker build -f Dockerfile.gcp --build-arg VERSION=$(git describe --always --dirty --match 'v*') -t napari-gcp:dev .
# Then:         bash run-napari-gcp.sh
# Site values (BRIEFLOW_OUTPUT, PLATE, the tunnel hint's PROJECT / ZONE / VM) live in
# ~/.config/napari-ops/viewer.env; see datasets/example.env for the keys.
set -euo pipefail

REPO_DATASETS=$(dirname "$0")/datasets

# >>> config (same rules in run-napari-dev.sh; tests: test_dataset_profiles.py)
# Precedence: the environment > the DATASET profile > the user config file
# (NAPARI_OPS_ENV, default ~/.config/napari-ops/viewer.env) > built-in defaults.
# Files are sourced with allexport; restoring the snapshot of the environment after
# each file is what lets a variable set on the command line win.
_ENV_SNAPSHOT=$(export -p)
_CFG=${NAPARI_OPS_ENV:-$HOME/.config/napari-ops/viewer.env}
if [ -f "$_CFG" ]; then
  set -a; . "$_CFG"; set +a; eval "$_ENV_SNAPSHOT"
elif [ -n "${NAPARI_OPS_ENV:-}" ]; then
  echo "$(basename "$0"): NAPARI_OPS_ENV=$NAPARI_OPS_ENV does not exist" >&2; exit 1
fi
# DATASET: a path (contains / or ends in .env), else ~/.config/napari-ops/datasets/<name>.env,
# else the repo's datasets/<name>.env (REPO_DATASETS, set by each launcher).
if [ -n "${DATASET:-}" ]; then
  case "$DATASET" in
    */*|*.env) PROFILE=$DATASET ;;
    *) PROFILE=$HOME/.config/napari-ops/datasets/$DATASET.env
       [ -f "$PROFILE" ] || PROFILE=${REPO_DATASETS:-.}/$DATASET.env ;;
  esac
  [ -f "$PROFILE" ] || { echo "$(basename "$0"): no dataset profile for DATASET=$DATASET (tried a path, ~/.config/napari-ops/datasets/, ${REPO_DATASETS:-.}/)" >&2; exit 1; }
  set -a; . "$PROFILE"; set +a; eval "$_ENV_SNAPSHOT"
fi
unset _ENV_SNAPSHOT _CFG
# <<< config

IMAGE=${IMAGE:-napari-gcp:dev}
CONTAINER=${CONTAINER:-napari-viewer}
PORT=${PORT:-9877}
need() { [ -n "${!1:-}" ] || { echo "run-napari-gcp.sh: $1 is not set; $2" >&2; exit 1; }; }
# Bucket path (gs:// => GCS mode) or directory the viewer derives all modalities from.
need BRIEFLOW_OUTPUT "set it in ~/.config/napari-ops/viewer.env, a DATASET profile, or the environment"
# One plate knob (#11): PLATE=5 bash run-napari-gcp.sh loads phenotype/aligned_5 +
# sbs/aligned_5 + merge/parquets/5 together. Explicit PHE_ZARR / SBS_ZARR /
# MERGE_PARQUET still override individually; sync_viewer tolerates the SBS store or
# merge table being absent (and warns).
need PLATE "the aligned plate index to open first (phenotype/aligned_<PLATE>.zarr)"
PHE_ZARR=${PHE_ZARR:-${BRIEFLOW_OUTPUT}/phenotype/aligned_${PLATE}.zarr}
SBS_ZARR=${SBS_ZARR:-${BRIEFLOW_OUTPUT}/sbs/aligned_${PLATE}.zarr}
WELL=${WELL:-A/1}
# #53: channel names come from the acquisition metadata; set PHE_CHANNEL_LABELS only to override.
PHE_CHANNEL_LABELS=${PHE_CHANNEL_LABELS:-}
_ROW=${WELL%/*}; _COL=${WELL#*/}
MERGE_PARQUET=${MERGE_PARQUET:-${BRIEFLOW_OUTPUT}/merge/parquets/${PLATE}/${_ROW}/${_COL}/merge_final.parquet}

# Xvfb framebuffer size. Must be >= the browser's device-pixel viewport or the
# HTML5 client's remote-resize fails (BadMatch), leaving a server/client size
# mismatch that offsets the pointer -> napari buttons seem unclickable. 4K covers
# a Retina laptop; raise for a >4K display.
XPRA_XVFB_SCREEN=${XPRA_XVFB_SCREEN:-3840x2160x24+32}

# Whole-well points cap (#31). Only forwarded when set, so sync_viewer.py stays the
# single owner of the default:  WELL_POINTS_MAX=150000 bash run-napari-gcp.sh
POINTS_ENV=()
[ -n "${WELL_POINTS_MAX:-}" ] && POINTS_ENV=(-e "WELL_POINTS_MAX=${WELL_POINTS_MAX}")
# Default-visible masks under "Show masks" (#54): comma list / all / none; the
# viewer defaults to "cells". Forwarded only when set, like WELL_POINTS_MAX.
[ -n "${PHE_MASKS_VISIBLE:-}" ] && POINTS_ENV+=(-e "PHE_MASKS_VISIBLE=${PHE_MASKS_VISIBLE}")
# Contrast windows from a coarser pyramid level (#207, opt-in trade-off); forwarded only when set.
[ -n "${CONTRAST_LEVEL:-}" ] && POINTS_ENV+=(-e "CONTRAST_LEVEL=${CONTRAST_LEVEL}")

# Keep the xpra server (and container) alive when the browser tab closes/reloads.
# The napari-xpra image defaults to exit-with-client=yes, so a reload tears the
# whole session down and the container exits -> the IAP tunnel then gets
# "connection refused". "no" lets you reconnect without re-running this script.
XPRA_EXIT_WITH_CLIENT=${XPRA_EXIT_WITH_CLIENT:-no}

# Persistent numba cache on the VM disk so the label colormap compiles once.
NUMBA_CACHE=${NUMBA_CACHE:-$HOME/napari-cache/numba}
mkdir -p "$NUMBA_CACHE"
# Style presets (#116/#117): the Export/Import buttons read and write JSON files
# here, so they outlive a relaunch and can be copied off the VM for sharing.
STYLE_PRESETS=${STYLE_PRESETS:-$HOME/napari-presets}
mkdir -p "$STYLE_PRESETS"

# Local-disk mode: when BRIEFLOW_OUTPUT is a filesystem path (not gs://), bind-mount
# it read-only at the same in-container path so the viewer reads it directly.
DATA_MOUNT=()
case "$BRIEFLOW_OUTPUT" in
  gs://*) : ;;
  *) DATA_MOUNT=(-v "${BRIEFLOW_OUTPUT}:${BRIEFLOW_OUTPUT}:ro") ;;
esac

# -X faulthandler (2026-11-04): a native crash (seen: Mesa swrast segfaults) kills
# napari with no Python traceback; the fault handler prints the Python stack of
# every thread to stderr (docker logs) at the signal, so the log says what the
# viewer was doing. Costs nothing while nothing crashes.
# Self-heal (#49): the image's own command starts napari with `--start`, so when
# napari dies (seen: a Mesa swrast segfault) xpra keeps serving an empty session
# and Docker sees a healthy container. Run xpra with `--start-child` +
# `--exit-with-children=yes` so it exits with napari, and let Docker restart the
# container. Everything else mirrors the image's command (XPRA_* env expands
# inside the container). ONE line: a newline inside the string splits the command.
XPRA_CMD='echo "Launching napari on Xpra (self-healing). Connect via http://localhost:$XPRA_PORT"; exec xpra start --bind-tcp=0.0.0.0:$XPRA_PORT --html=on --start-child="$XPRA_START" --exit-with-children=yes --exit-with-client="$XPRA_EXIT_WITH_CLIENT" --daemon=no --xvfb="/usr/bin/Xvfb +extension Composite -screen 0 $XPRA_XVFB_SCREEN -nolisten tcp -noreset" --pulseaudio=no --notifications=no --bell=no $DISPLAY'

# Preflight (PREFLIGHT=1): run check_dataset.py inside the image against the resolved
# dataset before touching the running container; a FAIL aborts the launch, WARNs print.
# Same env as the viewer gets below; reads one tile, one site and the merge table.
if [ "${PREFLIGHT:-0}" = "1" ]; then
  echo "Preflight: checking $BRIEFLOW_OUTPUT plate $PLATE well $WELL ..."
  docker run --rm --entrypoint python3 \
      -e "BRIEFLOW_OUTPUT=${BRIEFLOW_OUTPUT}" -e "PLATE=${PLATE}" -e "WELL=${WELL}" \
      -e "PHE_ZARR=${PHE_ZARR}" -e "SBS_ZARR=${SBS_ZARR}" -e "MERGE_PARQUET=${MERGE_PARQUET}" \
      -e "PHE_CHANNEL_LABELS=${PHE_CHANNEL_LABELS}" ${DATA_MOUNT[@]+"${DATA_MOUNT[@]}"} \
      "$IMAGE" -u /workspace/check_dataset.py ${PREFLIGHT_TILE:+--tile "$PREFLIGHT_TILE"} \
    || { echo "Preflight FAILED; container not started (set PREFLIGHT=0 to skip)"; exit 2; }
fi

docker rm -f "$CONTAINER" >/dev/null 2>&1 || true
docker run -d --name "$CONTAINER" \
    --restart unless-stopped \
    -p "127.0.0.1:${PORT}:${PORT}" \
    -e "XPRA_PORT=${PORT}" \
    -e "XPRA_START=python3 -X faulthandler -u /workspace/sync_viewer.py" \
    -e "XPRA_XVFB_SCREEN=${XPRA_XVFB_SCREEN}" \
    -e "XPRA_EXIT_WITH_CLIENT=${XPRA_EXIT_WITH_CLIENT}" \
    -e "BRIEFLOW_OUTPUT=${BRIEFLOW_OUTPUT}" \
    -e "PLATE=${PLATE}" \
    -e "PHE_ZARR=${PHE_ZARR}" \
    -e "SBS_ZARR=${SBS_ZARR}" \
    -e "MERGE_PARQUET=${MERGE_PARQUET}" \
    -e "WELL=${WELL}" \
    -e "PHE_CHANNEL_LABELS=${PHE_CHANNEL_LABELS}" \
    -e "NUMBA_CACHE_DIR=/cache/numba" \
    -v "${NUMBA_CACHE}:/cache/numba" \
    -e "NAPARI_STYLE_PRESETS=/presets" \
    -v "${STYLE_PRESETS}:/presets" \
    ${POINTS_ENV[@]+"${POINTS_ENV[@]}"} \
    ${DATA_MOUNT[@]+"${DATA_MOUNT[@]}"} \
    "$IMAGE" /bin/sh -c "$XPRA_CMD"

echo "Started $CONTAINER on 127.0.0.1:${PORT}  (dataset ${DATASET:-default}: $BRIEFLOW_OUTPUT plate $PLATE well $WELL)."
echo "Follow startup:  docker logs -f ${CONTAINER}"
echo
echo "Tunnel from your Mac (separate terminal):"
echo "  gcloud compute ssh ${VM:-<vm>} --project=${PROJECT:-<project>} --zone=${ZONE:-<zone>} \\"
echo "      --tunnel-through-iap -- -N -L ${PORT}:localhost:${PORT}"
echo "Then open http://localhost:${PORT}"
