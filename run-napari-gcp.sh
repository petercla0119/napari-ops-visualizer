#!/usr/bin/env bash
# Launch the brieflow GCS napari viewer on the GCP VM. Docker analogue of the
# Cheaha run-napari-dev.sh: no Singularity/SIF-staging/module-load (Docker's
# image cache replaces them), but keeps the persistent numba cache so napari's
# label colormap JIT-compiles once (else "Show masks" freezes on every start).
# Reads zarr from GCS via the VM's attached read-only service account.
#
# Build once on the VM:   docker build -f Dockerfile.gcp -t napari-gcp:dev .
# Then:                    ./run-napari-gcp.sh
# Reach it from your Mac with an IAP SSH -L 9877 tunnel (printed at the end).
set -euo pipefail

IMAGE=${IMAGE:-napari-gcp:dev}
CONTAINER=${CONTAINER:-napari-viewer}
PORT=${PORT:-9877}
ZONE=${ZONE:-us-central1-c}
PROJECT=${PROJECT:-uab-pmi-bdf}
VM=${VM:-napari-viewer}

# Dataset profile (datasets/<name>.env in this checkout): DATASET=big1 fills
# BRIEFLOW_OUTPUT / PLATE / WELL / PHE_CHANNEL_LABELS for that run; variables already
# set in the environment win, and the defaults below cover whatever is still unset
# (so no DATASET == tdp-gws, the historical behaviour).
if [ -n "${DATASET:-}" ]; then
  PROFILE=$(dirname "$0")/datasets/$DATASET.env
  [ -f "$PROFILE" ] || { echo "No dataset profile at $PROFILE"; exit 1; }
  . "$PROFILE"
fi
# Bucket path the viewer derives all modalities from (gs:// => GCS mode).
BRIEFLOW_OUTPUT=${BRIEFLOW_OUTPUT:-gs://broad-brieflow-output-us-c1/260827/brieflow_output}
# One plate knob (#11): PLATE=5 ./run-napari-gcp.sh loads phenotype/aligned_5 +
# sbs/aligned_5 + merge/parquets/5 together. Run 260827 has plates 4 and 5.
# Explicit PHE_ZARR / SBS_ZARR / MERGE_PARQUET still override individually;
# sync_viewer tolerates the SBS store or merge table being absent (and now warns).
PLATE=${PLATE:-4}
PHE_ZARR=${PHE_ZARR:-${BRIEFLOW_OUTPUT}/phenotype/aligned_${PLATE}.zarr}
SBS_ZARR=${SBS_ZARR:-${BRIEFLOW_OUTPUT}/sbs/aligned_${PLATE}.zarr}
WELL=${WELL:-A/1}
# Phenotype channel names for the picker, from the brieflow analysis config
# (broad-tdp-gws analysis/config/config*.yml -> preprocess.phenotype_channels_metadata,
# index order). Same markers on every plate of this screen. Override per run.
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
      -e "PHE_CHANNEL_LABELS=${PHE_CHANNEL_LABELS}" "${DATA_MOUNT[@]}" \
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
    "${POINTS_ENV[@]}" \
    "${DATA_MOUNT[@]}" \
    "$IMAGE" /bin/sh -c "$XPRA_CMD"

echo "Started $CONTAINER on 127.0.0.1:${PORT}  (dataset ${DATASET:-default}: $BRIEFLOW_OUTPUT plate $PLATE well $WELL)."
echo "Follow startup:  docker logs -f ${CONTAINER}"
echo
echo "Tunnel from your Mac (separate terminal):"
echo "  gcloud compute ssh ${VM} --project=${PROJECT} --zone=${ZONE} \\"
echo "      --tunnel-through-iap -- -N -L ${PORT}:localhost:${PORT}"
echo "Then open http://localhost:${PORT}"
