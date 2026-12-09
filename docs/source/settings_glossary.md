# Settings Glossary

The viewer has no config file. Every knob is an environment variable, read either by `sync_viewer.py` inside the container or by the launcher that starts the container. Set them in front of the launcher: `PLATE=5 WELL=A/2 bash run-napari-gcp.sh`.

**Scope** says where a variable matters: `tile` for the per-field view, `whole-well` for the mosaic view, `both`, or `launcher` for container plumbing the viewer never sees.

## Read by the viewer

| Variable | Default | Read by | Scope | Example |
|---|---|---|---|---|
| `BRIEFLOW_OUTPUT` | Cheaha big1 path (`/data/project/pmigroup/claire-ops/analysis/big1_analysis/1.5.0/test-brieflow-analysis/analysis/brieflow_output`); the GCP launcher sets `gs://broad-brieflow-output-us-c1/260827/brieflow_output` | `sync_viewer.py`, `run-napari-gcp.sh` | both | `BRIEFLOW_OUTPUT=/mnt/brieflow/brieflow_output` |
| `PLATE` | `4` on `gs://`, `1` on a local path; otherwise derived from the digits in the phenotype zarr name | `sync_viewer.py`, `run-napari-gcp.sh` | both | `PLATE=5` |
| `WELL` | `A/1` | `sync_viewer.py`, `run-napari-gcp.sh` | both | `WELL=B/3` |
| `PHE_ZARR` | `<BRIEFLOW_OUTPUT>/phenotype/aligned_<PLATE>.zarr` | `sync_viewer.py`, `run-napari-gcp.sh` | both | `PHE_ZARR=gs://.../phenotype/aligned_7.zarr` |
| `SBS_ZARR` | `<BRIEFLOW_OUTPUT>/sbs/aligned_<PLATE>.zarr` | `sync_viewer.py`, `run-napari-gcp.sh` | tile | `SBS_ZARR=gs://.../sbs/aligned_7.zarr` |
| `MERGE_PARQUET` | `<BRIEFLOW_OUTPUT>/merge/parquets/<PLATE>/<row>/<col>/merge_final.parquet` | `sync_viewer.py`, `run-napari-gcp.sh` | both | `MERGE_PARQUET=/tmp/merge_final.parquet` |
| `WELL_IMAGE_ZARR` | `<BRIEFLOW_OUTPUT>/merge/images/<PLATE>/<row>/<col>/phenotype_well.zarr` | `sync_viewer.py` | whole-well | `WELL_IMAGE_ZARR=gs://.../phenotype_well.zarr` |
| `PLACEMENT_PARQUET` | `<BRIEFLOW_OUTPUT>/merge/parquets/<PLATE>/<row>/<col>/positions_placement.parquet` | `sync_viewer.py` | both (whole-well placement, SBS registration) | `PLACEMENT_PARQUET=/tmp/positions_placement.parquet` |
| `WELL_POINTS_MAX` | `150000` (the launcher forwards it only when you set it) | `sync_viewer.py`, `run-napari-gcp.sh` | whole-well | `WELL_POINTS_MAX=100000` |
| `PHE_OVERLAY_CAP` | `8` | `sync_viewer.py` | tile | `PHE_OVERLAY_CAP=4` |
| `PHE_MASKS_VISIBLE` | `cells` (`all` and `none` accepted) | `sync_viewer.py`, `run-napari-gcp.sh` | tile | `PHE_MASKS_VISIBLE=cells,nuclei` |
| `SBS_BASE_ORDER` | `DAPI,G,T,A,C` (brieflow's default base order along the SBS stack's base axis) | `sync_viewer.py` | tile | `SBS_BASE_ORDER=DAPI,A,C,G,T` |
| `PHE_CHANNEL_LABELS` | unset in the viewer and on the VM (names come from the acquisition metadata, #53); `datasets/big1.env` sets the 16 BIG1 names | `sync_viewer.py`, `run-napari-gcp.sh` | both | `PHE_CHANNEL_LABELS=DAPI,GFP,RFP` |
| `NUMBA_CACHE_DIR` | `/cache/numba` inside the GCP container; `/data/user/cspeters/napari-dev/.numba_cache` on Cheaha | numba, set by both launchers | both | leave as set |

Notes:

- `PHE_ZARR`, `SBS_ZARR`, and `MERGE_PARQUET` are the only three the GCP launcher pre-resolves and forwards explicitly; the others reach the container as-is or are derived inside it.
- A `BRIEFLOW_OUTPUT` beginning with `gs://` selects GCS mode. Anything else is a filesystem path, which the GCP launcher bind-mounts read-only at the same location.
- Channel names fall back, in order, to the plate-root `channels_metadata` markers, the field's omero labels, then `c0`, `c1`, ... when `PHE_CHANNEL_LABELS` is unset.

## Launcher only

| Variable | Default | Read by | Scope | Example |
|---|---|---|---|---|
| `IMAGE` | `napari-gcp:dev` | `run-napari-gcp.sh` | launcher | `IMAGE=napari-gcp:fix51` |
| `CONTAINER` | `napari-viewer` | `run-napari-gcp.sh` | launcher | `CONTAINER=napari-fix51` |
| `PORT` | `9877` | `run-napari-gcp.sh` | launcher | `PORT=9878` |
| `ZONE` | `us-central1-c` | `run-napari-gcp.sh` (tunnel hint only) | launcher | |
| `PROJECT` | `uab-pmi-bdf` | `run-napari-gcp.sh` (tunnel hint only) | launcher | |
| `VM` | `napari-viewer` | `run-napari-gcp.sh` (tunnel hint only) | launcher | |
| `NUMBA_CACHE` | `$HOME/napari-cache/numba` | `run-napari-gcp.sh` | launcher | host path mounted at `/cache/numba` |
| `XPRA_XVFB_SCREEN` | `3840x2160x24+32` | `Dockerfile.gcp`, `run-napari-gcp.sh` | launcher | `XPRA_XVFB_SCREEN=5120x2880x24+32` for a 5K display |
| `XPRA_EXIT_WITH_CLIENT` | `no` | `Dockerfile.gcp`, `run-napari-gcp.sh` | launcher | leave `no`; `yes` tears the session down on tab reload |
| `XPRA_PORT` | `9877` | `Dockerfile.gcp`, set from `PORT` by the launcher | launcher | |
| `XPRA_START` | `python3 -u /workspace/sync_viewer.py` | `Dockerfile.gcp`, `run-napari-gcp.sh` | launcher | |
| `VIEWER` | `/data/user/cspeters/napari-dev/code/sync_viewer.py` | `run-napari-dev.sh` (Cheaha) | launcher | `VIEWER=napari` for bare napari |
| `PREFLIGHT` | `0` | `run-napari-gcp.sh` | launcher | `PREFLIGHT=1` runs `check_dataset.py` in the image first and aborts on FAIL; `PREFLIGHT_TILE=443` picks the tile |
| `DATASET` | unset | both launchers | launcher | `DATASET=big1` sources `datasets/big1.env` (next to the viewer) before the launcher's own defaults; variables already set win |
| `PORT` | `9877` | `run-napari-dev.sh` (Cheaha; the GCP launcher already had it) | launcher | `PORT=9879` for a second viewer next to the dev box |
