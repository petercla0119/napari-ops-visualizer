# Settings Glossary

Every knob is an environment variable, read either by `sync_viewer.py` inside the container or by the launcher that starts the container. The launchers first source the machine's config file (`~/.config/napari-ops/viewer.env`, or `NAPARI_OPS_ENV`) and then the `DATASET` profile; a variable set in front of the launcher wins over both: `PLATE=5 WELL=A/2 bash run-napari-gcp.sh`. `datasets/example.env` is the commented template (chapter 2, Configuration).

**Scope** says where a variable matters: `tile` for the per-field view, `whole-well` for the mosaic view, `both`, or `launcher` for container plumbing the viewer never sees.

## Read by the viewer

| Variable | Default | Read by | Scope | Example |
|---|---|---|---|---|
| `BRIEFLOW_OUTPUT` | none: required; the viewer and both launchers stop with `BRIEFLOW_OUTPUT is not set` without it. Usually set in the config file or a `DATASET` profile | `sync_viewer.py`, `run-napari-gcp.sh` | both | `BRIEFLOW_OUTPUT=/mnt/brieflow/brieflow_output` |
| `PLATE` | viewer: `4` on `gs://`, `1` on a local path, otherwise derived from the digits in the phenotype zarr name; `run-napari-gcp.sh` requires it | `sync_viewer.py`, `run-napari-gcp.sh` | both | `PLATE=5` |
| `WELL` | `A/1` | `sync_viewer.py`, `run-napari-gcp.sh` | both | `WELL=B/3` |
| `PHE_ZARR` | `<BRIEFLOW_OUTPUT>/phenotype/aligned_<PLATE>.zarr` | `sync_viewer.py`, `run-napari-gcp.sh` | both | `PHE_ZARR=gs://.../phenotype/aligned_7.zarr` |
| `SBS_ZARR` | `<BRIEFLOW_OUTPUT>/sbs/aligned_<PLATE>.zarr` | `sync_viewer.py`, `run-napari-gcp.sh` | tile | `SBS_ZARR=gs://.../sbs/aligned_7.zarr` |
| `MERGE_PARQUET` | `<BRIEFLOW_OUTPUT>/merge/parquets/<PLATE>/<row>/<col>/merge_final.parquet` | `sync_viewer.py`, `run-napari-gcp.sh` | both | `MERGE_PARQUET=/tmp/merge_final.parquet` |
| `WELL_IMAGE_ZARR` | `<BRIEFLOW_OUTPUT>/merge/images/<PLATE>/<row>/<col>/phenotype_well.zarr` | `sync_viewer.py` | whole-well | `WELL_IMAGE_ZARR=gs://.../phenotype_well.zarr` |
| `PLACEMENT_PARQUET` | `<BRIEFLOW_OUTPUT>/merge/parquets/<PLATE>/<row>/<col>/positions_placement.parquet` | `sync_viewer.py` | both (whole-well placement, SBS registration) | `PLACEMENT_PARQUET=/tmp/positions_placement.parquet` |
| `WELL_POINTS_MAX` | `150000` (the launcher forwards it only when you set it) | `sync_viewer.py`, `run-napari-gcp.sh` | whole-well | `WELL_POINTS_MAX=100000` |
| `NAPARI_OPS_VERSION` | `dev`; the GCP image sets it from `--build-arg VERSION=...`, `run-napari-dev.sh` from `git describe --always --dirty --match 'v*'` of the viewer's checkout, unless `VIEWER` exists only inside the image | `sync_viewer.py` | both | printed as `napari-ops-visualizer <version>` at startup and appended to the window title |
| `PHE_OVERLAY_CAP` | `8` | `sync_viewer.py` | tile | `PHE_OVERLAY_CAP=4` |
| `CONTRAST_LEVEL` | `0`: contrast windows and slider ranges from the finest pyramid level (the launcher forwards it only when you set it). `1` reads about a quarter of the bytes, saving about 0.1-0.2 s per phenotype field load and about 1 s per matched SBS site (about 2.3 s per field with Show SBS on plate 4), but the window max is lower (plate 4: median 5 %, worst 31 %) and the slider range narrows with it. Clamped to the coarsest level a store has, so single-level stores are unaffected (#207) | `sync_viewer.py`, `run-napari-gcp.sh` | tile | `CONTRAST_LEVEL=1` |
| `PHE_MASKS_VISIBLE` | `cells` (`all` and `none` accepted) | `sync_viewer.py`, `run-napari-gcp.sh` | tile | `PHE_MASKS_VISIBLE=cells,nuclei` |
| `SBS_BASE_ORDER` | `DAPI,G,T,A,C` (brieflow's default base order along the SBS stack's base axis) | `sync_viewer.py` | tile | `SBS_BASE_ORDER=DAPI,A,C,G,T` |
| `PHE_CHANNEL_LABELS` | unset in the viewer and on the VM (names come from the acquisition metadata, #53); a `DATASET` profile can set them (the BIG1 profile sets its 16 names) | `sync_viewer.py`, `run-napari-gcp.sh` | both | `PHE_CHANNEL_LABELS=DAPI,GFP,RFP` |
| `NUMBA_CACHE_DIR` | `/cache/numba` inside the GCP container; `$NAPARI_DIR/.numba_cache` under SLURM | numba, set by both launchers | both | leave as set |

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
| `ZONE` | none (placeholder in the hint) | `run-napari-gcp.sh` (tunnel hint only) | launcher | `ZONE=us-central1-c` in the config file |
| `PROJECT` | none (placeholder in the hint) | `run-napari-gcp.sh` (tunnel hint only) | launcher | `PROJECT=<gcp-project>` in the config file |
| `VM` | none (placeholder in the hint) | `run-napari-gcp.sh` (tunnel hint only) | launcher | `VM=<vm-name>` in the config file |
| `NUMBA_CACHE` | `$HOME/napari-cache/numba` | `run-napari-gcp.sh` | launcher | host path mounted at `/cache/numba` |
| `XPRA_XVFB_SCREEN` | `3840x2160x24+32` | `Dockerfile.gcp`, `run-napari-gcp.sh` | launcher | `XPRA_XVFB_SCREEN=5120x2880x24+32` for a 5K display |
| `XPRA_EXIT_WITH_CLIENT` | `no` | `Dockerfile.gcp`, `run-napari-gcp.sh` | launcher | leave `no`; `yes` tears the session down on tab reload |
| `XPRA_PORT` | `9877` | `Dockerfile.gcp`, set from `PORT` by the launcher | launcher | |
| `XPRA_START` | `python3 -u /workspace/sync_viewer.py` | `Dockerfile.gcp`, `run-napari-gcp.sh` | launcher | |
| `VIEWER` | `$NAPARI_DIR/code/sync_viewer.py` | `run-napari-dev.sh` (SLURM) | launcher | `VIEWER=/workspace/sync_viewer.py` runs the viewer shipped in the image; `VIEWER=napari` for bare napari |
| `PREFLIGHT` | `0` | `run-napari-gcp.sh` | launcher | `PREFLIGHT=1` runs `check_dataset.py` in the image first and aborts on FAIL; `PREFLIGHT_TILE=443` picks the tile |
| `DATASET` | unset | both launchers | launcher | `DATASET=big1` sources `~/.config/napari-ops/datasets/big1.env`, else the repo's `datasets/big1.env`; `DATASET=/path/to/mine.env` (any value with `/` or ending in `.env`) sources that file. The profile wins over the config file; variables set on the command line win over both |
| `NAPARI_OPS_ENV` | `~/.config/napari-ops/viewer.env` (sourced only if present) | both launchers | launcher | `NAPARI_OPS_ENV=~/other-site.env`; a named file that does not exist stops the launcher |
| `NAPARI_DIR` | none: required | `run-napari-dev.sh` | launcher | work dir for connect files, the numba cache and the default `code/` checkout |
| `NAPARI_SIF` | none: required | `run-napari-dev.sh` | launcher | path to the napari-xpra `.sif` |
| `NAPARI_BINDS` | unset (no extra binds) | `run-napari-dev.sh` | launcher | `NAPARI_BINDS=/data/user/$USER,/data/project/<group>` |
| `NAPARI_MODULES` | unset | `run-napari-dev.sh` | launcher | `NAPARI_MODULES=Singularity/3.5.2-GCC-5.4.0-2.26`; comma list, each `module load`ed |
| `NAPARI_LOGIN_HOST` | `<login-host>` placeholder | `run-napari-dev.sh` | launcher | host printed in the connect file's tunnel command |
| `LOCAL_PORT` | `PORT` | `run-napari-dev.sh` | launcher | laptop side of the printed tunnel and browser URL; set it when `PORT` is already taken on the laptop (e.g. by a tunnel to a cloud VM); the job keeps `PORT` |
| `OMP_NUM_THREADS`, `MKL_NUM_THREADS`, `OPENBLAS_NUM_THREADS`, `NUMEXPR_MAX_THREADS` | `SLURM_CPUS_PER_TASK` (8) | `run-napari-dev.sh`, passed into the container | launcher | caps numpy / BLAS threads at the job's allocation |
| `XPRA_BIND` | `0.0.0.0` | `run-napari-dev.sh` | launcher | `XPRA_BIND=127.0.0.1` listens on the node's loopback only (tunnel to `localhost` on the node) |
| `XPRA_PASSWORD_FILE` | unset (no password) | `run-napari-dev.sh` | launcher | `XPRA_PASSWORD_FILE=$HOME/.config/napari-ops/xpra-password`; the browser asks for the password in that file |
| `PORT` | `9877` | `run-napari-dev.sh` (SLURM; the GCP launcher already had it) | launcher | `PORT=9880` for the staging viewer next to the everyday one |
