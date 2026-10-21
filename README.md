# napari-ops-visualizer

A napari viewer for exploring [brieflow](https://github.com/cheeseman-lab/brieflow) OPS
(optical pooled screen) pipeline outputs — loads SBS and phenotype OME-Zarr stores
side-by-side with synchronized per-field (tile) navigation.

Development runs on the **Cheaha HPC** cluster inside an isolated napari-xpra
Singularity container (dev-box), separate from the existing prod napari instance.

## Contents

| File | Purpose |
|------|---------|
| `sync_viewer.py` | The viewer — SBS + phenotype fields, additive channel blending, label overlay, magicgui prev/next field navigation |
| `_check.py` | Headless check of the ngio data-access path (no display needed) |
| `run-napari-dev.sh` | Cheaha SLURM batch: launches the viewer under xpra in the dev container (job `napari-dev`, port `9877`) |
| `napari-dev.sh` | One-command launcher (lives in `~` on Cheaha) — cancels old dev jobs, submits, prints the tunnel + URL |

Not tracked (see `.gitignore`): the `napari/` and `napari-ome-zarr-navigator/`
reference clones, the test `*.zarr` data, the `*.sif` container image, and job logs.

## Running on Cheaha

```bash
# On the Cheaha login node (user cspeters):
~/napari-dev.sh
# It prints the SSH tunnel command + http://localhost:9877

# On your laptop, run the printed tunnel, e.g.:
ssh -L 9877:<node>:9877 cspeters@cheaha.rc.uab.edu
# then open http://localhost:9877 in Chrome
```

The container already ships napari, ngio 0.5.12, zarr 3.1.6, and magicgui — no venv.

### Data path

`sync_viewer.py` defaults to the big1 run and is overridable by env var:

```bash
BRIEFLOW_OUTPUT=/data/project/pmigroup/.../brieflow_output WELL=A/1 python3 sync_viewer.py
```

## Status & roadmap

**Full-well phenotype viewing works** as of `gcp-vm @ 9d39cfc` (tag
`whole-well-working`, 2026-10-21). Tick **Whole well** in the field navigator to
load the positions-placed phenotype mosaic of the current well (written by brieflow's
`render_well` step, `merge/images/{plate}/{row}/{col}/phenotype_well.zarr`) with the
merged PHE↔SBS cell matches overlaid and gene calls on hover. Channel names come from
the brieflow config (`PHE_CHANNEL_LABELS`). Verified on plate 4 A1 (DAPI + MAP2) from
the GCS bucket on the `napari-viewer` VM; see `run-napari-gcp.sh` for the env knobs
(`WELL_IMAGE_ZARR`, `PLACEMENT_PARQUET`, `WELL_POINTS_MAX`).

**Gene query** (issue #6): type a gene symbol in the **Gene** box and press **Find
gene** — every phenotype cell whose SBS call is that gene is ringed in yellow on the
well mosaic (Find switches *Whole well* on if needed), the status line gives the count
and number of tiles, and **Next hit ▶** steps the camera through the cells. Matching is
case-insensitive; the box autocompletes over the genes present in the well after the
first query.

Also working: synchronized SBS + phenotype field viewer with label overlay
(verified on Cheaha and GCP), per-cell PHE→SBS identity hover, Show masks.

Next:
- [ ] Fix SBS axis semantics — the OME metadata labels the size-5 axis `z`, but it
  is not physical z (likely imaging channels; the size-13 `c` axis is likely SBS
  cycles). Confirm and correct the channel handling.
- [ ] Well selector in the UI
- [ ] Barcode-call annotations per cell
- [ ] Package as a proper napari plugin
