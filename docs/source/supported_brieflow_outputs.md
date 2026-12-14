# Supported brieflow outputs

The viewer reads the output tree of a finished [brieflow](https://github.com/cheeseman-lab/brieflow) run and never writes to it. Point `BRIEFLOW_OUTPUT` at the run's `brieflow_output` directory (a `gs://` bucket path or a file system path) and choose a plate and well. This page is the short version for a new user; [chapter 1](1.data_inputs.md) is the full contract, with every override and what happens when a file is missing.

## What the viewer reads

`N` is the plate index (`PLATE`), `<row>/<col>` the well (`WELL`, for example `A/1`).

| Path under `brieflow_output/` | Needed for | If missing |
|---|---|---|
| `phenotype/aligned_N.zarr` | everything: phenotype fields at `<row>/<col>/<field>`, OME-Zarr images `(t, c, z, y, x)`, segmentation under each field's `labels/` (`cells`, `nuclei`, `identified_cytoplasms`) | the viewer cannot start |
| `sbs/aligned_N.zarr` | SBS sites, one image per cycle with the bases `DAPI, G, T, A, C`, and SBS labels | phenotype only; SBS stays empty |
| `merge/parquets/N/<row>/<col>/merge_final.parquet` | matched cells: gene overlay, hover identity, gene query, whole-well points; columns `tile`, `site`, `i_0`, `j_0`, `i_1`, `j_1`, `cell_barcode_0`, `gene_symbol_0`, `distance` | images only, no matches (a warning names the likely `PLATE` mix-up) |
| `merge/parquets/N/<row>/<col>/positions_placement.parquet` | SBS cycles registered onto the phenotype tile; whole-well point placement (brieflow's `positions` merge) | SBS shown unregistered; no whole-well points |
| `merge/images/N/<row>/<col>/phenotype_well.zarr` | whole-well mode (the positions-rendered mosaic) | no whole-well mode |
| `preprocess/metadata/phenotype/N/<row>/<col>/combined_metadata.parquet` | phenotype channel names | set `PHE_CHANNEL_LABELS` instead |
| `labels/zarr.json` under each field | ngio's label listing | handled: the viewer reads the label folders directly; `backfill_labels_index.py` can write the index |

Plates with or without OME plate and well metadata both work: the viewer uses the indexed plate when it exists and lists the field folders when it does not. Channel and cycle counts are read from the data.

## Runs it was tested against

Two brieflow runs, one of them on brieflow 1.5.0, cover both storage modes and both plate layouts:

- a **GCS bucket** with no plate or well metadata (field-level image groups only) and no labels group index (handled), with placement and a well mosaic present;
- a **cluster file system (GPFS)** with OME 0.5 plate and well metadata, channel names from `PHE_CHANNEL_LABELS` (its acquisition file names carry only color names), a merge table of several hundred GB with row groups sorted by tile, and placement plus a whole-well mosaic rendered at 4x down-sampling.

Other brieflow versions that write the same paths and columns should work; run the preflight below before relying on one, and report what it says if it fails.

## Check your run before the first launch

`check_dataset.py` (in the image at `/workspace/check_dataset.py`) enforces this contract. It reads the same settings the viewer reads, opens one phenotype tile, the SBS site matched to it and the merge table, and prints one line per check: `PASS`, `WARN` (a feature will be missing, as in the table above) or `FAIL` (something will be wrong or empty). It exits 1 on any `FAIL`.

- **GCP** — `PREFLIGHT=1 bash run-napari-gcp.sh` runs it inside the image and does not start the viewer on a `FAIL` ([GCP quickstart](quickstart_gce.md))
- **SLURM** — `singularity exec ... python3 /workspace/check_dataset.py` in an interactive job ([HPC quickstart](quickstart_hpc.md))
- `--tile <n>` checks a tile that has matched cells; tile 0 is often an edge tile with none

It catches, among others: fields that are not `(t, c, z, y, x)` or have z planes; an SBS base count different from `SBS_BASE_ORDER`; channel names whose count differs from the channel axis, or that are generic (`c0`, `c1`, ...) or color names; labels of another shape or a non-integer type; a merge table missing columns, whose tile or site numbers are not fields of the store (a `PLATE` mix-up), whose cell centroids fall outside the tile or off the cell they name (an `i`/`j` swap is called out), or a large table whose row groups are not sorted by tile (slow per-tile reads); a placement with the wrong tile size or a missing modality.
