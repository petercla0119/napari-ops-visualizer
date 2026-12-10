# napari-ops-visualizer

A napari viewer for exploring [brieflow](https://github.com/cheeseman-lab/brieflow) OPS
(optical pooled screen) pipeline outputs — loads SBS and phenotype OME-Zarr stores
side-by-side with synchronized per-field (tile) navigation.

## Quickstart

Each release is one container image, `ghcr.io/petercla0119/napari-ops-visualizer:vX.Y.Z`,
for Docker and for Apptainer / Singularity. To run it on your own brieflow output:

- **GCP Compute Engine (Docker)** — [GCP quickstart](https://petercla0119.github.io/napari-ops-visualizer/quickstart_gce.html)
- **SLURM cluster (Apptainer / Singularity)** — [HPC quickstart](https://petercla0119.github.io/napari-ops-visualizer/quickstart_hpc.html)
- **Before the first launch** — [supported brieflow outputs](https://petercla0119.github.io/napari-ops-visualizer/supported_brieflow_outputs.html) and the `check_dataset.py` preflight
- **Upgrading** — [upgrade and rollback](https://petercla0119.github.io/napari-ops-visualizer/upgrade_rollback.html); changes per release in [CHANGELOG.md](CHANGELOG.md)

## Documentation

The documentation is published at **https://petercla0119.github.io/napari-ops-visualizer/**
(built from `docs/source/` on every push to `main`). It is a Sphinx site in the same
layout as the brieflow docs. Build it locally with

```bash
uvx --from sphinx --with myst-parser --with sphinx-rtd-theme \
    sphinx-build -W --keep-going -b html docs/source docs/_build/html
```

or `make -C docs html` after `pip install -r docs/requirements.txt`, then open `docs/_build/html/index.html`.

## Contents

| File | Purpose |
|------|---------|
| `sync_viewer.py` | The viewer — phenotype and SBS fields, matched-cell gene overlay, masks with hover identity, channel picker, whole-well mode, gene query, Field Navigator dock |
| `placement.py` | Vendored reader for brieflow's `positions_placement.parquet` (tile pixels → well µm) |
| `check_dataset.py` | Preflight for a new dataset: opens one tile, one site and the merge table and reports PASS / WARN / FAIL per contract check; `PREFLIGHT=1` runs it from the GCP launcher |
| `backfill_labels_index.py` | Writes the missing `labels/zarr.json` group index under each field (dry-run by default) |
| `add_pyramids.py` | Adds OME-Zarr levels 1-4 beside level 0 of single-level aligned fields (images Gaussian, masks nearest); `snapshot` / `compare` prove level 0 untouched, `rollback` undoes it (dry-run by default) |
| `bench_well_points.py` | Benchmark for the whole-well points layer |
| `_check.py` | Headless check of the ngio data-access path (no display needed) |
| `Dockerfile.gcp` | The GCP image: napari-xpra base + zarr/GCS stack + the viewer |
| `run-napari-gcp.sh` | Docker launcher for the `napari-viewer` VM; site values come from `~/.config/napari-ops/viewer.env` |
| `run-napari-dev.sh`, `napari-dev.sh` | Cheaha SLURM batch script and its one-command wrapper (secondary, see the docs) |
| `datasets/example.env` | Template for the per-machine config `~/.config/napari-ops/viewer.env` and for dataset profiles (`~/.config/napari-ops/datasets/<name>.env`, selected with `DATASET=<name>`) |
| `constraints-gcp.txt` | Exact Python package versions for `Dockerfile.gcp`, so a rebuild reproduces the running image |
| `fixtures/` | Placement fixture and brieflow's reference values for a reference well |
| `test_*.py` | Test suite (`python -m pytest -q`, needs napari and ngio) |

Not tracked (see `.gitignore`): the `napari/` and `napari-ome-zarr-navigator/`
reference clones, the test `*.zarr` data, the `*.sif` container image, job logs, and `docs/_build/`.

## Status

Releases and what changed in each: [CHANGELOG.md](CHANGELOG.md) and the GitHub Releases page. Open work is on the docs' Roadmap page and in the issue tracker.
