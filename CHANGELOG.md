# Changelog

All notable changes to napari-ops-visualizer are listed here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and releases use
[semantic versioning](https://semver.org/). Each release is published as the image
`ghcr.io/petercla0119/napari-ops-visualizer:vX.Y.Z`; the GitHub Release for each tag
also lists every merged pull request.

## [Unreleased]

### Added

- `add_pyramids.py`: adds OME-Zarr pyramid levels 1-4 to single-level brieflow aligned fields in place, never rewriting level 0; snapshot / compare / rollback subcommands ([#198](https://github.com/petercla0119/napari-ops-visualizer/issues/198))
- `Show PHE common area`: an opt-in outline of the part of the tile where every phenotype
  channel has data, for multi-round phenotype stores whose aligned rounds carry zero-filled
  borders ([#200](https://github.com/petercla0119/napari-ops-visualizer/issues/200))

### Fixed

- `run-napari-dev.sh` starts the viewer with `python3 -X faulthandler`, as the GCP launcher
  does, so a native crash leaves the Python stack in the job log ([#219](https://github.com/petercla0119/napari-ops-visualizer/issues/219))

## [0.1.0] - 2026-12-09

First public release: a napari viewer for brieflow optical pooled screen output,
shipped as one container image for Docker (GCP Compute Engine) and Apptainer /
Singularity (SLURM clusters).

### Added

- **Viewer**
  - Phenotype and SBS fields side by side with synchronized per-field navigation, in a
    napari window served to the browser through xpra
  - Field Navigator dock: field list with match counts, plate and well switching without
    a relaunch, gene query with previous / next hit, display toggles
  - Matched cells from the merge table: gene overlay, and hover identity (primary barcode
    call and gene) on masks and points
  - Segmentation masks for phenotype and SBS, filled or outlined
  - Channel picker with marker names from brieflow's acquisition metadata; channel style
    lock across fields; style presets exported and imported as JSON
  - SBS cycles registered onto the phenotype tile through brieflow's positions placement,
    with per-base layers and a cycle slider
  - Whole-well mode: the positions-rendered well mosaic with matched cells at well scale
  - Multiscale images loaded lazily as you zoom
- **Data access**
  - Reads from a `gs://` bucket or a file system path; plates with or without OME plate
    metadata; label folders without a group index (`backfill_labels_index.py` writes one)
  - `check_dataset.py` preflight for a new run (`PREFLIGHT=1` in the GCP launcher)
- **Running it**
  - Portable configuration: `~/.config/napari-ops/viewer.env` plus named dataset profiles
    (`DATASET=<name>`), template in `datasets/example.env`; no site defaults in the code
  - Launchers for Docker (`run-napari-gcp.sh`) and SLURM with Apptainer / Singularity
    (`run-napari-dev.sh`), with thread caps and opt-in xpra password and loopback binding
  - A container that restarts itself after a renderer crash
  - The release version in the first log line and the window title
- **Distribution**
  - Pinned image: base image by digest and every Python package at an exact version
  - Image on GHCR and a GitHub Release built by Actions from a version tag; tests run in
    the built image on every pull request
  - User documentation on GitHub Pages: GCP and HPC quickstarts, upgrade and rollback,
    supported brieflow outputs
  - MIT license

[Unreleased]: https://github.com/petercla0119/napari-ops-visualizer/compare/v0.1.0...HEAD
[0.1.0]: https://github.com/petercla0119/napari-ops-visualizer/releases/tag/v0.1.0
