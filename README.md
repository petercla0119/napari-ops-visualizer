# napari-ops-visualizer

> **Active development and documentation live on the [`gcp-vm`](https://github.com/petercla0119/napari-ops-visualizer/tree/gcp-vm) branch**, which is what runs on the `napari-viewer` VM. Start at [`docs/source/index.md`](https://github.com/petercla0119/napari-ops-visualizer/blob/gcp-vm/docs/source/index.md) there. This `main` branch is the original Cheaha-era viewer and is not updated.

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

Working: synchronized SBS + phenotype field viewer with label overlay, verified
end-to-end on Cheaha.

Next:
- [ ] Fix SBS axis semantics — the OME metadata labels the size-5 axis `z`, but it
  is not physical z (likely imaging channels; the size-13 `c` axis is likely SBS
  cycles). Confirm and correct the channel handling.
- [ ] Well selector in the UI
- [ ] Barcode-call annotations per cell
- [ ] Package as a proper napari plugin
