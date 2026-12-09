---
name: Bug report
about: Create a report to help us improve
title: "[BUG] Issue Title"
labels: bug
assignees: ''

---

**Describe the bug**
A clear and concise description of what the bug is.

**To Reproduce**
Steps to reproduce the behavior:
1. Launch the viewer (HPC: `sbatch run-napari-dev.sh`; GCP VM: `bash run-napari-gcp.sh`; local: `python3 sync_viewer.py`)
2. Open well / field `...`
3. Click / interact with `...`
4. See error

**Expected behavior**
A clear and concise description of what you expected to happen.

**Screenshots / traceback**
If applicable, add screenshots or the Python traceback (HPC: the SLURM job log, e.g. `napari_dev_<jobid>.log`; GCP VM: `docker logs <container>`).

**Environment:**
 - Viewer version: [first line of the log, `napari-ops-visualizer <version>`, or the window title]
 - Platform: [GCE VM / Cheaha / Biowulf / other HPC (name it) / local]
 - brieflow version that wrote the data: [e.g. 1.5.0]
 - Data path (`BRIEFLOW_OUTPUT`), `PLATE`, `WELL`, `DATASET`: [e.g. gs://<bucket>/<run>/brieflow_output, 4, A/1]
 - ngio / napari / zarr versions, if known: [e.g. ngio 1.1.0, napari 0.9.1, zarr 3.1.6]

**Additional context**
Add any other context about the problem here.
