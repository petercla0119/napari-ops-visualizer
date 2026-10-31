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
1. Launch the viewer (Cheaha: `~/napari-dev.sh`; GCP VM: open the browser viewer URL; local: `python3 sync_viewer.py`)
2. Open well / field `...`
3. Click / interact with `...`
4. See error

**Expected behavior**
A clear and concise description of what you expected to happen.

**Screenshots / traceback**
If applicable, add screenshots or the Python traceback (Cheaha: `napari_dev_<jobid>.log`; GCP VM: container log via `docker logs`).

**Environment:**
 - Where: [Cheaha dev-box container / GCP VM browser viewer / local]
 - Data path (`BRIEFLOW_OUTPUT`) + `WELL`: [e.g. big1 default, A/1]
 - ngio / napari / zarr versions: [e.g. ngio 0.5.12, napari 0.7.2.dev, zarr 3.1.6]
 - napari-ops-visualizer commit: [`git rev-parse --short HEAD`]

**Additional context**
Add any other context about the problem here.
