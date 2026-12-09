# Upgrade and rollback

Each release is one image tag, `ghcr.io/petercla0119/napari-ops-visualizer:vX.Y.Z`. Nothing updates by itself: you move to a newer release when you choose, and you go back by pointing at the old tag again. Read the [changelog](https://github.com/petercla0119/napari-ops-visualizer/blob/gcp-vm/CHANGELOG.md) or the [release notes](https://github.com/petercla0119/napari-ops-visualizer/releases) first.

`:latest` also exists and follows the newest full release, but pin a version in your config: a relaunch then never changes what you run behind your back, and a bug report can name the release.

## Which release is running

- **Log** — the viewer's first line is `napari-ops-visualizer <version>`
  - GCP: `docker logs napari-viewer 2>&1 | grep -m1 napari-ops-visualizer`
  - SLURM: the job log `napari_dev_<jobid>.log`; the connect file repeats it
- **Window title** — `brieflow sync viewer <version>`, at the top of the napari window in the browser
- **Image label** — `docker inspect --format '{{ index .Config.Labels "org.opencontainers.image.version" }}' <image>`

## GCP VM (Docker)

Upgrade: pull the new tag, move the launcher checkout to the same release, point the config at the new tag, relaunch.

```bash
docker pull ghcr.io/petercla0119/napari-ops-visualizer:v0.2.0
cd ~/napari-ops && git fetch --depth 1 origin tag v0.2.0 && git checkout -q v0.2.0
sed -i 's|^IMAGE=.*|IMAGE=ghcr.io/petercla0119/napari-ops-visualizer:v0.2.0|' ~/.config/napari-ops/viewer.env
PREFLIGHT=1 bash run-napari-gcp.sh
```

The launcher replaces the running container; your config, style presets (`~/napari-presets`) and caches stay. The old image stays on the VM until you remove it, so rollback is immediate:

```bash
cd ~/napari-ops && git checkout -q v0.1.0
sed -i 's|^IMAGE=.*|IMAGE=ghcr.io/petercla0119/napari-ops-visualizer:v0.1.0|' ~/.config/napari-ops/viewer.env
bash run-napari-gcp.sh
```

To try a release without changing the config, set it for one launch: `IMAGE=ghcr.io/petercla0119/napari-ops-visualizer:v0.2.0 bash run-napari-gcp.sh`. Free disk later with `docker image rm <old tag>`.

## SLURM cluster (Apptainer or Singularity)

Upgrade: pull the new tag to a new file next to the old one (on a compute node, as in the [HPC quickstart](quickstart_hpc.md)), refresh the launcher from the same release, point `NAPARI_SIF` at the new file, and submit again.

```bash
cd <data dir>/napari-ops
apptainer pull napari-ops-visualizer_v0.2.0.sif docker://ghcr.io/petercla0119/napari-ops-visualizer:v0.2.0
curl -fsSLo run-napari-dev.sh https://raw.githubusercontent.com/petercla0119/napari-ops-visualizer/v0.2.0/run-napari-dev.sh
sed -i 's|^NAPARI_SIF=.*|NAPARI_SIF=<data dir>/napari-ops/napari-ops-visualizer_v0.2.0.sif|' ~/.config/napari-ops/viewer.env
```

Then `scancel` the running job and `sbatch run-napari-dev.sh`. Re-apply any edits you made to the `#SBATCH` lines, or pass them on the `sbatch` command line instead so a refreshed script needs none.

Rollback: point `NAPARI_SIF` at the old `.sif` (and take `run-napari-dev.sh` from the old release) and submit again. Delete an old `.sif` only once you no longer need it.

## Between releases

A release that changes or removes a configuration key lists it in its changelog entry under *Changed* or *Removed*. Running `check_dataset.py` (GCP: `PREFLIGHT=1`) after an upgrade confirms the new release still accepts your data.
