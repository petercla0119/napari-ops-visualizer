# Quickstart: SLURM cluster (Apptainer or Singularity)

Run a released viewer image as an Apptainer (or Singularity) container in a SLURM job, reading brieflow output from the cluster's file system, and open it in your laptop's browser through an SSH tunnel. The image is the same one the GCP quickstart uses; Apptainer converts it to a `.sif` file once.

The commands use release `v0.1.0`; replace it with the release you want (see the [releases page](https://github.com/petercla0119/napari-ops-visualizer/releases) and the [changelog](https://github.com/petercla0119/napari-ops-visualizer/blob/gcp-vm/CHANGELOG.md)). Values in `<angle brackets>` are yours. Site notes for [Cheaha](#cheaha-uab) and [Biowulf](#biowulf-nih) are at the end.

## What you need

- A cluster account with SLURM and Apptainer or Singularity (3.5 or newer) available on compute nodes, usually through `module load`
- brieflow output readable from compute nodes, laid out as described in [Supported brieflow outputs](supported_brieflow_outputs.md)
- SSH access to the cluster from your laptop, and Chrome (the tested browser)

## 1. Pull the image on a compute node

Pulling converts the image to a `.sif` file, which takes several minutes and a few GB of temporary space. Do it in a short interactive job, not on the login node (most sites forbid it there). Keep the image and the caches under a data directory, not your home directory, which is usually small.

```bash
srun --cpus-per-task=4 --mem=8G --time=01:00:00 --pty bash     # or your site's interactive command
module load apptainer                                           # or your site's Singularity module
export NAPARI_DIR=<data dir>/napari-ops                          # e.g. /data/user/$USER/napari-ops
mkdir -p "$NAPARI_DIR" && cd "$NAPARI_DIR"
export APPTAINER_CACHEDIR=$NAPARI_DIR/.apptainer SINGULARITY_CACHEDIR=$NAPARI_DIR/.apptainer
apptainer pull napari-ops-visualizer_v0.1.0.sif docker://ghcr.io/petercla0119/napari-ops-visualizer:v0.1.0
#   Singularity:  singularity pull napari-ops-visualizer_v0.1.0.sif docker://ghcr.io/petercla0119/napari-ops-visualizer:v0.1.0
exit
```

If the pull stops with `mksquashfs: executable file not found`, the tool exists but `/usr/sbin` is not on `PATH` in the job: run `export PATH=$PATH:/usr/sbin` and pull again.

Keep the release in the file name; it makes [upgrades and rollbacks](upgrade_rollback.md) a one-line change.

## 2. Get the launcher

`run-napari-dev.sh` is the SLURM batch script that starts the container. Take it, and the config template, from the same release:

```bash
cd <data dir>/napari-ops
curl -fsSLO https://raw.githubusercontent.com/petercla0119/napari-ops-visualizer/v0.1.0/run-napari-dev.sh
curl -fsSLO https://raw.githubusercontent.com/petercla0119/napari-ops-visualizer/v0.1.0/datasets/example.env
```

Edit the `#SBATCH` lines at the top for your site (partition, time, memory), or override them on the `sbatch` command line. The defaults ask for 8 CPUs, 16 GB and 12 hours on a partition called `short`.

## 3. Write your config file

The launcher reads `~/.config/napari-ops/viewer.env` inside the job. `example.env` lists every key with a comment; a typical file:

```bash
mkdir -p ~/.config/napari-ops
cat > ~/.config/napari-ops/viewer.env <<'EOF'
# where the launcher keeps connect files and caches, and the image
NAPARI_DIR=<data dir>/napari-ops
NAPARI_SIF=<data dir>/napari-ops/napari-ops-visualizer_v0.1.0.sif
# run the viewer that ships in the image
VIEWER=/workspace/sync_viewer.py
# module(s) that put `singularity` on PATH; comma list
NAPARI_MODULES=<apptainer or singularity module>
# host paths the container must see (your data, and anything they link to); comma list
NAPARI_BINDS=<data dir>,<project data dir>
NAPARI_LOGIN_HOST=<cluster login host>
# the dataset
BRIEFLOW_OUTPUT=<project data dir>/<run>/brieflow_output
PLATE=1
WELL=A/1
EOF
```

- `NAPARI_DIR`, `NAPARI_SIF` and `BRIEFLOW_OUTPUT` are required; the job stops with a one-line error naming any that is missing.
- `VIEWER=/workspace/sync_viewer.py` runs the viewer inside the image, so the image is the only thing to upgrade. The log line and window title then show the image's release.
- Several datasets: one file each in `~/.config/napari-ops/datasets/<name>.env`, selected with `DATASET=<name>`. A variable set on the command line wins over both files.
- **Thread caps** are already in the script: `OMP_NUM_THREADS`, `MKL_NUM_THREADS`, `OPENBLAS_NUM_THREADS` and `NUMEXPR_MAX_THREADS` follow `--cpus-per-task`, so numpy does not start one thread per node core.
- The launcher sets the `SINGULARITY_*` / `SINGULARITYENV_*` variables, which Apptainer still reads (it may print a deprecation notice).

## 4. Check the dataset (optional, recommended)

`check_dataset.py` ships in the image. In an interactive job, with your config loaded:

```bash
module load apptainer
set -a; . ~/.config/napari-ops/viewer.env; set +a
singularity exec -B "$NAPARI_BINDS" "$NAPARI_SIF" python3 /workspace/check_dataset.py
```

It prints `PASS`, `WARN` or `FAIL` per check and exits 1 on any `FAIL`; [Supported brieflow outputs](supported_brieflow_outputs.md) explains them. `--tile <n>` checks a tile with matched cells.

## 5. Launch and connect

```bash
cd <data dir>/napari-ops && sbatch run-napari-dev.sh
```

When the job starts, it writes `napari_dev_connect_<jobid>.txt` in `NAPARI_DIR` (and the same text at the top of the job log `napari_dev_<jobid>.log`). It names the node, the port (default `9877`, change with `PORT=<n> sbatch ...`), and the tunnel (its laptop-side port is `LOCAL_PORT`, default `PORT`; set `LOCAL_PORT=9879` in your config file if a tunnel to another viewer already holds 9877 on your laptop) to run on your laptop; with `VIEWER=/workspace/sync_viewer.py` it says `(version from the image)`, and the release itself appears in the job log line `napari-ops-visualizer <release>` and the window title. For example

```text
ssh -L 9877:<node>:9877 <user>@<login host>
```

Run it, leave it open, and browse to **http://localhost:9877**. The first start on a node is slower while the container is read; the job log shows `Found <n> phenotype fields` and `Loaded field 0` when the viewer is ready. Stop with `scancel <jobid>`. [Chapter 4](4.using_the_gui.md) explains the controls.

## Optional: restrict who can reach the session

By default xpra listens on all of the node's interfaces with no password, so any user who can reach the compute node can open your session. Two opt-in settings, in `viewer.env` or on the command line:

- **Password.** `XPRA_PASSWORD_FILE=$HOME/.config/napari-ops/xpra-password` makes the browser ask for the password stored in that file. Create it once:

  ```bash
  umask 077; openssl rand -base64 18 > ~/.config/napari-ops/xpra-password
  ```

  The file must be visible inside the container; your home directory is, by default.
- **Loopback only.** `XPRA_BIND=127.0.0.1` listens on the node's loopback interface. The connect file then prints a jump-host tunnel to `localhost` on the node:

  ```text
  ssh -L 9877:localhost:9877 -J <user>@<login host> <user>@<node>
  ```

  This needs SSH from the login node to a compute node where you have a job, which most sites allow. Biowulf uses its own tunnel instead (below).

Use both together where the site allows it.

## Site notes

### Cheaha (UAB)

- **Runtime** — Singularity 3.5.2 only: `NAPARI_MODULES=Singularity/3.5.2-GCC-5.4.0-2.26`. There is no `apptainer` command, so pull with `singularity pull ...` in step 1 (after `module load Singularity/3.5.2-GCC-5.4.0-2.26`). The release image is built without provenance or SBOM attestations so that this old Singularity can read it.
- **Interactive job for the pull** — `srun --partition=express --cpus-per-task=4 --mem=8G --time=01:00:00 --pty bash`.
- **Node-local image** — the launcher copies the `.sif` to `/local/$USER` on the node before starting it; reading it over GPFS made napari's start take more than ten minutes. This is automatic and falls back to the shared copy with a warning.
- **Faster start: node-local temp** — put Singularity's per-job temp (which also holds xpra's runtime sockets) on the node too: `SINGULARITY_TMPDIR=/local/$USER/singtmp` and add `/local/$USER` to `NAPARI_BINDS`. Measured on a slow GPFS night: 4 min 24 s to the first field instead of 10 min 34 s. An `export SINGULARITY_TMPDIR=...` in `~/.bashrc` overrides the config file (environment wins), so set it in the shell or wrapper that runs `sbatch`.
- **Pull fix** — batch jobs may lack `/usr/sbin` on `PATH`; `export PATH=$PATH:/usr/sbin` before `singularity pull`.
- **Values** — `NAPARI_DIR=/data/user/$USER/napari-ops`, `NAPARI_BINDS=/data/user/$USER,/data/project/<group>`, `NAPARI_LOGIN_HOST=cheaha.rc.uab.edu`; the script's default partition `short` exists.
- **Tunnel** — the printed `ssh -L 9877:<node>:9877 <user>@cheaha.rc.uab.edu` works; the jump-host form also works for `XPRA_BIND=127.0.0.1`.

### Biowulf (NIH)

Not yet run on Biowulf; these steps follow the NIH HPC documentation linked below.

- **Runtime** — `NAPARI_MODULES=apptainer`; load the module without a version ("Do NOT load a specific version", [Apptainer on Biowulf](https://hpc.nih.gov/apps/apptainer.html)). Apptainer cannot run on the login node; pull and run on compute nodes only. Set `APPTAINER_CACHEDIR=/data/$USER/.apptainer`, since the default cache in your home directory fills it up (same page). The launcher calls `singularity`, the compatibility name Apptainer installs; if `command -v singularity` finds nothing after `module load apptainer`, report it on the issue tracker.
- **Pull** — in `sinteractive -c4 --mem=8g --gres=lscratch:10`, as in step 1, with `NAPARI_DIR=/data/$USER/napari-ops`.
- **Binds** — `NAPARI_BINDS=/data/$USER,<your project data>`. NIH HPC also maintains a bind list, `/usr/local/current/apptainer/app_conf/sing_binds`, which you may source instead of listing paths ([Apptainer on Biowulf](https://hpc.nih.gov/apps/apptainer.html)).
- **Connect** — Biowulf reaches web services on compute nodes through `sinteractive --tunnel`, which creates the login-node-to-compute-node leg and sets `$PORT1` ([SSH tunneling on Biowulf](https://hpc.nih.gov/docs/tunneling/)). Run the launcher inside that session, bound to localhost as the [Jupyter guide](https://hpc.nih.gov/apps/jupyter.html) does for its server, rather than with `sbatch`:

  ```bash
  sinteractive --tunnel -c8 --mem=16g --time=8:00:00
  cd /data/$USER/napari-ops
  PORT=$PORT1 XPRA_BIND=127.0.0.1 XPRA_PASSWORD_FILE=$HOME/.config/napari-ops/xpra-password bash run-napari-dev.sh
  ```

  `sinteractive` prints the laptop side, `ssh -L <PORT1>:localhost:<PORT1> biowulf.nih.gov` (`reconnect_tunnels` prints it again); then browse to `http://localhost:<PORT1>`. Ignore the tunnel lines in the connect file here. Other users can reach `localhost` ports on a shared node, so keep the password.
- **Node-local image** — Biowulf's node-local scratch is `/lscratch/$SLURM_JOB_ID` (requested with `--gres=lscratch:<GB>`), not `/local`; where `/local/$USER` cannot be created the launcher reads the `.sif` from `/data` with a warning, which makes startup slower but works.
- **Policy** — no account sharing; see the [Biowulf user guide](https://hpc.nih.gov/docs/userguide.html) for what may run on the login node.

### Other clusters

The same steps apply. Find out which module provides Apptainer or Singularity, which partition allows interactive and multi-hour jobs, how compute nodes are reached from your laptop (direct `ssh -L` through the login node, a jump host, or a site tunnel helper like Biowulf's), and whether a node-local disk exists at `/local` (the launcher uses it when it does).
