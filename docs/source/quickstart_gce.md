# Quickstart: GCP Compute Engine (Docker)

Run a released viewer image on a Compute Engine VM in your own Google Cloud project, reading brieflow output from your own bucket, and open it in your browser through an IAP tunnel. Nothing is built: the image comes from the GitHub Container Registry.

The commands use release `v0.1.0`; replace it with the release you want (see the [releases page](https://github.com/petercla0119/napari-ops-visualizer/releases) and the [changelog](https://github.com/petercla0119/napari-ops-visualizer/blob/gcp-vm/CHANGELOG.md)). Values in `<angle brackets>` are yours to fill in.

## What you need

- A Google Cloud project where you can create a VM and a service account, and the `gcloud` CLI on your laptop
- brieflow output in a GCS bucket (or on the VM's disk), laid out as described in [Supported brieflow outputs](supported_brieflow_outputs.md)
- Chrome on your laptop (the tested browser)

## 1. Service account with read access to the bucket

The viewer reads the bucket with the VM's attached service account; there is no key file.

```bash
gcloud iam service-accounts create napari-viewer --project=<project> \
    --display-name="napari-ops-visualizer (read-only bucket access)"
gcloud storage buckets add-iam-policy-binding gs://<your-bucket> \
    --member=serviceAccount:napari-viewer@<project>.iam.gserviceaccount.com \
    --role=roles/storage.objectViewer
```

`roles/storage.objectViewer` is read-only; the viewer never writes to the bucket. Put the VM in the bucket's region, so reads do not cross regions.

## 2. Create the VM

`e2-standard-8` (8 vCPU, 32 GB) is the tested size. There is no GPU: napari renders through software GL inside the container. 100 GB of disk leaves room for the image and its caches.

```bash
gcloud compute instances create napari-viewer \
    --project=<project> --zone=<zone> \
    --machine-type=e2-standard-8 \
    --image-family=ubuntu-2404-lts-amd64 --image-project=ubuntu-os-cloud \
    --boot-disk-size=100GB \
    --service-account=napari-viewer@<project>.iam.gserviceaccount.com \
    --scopes=cloud-platform \
    --no-address
```

`--no-address` gives the VM no public IP; you reach it through Identity-Aware Proxy (IAP) only. Allow IAP's SSH range once per network, if no rule does yet:

```bash
gcloud compute firewall-rules create allow-iap-ssh --project=<project> --network=default \
    --direction=INGRESS --action=allow --rules=tcp:22 --source-ranges=35.235.240.0/20
```

## 3. Install Docker and pull the image

SSH in through IAP:

```bash
gcloud compute ssh napari-viewer --project=<project> --zone=<zone> --tunnel-through-iap
```

On the VM:

```bash
curl -fsSL https://get.docker.com | sudo sh
sudo usermod -aG docker "$USER"
exit
```

Log in again (same `gcloud compute ssh` command) so the `docker` group applies, then pull the image and fetch the launcher from the same release:

```bash
docker pull ghcr.io/petercla0119/napari-ops-visualizer:v0.1.0
git clone --depth 1 --branch v0.1.0 https://github.com/petercla0119/napari-ops-visualizer.git ~/napari-ops
```

The launcher (`run-napari-gcp.sh`) and the config template (`datasets/example.env`) come from the clone; the viewer itself runs from the image.

## 4. Write your config file

The launcher reads `~/.config/napari-ops/viewer.env`. `~/napari-ops/datasets/example.env` lists every key with a comment; the minimum is:

```bash
mkdir -p ~/.config/napari-ops
cat > ~/.config/napari-ops/viewer.env <<'EOF'
BRIEFLOW_OUTPUT=gs://<your-bucket>/<run>/brieflow_output
PLATE=1
WELL=A/1
IMAGE=ghcr.io/petercla0119/napari-ops-visualizer:v0.1.0
# only used to print the tunnel command:
PROJECT=<project>
ZONE=<zone>
VM=napari-viewer
EOF
```

- `BRIEFLOW_OUTPUT` is the brieflow output root; `gs://` reads the bucket, a plain path reads the VM's disk (mounted read-only into the container).
- `PLATE` and `WELL` are what opens first; both can be switched later in the viewer.
- A variable set on the command line wins over the file: `PLATE=3 bash run-napari-gcp.sh`.
- Several datasets: put each in `~/.config/napari-ops/datasets/<name>.env` and launch with `DATASET=<name>` (chapter 2, [Configuration](2.installation_deployment.md#configuration)).

## 5. Check the dataset, then launch

```bash
cd ~/napari-ops && PREFLIGHT=1 bash run-napari-gcp.sh
```

With `PREFLIGHT=1` the launcher first runs `check_dataset.py` inside the image against your config: it opens one phenotype tile, the SBS site matched to it and the merge table, and prints `PASS`, `WARN` or `FAIL` per check. A `FAIL` stops the launch before any container starts; `WARN` lines name a feature that will be missing (for example whole-well mode without a well mosaic). What each check means is on [Supported brieflow outputs](supported_brieflow_outputs.md). `PREFLIGHT_TILE=<n>` picks the tile to check.

The launcher then starts the container `napari-viewer`, published on `127.0.0.1:9877` of the VM only, with `--restart unless-stopped`. Use `bash run-napari-gcp.sh`, not `./run-napari-gcp.sh` (the file has no executable bit). Startup takes about 80 seconds; follow it with

```bash
docker logs -f napari-viewer 2>&1 | grep -E 'napari-ops-visualizer|Channels:|Found|Loaded|WARNING'
```

and wait for `napari-ops-visualizer v0.1.0`, `Found <n> phenotype fields` and `Loaded field 0`.

## 6. Tunnel and browser

On your laptop, in a separate terminal (the launcher prints this command with your values filled in):

```bash
gcloud compute ssh napari-viewer --project=<project> --zone=<zone> \
    --tunnel-through-iap -- -N -L 9877:localhost:9877
```

It prints nothing and keeps running; that is the tunnel. Open **http://localhost:9877** in Chrome. The napari window appears with the Field Navigator docked on the right; [chapter 4](4.using_the_gui.md) explains the controls.

## Day to day

- **Reload the tab** freely; the session survives a disconnect.
- **Relaunch** with `cd ~/napari-ops && bash run-napari-gcp.sh` (it replaces the running container), for example after editing the config.
- **Stop the viewer** with `docker rm -f napari-viewer`.
- **Stop billing** when you are done: `Ctrl-C` the tunnel, then `gcloud compute instances stop napari-viewer --project=<project> --zone=<zone>`. A stopped VM bills only its disk; the container comes back by itself when the VM starts again.
- **Upgrade** to a newer release: [Upgrade and rollback](upgrade_rollback.md).
- Problems: [Troubleshooting](troubleshooting.md), then the [issue tracker](https://github.com/petercla0119/napari-ops-visualizer/issues) (the bug template asks for the version line from the log).
