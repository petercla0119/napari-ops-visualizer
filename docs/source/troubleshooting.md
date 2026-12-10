# Troubleshooting

Symptoms first. Each entry names the cause that has actually been observed and the fix that worked. The container log is the first place to look for all of them:

```bash
gcloud compute ssh napari-viewer --project=uab-pmi-bdf --zone=us-central1-c --tunnel-through-iap \
    --command="docker logs napari-viewer 2>&1 | tail -50"
```

Two log lines are benign xpra noise and can be ignored: `ModuleNotFoundError: No module named 'xpra'` from the daemoniser, and `XError: BadMatch` / `size not found` during resize.

## Buttons seem unclickable, or clicks land in the wrong place

**Cause.** The virtual framebuffer inside the container is smaller than the browser's device-pixel viewport. xpra's remote-resize request then fails with `BadMatch`, the server stays at its own size while the client canvas is sized for the real display, and every pointer event is offset by the mismatch.

**Fix.** Raise `XPRA_XVFB_SCREEN` above your display's pixel size and relaunch. The image default, `3840x2160x24+32`, covers a Retina laptop; a 5K display needs `5120x2880x24+32`.

## Browser cannot connect, or the tunnel says connection refused after a tab reload

**Cause.** Either the IAP tunnel terminal is not running, the container is not serving yet (startup is about 80 s), or the container exited because xpra was told to exit when its client disconnected.

**Fix.** Check the tunnel terminal is still open and silent. On the VM, `curl -s -o /dev/null -w '%{http_code}\n' http://127.0.0.1:9877/` should print `200`. Confirm `XPRA_EXIT_WITH_CLIENT` is `no` (the image and launcher default); with `yes`, a reload tears the session down and the container exits.

## The page goes blank and stops responding, then comes back by itself

**Cause.** napari crashed inside the container; a Mesa `swrast_dri.so` segfault has been seen. xpra is run with `--exit-with-children=yes`, so it exits with napari and Docker's `--restart unless-stopped` restarts the container.

**Fix.** Wait about 40 seconds and reload. If it does not return: `docker exec napari-viewer pgrep -fc sync_viewer.py` (0 means dead), save `docker logs napari-viewer` somewhere, then `bash run-napari-gcp.sh`.

## The first `Show PHE masks` freezes the browser for tens of seconds

**Cause.** napari's label colormap is numba-compiled on the Qt main thread the first time a `Labels` layer is built. The container's site-packages are read-only, so without a writable `NUMBA_CACHE_DIR` numba cannot persist the compiled artifact and recompiles on every start, blocking the event loop so xpra stops repainting.

**Fix.** Both launchers already set a persistent cache: the GCP launcher mounts `$HOME/napari-cache/numba` at `/cache/numba`, the Cheaha script exports a GPFS directory. If the freeze is back, check the mount is present (`docker inspect napari-viewer | grep numba`) and that the directory is writable. With the cache warm the first mask build is about 1.4 s.

## No segmentation layers appear when `Show PHE masks` is on

**Cause.** brieflow writes the label arrays but not the `labels/zarr.json` group index, so ngio's `list_labels()` returns nothing. The viewer reads the label directories directly in that case, so this should only happen on a store whose `labels/` directory is genuinely absent, or on an older viewer build.

**Fix.** Check the log for `label load failed` or `list_labels failed`. Run `backfill_labels_index.py` in dry-run against the plate to see which fields lack the index, then with `--apply` to write it. See chapter 1.

## The SBS layers look shifted against the phenotype image

**What the viewer does.** When `Show SBS` is ticked it looks up every SBS site whose cells matched this phenotype tile in the merge table (most matches first), builds an affine from both modalities' `positions_placement.parquet` entries, and applies it to that site's image, mask and points layers. The log line `SBS site S registered onto PHE tile T: scale 3.72, shift (…) px` confirms the transform; `SBS site S shown unregistered on PHE tile T` means the placement was missing and the site is drawn untransformed, which looks like a large offset.

**How to tell which case you have.** Hover a nucleus in the SBS image and the matching cell in the phenotype image: a registered site is off by a few phenotype pixels (median 4 to 7 on plate 4 A/1), an unregistered one by hundreds. Check `PLACEMENT_PARQUET` points at the well's placement file and that the log has the `registered` line for the site.

**A residual few-pixel seam** between two SBS sites, or between an SBS site and the tile, is the placement itself (brieflow refines it per tile pair; tracked on the brieflow fork). It is not a viewer transform error.

## `SBS cells [site S]` is empty

**Cause.** brieflow's SBS segmentation can be configured to segment nuclei only, which is the usual choice because DAPI is the one reliable SBS channel. The store then carries a `cells` label group with no objects in it, the viewer still builds the layer because the group exists, and it is blank.

**Fix.** Nothing to fix. Use `SBS nuclei [site S]`; the phenotype masks are the cell-level segmentation.

## The gene overlay is empty on a field

**Cause.** Most often the field has no rows in the merge table: field 0, edge tiles outside the SBS footprint, or one of the interior tiles with zero matches. Less often the merge table itself was not readable, which the startup log reports as `WARNING: merge table unreadable ... check PLATE`.

**Fix.** Read the status line: it shows the field's PHE match count before you load it. Try fields `100`, `443`, or `913` on plate 4 A/1. If every field reports 0 and the log has the warning, the `PLATE` does not match the zarr; set it explicitly.

## Startup takes minutes on Cheaha

**Cause.** Reading the squashfs `.sif` over GPFS throttles Qt's import to about 16 MB/s, so the window can take ten minutes to appear.

**Fix.** `run-napari-dev.sh` stages the `.sif` to node-local `/local/$USER` before launch and prints `Staged container to ... (node-local)`; if the log instead says `WARN: could not stage to /local`, the node has no local scratch and the slow path is in use. Resubmit, or see the [Cheaha everyday viewer](2.installation_deployment.md#cheaha-everyday-viewer-secondary) section for the layout. This path is Cheaha-only and has not been re-run at the documented commit.
