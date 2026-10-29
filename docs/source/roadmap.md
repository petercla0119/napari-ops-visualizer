# Roadmap

What is open against the documented commit, and what the original README promised that is still outstanding.

## Open issues

- [#59](https://github.com/petercla0119/napari-ops-visualizer/issues/59) Gene navigation: add a `Previous` button and rename `Next hit ▶` to `Next`.
- [#58](https://github.com/petercla0119/napari-ops-visualizer/issues/58) napari 0.9 `viewer.camera is deprecated` warning pops up on every camera jump (Next hit, click-to-jump, whole-well). Eight `viewer.camera` uses to move to `viewer.scene.camera`.
- [#55](https://github.com/petercla0119/napari-ops-visualizer/issues/55) Segmentation masks: toggle between filled overlay and outline (contour). A one-checkbox change in the mask toggle.
- [#54](https://github.com/petercla0119/napari-ops-visualizer/issues/54) Setting for which layers a Field Navigator toggle shows by default. `Show masks` currently adds three visible layers and hides the image.
- [#53](https://github.com/petercla0119/napari-ops-visualizer/issues/53) Field Navigator channel names from the brieflow config (biological marker), not a hardcoded launcher list. Today the names come from `PHE_CHANNEL_LABELS` in the launcher.
- [#51](https://github.com/petercla0119/napari-ops-visualizer/issues/51) Contrast slider is dead after toggling `Show channel overlay`; the layer-controls panel stays on a stale layer. Fixed in [#52](https://github.com/petercla0119/napari-ops-visualizer/pull/52), not yet merged or deployed.
- [#34](https://github.com/petercla0119/napari-ops-visualizer/issues/34) Overlay multiple phenotype channels as separate layers in whole-well mode, and raise the tile-mode cap. The tile half shipped as the cap of 8; the whole-well half waits on brieflow's `render_well` rendering the full marker list.
- [#29](https://github.com/petercla0119/napari-ops-visualizer/issues/29) Per-cell SBS cycle montage viewer to verify nucleotide calls. Spec questions are posted on the issue and unanswered.

## From the old README

The pre-docs README carried a four-item "Next" list. Status at the documented commit:

- **Fix SBS axis semantics.** Still open. The OME metadata labels the size-5 axis `z` and the size-13 axis `c`; the viewer treats the store as it is written and shows the `c` axis on the slider. Which axis is cycle and which is channel has not been confirmed against the acquisition.
- **Well selector in the UI.** Still open. The well is chosen at launch with `WELL`.
- **Barcode-call annotations per cell.** Partly done. Hover identity on the `PHE cells` mask and on whole-well points shows the barcode and gene; there is no persistent per-cell text layer. The per-cell cycle montage in [#29](https://github.com/petercla0119/napari-ops-visualizer/issues/29) is the fuller version.
- **Package as a proper napari plugin.** Still open. The viewer is a script launched inside a purpose-built container.

## Not planned in this repository

- Hosting these docs. The `.readthedocs.yaml` is in place; the repository is private, so a hosting decision is pending.
- Re-verifying the Cheaha path at the documented commit (chapter 2 explains the gap).
