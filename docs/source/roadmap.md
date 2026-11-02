# Roadmap

What is open against the documented commit, and what the original README promised that is still outstanding.

## Open issues

Viewer-side, in the order they are queued:

- [#115](https://github.com/petercla0119/napari-ops-visualizer/issues/115) Multi-site `Show SBS cycles` is still one image and one points layer per site; the plan is one points layer per tile, the site lookup from the in-memory table and the secondary sites built after the first paint.
- [#112](https://github.com/petercla0119/napari-ops-visualizer/issues/112) The real-zarr fixture tests fail in a full-suite run (import order of the fixture path, one stale 3-D assertion).
- [#91](https://github.com/petercla0119/napari-ops-visualizer/issues/91) `Lock channel style` does not cover the base `PHE [tile N]` layer; then [#116](https://github.com/petercla0119/napari-ops-visualizer/issues/116) and [#117](https://github.com/petercla0119/napari-ops-visualizer/issues/117), saving and importing colormap, contrast and gamma settings.
- [#99](https://github.com/petercla0119/napari-ops-visualizer/issues/99) Re-measure the whole-well point budget under xpra; [#95](https://github.com/petercla0119/napari-ops-visualizer/issues/95) profile the per-layer Qt controls build, the largest share of a field load. [#93](https://github.com/petercla0119/napari-ops-visualizer/issues/93) tracks the performance work.
- [#53](https://github.com/petercla0119/napari-ops-visualizer/issues/53) Channel names from the brieflow config (biological marker) instead of the launcher's `PHE_CHANNEL_LABELS`.
- [#92](https://github.com/petercla0119/napari-ops-visualizer/issues/92) Multi-plate and multi-well navigation without a restart.

Waiting on brieflow's well renderer (fork issue [brieflow #95](https://github.com/petercla0119/brieflow/issues/95)): [#94](https://github.com/petercla0119/napari-ops-visualizer/issues/94) choosing any marker in whole-well mode (the picker half shipped), [#102](https://github.com/petercla0119/napari-ops-visualizer/issues/102) the stacked sliders in whole-well mode, [#34](https://github.com/petercla0119/napari-ops-visualizer/issues/34) several markers as separate layers on the mosaic.

Waiting on data or a spec: [#75](https://github.com/petercla0119/napari-ops-visualizer/issues/75) a tile whose second SBS site was rejected by brieflow's alignment (brieflow fork #94); [#29](https://github.com/petercla0119/napari-ops-visualizer/issues/29) the per-cell SBS cycle montage, whose spec questions are posted on the issue.

## From the old README

The pre-docs README carried a four-item "Next" list. Status at the documented commit:

- **Fix SBS axis semantics.** Done. The acquisition metadata confirmed the size-5 axis is the base channel (DAPI, G, T, A, C) and the other the cycle; the viewer shows both as labelled sliders.
- **Well selector in the UI.** Still open ([#92](https://github.com/petercla0119/napari-ops-visualizer/issues/92)). The well is chosen at launch with `WELL`.
- **Barcode-call annotations per cell.** Partly done. Hover identity on the `PHE cells` mask and on whole-well points shows the barcode and gene; there is no persistent per-cell text layer. The per-cell cycle montage in [#29](https://github.com/petercla0119/napari-ops-visualizer/issues/29) is the fuller version.
- **Package as a proper napari plugin.** Still open. The viewer is a script launched inside a purpose-built container.

## Not planned in this repository

- Hosting these docs. The `.readthedocs.yaml` is in place; the repository is private, so a hosting decision is pending.
- Re-verifying the Cheaha path at the documented commit (chapter 2 explains the gap).
