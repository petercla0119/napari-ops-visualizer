# napari-ops-visualizer documentation

A napari viewer for exploring [brieflow](https://github.com/cheeseman-lab/brieflow) optical pooled screen (OPS) output. It reads the phenotype and SBS OME-Zarr stores and the merge tables that brieflow writes, and never writes back to them. One napari window runs inside a container and is served to your browser through xpra.

Built from: {{ release }}

Content verified against commit {{ documented_commit }}

The two lines differ once the branch moves past the verified commit; that is expected, and the second line is bumped by hand only after the GUI chapter has been re-checked.

:::{warning}
**Internal runbook.** These pages use the lab's real identifiers so commands can be pasted as-is. Before publishing anywhere public, scrub: Cheaha paths under `/data/project/pmigroup/...` and `/data/user/cspeters/...`; the user name `cspeters`; the bucket `gs://broad-brieflow-output-us-c1`; the GCP project `uab-pmi-bdf` and zone `us-central1-c`; the VM name `napari-viewer`.
:::

```{toctree}
:maxdepth: 2
:caption: Contents:

0.viewer_brieflow
1.data_inputs
2.installation_deployment
3.running_the_viewer
4.using_the_gui
5.development
settings_glossary
troubleshooting
roadmap
```
