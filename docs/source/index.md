# napari-ops-visualizer documentation

A napari viewer for exploring [brieflow](https://github.com/cheeseman-lab/brieflow) optical pooled screen (OPS) output. It reads the phenotype and SBS OME-Zarr stores and the merge tables that brieflow writes, and never writes back to them. One napari window runs inside a container and is served to your browser through xpra.

## Get started

Each release is one container image, `ghcr.io/petercla0119/napari-ops-visualizer:vX.Y.Z`, that runs under Docker and under Apptainer / Singularity. Pick where your brieflow output lives:

- **In a Google Cloud bucket** → [Quickstart: GCP Compute Engine](quickstart_gce.md)
- **On a SLURM cluster** (Cheaha, Biowulf, others) → [Quickstart: SLURM cluster](quickstart_hpc.md)

Before the first launch, check that your run has what the viewer reads: [Supported brieflow outputs](supported_brieflow_outputs.md). To move between releases: [Upgrade and rollback](upgrade_rollback.md). What changed in each release: the [changelog](https://github.com/petercla0119/napari-ops-visualizer/blob/gcp-vm/CHANGELOG.md) and the [release notes](https://github.com/petercla0119/napari-ops-visualizer/releases).

```{toctree}
:maxdepth: 2
:caption: Get started

quickstart_gce
quickstart_hpc
supported_brieflow_outputs
upgrade_rollback
```

## Reference and maintainer guide

The chapters below explain the data contract, the GUI and the code. Chapters 2 and 3 also record how the original lab deployment is built and run (its GCP VM and Cheaha dev box); outside users can skip those parts.

Built from: {{ release }}

Content verified against commit {{ documented_commit }}

The two lines differ once the branch moves past the verified commit; that is expected, and the second line is bumped by hand only after the GUI chapter has been re-checked.

:::{warning}
**Maintainer runbook.** Chapters 2 and 3 use the original deployment's real identifiers so its maintainers can paste commands as-is; the Get started pages use placeholders instead. The launchers and the viewer carry no site defaults; site values live in each machine's `~/.config/napari-ops/viewer.env` (chapter 2, Configuration). Identifiers named in these pages: the Cheaha group path `/data/project/pmigroup`; the bucket `gs://broad-brieflow-output-us-c1`; the GCP project `uab-pmi-bdf` and zone `us-central1-c`; the VM name `napari-viewer`.
:::

```{toctree}
:maxdepth: 2
:caption: Reference and maintainer guide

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
