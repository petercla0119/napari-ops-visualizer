"""
Synchronized SBS+Phenotype viewer for brieflow output.

Loads a selected field (tile) from both SBS and phenotype aligned zarrs
into a single napari viewer. Field navigation via prev/next buttons.

Runs against the napari-xpra dev container on Cheaha (ngio 0.5.12).

Usage:
    python sync_viewer.py
Env overrides (optional):
    BRIEFLOW_OUTPUT   path to the brieflow_output dir
    WELL              well id as "row/col" (default "A/1")
"""

import os
from pathlib import Path

import napari
import ngio
from magicgui.widgets import ComboBox, Container, Label, PushButton

# ── paths ──────────────────────────────────────────────────────────────────────
# ponytail: env-overridable default instead of a config framework — YAGNI until a
# second dataset actually needs it.
BASE = Path(os.environ.get(
    "BRIEFLOW_OUTPUT",
    "/data/project/pmigroup/claire-ops/analysis/big1_analysis/1.5.0/"
    "test-brieflow-analysis/analysis/brieflow_output",
))
SBS_ZARR = BASE / "sbs/aligned_1.zarr"
PHE_ZARR = BASE / "phenotype/aligned_1.zarr"
WELL = os.environ.get("WELL", "A/1")


# ── open plates ───────────────────────────────────────────────────────────────
def _open_well(zarr_path: Path, well_id: str):
    row, col = well_id.split("/")
    plate = ngio.open_ome_zarr_plate(str(zarr_path), mode="r")
    return plate.get_well(row, col)


def _field_paths(well) -> list[str]:
    """Sorted list of field paths in the well."""
    return sorted(well.paths(), key=lambda p: int(p))


# ── layer loading ─────────────────────────────────────────────────────────────
_PALETTE = ["blue", "green", "red", "magenta", "yellow", "cyan", "orange", "purple"]


def _colors(n: int) -> list[str]:
    """A colormap per channel, cycling the palette (phenotype has 16 channels)."""
    return [_PALETTE[i % len(_PALETTE)] for i in range(n)]


def _add_store(viewer, well, field: str, tag: str):
    """Add one store's channels for `field` as an additive multichannel stack."""
    container = well.get_image(field)          # OmeZarrContainer for this field
    img = container.get_image()                # highest-res level ('0')
    data = img.get_array()[0, :, 0, :, :]      # (t,c,z,y,x) → (c,y,x): drop t, z=0
    viewer.add_image(
        data,
        name=f"{tag} [{field}]",
        channel_axis=0,
        colormap=_colors(data.shape[0]),
        blending="additive",
        visible=True,
    )
    return container


def _load_field(viewer: napari.Viewer, sbs_well, phe_well, field: str):
    """Clear layers and load both datasets (+ any phenotype labels) for `field`."""
    viewer.layers.clear()

    for well, tag in ((sbs_well, "SBS"), (phe_well, "PHE")):
        try:
            container = _add_store(viewer, well, field, tag)
        except Exception as e:
            print(f"{tag} load failed for field {field}: {e}")
            continue
        # Overlay any segmentation labels this store carries. On big1 the SBS
        # store holds cells+nuclei; phenotype holds none — so try both.
        try:
            for lbl_name in container.list_labels():
                lbl = container.get_label(name=lbl_name).get_array().squeeze()
                while lbl.ndim > 2:  # drop leading t/c/z until 2D (y, x)
                    lbl = lbl[0]
                viewer.add_labels(lbl, name=f"{tag} {lbl_name} [{field}]")
        except Exception as e:
            print(f"{tag} label load failed for field {field}: {e}")

    viewer.reset_view()
    print(f"Loaded field {field}")


# ── widget ────────────────────────────────────────────────────────────────────
class FieldNavigator(Container):
    def __init__(self, viewer: napari.Viewer, sbs_well, phe_well, fields: list[str]):
        self._viewer = viewer
        self._sbs = sbs_well
        self._phe = phe_well
        self._fields = fields
        self._idx = 0

        self._status = Label(value=f"Field: {fields[0]}  (1/{len(fields)})")
        self._picker = ComboBox(label="Field", choices=fields, value=fields[0])
        self._prev = PushButton(text="◀ Prev")
        self._next = PushButton(text="Next ▶")
        self._load = PushButton(text="Load")

        self._prev.clicked.connect(self._go_prev)
        self._next.clicked.connect(self._go_next)
        self._load.clicked.connect(self._go_load)
        self._picker.changed.connect(self._on_pick)

        super().__init__(
            widgets=[self._status, self._picker, self._prev, self._next, self._load],
            label="Field Navigator",
        )

        # load first field on start
        self._go_load()

    def _on_pick(self, value):
        self._idx = self._fields.index(value)
        self._update_status()

    def _update_status(self):
        f = self._fields[self._idx]
        self._status.value = f"Field: {f}  ({self._idx + 1}/{len(self._fields)})"
        self._picker.value = f

    def _go_prev(self):
        self._idx = (self._idx - 1) % len(self._fields)
        self._update_status()

    def _go_next(self):
        self._idx = (self._idx + 1) % len(self._fields)
        self._update_status()

    def _go_load(self):
        _load_field(self._viewer, self._sbs, self._phe, self._fields[self._idx])


# ── main ──────────────────────────────────────────────────────────────────────
if __name__ == "__main__":
    print("Opening plates...")
    sbs_well = _open_well(SBS_ZARR, WELL)
    phe_well = _open_well(PHE_ZARR, WELL)

    fields = _field_paths(sbs_well)
    print(f"Found {len(fields)} SBS fields (showing first): {fields[:5]}")

    viewer = napari.Viewer(title="brieflow sync viewer")
    nav = FieldNavigator(viewer, sbs_well, phe_well, fields)
    viewer.window.add_dock_widget(nav, area="right", name="Field Navigator")

    napari.run()
