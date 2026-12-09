"""Outline masks (issue #55): one checkbox flips every Labels layer between a
filled 50 % overlay and a 1-px contour at full opacity, and labels built later
honour the current setting. napari's `Labels.contour` is not a constructor
argument, so the style is applied right after each `add_labels`. Fake viewer,
no Qt; wiring by source inspection.

Run:
    python -m pytest -q test_mask_outline.py
"""
import inspect

import dask.array as da
import numpy as np

import sync_viewer as sv


class Labels:                      # name matters: the viewer finds mask layers by type name
    def __init__(self, name, opacity):
        self.name, self.opacity, self.contour, self.visible = name, opacity, 0, True


class _Image:
    def __init__(self, name): self.name = name


class _Viewer:
    def __init__(self):
        self.layers = [_Image("PHE [tile 443]")]

    def add_labels(self, data, **kw):
        ly = Labels(kw["name"], kw.get("opacity", 0.7)); self.layers.append(ly); return ly


class _Container:
    def list_labels(self): return ["cells", "nuclei"]
    def get_label(self, name):
        arr = np.zeros((1, 1, 1, 4, 4), "uint32")
        return type("L", (), {"get_array": lambda self, mode="numpy": arr if mode == "numpy" else da.from_array(arr)})()


def _masks(viewer): return [ly for ly in viewer.layers if type(ly).__name__ == "Labels"]


def test_default_is_filled_half_transparent(monkeypatch):
    monkeypatch.setattr(sv, "_MASK_OUTLINE", False)
    v = _Viewer(); sv._add_labels(v, _Container(), "443", "PHE")
    assert [(m.contour, m.opacity) for m in _masks(v)] == [(0, 0.5), (0, 0.5)]


def test_labels_built_while_outline_is_on_come_up_as_contours(monkeypatch):
    monkeypatch.setattr(sv, "_MASK_OUTLINE", True)
    v = _Viewer(); sv._add_labels(v, _Container(), "443", "PHE")
    assert [(m.contour, m.opacity) for m in _masks(v)] == [(1, 1.0), (1, 1.0)]


def test_toggle_restyles_existing_mask_layers_only(monkeypatch):
    monkeypatch.setattr(sv, "_MASK_OUTLINE", False)
    v = _Viewer(); sv._add_labels(v, _Container(), "443", "PHE")
    nav = sv.FieldNavigator.__new__(sv.FieldNavigator); nav._viewer = v
    nav._toggle_outline(True)
    assert sv._MASK_OUTLINE is True
    assert [(m.contour, m.opacity) for m in _masks(v)] == [(1, 1.0), (1, 1.0)]
    assert not hasattr(v.layers[0], "contour")          # the image layer is untouched
    nav._toggle_outline(False)
    assert [(m.contour, m.opacity) for m in _masks(v)] == [(0, 0.5), (0, 0.5)]


def test_outline_checkbox_is_wired():
    init = inspect.getsource(sv.FieldNavigator.__init__)
    assert 'CheckBox(text="Outline masks", value=False' in init
    assert "self._outline.changed.connect(self._toggle_outline)" in init
    assert 'CheckBox(text="Outline masks", value=False, visible=False' in init   # #152: hidden until masks are on screen
    assert "self._show_masks, self._show_sbs_masks, self._outline," in init   # under the two masks boxes in the dock (#166)
    assert "self._outline" in inspect.getsource(sv.FieldNavigator._per_field.fget)


# ── #152: Outline masks is offered only while masks are on screen ─────────────────
class _L:
    def __init__(self, name): self.name, self.visible = name, True


def _nav152(names, masks_on):
    nav = sv.FieldNavigator.__new__(sv.FieldNavigator)
    nav._viewer = type("V", (), {"layers": [_L(n) for n in names]})()
    nav._show_masks = type("CB", (), {"value": masks_on})()
    nav._outline = type("CB", (), {"value": True, "visible": True})()
    return nav


def test_outline_box_follows_the_phe_masks_box_and_keeps_its_value():
    nav = _nav152(["PHE [tile 443]", "PHE matches [tile 443]"], masks_on=False)
    nav._sync_outline_box()
    assert nav._outline.visible is False and nav._outline.value is True      # hidden, value kept
    nav._show_masks.value = True; nav._sync_outline_box()
    assert nav._outline.visible is True


def test_outline_box_stays_available_while_sbs_masks_are_shown():
    # design point from the issue: SBS masks come with Show SBS cycles, not the PHE box — they must stay outlineable
    nav = _nav152(["SBS [site 135]", "SBS cells [site 135]", "SBS matches [tile 443]"], masks_on=False)
    nav._sync_outline_box()
    assert nav._outline.visible is True
    nav = _nav152(["SBS [site 135]", "SBS matches [tile 443]"], masks_on=False)   # stack + points only, no masks
    nav._sync_outline_box()
    assert nav._outline.visible is False


def test_outline_sync_is_called_where_masks_appear_or_vanish():
    for fn in (sv.FieldNavigator._toggle_masks, sv.FieldNavigator._toggle_sbs, sv.FieldNavigator._apply_view):
        assert "_sync_outline_box()" in inspect.getsource(fn), fn.__name__
# ── #161: masks are read-only; the Labels drawing overlays never draw ──────────────
def test_style_mask_makes_the_layer_read_only_and_hides_the_drawing_overlays():
    class _Ov:
        def __init__(self): self.visible = True
    class _Labels:
        def __init__(self):
            self.editable = True; self.opacity = 1.0; self.contour = 0; self.visible = True
            self._overlays = {"polygon": _Ov(), "brush_stroke": _Ov(), "bounding_box": _Ov()}
            self.events = type("E", (), {})()
    ly = _Labels()
    sv._style_mask(ly)
    assert ly.editable is False
    assert ly._overlays["polygon"].visible is False and ly._overlays["brush_stroke"].visible is False
    assert ly._overlays["bounding_box"].visible is True               # only the two drawing overlays are touched
