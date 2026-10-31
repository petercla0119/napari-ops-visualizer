"""Outline masks (issue #55): one checkbox flips every Labels layer between a
filled 50 % overlay and a 1-px contour at full opacity, and labels built later
honour the current setting. napari's `Labels.contour` is not a constructor
argument, so the style is applied right after each `add_labels`. Fake viewer,
no Qt; wiring by source inspection.

Run:
    python -m pytest -q test_mask_outline.py
"""
import inspect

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
        return type("L", (), {"get_array": lambda self: arr})()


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
    assert "self._show_masks, self._outline," in init          # sits next to Show masks in the dock
    assert "self._outline" in inspect.getsource(sv.FieldNavigator._per_field.fget)
