"""Default mask visibility (issue #54, option A): `PHE_MASKS_VISIBLE` names the
mask layers that come up visible when *Show masks* is ticked; the others are
still built (hover identity needs them) but hidden. Default `cells`; `all` and
`none` are accepted. Re-ticking *Show masks* reapplies the default instead of
turning every mask on. Fake viewer, no Qt.

Run:
    python -m pytest -q test_masks_visible.py
"""
import inspect

import numpy as np

import sync_viewer as sv


class Labels:
    def __init__(self, name, visible): self.name, self.visible, self.contour, self.opacity = name, visible, 0, 0.5


class _Viewer:
    def __init__(self): self.layers = []
    def add_labels(self, data, **kw):
        ly = Labels(kw["name"], kw.get("visible", True)); self.layers.append(ly); return ly


class _Container:
    def list_labels(self): return ["cells", "identified_cytoplasms", "nuclei"]
    def get_label(self, name):
        arr = np.zeros((1, 1, 1, 4, 4), "uint32")
        return type("L", (), {"get_array": lambda self: arr})()


def _vis(v): return {ly.name.split(" ")[1]: ly.visible for ly in v.layers}


def test_parse_masks_visible_env():
    assert sv._parse_masks_visible(None) == {"cells"}
    assert sv._parse_masks_visible("") == {"cells"}
    assert sv._parse_masks_visible("cells, nuclei") == {"cells", "nuclei"}
    assert sv._parse_masks_visible("all") is None            # None = no filter
    assert sv._parse_masks_visible("none") == set()


def test_default_shows_only_cells(monkeypatch):
    monkeypatch.setattr(sv, "MASKS_VISIBLE", {"cells"})
    v = _Viewer(); sv._add_labels(v, _Container(), "443", "PHE")
    assert len(v.layers) == 3                                 # all built...
    assert _vis(v) == {"cells": True, "identified_cytoplasms": False, "nuclei": False}


def test_all_and_none(monkeypatch):
    monkeypatch.setattr(sv, "MASKS_VISIBLE", None)
    v = _Viewer(); sv._add_labels(v, _Container(), "443", "PHE")
    assert all(ly.visible for ly in v.layers)
    monkeypatch.setattr(sv, "MASKS_VISIBLE", set())
    v = _Viewer(); sv._add_labels(v, _Container(), "443", "SBS")
    assert not any(ly.visible for ly in v.layers)


def test_hidden_caller_overrides_the_default(monkeypatch):
    """visible=False from the caller (e.g. SBS stack built hidden) wins over the list."""
    monkeypatch.setattr(sv, "MASKS_VISIBLE", {"cells", "nuclei"})
    v = _Viewer(); sv._add_labels(v, _Container(), "443", "PHE", visible=False)
    assert not any(ly.visible for ly in v.layers)


def test_retick_show_masks_reapplies_the_default(monkeypatch):
    monkeypatch.setattr(sv, "MASKS_VISIBLE", {"cells"})
    v = _Viewer(); sv._add_labels(v, _Container(), "443", "PHE")
    nav = sv.FieldNavigator.__new__(sv.FieldNavigator); nav._viewer = v
    nav._toggle_masks(False)
    assert not any(ly.visible for ly in v.layers)
    nav._toggle_masks(True)
    assert _vis(v) == {"cells": True, "identified_cytoplasms": False, "nuclei": False}


def test_env_is_read_and_forwarded():
    src = inspect.getsource(sv)
    assert 'MASKS_VISIBLE = _parse_masks_visible(os.environ.get("PHE_MASKS_VISIBLE"))' in src
    launcher = open("run-napari-gcp.sh").read()
    assert "PHE_MASKS_VISIBLE" in launcher
