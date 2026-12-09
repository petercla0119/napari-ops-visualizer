"""Default mask visibility (issue #54, option A): `PHE_MASKS_VISIBLE` names the
mask layers that come up visible when *Show masks* is ticked; the others are
still built (hover identity needs them) but hidden. Default `cells`; `all` and
`none` are accepted. Re-ticking *Show masks* reapplies the default instead of
turning every mask on. Fake viewer, no Qt.

Run:
    python -m pytest -q test_masks_visible.py
"""
import inspect

import dask.array as da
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
        return type("L", (), {"get_array": lambda self, mode="numpy": arr if mode == "numpy" else da.from_array(arr)})()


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


def test_only_masks_that_start_visible_are_read(monkeypatch):
    """#208: a hidden mask is handed to napari as a lazy dask array (read when first
    shown); a visible one is read now, as before. Same pixels either way."""
    monkeypatch.setattr(sv, "MASKS_VISIBLE", {"cells"})
    datas = {}

    class _V(_Viewer):
        def add_labels(self, data, **kw):
            datas[kw["name"].split(" ")[1]] = data
            return super().add_labels(data, **kw)
    sv._add_labels(_V(), _Container(), "443", "PHE")
    assert isinstance(datas["cells"], np.ndarray)
    assert all(isinstance(datas[n], da.Array) for n in ("identified_cytoplasms", "nuclei"))
    assert all(d.shape == (4, 4) for d in datas.values())
    datas.clear()
    sv._add_labels(_V(), _Container(), "443", "SBS", visible=False)      # a secondary SBS site: all hidden
    assert all(isinstance(d, da.Array) for d in datas.values())


def test_fallback_reader_is_lazy_for_hidden_masks(tmp_path, monkeypatch):
    """#1 fallback (no labels/zarr.json): the same rule through _read_label_direct."""
    import zarr
    root = tmp_path / "labels"
    for name in ("cells", "nuclei"):
        z = zarr.create_array(str(root / name / "0"), shape=(1, 1, 1, 4, 4), dtype="uint32", chunks=(1, 1, 1, 4, 4))
        z[:] = 7
    assert isinstance(sv._read_label_direct(str(root), "cells"), np.ndarray)
    lazy = sv._read_label_direct(str(root), "nuclei", lazy=True)
    assert isinstance(lazy, da.Array) and lazy.shape == (4, 4) and int(lazy.compute()[0, 0]) == 7


def test_masks_are_opened_concurrently_and_added_in_order(monkeypatch):
    """#208: each label open waits on a barrier sized to the label count, so opening
    them one after another times out; the layers still come in list order."""
    import threading
    monkeypatch.setattr(sv, "MASKS_VISIBLE", None)
    barrier = threading.Barrier(3, timeout=5)

    class _BarrierContainer(_Container):
        def get_label(self, name):
            barrier.wait()
            return super().get_label(name)
    v = _Viewer()
    sv._add_labels(v, _BarrierContainer(), "443", "PHE")
    assert [ly.name for ly in v.layers] == ["PHE cells [tile 443]", "PHE identified_cytoplasms [tile 443]", "PHE nuclei [tile 443]"]


def test_one_failing_mask_does_not_stop_the_others(monkeypatch):
    monkeypatch.setattr(sv, "MASKS_VISIBLE", None)

    class _Flaky(_Container):
        def get_label(self, name):
            if name == "nuclei":
                raise OSError("gone")
            return super().get_label(name)
    v = _Viewer()
    sv._add_labels(v, _Flaky(), "443", "PHE")
    assert [ly.name.split(" ")[1] for ly in v.layers] == ["cells", "identified_cytoplasms"]
