"""Stacked independent sliders (issue #88).

napari has one dims model; it broadcasts a layer over *leading* dims it lacks
but not over length-1 dims. So the SBS image is built 4-D (cycle, base, y, x)
and the PHE image 5-D (channel, 1, 1, y, x) with the two singleton axes
stretched by a large scale so any cycle/base slider value rounds to PHE index
0. Result: PHE channel on top, SBS cycle and SBS base below, each driving only
its own layer; 2-D layers (points, masks, overlays) show everywhere. A View
radio (PHE | SBS | Both) drives the existing Show PHE / Show SBS toggles.

Run:
    python -m pytest -q test_sliders.py
"""
import inspect

import dask.array as da
import numpy as np

import sync_viewer as sv


class _Container:
    def __init__(self, shape, levels=1):
        self.level_paths = [str(i) for i in range(levels)]
        self._shape = shape

    def get_image(self, path="0"):
        s = list(self._shape); f = 2 ** int(path); s[-1] //= f; s[-2] //= f
        arr = da.zeros(tuple(s), chunks=-1, dtype="uint16")
        return type("I", (), {"get_array": lambda self, mode=None: arr})()


def test_pyramid_shapes_per_kind():
    phe = sv._pyramid_arrays(_Container((1, 8, 1, 64, 64)), kind="PHE")
    assert [a.shape for a in phe] == [(8, 1, 1, 64, 64)]
    sbs = sv._pyramid_arrays(_Container((1, 15, 5, 48, 48), levels=2), kind="SBS")
    assert [a.shape for a in sbs] == [(15, 5, 48, 48), (15, 5, 24, 24)]
    well = sv._pyramid_arrays(_Container((2, 400, 300)))          # whole-well mosaic (c, y, x): unchanged
    assert [a.shape for a in well] == [(2, 400, 300)]


class _Layer:
    def __init__(self, **kw): self.kw = kw; self.name = kw["name"]; self.visible = kw.get("visible", True)


class _Viewer:
    def __init__(self): self.layers = []
    def add_image(self, data, **kw): ly = _Layer(**kw); ly.data = data; self.layers.append(ly); return ly


class _Well:
    def __init__(self, shape): self.c = _Container(shape)
    def get_image(self, field): return self.c


def test_add_store_phe_is_5d_with_stretched_singletons():
    v = _Viewer(); sv._add_store(v, _Well((1, 8, 1, 64, 64)), "443", "PHE")
    ly = v.layers[0]
    assert ly.data.shape == (8, 1, 1, 64, 64)
    assert ly.kw["scale"] == (1, sv._BROADCAST_SCALE, sv._BROADCAST_SCALE, 1, 1)
    assert sv._BROADCAST_SCALE >= 100                               # 14/scale must round to 0
    assert ly.kw["affine"] is None


def test_add_store_sbs_is_4d_cycle_base_with_affine_on_yx():
    v = _Viewer(); aff = np.array([[0.27, 0, 10.0], [0, 0.27, 20.0], [0, 0, 1]])
    sv._add_store(v, _Well((1, 15, 5, 48, 48)), "135", "SBS", affine=aff)
    ly = v.layers[0]
    assert ly.data.shape == (15, 5, 48, 48)
    assert "scale" not in ly.kw
    A = ly.kw["affine"]; assert A.shape == (5, 5) and A[2, 2] == 0.27 and A[3, 4] == 20.0 and A[0, 0] == 1.0


def test_axis_labels_and_base_order():
    assert sv._parse_base_order(None) == ["DAPI", "G", "T", "A", "C"]
    assert sv._parse_base_order("DAPI,A,T,C,G") == ["DAPI", "A", "T", "C", "G"]
    labels = sv._tile_axis_labels()
    assert labels[0] == "PHE ch" and labels[1] == "SBS cycle" and labels[2].startswith("SBS base") and "DAPI" in labels[2]
    assert labels[3:] == ("y", "x")
    assert "_tile_axis_labels()" in inspect.getsource(sv._load_field)


class _CB:
    def __init__(self, v): self.value = v


def test_view_radio_drives_the_two_toggles():
    nav = sv.FieldNavigator.__new__(sv.FieldNavigator)
    nav._show_phe, nav._show_sbs = _CB(True), _CB(False)
    nav._view_events_off = False
    nav._set_view("SBS");  assert (nav._show_phe.value, nav._show_sbs.value) == (False, True)
    nav._set_view("PHE");  assert (nav._show_phe.value, nav._show_sbs.value) == (True, False)
    nav._set_view("Both"); assert (nav._show_phe.value, nav._show_sbs.value) == (True, True)
    init = inspect.getsource(sv.FieldNavigator.__init__)
    assert 'RadioButtons(choices=["PHE", "SBS", "Both"]' in init
    assert "self._view.changed.connect(self._set_view)" in init
