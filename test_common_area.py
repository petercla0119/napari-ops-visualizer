"""Show PHE common area (#200): one rectangle around the part of the tile where every
phenotype channel has data. Round alignment shifts each later round and fills the
uncovered strip with zeros, so the box is the intersection of each channel's
non-zero extent along the center row and column. Fake viewer, no Qt.

Run:
    python -m pytest -q test_common_area.py
"""
import inspect

import dask.array as da
import numpy as np

import sync_viewer as sv


def _stack(h=120, w=100):
    """(c, 1, 1, y, x) like the PHE level-0 array: ch0 full, ch1 shifted up/right
    (zero bottom 30 rows, left 20 cols), ch2 shifted down/left (zero top 10, right 5)."""
    a = np.full((3, 1, 1, h, w), 100, dtype=np.uint16)
    a[1, ..., h - 30:, :] = 0
    a[1, ..., :, :20] = 0
    a[2, ..., :10, :] = 0
    a[2, ..., :, w - 5:] = 0
    return a


def test_box_is_the_intersection_of_every_channel():
    assert sv.common_area(_stack()) == (10, 90, 20, 95)


def test_whole_tile_gives_none():
    assert sv.common_area(np.ones((4, 1, 1, 50, 60), dtype=np.uint16)) is None


def test_a_channel_without_data_on_the_lines_is_skipped():
    a = _stack()
    a[0] = 0                                   # an empty channel must not collapse the box
    assert sv.common_area(a) == (10, 90, 20, 95)


def test_lazy_dask_input_and_3d_input():
    a = _stack()
    assert sv.common_area(da.from_array(a, chunks=(3, 1, 1, 64, 64))) == (10, 90, 20, 95)
    assert sv.common_area(a[:, 0, 0]) == (10, 90, 20, 95)


def test_only_the_center_lines_are_read():
    a = _stack()
    a[1, ..., 0, :] = 0                        # a zero row off the center line changes nothing
    a[0, ..., 5, 50] = 0
    assert sv.common_area(a) == (10, 90, 20, 95)


class _Shapes:
    def __init__(self, data, name, **kw):
        self.data, self.name, self.kw, self.visible = data, name, kw, True


class _Layers(list):
    def remove(self, ly):
        list.remove(self, ly)


class _Viewer:
    def __init__(self):
        self.layers = _Layers()

    def add_shapes(self, data, name, **kw):
        ly = _Shapes(data, name, **kw)
        self.layers.append(ly)
        return ly


class _Container:
    pass


def _nav(monkeypatch, arr):
    monkeypatch.setattr(sv, "_pyramid_arrays", lambda container, kind=None: [arr])
    nav = sv.FieldNavigator.__new__(sv.FieldNavigator)
    nav._viewer = _Viewer()
    nav._fields, nav._idx = ["443"], 0
    nav._containers = {"PHE": _Container()}
    nav._status = type("L", (), {"value": "Field: 443"})()
    return nav


def test_toggle_on_draws_one_rectangle_and_off_removes_it(monkeypatch):
    nav = _nav(monkeypatch, _stack())
    nav._toggle_common_area(True)
    (ly,) = nav._viewer.layers
    assert ly.name == "PHE common area [tile 443]"
    assert ly.kw["shape_type"] == "rectangle"
    assert np.array_equal(np.asarray(ly.data[0]), [[10, 20], [90, 95]])
    assert "common area 80 × 75 px" in nav._status.value
    nav._toggle_common_area(True)              # redraw replaces, never stacks
    assert len(nav._viewer.layers) == 1
    nav._toggle_common_area(False)
    assert len(nav._viewer.layers) == 0


def test_whole_tile_draws_nothing_and_says_so(monkeypatch):
    nav = _nav(monkeypatch, np.ones((2, 1, 1, 40, 40), dtype=np.uint16))
    nav._toggle_common_area(True)
    assert len(nav._viewer.layers) == 0
    assert "whole tile" in nav._status.value


def test_no_phenotype_container_is_a_no_op(monkeypatch):
    nav = _nav(monkeypatch, _stack())
    nav._containers = {}
    nav._toggle_common_area(True)              # e.g. Whole-well mode: nothing to measure
    assert len(nav._viewer.layers) == 0


def test_box_is_wired_off_by_default_and_follows_the_field():
    src = inspect.getsource(sv.FieldNavigator.__init__)
    assert 'CheckBox(text="Show PHE common area", value=False' in src
    assert "self._show_common.changed.connect(self._toggle_common_area)" in src
    assert "self._draw_common_area()" in inspect.getsource(sv.FieldNavigator._go_load)
    assert "self._show_common" in inspect.getsource(sv.FieldNavigator._per_field.fget)
