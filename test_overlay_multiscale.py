"""Channel overlay layers follow the base PHE pyramid (issue #90).

The base `PHE [tile N]` layer is multiscale; the picker overlay was a single
full-resolution array, so whenever napari drew the base at a coarser level the
two could sit a few pixels apart. The overlay now carries the same pyramid
levels (one channel each) so both layers always render the same level with the
same transform. Fake viewer, no Qt.

Run:
    python -m pytest -q test_overlay_multiscale.py
"""
import dask.array as da
import numpy as np

import sync_viewer as sv


class _Layer:
    def __init__(self, data, kw): self.data, self.kw, self.name = data, kw, kw.get("name")


class _Viewer:
    def __init__(self): self.layers = []
    def add_image(self, data, **kw):
        ly = _Layer(data, kw); self.layers.append(ly); return ly


class _Container:
    """ngio-like: level_paths + get_image(path=...) -> (t, c, z, y, x) per level."""
    def __init__(self, levels):
        self.level_paths = [str(i) for i in range(len(levels))]
        self._levels = levels
    def get_image(self, path="0"):
        arr = self._levels[int(path)]
        return type("Img", (), {"get_array": lambda self, mode=None: arr})()


class _Well:
    def __init__(self, levels): self._levels = levels
    def get_image(self, field): return _Container(self._levels)


L0 = da.from_array(np.arange(2 * 16, dtype="uint16").reshape(1, 2, 1, 4, 4), chunks=-1)
L1 = da.from_array(np.arange(2 * 4, dtype="uint16").reshape(1, 2, 1, 2, 2), chunks=-1)


def test_overlay_is_multiscale_when_the_store_has_a_pyramid():
    v = _Viewer()
    names = sv._add_channel_overlay(v, _Well([L0, L1]), "443", [1], ["DAPI", "MAP2"], [None, None])
    ly = v.layers[0]
    assert names == ["MAP2 [tile 443]"]
    assert ly.kw["multiscale"] is True
    assert [a.shape for a in ly.data] == [(4, 4), (2, 2)]             # same levels as PHE [tile 443], channel 1 only
    np.testing.assert_array_equal(np.asarray(ly.data[0]), np.asarray(L0[0, 1, 0]))
    np.testing.assert_array_equal(np.asarray(ly.data[1]), np.asarray(L1[0, 1, 0]))


def test_single_level_store_keeps_the_plain_2d_overlay():
    v = _Viewer()
    sv._add_channel_overlay(v, _Well([L0]), "443", [0], ["DAPI", "MAP2"], [None, None])
    ly = v.layers[0]
    assert ly.kw["multiscale"] is False
    assert ly.data.shape == (4, 4)


def test_overlay_contrast_window_from_the_finest_level():
    # #202: one read of level 0 (not the smoothed coarsest level) for the windows
    v = _Viewer()
    sv._add_channel_overlay(v, _Well([L0, L1]), "443", [1], ["DAPI", "MAP2"], [None, None])
    assert v.layers[0].kw["contrast_limits"] == [16.0, 31.0]          # L0 channel 1; L1 would give [4, 7]
