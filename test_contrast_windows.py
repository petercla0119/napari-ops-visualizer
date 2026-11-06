"""Issue #95: the channel overlay reads the contrast windows of every picked channel
in ONE read of the coarsest level, instead of one read per channel. On a store with
no pyramid (plate 4) each per-channel read was a full 20 MB channel over GCS, about
0.5 s, eight times in a row; one read of all picked channels took about 1 s.
Fake lazy array that counts `.compute()` calls, fake viewer, no Qt.

Run:
    python -m pytest -q test_contrast_windows.py
"""
import numpy as np

import sync_viewer as sv


class _Lazy:
    """A (c, y, x) array that behaves like dask: indexing is lazy, `.compute()` is the read."""
    computes = []

    def __init__(self, arr): self._a = arr
    @property
    def shape(self): return self._a.shape
    def __getitem__(self, key): return _Lazy(self._a[key])
    def compute(self):
        _Lazy.computes.append(self._a.shape)
        return self._a


def _level():
    a = np.zeros((4, 6, 6), "uint16")
    a[0] = 10; a[0, 0, 0] = 300           # window [10, 300]
    a[1] = 7                              # flat channel -> None (napari auto)
    a[2] = 1000; a[2, 0, 0] = 5           # window [5, 1000]
    a[3] = np.arange(36, dtype="uint16").reshape(6, 6)   # [0, 35]
    return _Lazy(a)


def test_contrast_windows_one_read_for_all_picked_channels():
    _Lazy.computes.clear()
    wins = sv._contrast_windows(_level(), [0, 1, 2])
    assert wins == {0: [10.0, 300.0], 1: None, 2: [5.0, 1000.0]}
    assert _Lazy.computes == [(3, 6, 6)]            # one compute, only the picked channels


def test_contrast_windows_match_the_per_channel_helper_and_dedupe():
    _Lazy.computes.clear()
    lvl = _level()
    wins = sv._contrast_windows(lvl, [3, 0, 3])
    assert wins == {3: [0.0, 35.0], 0: [10.0, 300.0]}
    assert _Lazy.computes == [(2, 6, 6)]            # the duplicate pick is read once
    for i in (0, 3):
        assert wins[i] == sv._contrast_limits(lvl[i:i + 1])   # same numbers as the per-channel helper
    n = len(_Lazy.computes)
    assert sv._contrast_windows(lvl, []) == {} and len(_Lazy.computes) == n   # nothing picked -> no read


class _Layer:
    def __init__(self, **kw): self.__dict__.update(kw)


class _Viewer:
    def __init__(self): self.layers = []; self.added = []
    def add_image(self, data, **kw):
        self.added.append(kw); ly = _Layer(**kw); self.layers.append(ly); return ly


class _Lock:
    on = True
    def style_for(self, label): return (None, [1.0, 2.0]) if label == "TDP43" else (None, None)
    def range_for(self, label): return None
    def gamma_for(self, label): return None
    def attach(self, layer, label): pass


def test_add_channel_overlay_reads_once_and_skips_locked_channels(monkeypatch):
    _Lazy.computes.clear()
    monkeypatch.setattr(sv, "_pyramid_arrays", lambda container: [_level()])
    well = type("W", (), {"get_image": lambda self, field: object()})()
    labels = ["MAP2", "FLAT", "DAPI", "TDP43"]
    v = _Viewer()
    names = sv._add_channel_overlay(v, well, "443", [0, 1, 2, 3], labels, [None] * 4, lock=_Lock())
    assert names == ["MAP2 [tile 443]", "FLAT [tile 443]", "DAPI [tile 443]", "TDP43 [tile 443]"]
    assert [kw["contrast_limits"] for kw in v.added] == [[10.0, 300.0], None, [5.0, 1000.0], [1.0, 2.0]]
    assert _Lazy.computes == [(3, 6, 6)]            # one read, the locked TDP43 channel not in it
