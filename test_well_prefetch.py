"""Whole-well prefetch after the first field (issue #98).

The first Whole-well toggle paid ~6.5 s before any layer was built (open the
mosaic 2.2 s, contrast window 0.7 s, 593k canvas points 3.8 s, measured on the
VM). `_well_prefetch` does that work in a daemon thread once the first field is
on screen: it opens the mosaic (now cached), computes the coarsest pyramid level
into memory, and warms the points cache. `_show_whole_well` uses the in-memory
coarsest level when present (napari gets numpy for that level, dask for the
rest). Only zarr/parquet reads happen off the main thread. Fake viewer, no Qt.

Run:
    python -m pytest -q test_well_prefetch.py
"""
import inspect

import dask.array as da
import numpy as np

import sync_viewer as sv

CANVAS = {"origin_um": [0.0, 0.0], "um_per_px": 0.325}


class _Container:
    def __init__(self, arrays): self._arrays, self.level_paths = arrays, [str(i) for i in range(len(arrays))]
    def get_image(self, path="0"):
        arr = self._arrays[int(path)]
        return type("I", (), {"get_array": lambda self, mode="dask": arr})()


class _Layer:
    def __init__(self, data, kw): self.data, self.kw, self.name = data, kw, kw.get("name"); self.mouse_move_callbacks = []; self.metadata = {}


class _Viewer:
    def __init__(self): self.layers = []
    def add_image(self, data, **kw):
        ly = _Layer(data, kw); self.layers.append(ly); return ly
    def add_points(self, coords, **kw):
        ly = _Layer(coords, kw); self.layers.append(ly); return ly
    def reset_view(self): pass


class _Null:
    def __enter__(self): return self
    def __exit__(self, *a): return False


def test_prefetch_opens_computes_the_coarsest_level_and_warms_the_points(monkeypatch):
    calls = []
    levels = [da.ones((1, 8, 8), chunks=-1), da.full((1, 4, 4), 3, chunks=-1)]
    monkeypatch.setattr(sv, "_open_well_image", lambda url: (calls.append(("open", url)), (_Container(levels), CANVAS))[1])
    monkeypatch.setattr(sv, "_well_points_full", lambda m, p, k: (calls.append(("points", m, p)), (np.zeros((0, 2)), {}, np.zeros((0, 4))))[1])
    sv._WELL_COARSE.clear()
    sv._well_prefetch("gs://x/well.zarr", "m.parquet", "p.parquet")
    assert [c[0] for c in calls] == ["open", "points"]
    assert isinstance(sv._WELL_COARSE["gs://x/well.zarr"], np.ndarray) and (sv._WELL_COARSE["gs://x/well.zarr"] == 3).all()


def test_prefetch_failure_is_swallowed(monkeypatch):
    monkeypatch.setattr(sv, "_open_well_image", lambda url: None)
    sv._WELL_COARSE.clear()
    sv._well_prefetch("gs://x/none.zarr", "m", "p")               # no raise
    assert sv._WELL_COARSE == {}


def test_show_whole_well_uses_the_prefetched_coarsest_level(monkeypatch):
    levels = [da.ones((1, 8, 8), chunks=-1), da.ones((1, 4, 4), chunks=-1)]
    monkeypatch.setattr(sv, "_open_well_image", lambda url: (_Container(levels), CANVAS))
    monkeypatch.setattr(sv, "_well_points_full", lambda *a, **k: (np.zeros((0, 2)), {}, np.zeros((0, 4), np.float32)))
    monkeypatch.setattr(sv, "_quiet_selection", lambda v: _Null())
    monkeypatch.setattr(sv, "_placement_for", lambda p: (_ for _ in ()).throw(OSError("none")))
    sv._WELL_COARSE.clear(); sv._WELL_COARSE["gs://x/well.zarr"] = np.full((1, 4, 4), 9, dtype=np.uint16)
    v = _Viewer()
    sv._show_whole_well(v, "gs://x/well.zarr", "m", "p")
    data = v.layers[0].data
    assert isinstance(data, list) and isinstance(data[0], da.Array) and isinstance(data[1], np.ndarray)
    assert (data[1] == 9).all()


def test_first_field_load_kicks_off_the_prefetch_once(monkeypatch):
    nav = sv.FieldNavigator.__new__(sv.FieldNavigator)
    started = []
    monkeypatch.setattr(sv, "_start_thread", lambda fn, *a, **k: started.append((fn.__name__, a)))
    nav._prefetched = False
    nav._kick_well_prefetch(); nav._kick_well_prefetch()
    assert len(started) == 1 and started[0][0] == "_well_prefetch"
    assert "self._kick_well_prefetch()" in inspect.getsource(sv.FieldNavigator._go_load)
