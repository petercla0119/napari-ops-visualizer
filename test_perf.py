"""Tests for the two load-performance levers in sync_viewer.py.

Lever A — Qt font-metric warming (`_warm_font_metrics`, `_warm_qt`).
Lever B — lazy dask slice reads (`_contrast_limits`, `_add_store`).

Both are exercised deterministically: the pure helpers against synthetic input,
and `_add_store` against a fake ngio chain (no Qt, no testdata). Real-zarr and
real-Qt paths are opt-in integration tests guarded by the same flags the overlay
suite uses.

Run:
    python -m pytest -q test_perf.py
"""

import os
from pathlib import Path

import dask.array as da
import numpy as np
import pytest

# Match test_overlay: point derived paths at the local fixture before import.
_TESTDATA = Path(__file__).parent / "testdata"
os.environ.setdefault("BRIEFLOW_OUTPUT", str(_TESTDATA))

import sync_viewer as sv  # noqa: E402

_HAVE_TESTDATA = (_TESTDATA / "phenotype" / "aligned_1.zarr").exists()


# ════════════════════════════════════════════════════════════════════════════
# Lever A — Qt font-metric warming
# ════════════════════════════════════════════════════════════════════════════
def test_warm_strings_nonempty():
    # A no-op warm list would silently disable the lever.
    assert sv._WARM_STRINGS
    assert all(isinstance(s, str) for s in sv._WARM_STRINGS)


# ── unit: clear-cut ──────────────────────────────────────────────────────────
def test_warm_font_metrics_measures_every_string():
    seen = []
    n = sv._warm_font_metrics(seen.append)
    assert n == len(sv._WARM_STRINGS)
    assert seen == list(sv._WARM_STRINGS)  # every warm string, in order


def test_warm_font_metrics_return_counts_successes():
    n = sv._warm_font_metrics(lambda s: None)
    assert n == len(sv._WARM_STRINGS)


# ── unit: edge cases ─────────────────────────────────────────────────────────
def test_warm_font_metrics_tolerates_one_failure():
    """A measure that throws on one string must not abort the rest (best-effort)."""
    attempted = []

    def flaky(s):
        attempted.append(s)
        if s == "255":
            raise RuntimeError("cold fontconfig hiccup")

    n = sv._warm_font_metrics(flaky)
    assert attempted == list(sv._WARM_STRINGS)      # every string still attempted
    assert n == len(sv._WARM_STRINGS) - 1           # the failing one not counted


def test_warm_font_metrics_tolerates_all_failures():
    n = sv._warm_font_metrics(lambda s: (_ for _ in ()).throw(ValueError("boom")))
    assert n == 0                                    # nothing counted, no raise


def test_warm_qt_noop_without_qapplication():
    """Headless: no QApplication instance → returns False, never raises."""
    # No napari.Viewer/QApplication is created anywhere in this suite.
    assert sv._warm_qt() is False


def test_warm_qt_swallows_qt_import_failure(monkeypatch):
    """If qtpy can't be imported/used, warming degrades to a no-op, not a crash."""
    import builtins

    real_import = builtins.__import__

    def boom(name, *a, **k):
        if name.startswith("qtpy"):
            raise ImportError("no qt here")
        return real_import(name, *a, **k)

    monkeypatch.setattr(builtins, "__import__", boom)
    assert sv._warm_qt() is False


@pytest.mark.skipif(
    os.environ.get("NAPARI_REAL_VIEWER") != "1",
    reason="real Qt opt-in: set NAPARI_REAL_VIEWER=1 on a box with a GL backend",
)
def test_warm_qt_true_with_real_app():
    from qtpy.QtWidgets import QApplication

    app = QApplication.instance() or QApplication([])
    try:
        assert sv._warm_qt() is True
    finally:
        pass  # leave the app for other opt-in tests / napari to reuse


# ════════════════════════════════════════════════════════════════════════════
# Lever B — lazy dask slice reads
# ════════════════════════════════════════════════════════════════════════════
def _cyx(values_per_channel):
    """Build a (c,y,x) uint16 array where channel k is filled from a range."""
    chans = [np.full((4, 4), 0, dtype=np.uint16) for _ in values_per_channel]
    for k, (lo, hi) in enumerate(values_per_channel):
        chans[k] = np.linspace(lo, hi, 16, dtype=np.uint16).reshape(4, 4)
    return np.stack(chans, axis=0)


# ── unit: contrast limits, clear-cut ─────────────────────────────────────────
def test_contrast_limits_uses_first_channel_only_numpy():
    # ch0 range 0..15, ch1 range 1000..2000 — limits must come from ch0 ONLY.
    data = _cyx([(0, 15), (1000, 2000)])
    assert sv._contrast_limits(data) == [0.0, 15.0]


def test_contrast_limits_uses_first_channel_only_dask():
    data = da.from_array(_cyx([(0, 15), (1000, 2000)]), chunks=(1, 4, 4))
    assert sv._contrast_limits(data) == [0.0, 15.0]


# ── unit: contrast limits, edge cases ────────────────────────────────────────
def test_contrast_limits_degenerate_first_channel_returns_none():
    # ch0 constant (min == max) → None so napari auto-scales instead of blanking.
    data = _cyx([(7, 7), (0, 100)])
    assert sv._contrast_limits(data) is None


def test_contrast_limits_degenerate_dask_returns_none():
    data = da.from_array(_cyx([(7, 7), (0, 100)]), chunks=(1, 4, 4))
    assert sv._contrast_limits(data) is None


# ── fake ngio chain so _add_store is testable with no Qt / no zarr ───────────
class _FakeImg:
    def __init__(self, tczyx):
        self._a = tczyx  # (t,c,z,y,x) numpy

    def get_array(self, mode="numpy"):
        return da.from_array(self._a, chunks=(1, 1, 1) + self._a.shape[3:]) \
            if mode == "dask" else self._a


class _FakeContainer:
    def __init__(self, imgs):
        # imgs: list of _FakeImg, finest→coarsest; level path = str(index).
        self._imgs = list(imgs) if isinstance(imgs, (list, tuple)) else [imgs]

    @property
    def level_paths(self):
        return [str(i) for i in range(len(self._imgs))]

    def get_image(self, path=None):
        return self._imgs[0] if path is None else self._imgs[int(path)]


class _FakeWell:
    def __init__(self, container):
        self._c = container

    def get_image(self, field):
        return self._c


class _RecViewer:
    def __init__(self):
        self.added = []

    def add_image(self, data, **kw):
        self.added.append((data, kw))


def _well_from_cyx(cyx):
    """Wrap a (c,y,x) array as the (t,c,z,y,x) an ngio store returns."""
    tczyx = cyx[np.newaxis, :, np.newaxis, :, :]
    return _FakeWell(_FakeContainer(_FakeImg(tczyx)))


def _well_from_levels(cyx_levels):
    """Wrap several (c,y,x) arrays (finest→coarsest) as a multiscale store."""
    imgs = [_FakeImg(c[np.newaxis, :, np.newaxis, :, :]) for c in cyx_levels]
    return _FakeWell(_FakeContainer(imgs))


# ── unit: _add_store, clear-cut ──────────────────────────────────────────────
def test_add_store_passes_lazy_dask_array():
    well = _well_from_cyx(_cyx([(0, 15), (1000, 2000)]))
    viewer = _RecViewer()
    container = sv._add_store(viewer, well, "0", "PHE")

    assert container is well._c
    data, kw = viewer.added[0]
    # lazy: a dask array, not a materialized numpy read of all channels
    assert isinstance(data, da.Array)
    assert data.shape == (2, 1, 1, 4, 4)        # (c,1,1,y,x): #88 stacked-slider layout for PHE
    assert kw["name"] == "PHE [tile 0]"
    assert kw["colormap"] == "gray"


def test_add_store_sets_contrast_from_first_channel():
    well = _well_from_cyx(_cyx([(0, 15), (1000, 2000)]))
    viewer = _RecViewer()
    sv._add_store(viewer, well, "0", "PHE")
    _, kw = viewer.added[0]
    assert kw["contrast_limits"] == [0.0, 15.0]  # ch0 only, not the 1000..2000 ch1


# ── unit: _add_store, edge case ──────────────────────────────────────────────
def test_add_store_degenerate_image_passes_none_contrast():
    well = _well_from_cyx(_cyx([(5, 5), (0, 99)]))  # ch0 constant
    viewer = _RecViewer()
    sv._add_store(viewer, well, "3", "SBS")
    _, kw = viewer.added[0]
    assert kw["contrast_limits"] is None            # napari auto-scales
    assert kw["name"] == "SBS [site 3]"


# ── unit: _add_store, multiscale (issue #8) ──────────────────────────────────
def test_add_store_multiscale_builds_level_list():
    # Two levels: finest 4x4, coarsest 2x2. napari gets the list + multiscale flag
    # and owns lazy zoom-driven level selection.
    fine = _cyx([(0, 15), (1000, 2000)])                            # (2,4,4)
    coarse = np.stack([np.full((2, 2), v, np.uint16) for v in (3, 1500)])  # (2,2,2)
    well = _well_from_levels([fine, coarse])
    viewer = _RecViewer()
    sv._add_store(viewer, well, "0", "PHE")

    data, kw = viewer.added[0]
    assert kw["multiscale"] is True
    assert isinstance(data, list) and len(data) == 2               # one per level
    assert all(isinstance(d, da.Array) for d in data)              # every level lazy
    assert data[0].shape == (2, 1, 1, 4, 4)                        # finest first (#88 PHE layout)
    assert data[1].shape == (2, 1, 1, 2, 2)                        # coarsest last


def _smoothed_pyramid(cyx, n=5):
    """Finest-first levels, each a rounded 2x2 mean of the previous: smooths like
    the Gaussian levels add_pyramids.py writes (#198), so lone bright pixels fade."""
    levels = [cyx]
    for _ in range(n - 1):
        a = levels[-1].astype(np.float64)
        c, ny, nx = a.shape
        levels.append(np.rint(a.reshape(c, ny // 2, 2, nx // 2, 2).mean(axis=(2, 4))).astype(cyx.dtype))
    return levels


def test_add_store_multiscale_contrast_from_finest_level():
    # #202: the window comes from level 0, not the smoothed coarsest level, so it
    # (and the slider range napari derives from it) matches a single-level store.
    rng = np.random.default_rng(0)
    cyx = rng.normal(1000, 50, (2, 64, 64)).clip(0).astype(np.uint16)
    cyx[0, 10, 17], cyx[0, 40, 3], cyx[1, 5, 5] = 15870, 9000, 30000   # few bright pixels set the max
    levels = _smoothed_pyramid(cyx)                                     # 64 -> 32 -> 16 -> 8 -> 4
    viewer = _RecViewer()
    sv._add_store(viewer, _well_from_levels(levels), "0", "PHE")
    data, kw = viewer.added[0]
    assert kw["multiscale"] is True and len(data) == 5
    lo0, hi0 = float(cyx[0].min()), float(cyx[0].max())
    assert kw["contrast_limits"] == [lo0, hi0]                          # level-0 window, exactly
    assert sv._contrast_limits(levels[-1])[1] < 0.2 * hi0               # what the coarsest level gave
    single = _RecViewer()
    sv._add_store(single, _well_from_cyx(cyx), "0", "PHE")
    assert single.added[0][1]["contrast_limits"] == kw["contrast_limits"]   # same as the single-level store
    napari = pytest.importorskip("napari")
    layer = napari.layers.Image(data, multiscale=True, contrast_limits=kw["contrast_limits"])
    assert tuple(layer.contrast_limits_range) == (lo0, hi0)             # slider range not narrowed


def test_add_store_single_level_falls_back_to_scalar():
    # Pre-#43 single-level store → exactly the old behavior: a scalar dask array
    # (not a list), multiscale off, contrast from that only level. No regression.
    well = _well_from_cyx(_cyx([(0, 15), (1000, 2000)]))
    viewer = _RecViewer()
    sv._add_store(viewer, well, "0", "PHE")
    data, kw = viewer.added[0]
    assert kw["multiscale"] is False
    assert isinstance(data, da.Array)               # scalar array, not a list
    assert data.shape == (2, 1, 1, 4, 4)            # #88 PHE layout
    assert kw["contrast_limits"] == [0.0, 15.0]     # level-0 ch0, unchanged


# ════════════════════════════════════════════════════════════════════════════
# Integration — real OME-Zarr (opt-in via testdata presence)
# ════════════════════════════════════════════════════════════════════════════
@pytest.mark.skipif(not _HAVE_TESTDATA, reason="OME-Zarr testdata dir missing (gitignored)")
def test_add_store_real_zarr_is_lazy_with_contrast():
    from test_overlay import _RecordingViewer  # reuse the overlay stub viewer

    phe_well = sv._open_well(sv.PHE_ZARR, sv.WELL)
    viewer = _RecordingViewer()
    sv._add_store(viewer, phe_well, "0", "PHE", visible=True)

    layer = viewer.layers[0]
    # real read stays lazy: dask array, not an eager numpy of all channels
    assert isinstance(layer.data, da.Array)
    assert layer.data.ndim == 5                      # (c, 1, 1, y, x) since #101: PHE broadcasts over the SBS sliders
    assert layer.data.shape[1:3] == (1, 1)
    cl = layer.contrast_limits
    assert cl is None or (cl[0] < cl[1])             # a usable window (or auto)


# ── #214: the startup heap is frozen before the first field ──────────────────
def test_freeze_heap_freezes_and_main_calls_it_before_the_first_load():
    import gc
    import inspect
    gc.unfreeze()
    try:
        sv._freeze_heap()
        assert gc.get_freeze_count() > 0
    finally:
        gc.unfreeze()
    main = inspect.getsource(sv).split('if __name__ == "__main__":', 1)[1]
    assert main.index("_freeze_heap()") < main.index("napari.run()")     # before the event loop and the first load
    assert main.index("FieldNavigator(") < main.index("_freeze_heap()")   # after the viewer and the dock exist


@pytest.mark.skipif(
    os.environ.get("NAPARI_REAL_VIEWER") != "1",
    reason="real Qt opt-in: set NAPARI_REAL_VIEWER=1 on a box with a GL backend",
)
def test_real_viewer_removed_layer_not_leaked_after_freeze():
    """With a real napari Viewer: freeze the startup heap, add a layer, remove
    it, and confirm the removed layer is garbage-collected (weakref → None).

    This is the end-to-end check that field layers created after the freeze
    remain collectable: napari's layers.clear() can still free them.
    """
    import gc
    import weakref

    import napari
    import numpy as np

    gc.unfreeze()
    gc.collect()

    viewer = napari.Viewer(show=False)
    try:
        sv._freeze_heap()

        layer = viewer.add_image(np.zeros((64, 64), dtype=np.uint16),
                                 name="test-field-layer")
        ref = weakref.ref(layer)
        del layer                   # drop our reference; viewer still holds one

        viewer.layers.clear()       # simulate per-field layers.clear()

        gc.collect()
        assert ref() is None, (
            "field layer not collected after layers.clear() — may have been frozen"
        )
    finally:
        gc.unfreeze()
        viewer.close()

# ── #204: pyramid levels are opened concurrently ─────────────────────────────
def test_pyramid_levels_open_concurrently_in_order():
    """Every level's open waits on a barrier sized to the level count: opened one
    after another, the first open would time out; opened together, all pass. The
    returned levels keep the finest-first order."""
    import threading

    levels = _smoothed_pyramid(np.arange(2 * 32 * 32, dtype=np.uint16).reshape(2, 32, 32), n=5)
    barrier = threading.Barrier(len(levels), timeout=5)

    class _BarrierImg(_FakeImg):
        def get_array(self, mode="numpy"):
            barrier.wait()                       # BrokenBarrierError if opened sequentially
            return super().get_array(mode)

    container = _FakeContainer([_BarrierImg(c[np.newaxis, :, np.newaxis]) for c in levels])
    out = sv._pyramid_arrays(container, kind="PHE")
    assert [a.shape[-1] for a in out] == [32, 16, 8, 4, 2]
    np.testing.assert_array_equal(np.asarray(out[0])[:, 0, 0], levels[0])


def test_single_level_store_opens_once():
    calls = []

    class _CountImg(_FakeImg):
        def get_array(self, mode="numpy"):
            calls.append(mode)
            return super().get_array(mode)

    out = sv._pyramid_arrays(_FakeContainer(_CountImg(_cyx([(0, 15)])[np.newaxis, :, np.newaxis])))
    assert calls == ["dask"] and len(out) == 1
