"""Independent tests for issue #206 — SBS base overlay uses one shared
_contrast_windows read per site instead of one _contrast_limits call per base.

Tests written from the spec and the code diff, NOT from the other agent's tests.
Fake viewer, fake ngio chain (no Qt, no real zarr).  Real-viewer opt-in gated
on NAPARI_REAL_VIEWER=1 (same pattern as test_perf.py).

Run:
    python -m pytest -q test_review_206.py
"""
import os
from pathlib import Path

import dask.array as da
import numpy as np
import pytest

os.environ.setdefault("BRIEFLOW_OUTPUT", str(Path(__file__).parent / "testdata"))

import sync_viewer as sv  # noqa: E402


# ─── minimal fakes ────────────────────────────────────────────────────────────

class _Layer:
    def __init__(self, data, kw):
        self.data = data
        self.kw = kw
        self.name = kw.get("name")
        self.contrast_limits = kw.get("contrast_limits")
        self.events = type("E", (), {
            "colormap": _Emitter(),
            "contrast_limits": _Emitter(),
        })()

class _Emitter:
    def __init__(self): self.callbacks = []
    def connect(self, cb): self.callbacks.append(cb)

class _Viewer:
    def __init__(self): self.layers = []
    def add_image(self, data, **kw):
        ly = _Layer(data, kw); self.layers.append(ly); return ly


def _sbs_tczyx(cycles, bases, y, x, seed=0):
    """Return a uint16 numpy array shaped (1, cycles, bases, y, x) with
    distinct ranges per base so windows are individually meaningful."""
    rng = np.random.default_rng(seed)
    arr = np.zeros((1, cycles, bases, y, x), dtype="uint16")
    for b in range(bases):
        lo = b * 1000 + 100
        hi = lo + 500
        arr[0, :, b] = rng.integers(lo, hi, size=(cycles, y, x), dtype="uint16")
    return arr


class _FakeImg:
    def __init__(self, arr): self._arr = arr  # (1, cycle, base, y, x)
    def get_array(self, mode="numpy"):
        return da.from_array(self._arr, chunks=-1) if mode == "dask" else self._arr


class _FakeContainer:
    def __init__(self, levels):
        self._levels = list(levels)
        self.level_paths = [str(i) for i in range(len(self._levels))]
    def get_image(self, path="0"):
        return self._levels[int(path)]


class _FakeWell:
    def __init__(self, levels):
        self._container = _FakeContainer(levels)
    def get_image(self, field):
        return self._container


def _make_well(arr_tczyx, extra_levels=None):
    """Single-level or multiscale well from a (1,cycle,base,y,x) array."""
    imgs = [_FakeImg(arr_tczyx)]
    if extra_levels:
        for a in extra_levels:
            imgs.append(_FakeImg(a))
    return _FakeWell(imgs)


# ─── 1. Happy path: each base window == old per-base _contrast_limits result ──

def test_window_equals_old_per_base_contrast_limits(monkeypatch):
    """The new window per base must be numerically identical to what the old
    _contrast_limits(data[0]) call returned.

    Old code: data[0] = levels[0][:, k:k+1], shape (cycle, 1, y, x).
      _contrast_limits takes first = data[0][0] = cycle-0 slice shape (1, y, x).
    New code: _contrast_windows(levels[0][0], [k]) = min/max of levels[0][0, k].
    Both should give the same [lo, hi] for each base.
    """
    monkeypatch.setattr(sv, "sbs_registration", lambda f, s: None)
    arr = _sbs_tczyx(cycles=3, bases=5, y=4, x=4, seed=1)
    well = _make_well(arr)
    v = _Viewer()
    sv._add_sbs_base_overlay(v, well, "419", ["150"], [0, 1, 2, 3, 4])

    # Reconstruct what the old code would have produced:
    # levels[0] after _pyramid_arrays(kind="SBS") = arr[0] = (cycle, base, y, x)
    level0 = arr[0]  # (cycle, base, y, x)
    for ly in v.layers:
        # name pattern "SBS_<base> [site 150]"
        base_name = ly.name.split(" ")[0].replace("SBS_", "")
        k = sv.SBS_BASE_ORDER.index(base_name) if base_name in sv.SBS_BASE_ORDER else int(base_name)
        # Old: _contrast_limits(levels[0][:, k:k+1]) → first = levels[0][0, k:k+1]
        old_slice = level0[:, k:k + 1]           # (cycle, 1, y, x)
        expected = sv._contrast_limits(old_slice)
        assert ly.contrast_limits == expected, (
            f"base {base_name}: got {ly.contrast_limits}, expected {expected}"
        )


def test_window_uses_cycle_zero_not_all_cycles(monkeypatch):
    """The window comes from cycle 0 only.  Make cycle 1 much brighter — the
    window must NOT reflect cycle 1's high values."""
    monkeypatch.setattr(sv, "sbs_registration", lambda f, s: None)
    arr = _sbs_tczyx(cycles=3, bases=5, y=4, x=4, seed=2)
    # Make cycle 1, base 0 much brighter than cycle 0
    arr[0, 1, 0] = 60000
    arr[0, 0, 0] = np.linspace(100, 500, 16, dtype="uint16").reshape(4, 4)
    well = _make_well(arr)
    v = _Viewer()
    sv._add_sbs_base_overlay(v, well, "419", ["150"], [0])
    ly = v.layers[0]
    # Window must come from cycle 0 (max ~500), not cycle 1 (max 60000)
    assert ly.contrast_limits is not None
    assert ly.contrast_limits[1] < 1000, (
        f"window max {ly.contrast_limits[1]} looks like it used cycle 1 (60000)"
    )
    # Exact match against cycle-0 slice
    level0_b0_cycle0 = arr[0, 0, 0]  # (y, x)
    expected_hi = float(level0_b0_cycle0.max())
    assert ly.contrast_limits[1] == expected_hi


# ─── 2. Second (overlap-masked) site: window comes from the masked data ───────

def test_window_on_overlap_masked_second_site(monkeypatch):
    """When a second site partially overlaps the first, some pixels are zeroed.
    The contrast window for the second site must be computed from the MASKED data,
    not the raw underlying values."""
    # Site 150: identity registration (di=0, dj=0)
    # Site 151: shift right by 2 pixels (dj=2) → left 2 cols overlap site 150
    def reg(field, site):
        if site == "150":
            return np.array([[1.0, 0, 0], [0, 1.0, 0], [0, 0, 1]])
        return np.array([[1.0, 0, 0], [0, 1.0, 2], [0, 0, 1]])
    monkeypatch.setattr(sv, "sbs_registration", reg)

    arr = _sbs_tczyx(cycles=3, bases=5, y=4, x=4, seed=3)
    # Give base 1 a distinctive value in its left columns (will be masked for site 151)
    arr[0, 0, 1, :, :2] = 65000   # cycle 0, base 1, left 2 cols = huge
    well = _make_well(arr)

    # Need TWO sites from same well data
    class _TwoSiteWell:
        def __init__(self, arr):
            self._arr = arr
        def get_image(self, field):
            return _FakeContainer([_FakeImg(self._arr)])

    v = _Viewer()
    sv._add_sbs_base_overlay(v, _TwoSiteWell(arr), "419", ["150", "151"], [1])
    # Two layers: SBS_G [site 150] and SBS_G [site 151]
    assert len(v.layers) == 2
    ly_first, ly_second = v.layers

    # First site: window uses all pixels (no masking), left-cols are 65000
    assert ly_first.contrast_limits[1] == 65000.0

    # Second site: left 2 columns should be zeroed by the overlap mask.
    # After masking, the max of base 1 at cycle 0 for site 151 drops to whatever
    # the right 2 columns contain (< 65000).
    assert ly_second.contrast_limits is not None
    assert ly_second.contrast_limits[1] < 65000.0, (
        "second site window should not include the overlap-masked pixels (65000)"
    )


# ─── 3. One read per site (not one per base) ──────────────────────────────────

def test_one_contrast_read_per_site_not_per_base(monkeypatch):
    """_contrast_windows must be called once per site; _contrast_limits must
    not be called at all.  With N bases and M sites that is M calls, not N*M."""
    monkeypatch.setattr(sv, "sbs_registration", lambda f, s: None)
    arr = _sbs_tczyx(cycles=3, bases=5, y=4, x=4, seed=4)
    well = _make_well(arr)

    windows_calls = []
    real_windows = sv._contrast_windows

    def spy_windows(level, indices):
        windows_calls.append(list(indices))
        return real_windows(level, indices)

    limits_called = []
    def spy_limits(data):
        limits_called.append(data.shape if hasattr(data, "shape") else data)
        return sv._contrast_limits.__wrapped__(data) if hasattr(sv._contrast_limits, "__wrapped__") else None

    monkeypatch.setattr(sv, "_contrast_windows", spy_windows)
    # We do NOT monkeypatch _contrast_limits away — just track if it gets called
    real_limits = sv._contrast_limits
    monkeypatch.setattr(sv, "_contrast_limits", lambda d: (limits_called.append(True), real_limits(d))[1])

    v = _Viewer()
    sv._add_sbs_base_overlay(v, well, "419", ["150", "151"], [0, 1, 2])

    # Two sites → two _contrast_windows calls, one per site
    assert len(windows_calls) == 2, f"expected 2 windows calls, got {windows_calls}"
    # _contrast_limits must NOT be called (new code paths through windows.get(k))
    assert limits_called == [], f"_contrast_limits was called: {limits_called}"
    # Each call covers all unlocked bases
    for call_indices in windows_calls:
        assert set(call_indices) == {0, 1, 2}


# ─── 4. Locked bases: skipped from read, keep locked window ───────────────────

def test_locked_base_skipped_from_read_and_keeps_locked_window(monkeypatch):
    """A base with a locked window must NOT appear in the _contrast_windows call
    and must keep its locked [lo, hi] unchanged."""
    monkeypatch.setattr(sv, "sbs_registration", lambda f, s: None)
    arr = _sbs_tczyx(cycles=3, bases=5, y=4, x=4, seed=5)
    well = _make_well(arr)

    windows_indices_seen = []
    real_windows = sv._contrast_windows
    monkeypatch.setattr(sv, "_contrast_windows",
                        lambda level, idx: (windows_indices_seen.extend(idx), real_windows(level, idx))[1])

    lock = sv.ChannelStyleLock()
    lock.on = True
    # Lock base 1 (SBS_G) with known limits
    lock.remember("SBS_G", "green", (10.0, 20.0))

    v = _Viewer()
    sv._add_sbs_base_overlay(v, well, "419", ["150"], [0, 1, 2], lock=lock)

    # Base 1 (SBS_G) locked → must not appear in the windows read
    assert 1 not in windows_indices_seen, (
        f"base 1 (SBS_G) is locked but appeared in _contrast_windows call: {windows_indices_seen}"
    )
    # Unlocked bases 0 and 2 must be in the read
    assert 0 in windows_indices_seen and 2 in windows_indices_seen

    # The locked layer must have its locked limits
    locked_layer = next(ly for ly in v.layers if "SBS_G" in ly.name)
    assert locked_layer.contrast_limits == (10.0, 20.0), (
        f"locked base got {locked_layer.contrast_limits}"
    )

    # Unlocked layers must have computed limits (not None unless genuinely flat)
    for ly in v.layers:
        if "SBS_G" not in ly.name:
            # They may be None only if flat; with our test data they won't be
            assert ly.contrast_limits is not None


# ─── 5. Flat base gets None ───────────────────────────────────────────────────

def test_flat_base_gets_none_contrast(monkeypatch):
    """When cycle 0 of a base is constant (min == max), window must be None
    so napari auto-scales rather than rendering a blank layer."""
    monkeypatch.setattr(sv, "sbs_registration", lambda f, s: None)
    arr = _sbs_tczyx(cycles=3, bases=5, y=4, x=4, seed=6)
    # Make base 2 completely flat at cycle 0
    arr[0, 0, 2] = 500   # constant
    well = _make_well(arr)
    v = _Viewer()
    sv._add_sbs_base_overlay(v, well, "419", ["150"], [2])
    assert len(v.layers) == 1
    assert v.layers[0].contrast_limits is None, (
        f"flat base should give None, got {v.layers[0].contrast_limits}"
    )


# ─── 6. Failed site is skipped, rest built ────────────────────────────────────

def test_failed_site_skipped_rest_built(monkeypatch):
    """If a site raises on get_image, that site is skipped and the remaining
    sites are still processed successfully."""
    monkeypatch.setattr(sv, "sbs_registration", lambda f, s: None)
    arr = _sbs_tczyx(cycles=3, bases=5, y=4, x=4, seed=7)

    class _FailOnFirst:
        def get_image(self, field):
            if field == "bad_site":
                raise ValueError("zarr store not found")
            return _FakeContainer([_FakeImg(arr)])

    v = _Viewer()
    names = sv._add_sbs_base_overlay(v, _FailOnFirst(), "419", ["bad_site", "150"], [0])
    # Only the good site's layer should appear
    assert len(v.layers) == 1
    assert "site 150" in v.layers[0].name
    assert "bad_site" not in str(names)
    assert "site 150" in str(names)


# ─── 7. Single-level store ────────────────────────────────────────────────────

def test_single_level_store_uses_correct_window(monkeypatch):
    """A store with no pyramid (single level) must still compute the correct
    contrast window and pass multiscale=False to the viewer."""
    monkeypatch.setattr(sv, "sbs_registration", lambda f, s: None)
    arr = _sbs_tczyx(cycles=3, bases=5, y=4, x=4, seed=8)
    well = _make_well(arr)   # single level
    v = _Viewer()
    sv._add_sbs_base_overlay(v, well, "419", ["150"], [0])
    assert len(v.layers) == 1
    ly = v.layers[0]
    assert ly.kw["multiscale"] is False
    # Window must match cycle-0, base-0 min/max
    level0_b0 = arr[0, 0, 0]   # (y, x): cycle 0, base 0
    expected_lo = float(level0_b0.min())
    expected_hi = float(level0_b0.max())
    assert ly.contrast_limits == [expected_lo, expected_hi]


# ─── 8. Multiscale store: window still from level 0, not a coarser level ──────

def test_multiscale_window_from_level_zero_not_coarser(monkeypatch):
    """With a pyramid, the window comes from level 0 (finest), not a coarser
    smoothed level.  This is the #202 contract that #206 must preserve."""
    monkeypatch.setattr(sv, "sbs_registration", lambda f, s: None)
    arr_fine = _sbs_tczyx(cycles=3, bases=5, y=4, x=4, seed=9)
    # coarse level: 2x2, fill with midpoint values (much lower max)
    arr_coarse = np.full((1, 3, 5, 2, 2), 300, dtype="uint16")
    # Give base 0 a bright pixel ONLY at the finest level
    arr_fine[0, 0, 0, 0, 0] = 65000
    arr_coarse[0, 0, 0] = 1000  # coarsest level max = 1000

    well = _make_well(arr_fine, extra_levels=[arr_coarse])
    v = _Viewer()
    sv._add_sbs_base_overlay(v, well, "419", ["150"], [0])
    assert len(v.layers) == 1
    ly = v.layers[0]
    assert ly.kw["multiscale"] is True
    # Level-0 max = 65000; coarser-level max = 1000
    # Window must be from level 0
    assert ly.contrast_limits[1] == 65000.0, (
        f"window max {ly.contrast_limits[1]} should be 65000 (level-0 value)"
    )


# ─── 9. Real-viewer UI test (opt-in) ─────────────────────────────────────────

@pytest.mark.skipif(
    os.environ.get("NAPARI_REAL_VIEWER") != "1",
    reason="real Qt/napari opt-in: set NAPARI_REAL_VIEWER=1 and QT_QPA_PLATFORM=offscreen",
)
def test_real_viewer_contrast_limits_per_layer(monkeypatch):
    """Build the SBS base overlay into a real napari.Viewer and verify that
    each layer's contrast_limits matches the expected [lo, hi] from cycle-0
    of the finest level for that base."""
    import napari

    monkeypatch.setattr(sv, "sbs_registration", lambda f, s: None)
    arr = _sbs_tczyx(cycles=3, bases=5, y=8, x=8, seed=42)
    well = _make_well(arr)

    viewer = napari.Viewer(show=False)
    try:
        sv._add_sbs_base_overlay(viewer, well, "419", ["150"], [0, 1, 2])
        assert len(viewer.layers) == 3

        level0 = arr[0]  # (cycle, base, y, x)
        for layer in viewer.layers:
            base_name = layer.name.split(" ")[0].replace("SBS_", "")
            if base_name in sv.SBS_BASE_ORDER:
                k = sv.SBS_BASE_ORDER.index(base_name)
            else:
                continue
            cycle0_base_k = level0[0, k]  # (y, x)
            expected_lo = float(cycle0_base_k.min())
            expected_hi = float(cycle0_base_k.max())
            cl = layer.contrast_limits
            assert cl is not None, f"layer {layer.name} has None contrast_limits"
            assert list(cl) == [expected_lo, expected_hi], (
                f"layer {layer.name}: expected {[expected_lo, expected_hi]}, got {list(cl)}"
            )
    finally:
        viewer.close()
