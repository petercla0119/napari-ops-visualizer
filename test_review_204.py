"""Independent review tests for issue #204: concurrent pyramid-level opens.

Spec: open the levels concurrently (one thread per level, only when there is
more than one level). Same arrays, same order; single-level stores unchanged.

Covers:
  - Happy path: 3-level store opened concurrently via barrier proof
  - Finest-first order preserved after concurrent open
  - PHE kind: 5D levels reshaped to (c, 1, 1, y, x) per level
  - SBS kind: 5D levels reshaped to (c, z, y, x) per level
  - Default kind (no kind arg): 5D levels squeezed to (c, y, x) per level
  - Single-level store: returns list of one, correct shape, no threading penalty
  - Failure propagation: one bad level raises through _pyramid_arrays
  - Real-viewer UI test gated on NAPARI_REAL_VIEWER=1 (skipped otherwise)

Run:
    python -m pytest -q test_review_204.py
"""
import os
import threading
from pathlib import Path

import dask.array as da
import numpy as np
import pytest

os.environ.setdefault("BRIEFLOW_OUTPUT", str(Path(__file__).parent / "testdata"))
import sync_viewer as sv  # noqa: E402


# ─────────────────────────── minimal fake ngio chain ─────────────────────────

class _Img:
    """Wraps a (t, c, z, y, x) numpy array; mimics ngio get_array."""
    def __init__(self, arr):
        self._arr = arr

    def get_array(self, mode="numpy"):
        if mode == "dask":
            return da.from_array(self._arr, chunks=self._arr.shape)
        return self._arr


class _Container:
    """Mimics an ngio OmeZarrContainer with level_paths + get_image(path=)."""
    def __init__(self, imgs):
        self._imgs = list(imgs)

    @property
    def level_paths(self):
        return [str(i) for i in range(len(self._imgs))]

    def get_image(self, path="0"):
        return self._imgs[int(path)]


def _make_levels(n_levels, c=2, base_yx=32, kind_5d=True):
    """Return n_levels of (1,c,1,y,x) numpy arrays, finest (base_yx) first."""
    out = []
    yx = base_yx
    for _ in range(n_levels):
        shape = (1, c, 1, yx, yx) if kind_5d else (c, yx, yx)
        out.append(np.arange(int(np.prod(shape)), dtype=np.uint16).reshape(shape))
        yx = max(yx // 2, 1)
    return out


# ═════════════════════════════════════════════════════════════════════════════
# Happy path — concurrency proof
# ═════════════════════════════════════════════════════════════════════════════

def test_three_levels_opened_concurrently():
    """3-level barrier: all three get_array calls must land at the barrier at
    the same time. Sequential open would stall the first caller forever."""
    n = 3
    barrier = threading.Barrier(n, timeout=5)

    class _BarrierImg(_Img):
        def get_array(self, mode="numpy"):
            barrier.wait()  # raises BrokenBarrierError if < n threads call simultaneously
            return super().get_array(mode)

    levels = _make_levels(n)
    container = _Container([_BarrierImg(a) for a in levels])
    result = sv._pyramid_arrays(container)
    assert len(result) == n


# ═════════════════════════════════════════════════════════════════════════════
# Finest-first order
# ═════════════════════════════════════════════════════════════════════════════

def test_finest_first_order_preserved():
    """The returned list must be finest (largest spatial dims) first, matching
    level_paths[0]. Concurrent map preserves insertion order."""
    levels = _make_levels(4)  # 32, 16, 8, 4
    container = _Container([_Img(a) for a in levels])
    result = sv._pyramid_arrays(container)
    # finest level is result[0]; spatial dims decrease monotonically
    sizes = [r.shape[-1] for r in result]  # last axis = x
    assert sizes == sorted(sizes, reverse=True), f"not finest-first: {sizes}"
    assert sizes[0] == 32


def test_level_zero_array_data_matches_input():
    """The array at index 0 of the result is the data from path '0', not a
    shuffled level (order-after-concurrent-map correctness)."""
    levels = _make_levels(3)
    container = _Container([_Img(a) for a in levels])
    result = sv._pyramid_arrays(container)
    # compare raw values: result[0] should be the squeezed form of levels[0]
    # default kind (no kind arg) on a 5D (1,c,1,y,x): arr[0,:,0,:,:] = (c,y,x)
    expected = levels[0][0, :, 0, :, :]  # (c, y, x)
    np.testing.assert_array_equal(np.asarray(result[0]), expected)


# ═════════════════════════════════════════════════════════════════════════════
# Output shapes by kind
# ═════════════════════════════════════════════════════════════════════════════

def test_phe_kind_shape_per_level():
    """kind='PHE' on a 5D (t,c,z,y,x) array → (c, 1, 1, y, x) for stacked sliders."""
    levels = _make_levels(2, c=3, base_yx=8)  # shapes: (1,3,1,8,8), (1,3,1,4,4)
    container = _Container([_Img(a) for a in levels])
    result = sv._pyramid_arrays(container, kind="PHE")
    assert len(result) == 2
    assert result[0].shape == (3, 1, 1, 8, 8), result[0].shape
    assert result[1].shape == (3, 1, 1, 4, 4), result[1].shape
    assert all(isinstance(r, da.Array) for r in result)


def test_sbs_kind_shape_per_level():
    """kind='SBS' on a 5D (t,c,z,y,x) array → (c, z, y, x) = (cycle, base, y, x)."""
    # For SBS the z axis maps to base, c to cycle; use z=4 to test.
    n_levels = 2
    base_yx = 8
    imgs = []
    yx = base_yx
    for _ in range(n_levels):
        a = np.zeros((1, 2, 4, yx, yx), dtype=np.uint16)  # (t, cycle, base, y, x)
        imgs.append(_Img(a))
        yx //= 2
    container = _Container(imgs)
    result = sv._pyramid_arrays(container, kind="SBS")
    assert result[0].shape == (2, 4, 8, 8), result[0].shape  # (cycle, base, y, x)
    assert result[1].shape == (2, 4, 4, 4), result[1].shape


def test_default_kind_squeezes_to_cyx():
    """No kind arg on 5D (t,c,z,y,x) → (c, y, x) squeeze."""
    levels = _make_levels(2, c=4, base_yx=16)
    container = _Container([_Img(a) for a in levels])
    result = sv._pyramid_arrays(container)
    assert result[0].shape == (4, 16, 16), result[0].shape
    assert result[1].shape == (4, 8, 8), result[1].shape


# ═════════════════════════════════════════════════════════════════════════════
# Single-level store (spec: "single-level stores are unchanged")
# ═════════════════════════════════════════════════════════════════════════════

def test_single_level_returns_list_of_one():
    """Single-level stores must behave identically to before the change."""
    levels = _make_levels(1, c=2, base_yx=8)
    container = _Container([_Img(a) for a in levels])
    result = sv._pyramid_arrays(container, kind="PHE")
    assert isinstance(result, list) and len(result) == 1
    assert result[0].shape == (2, 1, 1, 8, 8)


def test_single_level_calls_get_array_exactly_once():
    """get_array should be called once for a single-level container."""
    call_count = []

    class _CountImg(_Img):
        def get_array(self, mode="numpy"):
            call_count.append(mode)
            return super().get_array(mode)

    levels = _make_levels(1)
    container = _Container([_CountImg(levels[0])])
    sv._pyramid_arrays(container)
    assert call_count == ["dask"], call_count


# ═════════════════════════════════════════════════════════════════════════════
# Failure propagation
# ═════════════════════════════════════════════════════════════════════════════

def test_one_failing_level_raises():
    """If one level's get_array raises, _pyramid_arrays must propagate the
    exception — not silently return a partial list."""
    levels = _make_levels(3)

    class _BadImg(_Img):
        def get_array(self, mode="numpy"):
            raise RuntimeError("simulated GCS metadata read failure")

    # level 1 (index 1) is broken
    imgs = [_Img(levels[0]), _BadImg(levels[1]), _Img(levels[2])]
    container = _Container(imgs)
    with pytest.raises(RuntimeError, match="GCS metadata read failure"):
        sv._pyramid_arrays(container)


def test_all_levels_failing_raises():
    """All levels failing also raises (not an empty list or None)."""
    levels = _make_levels(2)

    class _AlwaysBad(_Img):
        def get_array(self, mode="numpy"):
            raise ValueError("gone")

    container = _Container([_AlwaysBad(a) for a in levels])
    with pytest.raises((ValueError, RuntimeError)):
        sv._pyramid_arrays(container)


# ═════════════════════════════════════════════════════════════════════════════
# Real-viewer opt-in (requires NAPARI_REAL_VIEWER=1 and QT_QPA_PLATFORM=offscreen)
# ═════════════════════════════════════════════════════════════════════════════

@pytest.mark.skipif(
    os.environ.get("NAPARI_REAL_VIEWER") != "1",
    reason="real Qt opt-in: set NAPARI_REAL_VIEWER=1 (and QT_QPA_PLATFORM=offscreen on headless)",
)
def test_real_viewer_multiscale_pyramid_renders():
    """End-to-end: _pyramid_arrays output is accepted by napari.layers.Image with
    multiscale=True, and contrast_limits from the finest level are preserved."""
    import napari

    levels = _make_levels(3, c=2, base_yx=16)
    # Build a dask multiscale list as _add_store would
    container = _Container([_Img(a) for a in levels])
    result = sv._pyramid_arrays(container, kind="PHE")

    # Mimic what _add_store passes to viewer.add_image
    layer = napari.layers.Image(
        result,
        multiscale=True,
        contrast_limits=[float(levels[0].min()), float(levels[0].max())],
    )
    assert layer.multiscale is True
    assert len(layer.data) == 3
    # finest level accessible
    assert layer.data[0].shape[-1] == 16
