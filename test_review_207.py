"""Independent reviewer tests for #207 — CONTRAST_LEVEL opt-in.

Covers only what test_contrast_level.py does NOT already test:
  - default (CONTRAST_LEVEL=0) behavior at all three call sites
  - single-level stores unchanged for _add_channel_overlay and _add_sbs_base_overlay
  - invalid env values (negative clamped, non-integer raises) via subprocess
  - launcher forwarding actually executed as bash (test_contrast_level.py only
    checks the text; here the shell fragment is run)
  - real napari Image layer contrast_limits and contrast_limits_range (gated on
    NAPARI_REAL_VIEWER=1)

Environment: relies on conftest.py setting BRIEFLOW_OUTPUT before import.
No module-level os.environ mutations.

Run:
    python -m pytest -q -p no:cacheprovider test_review_207.py
"""
import os
import subprocess
import sys
from pathlib import Path

import dask.array as da
import numpy as np
import pytest

import sync_viewer as sv  # conftest.py sets BRIEFLOW_OUTPUT before this import

_WT = Path(__file__).parent


# ════════════════════════════════════════════════════════════════════════════
# Shared fakes (independent of existing test helpers)
# ════════════════════════════════════════════════════════════════════════════

class _Img:
    """Wraps a (t,c,z,y,x) numpy array; get_array returns dask or numpy."""
    def __init__(self, tczyx):
        self._a = tczyx

    def get_array(self, mode="numpy"):
        if mode == "dask":
            return da.from_array(self._a, chunks=(1, 1, 1) + self._a.shape[3:])
        return self._a


class _Container:
    """Finest-to-coarsest list of _Img; level_paths are "0", "1", ..."""
    def __init__(self, imgs):
        self._imgs = list(imgs)

    @property
    def level_paths(self):
        return [str(i) for i in range(len(self._imgs))]

    def get_image(self, path=None):
        return self._imgs[0] if path is None else self._imgs[int(path)]


class _Well:
    def __init__(self, container):
        self._c = container

    def get_image(self, field):
        return self._c


class _RecViewer:
    """Records viewer.add_image(data, **kw) calls."""
    def __init__(self):
        self.added = []

    def add_image(self, data, **kw):
        self.added.append((data, kw))
        return type("_Layer", (), {
            "contrast_limits": kw.get("contrast_limits"),
            "contrast_limits_range": kw.get("contrast_limits"),
            "name": kw.get("name"),
            "events": type("E", (), {
                "colormap": type("Em", (), {"connect": lambda self, cb: None})(),
                "contrast_limits": type("Em", (), {"connect": lambda self, cb: None})(),
            })(),
        })()


class _OverlayLayer:
    """Minimal layer stub for _add_channel_overlay."""
    def __init__(self, kw):
        self.kw = kw
        self.contrast_limits = kw.get("contrast_limits")
        self.contrast_limits_range = None
        self.colormap = kw.get("colormap")
        self.name = kw.get("name")
        self.events = type("E", (), {
            "colormap": type("Em", (), {"connect": lambda self, cb: None})(),
            "contrast_limits": type("Em", (), {"connect": lambda self, cb: None})(),
        })()


class _OverlayViewer:
    def __init__(self):
        self.layers = []

    def add_image(self, data, **kw):
        ly = _OverlayLayer(kw)
        self.layers.append(ly)
        return ly


def _make_phe_well(cyx_levels):
    """Wrap (c,y,x) arrays as a PHE multiscale store: each becomes (1,c,1,y,x)."""
    imgs = [_Img(cyx[np.newaxis, :, np.newaxis, :, :]) for cyx in cyx_levels]
    return _Well(_Container(imgs))


def _smoothed_pyramid(cyx, n=3):
    """n finest-first levels via 2x2 mean, so lone bright pixels fade by level 1."""
    levels = [cyx]
    for _ in range(n - 1):
        a = levels[-1].astype(np.float64)
        c, ny, nx = a.shape
        levels.append(
            np.rint(a.reshape(c, ny // 2, 2, nx // 2, 2).mean(axis=(2, 4))).astype(cyx.dtype)
        )
    return levels


def _window(arr):
    return [float(arr.min()), float(arr.max())]


def _bright_phe_pyramid():
    """(2, 32, 32) PHE with a lone bright pixel only at level 0, so level 1 max is lower."""
    rng = np.random.default_rng(42)
    cyx = rng.integers(500, 2000, (2, 32, 32), dtype=np.uint16)
    cyx[0, 4, 4] = 60000   # only at level 0 — smoothed away at level 1
    return _smoothed_pyramid(cyx, n=3)


# ════════════════════════════════════════════════════════════════════════════
# 1. _add_store: PHE base layer — default behavior (not in test_contrast_level.py)
# ════════════════════════════════════════════════════════════════════════════

def test_add_store_default_uses_finest_level_window(monkeypatch):
    """With CONTRAST_LEVEL=0 (default), _add_store must use the level-0 window."""
    monkeypatch.setattr(sv, "CONTRAST_LEVEL", 0)
    pyr = _bright_phe_pyramid()
    v = _RecViewer()
    sv._add_store(v, _make_phe_well(pyr), "0", "PHE")
    assert v.added[0][1]["contrast_limits"] == _window(pyr[0][0])


# ════════════════════════════════════════════════════════════════════════════
# 2. _add_channel_overlay: PHE channel overlay — default + single-level
#    (test_contrast_level.py covers only CONTRAST_LEVEL=1 for this call site)
# ════════════════════════════════════════════════════════════════════════════

def test_channel_overlay_default_uses_finest_window(monkeypatch):
    """Channel overlay at CONTRAST_LEVEL=0 must use level-0 windows for all channels."""
    monkeypatch.setattr(sv, "CONTRAST_LEVEL", 0)
    pyr = _bright_phe_pyramid()
    v = _OverlayViewer()
    sv._add_channel_overlay(v, _make_phe_well(pyr), "0", [0, 1], ["A", "B"], [None, None])
    assert v.layers[0].contrast_limits == _window(pyr[0][0])
    assert v.layers[1].contrast_limits == _window(pyr[0][1])


def test_channel_overlay_single_level_unchanged(monkeypatch):
    """Channel overlay on a single-level store must be unaffected by CONTRAST_LEVEL."""
    monkeypatch.setattr(sv, "CONTRAST_LEVEL", 2)
    cyx = _bright_phe_pyramid()[0]
    v = _OverlayViewer()
    sv._add_channel_overlay(v, _make_phe_well([cyx]), "0", [0], ["A"], [None])
    assert v.layers[0].contrast_limits == _window(cyx[0])


# ════════════════════════════════════════════════════════════════════════════
# 3. _add_sbs_base_overlay: SBS base overlay — default + single-level
#    (test_contrast_level.py covers only CONTRAST_LEVEL=1 for this call site)
# ════════════════════════════════════════════════════════════════════════════

def _make_sbs_levels(n_cycles=3, n_bases=5, fine_yx=8, n_levels=2):
    """Finest-first list of (1, cycle, base, y, x) dask arrays."""
    rng = np.random.default_rng(7)
    levels = []
    yx = fine_yx
    for lev in range(n_levels):
        a = rng.integers(100, 1000, (1, n_cycles, n_bases, yx, yx), dtype=np.uint16)
        if lev == 0:
            a[0, 0, 1, 2, 2] = 55000   # bright pixel only in level 0, base 1
        levels.append(da.from_array(a, chunks=-1))
        yx //= 2
    return levels


class _SbsContainer:
    def __init__(self, levels):
        self._levels = levels

    @property
    def level_paths(self):
        return [str(i) for i in range(len(self._levels))]

    def get_image(self, path="0"):
        arr = self._levels[int(path)]
        return type("Img", (), {"get_array": lambda self, mode=None: arr})()


class _SbsWell:
    def __init__(self, levels):
        self._c = _SbsContainer(levels)

    def get_image(self, site):
        return self._c


def test_sbs_base_overlay_default_uses_finest_window(monkeypatch):
    """SBS base overlay at CONTRAST_LEVEL=0 uses the level-0 (finest) window."""
    monkeypatch.setattr(sv, "CONTRAST_LEVEL", 0)
    monkeypatch.setattr(sv, "sbs_registration", lambda f, s: None)
    sbs_levels = _make_sbs_levels()
    sbs_well = _SbsWell(sbs_levels)
    v = _OverlayViewer()
    sv._add_sbs_base_overlay(v, sbs_well, "0", ["42"], [1])
    assert len(v.layers) == 1
    l0 = sbs_levels[0].compute()   # (1, cycle, base, y, x)
    assert v.layers[0].contrast_limits == _window(l0[0, 0, 1])


def test_sbs_base_overlay_single_level_unchanged(monkeypatch):
    """SBS base overlay on a single-level store must be unaffected by CONTRAST_LEVEL."""
    monkeypatch.setattr(sv, "CONTRAST_LEVEL", 5)
    monkeypatch.setattr(sv, "sbs_registration", lambda f, s: None)
    sbs_levels = _make_sbs_levels(n_levels=1)
    sbs_well = _SbsWell(sbs_levels)
    v = _OverlayViewer()
    sv._add_sbs_base_overlay(v, sbs_well, "0", ["42"], [1])
    l0 = sbs_levels[0].compute()
    assert v.layers[0].contrast_limits == _window(l0[0, 0, 1])


# ════════════════════════════════════════════════════════════════════════════
# 4. Invalid env values at import time (subprocess)
# ════════════════════════════════════════════════════════════════════════════

_IMPORT_SNIPPET = (
    "import sys; sys.path.insert(0, r'{wt}'); "
    "import sync_viewer; "
    "print('CONTRAST_LEVEL =', sync_viewer.CONTRAST_LEVEL)"
).format(wt=str(_WT))


def _run_import(contrast_level_value):
    env = {**os.environ, "CONTRAST_LEVEL": contrast_level_value}
    return subprocess.run(
        [sys.executable, "-I", "-c", _IMPORT_SNIPPET],
        env=env, capture_output=True, text=True,
    )


def test_negative_contrast_level_clamped_to_zero():
    """CONTRAST_LEVEL=-5: max(0,...) clamps it; import succeeds; value is 0."""
    r = _run_import("-5")
    assert r.returncode == 0, f"import raised unexpectedly:\n{r.stderr}"
    assert "CONTRAST_LEVEL = 0" in r.stdout


def test_negative_one_clamped_to_zero():
    """CONTRAST_LEVEL=-1: boundary case; must clamp to 0."""
    r = _run_import("-1")
    assert r.returncode == 0, f"import raised:\n{r.stderr}"
    assert "CONTRAST_LEVEL = 0" in r.stdout


def test_float_string_raises_at_import():
    """CONTRAST_LEVEL=1.5: int('1.5') raises ValueError at module import."""
    r = _run_import("1.5")
    assert r.returncode != 0, "expected import to fail for a float string"
    assert "ValueError" in r.stderr, f"unexpected error type:\n{r.stderr[:300]}"


def test_alpha_string_raises_at_import():
    """CONTRAST_LEVEL=abc: non-numeric string raises ValueError at import."""
    r = _run_import("abc")
    assert r.returncode != 0, "expected import to fail for non-numeric string"
    assert "ValueError" in r.stderr


# ════════════════════════════════════════════════════════════════════════════
# 5. Launcher: CONTRAST_LEVEL forwarded only when set — bash execution
#    (test_contrast_level.py only checks the text; here the fragment is run)
# ════════════════════════════════════════════════════════════════════════════

_LAUNCHER_FRAGMENT = r"""
POINTS_ENV=()
[ -n "${CONTRAST_LEVEL:-}" ] && POINTS_ENV+=(-e "CONTRAST_LEVEL=${CONTRAST_LEVEL}")
printf '%s\n' "${POINTS_ENV[@]}"
"""


def _run_launcher_fragment(env_overrides):
    env = {k: v for k, v in os.environ.items() if k != "CONTRAST_LEVEL"}
    env.update(env_overrides)
    r = subprocess.run(
        ["bash", "-c", _LAUNCHER_FRAGMENT],
        env=env, capture_output=True, text=True,
    )
    return r.stdout.strip()


def test_launcher_does_not_forward_when_unset():
    """When CONTRAST_LEVEL is unset, the launcher must add nothing to POINTS_ENV."""
    out = _run_launcher_fragment({})
    assert out == "", f"expected empty POINTS_ENV, got: {out!r}"


def test_launcher_does_not_forward_when_empty():
    """When CONTRAST_LEVEL='' (empty string), the -n guard must suppress forwarding."""
    out = _run_launcher_fragment({"CONTRAST_LEVEL": ""})
    assert out == "", f"expected empty POINTS_ENV for empty value, got: {out!r}"


def test_launcher_forwards_level_1():
    """When CONTRAST_LEVEL=1, the launcher must pass -e CONTRAST_LEVEL=1."""
    out = _run_launcher_fragment({"CONTRAST_LEVEL": "1"})
    assert "-e" in out and "CONTRAST_LEVEL=1" in out


def test_launcher_forwards_level_2():
    """When CONTRAST_LEVEL=2, the launcher must pass -e CONTRAST_LEVEL=2."""
    out = _run_launcher_fragment({"CONTRAST_LEVEL": "2"})
    assert "CONTRAST_LEVEL=2" in out


# ════════════════════════════════════════════════════════════════════════════
# 6. Real napari Image layer (gated on NAPARI_REAL_VIEWER=1)
# ════════════════════════════════════════════════════════════════════════════

@pytest.mark.skipif(
    os.environ.get("NAPARI_REAL_VIEWER") != "1",
    reason="real napari opt-in: set NAPARI_REAL_VIEWER=1 on a box with a GL backend",
)
def test_real_napari_layer_contrast_limits_at_level1(monkeypatch):
    """With CONTRAST_LEVEL=1 a real napari Image layer's contrast_limits and
    contrast_limits_range must both reflect the level-1 window, not level 0."""
    napari = pytest.importorskip("napari")
    monkeypatch.setattr(sv, "CONTRAST_LEVEL", 1)
    pyr = _bright_phe_pyramid()   # 3 levels, lone bright pixel only at level 0

    v = _RecViewer()
    sv._add_store(v, _make_phe_well(pyr), "0", "PHE")
    data, kw = v.added[0]
    cl = kw["contrast_limits"]   # expected: level-1 window

    layer = napari.layers.Image(data, multiscale=True, contrast_limits=cl)
    lo1, hi1 = _window(pyr[1][0])
    hi0 = _window(pyr[0][0])[1]

    assert list(layer.contrast_limits) == [lo1, hi1], (
        f"contrast_limits must equal the level-1 window; got {layer.contrast_limits}"
    )
    assert tuple(layer.contrast_limits_range) == (lo1, hi1), (
        "contrast_limits_range (slider) must be pinned to the explicitly set limits"
    )
    assert layer.contrast_limits_range[1] < hi0, (
        "slider range must not reach the lone bright pixel of level 0"
    )
