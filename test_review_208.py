"""Independent reviewer tests for issue #208: lazy hidden masks + concurrent opens.

Tests are written from the spec and the code diff, NOT from the existing test
files. The existing tests were read only to learn the fake-container patterns.

Covers:
- _squeeze2d: dask stays lazy, numpy materializes
- Happy path: visible masks are numpy, hidden ones are dask with identical pixels
- PHE_MASKS_VISIBLE variants: cells / all / none
- visible=False caller overrides the list (secondary SBS sites)
- Fallback path (#1, no labels/zarr.json) with real local zarr label groups
- Concurrent opens: barrier test proves all labels open in parallel
- List order preserved after concurrent open
- One failing label does not stop the others
- build_label_identity_map works with numpy (cells visible) and via np.asarray of
  a dask array (cells hidden, as _attach_cell_identity does it)
- Real-viewer opt-in tests (NAPARI_REAL_VIEWER=1): gated, report if Mac cannot run

Run (headless):
    python -m pytest -q -p no:cacheprovider test_review_208.py
Run (real viewer, needs GL):
    NAPARI_REAL_VIEWER=1 python -m pytest -q -p no:cacheprovider test_review_208.py
"""

import os
import threading
from pathlib import Path

import dask.array as da
import numpy as np
import pytest

# conftest sets BRIEFLOW_OUTPUT when testdata/phenotype exists; replicate the
# same guard so this file also works in an isolated run.
os.environ.setdefault("BRIEFLOW_OUTPUT", str(Path(__file__).parent / "testdata"))

import sync_viewer as sv  # noqa: E402


# ─── Minimal fake ngio infrastructure ────────────────────────────────────────

class _FakeLabel:
    """Minimal ngio label: returns numpy or dask from get_array, matching ngio API."""
    def __init__(self, data):
        self._data = data  # (1,1,1,H,W) uint32

    def get_array(self, mode="numpy"):
        if mode == "dask":
            return da.from_array(self._data)
        return self._data


class _FakeContainer:
    """ngio container with a fixed label list; every label returns the same array."""
    def __init__(self, names, shape=(1, 1, 1, 4, 4), fill=1):
        self._names = list(names)
        self._data = np.full(shape, fill, dtype="uint32")

    def list_labels(self):
        return self._names

    def get_label(self, name):
        return _FakeLabel(self._data)


class _NoLabelsContainer:
    """ngio container whose list_labels raises — simulates missing labels/zarr.json (#1)."""
    def list_labels(self):
        raise OSError("zarr.json missing — #1 fallback needed")


class _RecViewer:
    """Minimal viewer that records what was passed to add_labels."""
    def __init__(self):
        self.layers = []

    def add_labels(self, data, **kw):
        from types import SimpleNamespace
        ly = SimpleNamespace(
            name=kw["name"],
            visible=kw.get("visible", True),
            data=data,
            contour=0,
            opacity=0.5,
            editable=True,
            _overlays={},
        )
        self.layers.append(ly)
        return ly


def _short_name(layer):
    """Extract the mask name token from a full layer name like 'PHE cells [tile 443]'."""
    return layer.name.split(" ")[1]


def _datas(viewer):
    """Dict of mask short name → data passed to add_labels."""
    return {_short_name(ly): ly.data for ly in viewer.layers}


# ═══════════════════════════════════════════════════════════════════════════════
# _squeeze2d: dask stays lazy, numpy is materialized
# ═══════════════════════════════════════════════════════════════════════════════

def test_squeeze2d_dask_stays_lazy():
    """A dask input must remain a dask.Array — no premature compute."""
    arr = da.zeros((1, 1, 1, 4, 4), chunks=(1, 1, 1, 4, 4), dtype="uint32")
    result = sv._squeeze2d(arr)
    assert isinstance(result, da.Array)
    assert result.shape == (4, 4)


def test_squeeze2d_numpy_becomes_numpy():
    """A numpy input is squeezed into a plain ndarray."""
    arr = np.ones((1, 1, 1, 4, 4), dtype="uint32")
    result = sv._squeeze2d(arr)
    assert isinstance(result, np.ndarray)
    assert result.shape == (4, 4)


def test_squeeze2d_dask_pixels_match_numpy():
    """Lazy and eager paths over the same values produce identical 2D pixels."""
    base = np.arange(16, dtype="uint32").reshape(4, 4)
    arr_np = base[np.newaxis, np.newaxis, np.newaxis]
    arr_da = da.from_array(arr_np, chunks=(1, 1, 1, 4, 4))
    np.testing.assert_array_equal(sv._squeeze2d(arr_da).compute(), sv._squeeze2d(arr_np))


# ═══════════════════════════════════════════════════════════════════════════════
# Happy path: visible → numpy, hidden → dask, same pixels
# ═══════════════════════════════════════════════════════════════════════════════

def test_visible_mask_is_numpy(monkeypatch):
    """The mask that starts visible must be a materialized numpy array."""
    monkeypatch.setattr(sv, "MASKS_VISIBLE", {"cells"})
    v = _RecViewer()
    sv._add_labels(v, _FakeContainer(["cells", "nuclei"]), "0", "PHE")
    assert isinstance(_datas(v)["cells"], np.ndarray)


def test_hidden_mask_is_dask(monkeypatch):
    """The mask that starts hidden must be a lazy dask array."""
    monkeypatch.setattr(sv, "MASKS_VISIBLE", {"cells"})
    v = _RecViewer()
    sv._add_labels(v, _FakeContainer(["cells", "nuclei"]), "0", "PHE")
    assert isinstance(_datas(v)["nuclei"], da.Array)


def test_hidden_dask_has_same_shape_as_visible_numpy(monkeypatch):
    """Lazy and eager paths produce the same 2D shape."""
    monkeypatch.setattr(sv, "MASKS_VISIBLE", {"cells"})
    v = _RecViewer()
    sv._add_labels(v, _FakeContainer(["cells", "nuclei"]), "0", "PHE")
    d = _datas(v)
    assert d["cells"].shape == d["nuclei"].shape == (4, 4)


def test_hidden_dask_pixels_match_visible_numpy(monkeypatch):
    """When the lazy dask resolves, its pixels are identical to the eager read."""
    monkeypatch.setattr(sv, "MASKS_VISIBLE", {"cells"})
    v = _RecViewer()
    sv._add_labels(v, _FakeContainer(["cells", "nuclei"], fill=42), "0", "PHE")
    d = _datas(v)
    np.testing.assert_array_equal(d["nuclei"].compute(), d["cells"])


# ═══════════════════════════════════════════════════════════════════════════════
# PHE_MASKS_VISIBLE variants: cells / all / none
# ═══════════════════════════════════════════════════════════════════════════════

def test_masks_visible_all_every_mask_is_numpy(monkeypatch):
    """MASKS_VISIBLE=None (PHE_MASKS_VISIBLE=all) → every mask reads eagerly as numpy."""
    monkeypatch.setattr(sv, "MASKS_VISIBLE", None)
    v = _RecViewer()
    sv._add_labels(v, _FakeContainer(["cells", "nuclei", "identified_cytoplasms"]), "0", "PHE")
    for name, data in _datas(v).items():
        assert isinstance(data, np.ndarray), f"{name} should be numpy when all are visible"


def test_masks_visible_none_every_mask_is_dask(monkeypatch):
    """MASKS_VISIBLE=set() (PHE_MASKS_VISIBLE=none) → every mask is lazy dask."""
    monkeypatch.setattr(sv, "MASKS_VISIBLE", set())
    v = _RecViewer()
    sv._add_labels(v, _FakeContainer(["cells", "nuclei", "identified_cytoplasms"]), "0", "PHE")
    for name, data in _datas(v).items():
        assert isinstance(data, da.Array), f"{name} should be dask when none are visible"


def test_masks_visible_cells_only_cells_numpy_others_dask(monkeypatch):
    """MASKS_VISIBLE={'cells'} → cells numpy, nuclei and identified_cytoplasms dask."""
    monkeypatch.setattr(sv, "MASKS_VISIBLE", {"cells"})
    v = _RecViewer()
    sv._add_labels(v, _FakeContainer(["cells", "nuclei", "identified_cytoplasms"]), "0", "PHE")
    d = _datas(v)
    assert isinstance(d["cells"], np.ndarray)
    assert isinstance(d["nuclei"], da.Array)
    assert isinstance(d["identified_cytoplasms"], da.Array)


# ═══════════════════════════════════════════════════════════════════════════════
# visible=False caller (secondary SBS sites — built entirely hidden)
# ═══════════════════════════════════════════════════════════════════════════════

def test_visible_false_caller_all_data_is_dask(monkeypatch):
    """visible=False from the caller overrides MASKS_VISIBLE: every label is lazy."""
    monkeypatch.setattr(sv, "MASKS_VISIBLE", {"cells", "nuclei"})
    v = _RecViewer()
    sv._add_labels(v, _FakeContainer(["cells", "nuclei", "identified_cytoplasms"]),
                   "0", "SBS", visible=False)
    for name, data in _datas(v).items():
        assert isinstance(data, da.Array), f"{name} should be dask with visible=False"


def test_visible_false_caller_all_layers_hidden(monkeypatch):
    """visible=False → every added layer.visible is False."""
    monkeypatch.setattr(sv, "MASKS_VISIBLE", {"cells"})
    v = _RecViewer()
    sv._add_labels(v, _FakeContainer(["cells", "nuclei"]), "0", "SBS", visible=False)
    assert not any(ly.visible for ly in v.layers)


# ═══════════════════════════════════════════════════════════════════════════════
# Fallback path (#1): no labels/zarr.json — real local zarr label groups
# ═══════════════════════════════════════════════════════════════════════════════

def _make_zarr_labels(tmp_path, names, fill=5):
    """Write minimal zarr label groups at tmp_path/{name}/0 (shape 1,1,1,4,4)."""
    import zarr
    for name in names:
        z = zarr.create_array(
            str(tmp_path / name / "0"),
            shape=(1, 1, 1, 4, 4),
            dtype="uint32",
            chunks=(1, 1, 1, 4, 4),
        )
        z[:] = fill
    return tmp_path


def test_fallback_visible_mask_is_numpy(monkeypatch, tmp_path):
    """#1 fallback path: a visible label is read eagerly as numpy."""
    monkeypatch.setattr(sv, "MASKS_VISIBLE", {"cells"})
    root = _make_zarr_labels(tmp_path, ["cells", "nuclei"])
    monkeypatch.setattr(sv, "_labels_root", lambda tag, field: str(root))
    v = _RecViewer()
    sv._add_labels(v, _NoLabelsContainer(), "0", "PHE")
    assert isinstance(_datas(v)["cells"], np.ndarray)


def test_fallback_hidden_mask_is_dask(monkeypatch, tmp_path):
    """#1 fallback path: a hidden label is lazy dask."""
    monkeypatch.setattr(sv, "MASKS_VISIBLE", {"cells"})
    root = _make_zarr_labels(tmp_path, ["cells", "nuclei"])
    monkeypatch.setattr(sv, "_labels_root", lambda tag, field: str(root))
    v = _RecViewer()
    sv._add_labels(v, _NoLabelsContainer(), "0", "PHE")
    assert isinstance(_datas(v)["nuclei"], da.Array)


def test_fallback_hidden_dask_resolves_to_correct_pixels(monkeypatch, tmp_path):
    """#1 fallback: lazy dask resolves to the fill value written into zarr."""
    monkeypatch.setattr(sv, "MASKS_VISIBLE", {"cells"})
    root = _make_zarr_labels(tmp_path, ["cells", "nuclei"], fill=99)
    monkeypatch.setattr(sv, "_labels_root", lambda tag, field: str(root))
    v = _RecViewer()
    sv._add_labels(v, _NoLabelsContainer(), "0", "PHE")
    computed = _datas(v)["nuclei"].compute()
    assert int(computed[0, 0]) == 99


def test_fallback_all_hidden_caller_all_dask(monkeypatch, tmp_path):
    """#1 fallback + visible=False: both labels are lazy dask."""
    monkeypatch.setattr(sv, "MASKS_VISIBLE", {"cells"})
    root = _make_zarr_labels(tmp_path, ["cells", "nuclei"])
    monkeypatch.setattr(sv, "_labels_root", lambda tag, field: str(root))
    v = _RecViewer()
    sv._add_labels(v, _NoLabelsContainer(), "0", "PHE", visible=False)
    for name, data in _datas(v).items():
        assert isinstance(data, da.Array), f"{name} should be dask in fallback with visible=False"


# ═══════════════════════════════════════════════════════════════════════════════
# Concurrency: labels opened in parallel, added in list order
# ═══════════════════════════════════════════════════════════════════════════════

def test_labels_opened_concurrently(monkeypatch):
    """get_label waits on a barrier sized to the label count: sequential execution
    would deadlock (timeout); concurrent execution passes."""
    monkeypatch.setattr(sv, "MASKS_VISIBLE", None)
    barrier = threading.Barrier(3, timeout=5)

    class _BarrierContainer(_FakeContainer):
        def get_label(self, name):
            barrier.wait()
            return super().get_label(name)

    v = _RecViewer()
    sv._add_labels(v, _BarrierContainer(["cells", "nuclei", "identified_cytoplasms"]), "0", "PHE")
    assert len(v.layers) == 3  # all three completed


def test_layers_added_in_list_order(monkeypatch):
    """Layers are added in the order list_labels returned, regardless of which
    concurrent future finished first."""
    monkeypatch.setattr(sv, "MASKS_VISIBLE", None)
    names = ["cells", "identified_cytoplasms", "nuclei"]
    v = _RecViewer()
    sv._add_labels(v, _FakeContainer(names), "0", "PHE")
    assert [_short_name(ly) for ly in v.layers] == names


# ═══════════════════════════════════════════════════════════════════════════════
# Failure case: one failing label does not stop the others
# ═══════════════════════════════════════════════════════════════════════════════

def test_one_failing_label_does_not_stop_others(monkeypatch):
    """If get_label raises for one label, the other two are still added."""
    monkeypatch.setattr(sv, "MASKS_VISIBLE", None)

    class _Flaky(_FakeContainer):
        def get_label(self, name):
            if name == "nuclei":
                raise OSError("GCS 503 — transient")
            return super().get_label(name)

    v = _RecViewer()
    sv._add_labels(v, _Flaky(["cells", "nuclei", "identified_cytoplasms"]), "0", "PHE")
    result_names = [_short_name(ly) for ly in v.layers]
    assert "nuclei" not in result_names
    assert "cells" in result_names
    assert "identified_cytoplasms" in result_names


def test_first_label_fails_rest_still_added(monkeypatch):
    """Failure on the first label (cells) leaves the others intact."""
    monkeypatch.setattr(sv, "MASKS_VISIBLE", None)

    class _FirstFlaky(_FakeContainer):
        def get_label(self, name):
            if name == "cells":
                raise OSError("first fails")
            return super().get_label(name)

    v = _RecViewer()
    sv._add_labels(v, _FirstFlaky(["cells", "nuclei", "identified_cytoplasms"]), "0", "PHE")
    result_names = [_short_name(ly) for ly in v.layers]
    assert "cells" not in result_names
    assert "nuclei" in result_names
    assert "identified_cytoplasms" in result_names


# ═══════════════════════════════════════════════════════════════════════════════
# Cell identity map: works with numpy (cells visible) and via np.asarray of dask
# ═══════════════════════════════════════════════════════════════════════════════

def _make_identity_data():
    """Small 4×4 label array and matching coords/identities for two cells."""
    labels = np.zeros((4, 4), dtype="uint32")
    labels[1, 1] = 7
    labels[3, 2] = 12
    coords = np.array([[1.0, 1.0], [3.0, 2.0]])
    identities = [
        {"barcode": "bc7", "gene": "GENE7", "distance": 0.7},
        {"barcode": "bc12", "gene": "GENE12", "distance": 1.2},
    ]
    return labels, coords, identities


def test_identity_map_with_numpy_array():
    """build_label_identity_map works with an eager numpy array (cells visible path)."""
    labels, coords, identities = _make_identity_data()
    m = sv.build_label_identity_map(labels, coords, identities)
    assert m[7]["gene"] == "GENE7"
    assert m[12]["barcode"] == "bc12"


def test_identity_map_with_dask_via_np_asarray():
    """_attach_cell_identity calls np.asarray(layer.data) before build_label_identity_map.
    When cells is hidden (dask), this triggers compute; the resulting numpy array must
    produce the same map as the eager path."""
    labels, coords, identities = _make_identity_data()
    lazy_labels = da.from_array(labels, chunks=(4, 4))
    # Mimic _attach_cell_identity line: np.asarray(layer.data)
    materialized = np.asarray(lazy_labels)
    m = sv.build_label_identity_map(materialized, coords, identities)
    assert m[7]["gene"] == "GENE7"
    assert m[12]["barcode"] == "bc12"


def test_identity_map_hidden_cells_matches_visible_cells():
    """The identity map is identical whether cells was eager or lazy at load time."""
    labels, coords, identities = _make_identity_data()
    lazy = da.from_array(labels, chunks=(4, 4))
    m_eager = sv.build_label_identity_map(labels, coords, identities)
    m_lazy_path = sv.build_label_identity_map(np.asarray(lazy), coords, identities)
    assert m_eager == m_lazy_path


# ═══════════════════════════════════════════════════════════════════════════════
# Real-viewer opt-in tests (gated on NAPARI_REAL_VIEWER=1)
# Needs a real GL backend; with QT_QPA_PLATFORM=offscreen on this Mac the
# viewer segfaults (see test-results.md). Gate matches test_perf.py.
# ═══════════════════════════════════════════════════════════════════════════════

@pytest.mark.skipif(
    os.environ.get("NAPARI_REAL_VIEWER") != "1",
    reason="real Qt/GL opt-in: set NAPARI_REAL_VIEWER=1 on a box with a GL backend",
)
def test_real_viewer_hidden_lazy_mask_shows_correct_pixels():
    """Hidden lazy mask added to a real napari Viewer → after layer.visible = True
    the dask data resolves to the right pixel values via np.asarray(layer.data)."""
    napari = pytest.importorskip("napari")

    labels_np = np.zeros((8, 8), dtype="uint32")
    labels_np[3, 5] = 77
    labels_np[6, 1] = 33
    lazy = da.from_array(labels_np, chunks=(8, 8))

    viewer = napari.Viewer(show=False)
    try:
        layer = viewer.add_labels(lazy, name="test_hidden_208", visible=False)
        assert not layer.visible, "layer must start hidden"
        assert isinstance(layer.data, da.Array), "data must be dask before show"

        layer.visible = True

        # Data is still a dask Array (napari renders via vispy, not by materializing)
        # but np.asarray computes it and reveals the correct pixel values.
        arr = np.asarray(layer.data)
        assert int(arr[3, 5]) == 77, f"expected 77 at (3,5), got {arr[3, 5]}"
        assert int(arr[6, 1]) == 33, f"expected 33 at (6,1), got {arr[6, 1]}"
    finally:
        viewer.close()


@pytest.mark.skipif(
    os.environ.get("NAPARI_REAL_VIEWER") != "1",
    reason="real Qt/GL opt-in: set NAPARI_REAL_VIEWER=1 on a box with a GL backend",
)
def test_real_viewer_contour_styling_applies_to_lazy_layer():
    """_style_mask (outline/contour) applies to a lazy dask labels layer without error."""
    napari = pytest.importorskip("napari")

    labels_np = np.zeros((4, 4), dtype="uint32")
    labels_np[1, 1] = 1
    lazy = da.from_array(labels_np, chunks=(4, 4))

    viewer = napari.Viewer(show=False)
    try:
        layer = viewer.add_labels(lazy, name="test_style_208", visible=False, opacity=0.5)
        # _style_mask applies the global _MASK_OUTLINE setting.
        # By default _MASK_OUTLINE=False → contour=0, opacity=0.5.
        sv._style_mask(layer)
        assert layer.contour == 0
        assert layer.opacity == pytest.approx(0.5)
    finally:
        viewer.close()
