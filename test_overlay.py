"""Tests for the matched-cell overlay in sync_viewer.py.

Unit tests exercise the pure function `load_field_matches` against tiny
synthetic parquet fixtures. One integration test drives the real viewer
overlay path against the gitignored OME-Zarr fixture under ./testdata.

Run:
    python -m pytest -q test_overlay.py
"""

import os
import types
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

# Point the module's derived paths at the local fixture before import so the
# integration test can reuse SBS_ZARR/PHE_ZARR/WELL without recomputation.
_TESTDATA = Path(__file__).parent / "testdata"
os.environ.setdefault("BRIEFLOW_OUTPUT", str(_TESTDATA))

import sync_viewer as sv  # noqa: E402


# ── fixtures ─────────────────────────────────────────────────────────────────
def _write_merge(path, df):
    pq.write_table(pa.Table.from_pandas(df, preserve_index=False), str(path))
    return path


def _full_df():
    """A merge-table stand-in with both modalities' columns.

    site 5 has two rows, site 6 one; tile 0 has two rows, tile 1 one.
    Row 0 uses an asymmetric point (i=10, j=99) to catch coord swaps.
    Row 1's primary gene is None (unmapped); the _1 columns hold a secondary call that must be ignored (#145).
    """
    return pd.DataFrame(
        {
            "site": [5, 5, 6],
            "tile": [0, 1, 0],
            "i_1": [10.0, 20.0, 30.0],
            "j_1": [99.0, 88.0, 77.0],
            "i_0": [1.0, 2.0, 3.0],
            "j_0": [4.0, 5.0, 6.0],
            "cell_barcode_0": ["a1", "a2", "a3"],          # primary call = what every surface shows (#145)
            "gene_symbol_0": ["GENEA", None, "GENEB"],
            "cell_barcode_1": ["b1", "b2", "b3"],          # secondary call: must never surface
            "gene_symbol_1": ["WRONGA", "WRONGB", "WRONGC"],
            "distance": [0.1, 0.2, 0.3],
        }
    )


@pytest.fixture
def merge_parquet(tmp_path):
    return _write_merge(tmp_path / "merge_final.parquet", _full_df())


# ── unit: clear-cut ──────────────────────────────────────────────────────────
def test_sbs_selects_site_rows(merge_parquet):
    coords, feats = sv.load_field_matches(merge_parquet, "5", "SBS")
    assert coords.shape == (2, 2)
    # site 5 rows only, in (i_1, j_1) order
    assert coords.tolist() == [[10.0, 99.0], [20.0, 88.0]]
    assert feats["cell_barcode_0"] == ["a1", "a2"]   # #145: primary call, for SBS too
    assert feats["distance"] == [0.1, 0.2]
    assert feats["gene"] == ["GENEA", "unmapped"]


def test_phe_selects_tile_and_phenotype_columns(merge_parquet):
    coords, feats = sv.load_field_matches(merge_parquet, "0", "PHE")
    # tile 0 -> rows 0 and 2
    assert coords.shape == (2, 2)
    assert coords.tolist() == [[1.0, 4.0], [3.0, 6.0]]
    assert feats["cell_barcode_0"] == ["a1", "a3"]
    assert feats["gene"] == ["GENEA", "GENEB"]
    assert "cell_barcode_1" not in feats


def test_coord_order_not_swapped(merge_parquet):
    coords, _ = sv.load_field_matches(merge_parquet, "5", "SBS")
    # i=10 is row, j=99 is col — must NOT be (99, 10)
    assert tuple(coords[0]) == (10.0, 99.0)


# ── unit: edge cases ─────────────────────────────────────────────────────────
def test_absent_field_returns_empty(merge_parquet):
    coords, feats = sv.load_field_matches(merge_parquet, "999", "SBS")
    assert coords.shape == (0, 2)
    assert feats == {"cell_barcode_0": [], "gene": [], "distance": []}


def test_missing_file_returns_empty_no_raise(tmp_path):
    coords, feats = sv.load_field_matches(tmp_path / "nope.parquet", "5", "SBS")
    assert coords.shape == (0, 2)
    assert feats["cell_barcode_0"] == []


def test_nan_gene_becomes_unmapped(merge_parquet):
    # site 5 row 1 has gene None; must be returned, coerced to "unmapped".
    coords, feats = sv.load_field_matches(merge_parquet, "5", "SBS")
    assert len(coords) == 2
    assert feats["gene"][1] == "unmapped"
    assert "" not in feats["gene"]


def test_empty_string_gene_becomes_unmapped(tmp_path):
    df = _full_df()
    df.loc[0, "gene_symbol_0"] = ""  # empty string, not NaN
    p = _write_merge(tmp_path / "m.parquet", df)
    _, feats = sv.load_field_matches(p, "5", "SBS")
    assert feats["gene"][0] == "unmapped"


def test_non_numeric_field_returns_empty(merge_parquet):
    coords, feats = sv.load_field_matches(merge_parquet, "abc", "SBS")
    assert coords.shape == (0, 2)
    assert feats["cell_barcode_0"] == []


def test_none_field_returns_empty(merge_parquet):
    coords, _ = sv.load_field_matches(merge_parquet, None, "SBS")
    assert coords.shape == (0, 2)


def test_projected_parquet_only_needed_columns(tmp_path):
    """Function must work when the file has ONLY the needed columns (not 8363)."""
    df = pd.DataFrame(
        {
            "site": [5, 6],
            "i_1": [10.0, 30.0],
            "j_1": [99.0, 77.0],
            "cell_barcode_0": ["a1", "a3"],      # #145: the primary call is what SBS needs
            "gene_symbol_0": ["GENEA", "GENEB"],
            "distance": [0.1, 0.3],
        }
    )
    p = _write_merge(tmp_path / "slim.parquet", df)
    coords, feats = sv.load_field_matches(p, "5", "SBS")
    assert coords.tolist() == [[10.0, 99.0]]
    assert feats["cell_barcode_0"] == ["a1"]


def test_bad_modality_raises(merge_parquet):
    # Bad modality is programmer error, not tolerated input.
    with pytest.raises(KeyError):
        sv.load_field_matches(merge_parquet, "5", "XYZ")


# ── point size (issue #14) ───────────────────────────────────────────────────
def test_add_points_uses_module_point_size(tmp_path, monkeypatch):
    """_add_points reads the module-level _POINT_SIZE so a size chosen via the
    slider persists across field loads. No Qt/GL — uses the stub viewer."""
    monkeypatch.setattr(sv, "MERGE_PARQUET", _merge_for_fields(tmp_path))
    monkeypatch.setattr(sv, "_POINT_SIZE", 25)
    viewer = _RecordingViewer()
    sv._add_points(viewer, "0", "SBS")  # site 0 -> two points
    assert viewer.layers["SBS matches [site 0]"].size == 25


def test_slider_resizes_all_points_and_persists(tmp_path, monkeypatch):
    """The layer-controls slider sets current_size; _add_points mirrors that
    onto size (resizing every point, not just the empty selection) and remembers
    it in _POINT_SIZE so the next field loads at the chosen size (issue #14)."""
    monkeypatch.setattr(sv, "MERGE_PARQUET", _merge_for_fields(tmp_path))
    monkeypatch.setattr(sv, "_POINT_SIZE", 12)
    viewer = _RecordingViewer()
    sv._add_points(viewer, "0", "SBS")
    ly = viewer.layers["SBS matches [site 0]"]
    assert ly.size == 12

    ly.current_size = 40           # simulate dragging the slider
    ly.events.current_size.emit()

    assert ly.size == 40           # ALL points resized, not just the selection
    assert sv._POINT_SIZE == 40    # persisted for the next field load


def test_phe_match_counts(tmp_path):
    """Per-tile PHE match counts, so the navigator status can flag empty fields.
    The fixture has tile 0 -> 1 match, tile 1 -> 2, nothing for other tiles."""
    counts = sv._phe_match_counts(_merge_for_fields(tmp_path))
    assert counts == {0: 1, 1: 2}
    assert counts.get(99, 0) == 0        # a tile with no matches reports 0


# ── integration ──────────────────────────────────────────────────────────────
# A real napari.Viewer(show=False) HARD-ABORTS under pytest in this env
# ("Fatal Python error: Aborted" in Qt get_qapp), and even in plain Python the
# headless vispy backend throws texture-build errors on add_labels/add_image —
# rendering artifacts, not overlay bugs (the points still get correct coords).
# So the default integration test drives the REAL _load_field end-to-end against
# the real OME-Zarr wells (real ngio reads) + a synthetic parquet, recording
# layer construction via a stub viewer that mimics the napari surface _load_field
# uses. Set NAPARI_REAL_VIEWER=1 to also run the real-Viewer version where a
# display / working GL backend is available (e.g. the Cheaha napari-xpra box).
_HAVE_TESTDATA = (_TESTDATA / "sbs" / "aligned_1.zarr").exists()


class _LayerList(list):
    def clear(self):
        del self[:]

    def __getitem__(self, key):
        if isinstance(key, str):
            for ly in self:
                if ly.name == key:
                    return ly
            raise KeyError(key)
        return super().__getitem__(key)

    def __contains__(self, key):
        if isinstance(key, str):
            return any(ly.name == key for ly in self)
        return super().__contains__(key)


class _FakeEvent:
    """Minimal napari EventEmitter: connect callbacks, emit() to fire them."""

    def __init__(self):
        self._cbs = []

    def connect(self, cb):
        self._cbs.append(cb)

    def emit(self):
        for cb in self._cbs:
            cb(None)


class _FakePoints:
    """Stand-in for a napari Points layer that models the slider-relevant bit:
    the layer-controls slider sets current_size; _add_points mirrors that onto
    size. events.current_size.emit() simulates a slider drag."""

    kind = "points"

    def __init__(self, data, name, features, size=10, **kw):
        self.data = data
        self.name = name
        self.features = features
        self.size = size
        self.current_size = size
        self.events = types.SimpleNamespace(current_size=_FakeEvent())
        for k, v in kw.items():
            setattr(self, k, v)


class _RecordingViewer:
    """Minimal stand-in for napari.Viewer capturing add_* calls, no Qt/GL."""

    def __init__(self):
        self.layers = _LayerList()

    def _rec(self, kind, data, name, **kw):
        ly = types.SimpleNamespace(kind=kind, data=data, name=name, **kw)
        self.layers.append(ly)
        return ly

    def add_image(self, data, name=None, **kw):
        return self._rec("image", data, name, **kw)

    def add_labels(self, data, name=None, **kw):
        return self._rec("labels", data, name, **kw)

    def add_points(self, data, name=None, features=None, **kw):
        ly = _FakePoints(data, name, features, **kw)
        self.layers.append(ly)
        return ly

    def reset_view(self):
        pass


def _merge_for_fields(tmp_path):
    """Synthetic merge keyed to zarr field ids "0" and "1"."""
    df = pd.DataFrame(
        {
            "site": [0, 0, 1],
            "tile": [0, 1, 1],
            "i_1": [10.0, 20.0, 30.0],
            "j_1": [11.0, 21.0, 31.0],
            "i_0": [40.0, 50.0, 60.0],
            "j_0": [41.0, 51.0, 61.0],
            "cell_barcode_0": ["a1", "a2", "a3"],          # primary call = what every surface shows (#145)
            "gene_symbol_0": ["GENEA", None, "GENEB"],
            "cell_barcode_1": ["b1", "b2", "b3"],          # secondary call: must never surface
            "gene_symbol_1": ["WRONGA", "WRONGB", "WRONGC"],
            "distance": [0.1, 0.2, 0.3],
        }
    )
    return _write_merge(tmp_path / "merge_final.parquet", df)


@pytest.mark.skipif(not _HAVE_TESTDATA, reason="OME-Zarr testdata dir missing (gitignored)")
def test_load_field_wires_overlay_with_real_zarr(tmp_path, monkeypatch):
    monkeypatch.setattr(sv, "MERGE_PARQUET", _merge_for_fields(tmp_path))

    sbs_well = sv._open_well(sv.SBS_ZARR, sv.WELL)
    phe_well = sv._open_well(sv.PHE_ZARR, sv.WELL)

    viewer = _RecordingViewer()
    sv._load_field(viewer, sbs_well, phe_well, "0", show_sbs=True, show_masks=True)

    kinds = {ly.name: ly.kind for ly in viewer.layers}

    # images loaded for both panels (real ngio read through _add_store)
    assert kinds.get("SBS [site 0]") == "image"
    assert kinds.get("PHE [tile 0]") == "image"

    # labels load when masks are requested (SBS carries cells + nuclei)
    assert any(ly.kind == "labels" for ly in viewer.layers)

    # SBS matches: one layer per tile since #115, named by the PHE tile; site 0 -> two points at (i_1, j_1), NaN gene -> unmapped
    sbs_pts = viewer.layers["SBS matches [tile 0]"]
    assert sbs_pts.kind == "points"
    assert sbs_pts.data.shape == (2, 2)
    assert sbs_pts.data.tolist() == [[10.0, 11.0], [20.0, 21.0]]
    assert sbs_pts.features["gene"] == ["GENEA", "unmapped"]
    assert sbs_pts.face_color == "gene"

    # PHE matches for tile 0 -> one point at (i_0, j_0)
    phe_pts = viewer.layers["PHE matches [tile 0]"]
    assert phe_pts.data.tolist() == [[40.0, 41.0]]


@pytest.mark.skipif(not _HAVE_TESTDATA, reason="OME-Zarr testdata dir missing (gitignored)")
def test_sbs_not_built_by_default_but_built_on_request(tmp_path, monkeypatch):
    """Default (show_sbs=False): no SBS layer is built at all; PHE layers shown.

    show_sbs=True builds the SBS layers visible (the lazy path the toggle uses).
    """
    monkeypatch.setattr(sv, "MERGE_PARQUET", _merge_for_fields(tmp_path))
    sbs_well = sv._open_well(sv.SBS_ZARR, sv.WELL)
    phe_well = sv._open_well(sv.PHE_ZARR, sv.WELL)

    # default: SBS skipped entirely, PHE present and visible
    viewer = _RecordingViewer()
    sv._load_field(viewer, sbs_well, phe_well, "0")
    assert not any(ly.name.startswith("SBS ") for ly in viewer.layers)
    assert any(ly.name.startswith("PHE ") for ly in viewer.layers)
    assert all(ly.visible for ly in viewer.layers)
    # masks are lazy too: no label layers built by default
    assert not any(ly.kind == "labels" for ly in viewer.layers)

    # opt in: SBS built and visible (mirrors _load_modality from the toggle)
    viewer2 = _RecordingViewer()
    sv._load_field(viewer2, sbs_well, phe_well, "0", show_sbs=True)
    sbs_layers = [ly for ly in viewer2.layers if ly.name.startswith("SBS ")]
    assert sbs_layers and all(ly.visible for ly in sbs_layers)


@pytest.mark.skipif(not _HAVE_TESTDATA, reason="OME-Zarr testdata dir missing (gitignored)")
def test_load_field_absent_field_adds_no_points(tmp_path, monkeypatch):
    """A field id absent from the merge table loads images but no Points layer."""
    df = pd.DataFrame(
        {
            "site": [7], "tile": [7],
            "i_1": [1.0], "j_1": [2.0], "i_0": [3.0], "j_0": [4.0],
            "cell_barcode_1": ["b"], "cell_barcode_0": ["a"],
            "gene_symbol_1": ["G"], "gene_symbol_0": ["G"], "distance": [0.5],
        }
    )
    monkeypatch.setattr(sv, "MERGE_PARQUET", _write_merge(tmp_path / "merge_final.parquet", df))

    sbs_well = sv._open_well(sv.SBS_ZARR, sv.WELL)
    phe_well = sv._open_well(sv.PHE_ZARR, sv.WELL)

    viewer = _RecordingViewer()
    sv._load_field(viewer, sbs_well, phe_well, "0")

    assert not any(ly.kind == "points" for ly in viewer.layers)
    assert "PHE [tile 0]" in viewer.layers


@pytest.mark.skipif(
    not _HAVE_TESTDATA or os.environ.get("NAPARI_REAL_VIEWER") != "1",
    reason="real Viewer opt-in: set NAPARI_REAL_VIEWER=1 on a box with a GL backend",
)
def test_load_field_real_viewer(tmp_path, monkeypatch):
    import napari
    from napari.layers import Points

    monkeypatch.setattr(sv, "MERGE_PARQUET", _merge_for_fields(tmp_path))
    sbs_well = sv._open_well(sv.SBS_ZARR, sv.WELL)
    phe_well = sv._open_well(sv.PHE_ZARR, sv.WELL)

    viewer = napari.Viewer(show=False)
    try:
        sv._load_field(viewer, sbs_well, phe_well, "0", show_sbs=True)
        sbs_pts = viewer.layers["SBS matches [site 0]"]
        assert isinstance(sbs_pts, Points)
        assert sbs_pts.data.tolist() == [[10.0, 11.0], [20.0, 21.0]]
        assert viewer.layers["PHE matches [tile 0]"].data.tolist() == [[40.0, 41.0]]
    finally:
        viewer.close()


# ── issue #20: SBS cycles must come from the matched site, not the PHE index ──
def test_matched_sbs_site_for_tile(merge_parquet):
    assert sv.matched_sbs_site(merge_parquet, 1) == 5


def test_matched_sbs_site_picks_dominant_site(tmp_path):
    df = _full_df().iloc[[0, 0, 2]].copy()      # tile 0 → sites 5, 5, 6
    df["tile"] = 0
    assert sv.matched_sbs_site(_write_merge(tmp_path / "m.parquet", df), "0") == 5


def test_matched_sbs_site_none_when_unmatched_or_unreadable(merge_parquet, tmp_path):
    assert sv.matched_sbs_site(merge_parquet, 7) is None
    assert sv.matched_sbs_site(merge_parquet, "x") is None
    assert sv.matched_sbs_site(tmp_path / "missing.parquet", 1) is None


def test_load_field_loads_sbs_at_matched_site(monkeypatch, merge_parquet):
    monkeypatch.setattr(sv, "MERGE_PARQUET", merge_parquet)
    calls = []
    monkeypatch.setattr(sv, "_load_modality",
                        lambda viewer, well, field, tag, **kw: calls.append((tag, field)))
    monkeypatch.setattr(sv, "_add_sbs_points", lambda *a, **k: None)   # #115: the points layer is built separately
    viewer = types.SimpleNamespace(layers=[], reset_view=lambda: None)
    sv._load_field(viewer, "sbs", "phe", "1", show_sbs=True)
    assert calls == [("PHE", "1"), ("SBS", "5")]


def test_load_field_falls_back_to_phe_index_when_unmatched(monkeypatch, merge_parquet):
    monkeypatch.setattr(sv, "MERGE_PARQUET", merge_parquet)
    calls = []
    monkeypatch.setattr(sv, "_load_modality",
                        lambda viewer, well, field, tag, **kw: calls.append((tag, field)))
    monkeypatch.setattr(sv, "_add_sbs_points", lambda *a, **k: None)
    viewer = types.SimpleNamespace(layers=[], reset_view=lambda: None)
    sv._load_field(viewer, "sbs", "phe", "7", show_sbs=True)
    assert calls == [("PHE", "7"), ("SBS", "7")]
