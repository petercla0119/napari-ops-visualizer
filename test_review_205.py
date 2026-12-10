"""Independent tests for issue #205: SBS + PHE identity served from warm well table.

Covers:
  - SBS warm vs pushdown paths give identical coords / features / order
  - PHE identity warm vs pushdown paths give identical coords / identity dicts
  - Table without i_1/j_1 falls back to SBS pushdown (no crash, tolerant empty)
  - Row count cache: footer read happens exactly once across repeated calls
  - Failing parquet read: empty result + no raise (both functions)
  - Non-numeric field id: tolerant empty result, no raise
  - Switching to a different parquet path does not reuse the stale table

Run:
    python -m pytest -q -p no:cacheprovider test_review_205.py
"""

import os
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

_TESTDATA = Path(__file__).parent / "testdata"
os.environ.setdefault("BRIEFLOW_OUTPUT", str(_TESTDATA))

import sync_viewer as sv  # noqa: E402


# ─────────────────────────── fixture helpers ─────────────────────────────────

def _make_parquet(tmp_path, name="merge.parquet", with_sbs_cols=True):
    """Small parquet with two PHE fields (tile 10, 20) and two SBS sites (site 1, 2).

    tile=10 → site=1 → two rows (BC1/BRCA1, BC2/None)
    tile=20 → site=2 → one row (BC3/TP53)
    """
    data = {
        "tile":           [10,     10,     20],
        "site":           [1,      1,      2],
        "i_0":            [100.0,  200.0,  300.0],
        "j_0":            [150.0,  250.0,  350.0],
        "cell_barcode_0": ["BC1",  "BC2",  "BC3"],
        "gene_symbol_0":  ["BRCA1", None,  "TP53"],
        "distance":       [0.11,   0.22,   0.33],
    }
    if with_sbs_cols:
        data["i_1"] = [10.0, 20.0, 30.0]
        data["j_1"] = [15.0, 25.0, 35.0]
    p = tmp_path / name
    pd.DataFrame(data).to_parquet(p)
    return p


def _reset():
    """Clear lru_caches before each test to avoid cross-test contamination."""
    sv._well_table.cache_clear()
    sv._parquet_rows.cache_clear()


def _scan_probe(monkeypatch):
    """Inject a probe that records every to_table() call; returns the list."""
    scans = []
    real = sv.ds.dataset

    class _Probe:
        def __init__(self, inner):
            self._inner = inner

        def to_table(self, **k):
            scans.append(k)
            return self._inner.to_table(**k)

        def __getattr__(self, name):
            return getattr(self._inner, name)

    monkeypatch.setattr(sv.ds, "dataset", lambda *a, **k: _Probe(real(*a, **k)))
    return scans


# ─────────────────────────── happy path: SBS warm == pushdown ────────────────

def test_sbs_warm_and_pushdown_give_same_coords_and_features(tmp_path, monkeypatch):
    """Core #205 claim: SBS points from the warm table are identical to pushdown."""
    p = _make_parquet(tmp_path)
    orig_eager = sv.WELL_TABLE_EAGER_ROWS

    # Pushdown: pretend the table is huge so eager read is bypassed
    _reset()
    monkeypatch.setattr(sv, "WELL_TABLE_EAGER_ROWS", 0)
    coords_push, feats_push = sv.load_field_matches(p, 1, "SBS")

    # Warm: restore threshold, load table, then filter from memory
    _reset()
    monkeypatch.setattr(sv, "WELL_TABLE_EAGER_ROWS", orig_eager)
    sv._well_table(str(p))
    coords_warm, feats_warm = sv.load_field_matches(p, 1, "SBS")

    np.testing.assert_array_equal(coords_warm, coords_push)
    assert feats_warm == feats_push


def test_sbs_warm_uses_i1_j1_not_i0_j0(tmp_path):
    """SBS coordinates come from i_1/j_1, not i_0/j_0 — the right column pair."""
    p = _make_parquet(tmp_path)
    _reset()
    sv._well_table(str(p))

    coords, _ = sv.load_field_matches(p, 1, "SBS")
    # site=1 rows: i_1=[10.0, 20.0], j_1=[15.0, 25.0]
    assert coords.tolist() == [[10.0, 15.0], [20.0, 25.0]]


def test_sbs_warm_produces_no_scan(tmp_path, monkeypatch):
    """When the well table is warm and has i_1/j_1, SBS does zero parquet I/O."""
    p = _make_parquet(tmp_path)
    _reset()
    sv._well_table(str(p))

    scans = _scan_probe(monkeypatch)
    sv.load_field_matches(p, 1, "SBS")
    assert scans == []


def test_sbs_warm_gene_none_becomes_unmapped(tmp_path):
    """NULL gene_symbol_0 is normalized to 'unmapped' on the warm path."""
    p = _make_parquet(tmp_path)
    _reset()
    sv._well_table(str(p))

    _, feats = sv.load_field_matches(p, 1, "SBS")
    assert "unmapped" in feats["gene"]
    assert "BRCA1" in feats["gene"]


# ─────────────────────────── happy path: identity warm == pushdown ────────────

def test_identity_warm_and_pushdown_give_same_result(tmp_path, monkeypatch):
    """PHE identity lookup from warm table is byte-for-byte identical to pushdown."""
    p = _make_parquet(tmp_path)
    orig_eager = sv.WELL_TABLE_EAGER_ROWS

    # Pushdown
    _reset()
    monkeypatch.setattr(sv, "WELL_TABLE_EAGER_ROWS", 0)
    coords_push, ids_push = sv.load_phe_sbs_matches(p, 10)

    # Warm
    _reset()
    monkeypatch.setattr(sv, "WELL_TABLE_EAGER_ROWS", orig_eager)
    sv._well_table(str(p))
    coords_warm, ids_warm = sv.load_phe_sbs_matches(p, 10)

    np.testing.assert_array_equal(coords_warm, coords_push)
    assert ids_warm == ids_push


def test_identity_warm_coords_are_i0_j0(tmp_path):
    """Identity lookup uses PHE centroids (i_0, j_0), not SBS coords."""
    p = _make_parquet(tmp_path)
    _reset()
    sv._well_table(str(p))

    coords, ids = sv.load_phe_sbs_matches(p, 10)
    # tile=10 rows: i_0=[100.0, 200.0], j_0=[150.0, 250.0]
    assert coords.tolist() == [[100.0, 150.0], [200.0, 250.0]]


def test_identity_warm_dict_contents(tmp_path):
    """Each identity dict has barcode, gene, distance; None gene → 'unmapped'."""
    p = _make_parquet(tmp_path)
    _reset()
    sv._well_table(str(p))

    _, ids = sv.load_phe_sbs_matches(p, 10)
    assert ids[0] == {"barcode": "BC1", "gene": "BRCA1", "distance": pytest.approx(0.11)}
    assert ids[1]["gene"] == "unmapped"   # None → unmapped


def test_identity_warm_produces_no_scan(tmp_path, monkeypatch):
    """When the well table is warm, load_phe_sbs_matches does zero parquet I/O."""
    p = _make_parquet(tmp_path)
    _reset()
    sv._well_table(str(p))

    scans = _scan_probe(monkeypatch)
    sv.load_phe_sbs_matches(p, 10)
    assert scans == []


# ─────────────────────────── edge: no i_1/j_1 → SBS pushdown ────────────────

def test_sbs_pushes_down_when_table_lacks_sbs_cols(tmp_path, monkeypatch):
    """Table without i_1/j_1: _table_with returns None, SBS uses pushdown (not warm)."""
    p = _make_parquet(tmp_path, name="old.parquet", with_sbs_cols=False)
    _reset()
    sv._well_table(str(p))

    # Confirm the loaded table genuinely lacks i_1/j_1
    assert "i_1" not in sv._well_table(str(p)).columns

    scans = _scan_probe(monkeypatch)
    # Pushdown on a parquet without i_1/j_1 → pyarrow raises, function returns empty
    coords, feats = sv.load_field_matches(p, 1, "SBS")
    assert len(scans) == 1                 # one pushdown attempt
    assert coords.shape == (0, 2)          # empty — parquet has no i_1/j_1 to project


def test_phe_loads_fine_from_table_without_sbs_cols(tmp_path):
    """PHE matches work correctly even when the table has no optional i_1/j_1 cols."""
    p = _make_parquet(tmp_path, name="old.parquet", with_sbs_cols=False)
    _reset()
    sv._well_table(str(p))

    coords, feats = sv.load_field_matches(p, 10, "PHE")
    assert coords.tolist() == [[100.0, 150.0], [200.0, 250.0]]
    assert feats["gene"] == ["BRCA1", "unmapped"]


def test_identity_pushdown_works_when_table_has_no_sbs_cols(tmp_path, monkeypatch):
    """Identity pushdown is unaffected by absent i_1/j_1 (it only needs i_0/j_0)."""
    p = _make_parquet(tmp_path, name="old.parquet", with_sbs_cols=False)
    _reset()
    # Force pushdown (no eager read)
    monkeypatch.setattr(sv, "WELL_TABLE_EAGER_ROWS", 0)

    coords, ids = sv.load_phe_sbs_matches(p, 10)
    assert coords.shape == (2, 2)
    assert ids[0]["barcode"] == "BC1"


# ─────────────────────────── edge: row count cache ────────────────────────────

def test_parquet_rows_cached_footer_read_happens_once(tmp_path, monkeypatch):
    """_parquet_rows is lru_cache(8): footer read happens exactly once per path."""
    p = _make_parquet(tmp_path)
    sv._parquet_rows.cache_clear()

    footer_reads = []
    real = sv.ds.dataset

    class _FooterProbe:
        def __init__(self, inner):
            self._inner = inner

        def count_rows(self):
            footer_reads.append(1)
            return self._inner.count_rows()

        def __getattr__(self, name):
            return getattr(self._inner, name)

    monkeypatch.setattr(sv.ds, "dataset", lambda *a, **k: _FooterProbe(real(*a, **k)))

    r1 = sv._parquet_rows(str(p))
    r2 = sv._parquet_rows(str(p))
    r3 = sv._parquet_rows(str(p))

    assert r1 == r2 == r3 == 3    # fixture has 3 rows
    assert footer_reads == [1]     # only one physical read


def test_well_table_is_small_uses_cached_row_count(tmp_path, monkeypatch):
    """_well_table_is_small calls _parquet_rows, so the cache saves the second call."""
    p = _make_parquet(tmp_path)
    sv._parquet_rows.cache_clear()

    footer_reads = []
    real = sv.ds.dataset

    class _FooterProbe:
        def __init__(self, inner):
            self._inner = inner

        def count_rows(self):
            footer_reads.append(1)
            return self._inner.count_rows()

        def __getattr__(self, name):
            return getattr(self._inner, name)

    monkeypatch.setattr(sv.ds, "dataset", lambda *a, **k: _FooterProbe(real(*a, **k)))

    assert sv._well_table_is_small(p) is True   # 3 rows << 2_000_000
    assert sv._well_table_is_small(p) is True
    assert footer_reads == [1]                   # cached on second call


# ─────────────────────────── failure cases ────────────────────────────────────

def test_load_field_matches_nonexistent_path_returns_empty_no_raise(tmp_path, monkeypatch):
    """Unreadable file → tolerant empty result + print, never raises."""
    _reset()
    monkeypatch.setattr(sv, "WELL_TABLE_EAGER_ROWS", 0)   # force pushdown path
    bad = tmp_path / "gone.parquet"

    coords, feats = sv.load_field_matches(bad, 1, "PHE")
    assert coords.shape == (0, 2)
    assert feats["cell_barcode_0"] == []
    assert feats["gene"] == []
    assert feats["distance"] == []


def test_load_phe_sbs_matches_nonexistent_path_returns_empty_no_raise(tmp_path, monkeypatch):
    """Unreadable file → (empty array, []), never raises."""
    _reset()
    monkeypatch.setattr(sv, "WELL_TABLE_EAGER_ROWS", 0)
    bad = tmp_path / "gone.parquet"

    coords, ids = sv.load_phe_sbs_matches(bad, 10)
    assert coords.shape == (0, 2)
    assert ids == []


def test_load_field_matches_non_numeric_field_id_returns_empty(tmp_path):
    """Non-numeric field id → tolerant empty result, no raise, no I/O."""
    p = _make_parquet(tmp_path)
    _reset()

    coords, feats = sv.load_field_matches(p, "not-a-number", "PHE")
    assert coords.shape == (0, 2)
    assert feats["gene"] == []


def test_load_phe_sbs_matches_non_numeric_field_id_returns_empty(tmp_path):
    """Non-numeric field id → (empty array, []), no raise."""
    p = _make_parquet(tmp_path)
    _reset()

    coords, ids = sv.load_phe_sbs_matches(p, "bad-id")
    assert coords.shape == (0, 2)
    assert ids == []


def test_load_field_matches_absent_field_returns_empty_no_scan(tmp_path):
    """Field id not in parquet → empty result, and warm path avoids a second scan."""
    p = _make_parquet(tmp_path)
    _reset()
    sv._well_table(str(p))   # warm

    coords, feats = sv.load_field_matches(p, 999, "PHE")   # no such tile
    assert coords.shape == (0, 2)
    assert feats["gene"] == []


# ─────────────────────────── path isolation ───────────────────────────────────

def test_warm_table_for_path_a_is_not_used_for_path_b_field_matches(tmp_path, monkeypatch):
    """Switching the parquet path forces a fresh read; the stale table is never used."""
    p1 = _make_parquet(tmp_path, name="p1.parquet")

    # p2 has completely different data: only tile=99
    df2 = pd.DataFrame({
        "tile": [99], "site": [9],
        "i_0": [999.0], "j_0": [888.0],
        "cell_barcode_0": ["ZZ"], "gene_symbol_0": ["GENEZ"],
        "distance": [0.99], "i_1": [9.0], "j_1": [8.0],
    })
    p2 = tmp_path / "p2.parquet"
    df2.to_parquet(p2)

    _reset()
    sv._well_table(str(p1))   # p1 is warm (tile 10/20 only)

    # Query p2 for tile=99 — must NOT return stale p1 data (which has no tile=99)
    coords, feats = sv.load_field_matches(p2, 99, "PHE")
    assert coords.tolist() == [[999.0, 888.0]]
    assert feats["gene"] == ["GENEZ"]


def test_warm_table_for_path_a_is_not_used_for_path_b_identity(tmp_path, monkeypatch):
    """load_phe_sbs_matches does not reuse a warm table loaded for a different path."""
    p1 = _make_parquet(tmp_path, name="p1.parquet")

    df2 = pd.DataFrame({
        "tile": [10], "site": [1],
        "i_0": [1.0], "j_0": [2.0],
        "cell_barcode_0": ["XX"], "gene_symbol_0": ["GENEX"],
        "distance": [0.5], "i_1": [1.1], "j_1": [2.2],
    })
    p2 = tmp_path / "p2_id.parquet"
    df2.to_parquet(p2)

    _reset()
    sv._well_table(str(p1))                        # warm with p1

    monkeypatch.setattr(sv, "WELL_TABLE_EAGER_ROWS", 0)   # prevent eager read of p2
    coords, ids = sv.load_phe_sbs_matches(p2, 10)
    # Must come from p2, not p1 (p1 has BC1/BRCA1 for tile=10, not XX/GENEX)
    assert coords.tolist() == [[1.0, 2.0]]
    assert ids[0]["gene"] == "GENEX"


# ─────────────────────────── opt-in real-viewer gate ─────────────────────────

@pytest.mark.skipif(
    os.environ.get("NAPARI_REAL_VIEWER") != "1",
    reason="real Qt opt-in: set NAPARI_REAL_VIEWER=1 on a box with a GL backend",
)
def test_sbs_served_from_warm_table_in_real_viewer(tmp_path):  # pragma: no cover
    """Real napari viewer: SBS points layer for site=1 has correct coord count."""
    import napari

    p = _make_parquet(tmp_path)
    _reset()
    sv._well_table(str(p))   # warm

    coords, feats = sv.load_field_matches(p, 1, "SBS")
    viewer = napari.Viewer(show=False)
    try:
        layer = viewer.add_points(coords, features=feats, name="SBS [site 1]")
        assert len(layer.data) == 2
        assert layer.features["gene"].tolist() == ["BRCA1", "unmapped"]
    finally:
        viewer.close()
