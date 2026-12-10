"""Field-mode matches reuse the cached well table (issue #96) and a field-load
timing guard (issue #100).

`load_field_matches` used a fresh pyarrow pushdown scan on every prev/next/load.
The PHE path now filters the in-memory `_well_table` instead: reused when it is
already warm (whole-well mode, gene query), read once on the first field when
the parquet is below `WELL_TABLE_EAGER_ROWS` (VM measurement: 0.85 s for the
593k-row well vs 0.6-0.7 s per pushdown), pushdown only for a huge table. Since
#205 the table also carries `i_1` / `j_1` when the parquet has them, so the SBS
points and the PHE identity lookup are served from it too.

Run:
    python -m pytest -q test_field_matches_cache.py
"""
import os
import time
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

_TESTDATA = Path(__file__).parent / "testdata"
os.environ.setdefault("BRIEFLOW_OUTPUT", str(_TESTDATA))

import sync_viewer as sv  # noqa: E402

_HAVE_TESTDATA = (_TESTDATA / "phenotype" / "aligned_1.zarr").exists()


def _parquet(tmp_path):
    df = pd.DataFrame({
        "tile": [7, 7, 8], "site": [1, 1, 2],
        "i_0": [1.0, 2.0, 3.0], "j_0": [4.0, 5.0, 6.0], "i_1": [0.1, 0.2, 0.3], "j_1": [0.4, 0.5, 0.6],
        "cell_barcode_0": ["a", "b", "c"], "cell_barcode_1": ["x", "y", "z"],
        "gene_symbol_0": ["TP53", None, "FUS"], "gene_symbol_1": ["TP53", "FUS", "FUS"],
        "distance": [0.1, 0.2, 0.3],
    })
    p = tmp_path / "merge_final.parquet"; df.to_parquet(p); return p


def _count_scans(monkeypatch):
    """Log every `to_table` read (the costly part); `count_rows` is footer-only and free."""
    reads = []
    real = sv.ds.dataset

    class _Counting:
        def __init__(self, inner): self._inner = inner
        def to_table(self, **k): reads.append(k); return self._inner.to_table(**k)
        def __getattr__(self, name): return getattr(self._inner, name)

    monkeypatch.setattr(sv.ds, "dataset", lambda *a, **k: _Counting(real(*a, **k)))
    return reads


def test_cold_small_table_is_read_once_then_served_from_memory(tmp_path, monkeypatch):
    """Measured on the VM: one well table (593k rows) reads in 0.85 s vs 0.6-0.7 s
    per-field pushdown, so below the row cap the first PHE field warms it."""
    p = _parquet(tmp_path); sv._well_table.cache_clear()
    reads = _count_scans(monkeypatch)
    coords, feats = sv.load_field_matches(p, 7, "PHE")
    assert len(reads) == 1 and reads[0].get("columns") == sv._WELL_COLS + ["i_1", "j_1"]   # the whole-well read, not a pushdown
    assert sv._well_table.cache_info().currsize == 1
    np.testing.assert_array_equal(coords, [[1.0, 4.0], [2.0, 5.0]])
    assert feats["gene"] == ["TP53", "unmapped"]
    assert sv.load_field_matches(p, 8, "PHE")[0].tolist() == [[3.0, 6.0]] and len(reads) == 1


def test_cold_large_table_pushes_down_and_does_not_read_the_whole_table(tmp_path, monkeypatch):
    p = _parquet(tmp_path); sv._well_table.cache_clear()
    monkeypatch.setattr(sv, "WELL_TABLE_EAGER_ROWS", 0)                      # pretend it is huge
    reads = _count_scans(monkeypatch)
    coords, feats = sv.load_field_matches(p, 7, "PHE")
    assert len(reads) == 1 and "filter" in reads[0] and sv._well_table.cache_info().currsize == 0
    np.testing.assert_array_equal(coords, [[1.0, 4.0], [2.0, 5.0]])


def test_warm_cache_serves_phe_fields_without_a_new_scan(tmp_path, monkeypatch):
    p = _parquet(tmp_path); sv._well_table.cache_clear()
    sv._well_table(str(p))                                   # whole-well / gene query warmed it
    scans = _count_scans(monkeypatch)
    coords, feats = sv.load_field_matches(p, 7, "PHE")
    assert scans == []                                       # no parquet I/O
    np.testing.assert_array_equal(coords, [[1.0, 4.0], [2.0, 5.0]])
    assert feats == {"cell_barcode_0": ["a", "b"], "gene": ["TP53", "unmapped"], "distance": [0.1, 0.2]}
    assert sv.load_field_matches(p, 99, "PHE")[0].shape == (0, 2)   # absent field -> empty, still no scan
    assert scans == []


def test_warm_cache_for_another_parquet_is_not_used(tmp_path, monkeypatch):
    p = _parquet(tmp_path); sv._well_table.cache_clear()
    other = tmp_path / "other.parquet"
    pd.DataFrame({"tile": [7], "site": [1], "i_0": [9.0], "j_0": [9.0], "cell_barcode_0": ["q"], "gene_symbol_0": ["Q"], "distance": [0.0]}).to_parquet(other)
    sv._well_table(str(other))
    monkeypatch.setattr(sv, "WELL_TABLE_EAGER_ROWS", 0)
    scans = _count_scans(monkeypatch)
    coords, _ = sv.load_field_matches(p, 7, "PHE")
    assert len(scans) == 1 and "filter" in scans[0] and coords.tolist() == [[1.0, 4.0], [2.0, 5.0]]


def test_sbs_points_come_from_the_warm_table(tmp_path, monkeypatch):
    """#205: the SBS points of each site were a pushdown per site (0.35-0.7 s over
    GCS) although the table was in memory; same rows and features, no scan."""
    p = _parquet(tmp_path); sv._well_table.cache_clear(); sv._well_table(str(p))
    scans = _count_scans(monkeypatch)
    coords, feats = sv.load_field_matches(p, 1, "SBS")
    assert scans == [] and coords.tolist() == [[0.1, 0.4], [0.2, 0.5]]
    assert feats["cell_barcode_0"] == ["a", "b"] and feats["gene"] == ["TP53", "unmapped"]   # #145: primary call, not _1
    sv._well_table.cache_clear()
    monkeypatch.setattr(sv, "WELL_TABLE_EAGER_ROWS", 0)
    pushed = sv.load_field_matches(p, 1, "SBS")                         # the pushdown gives the same answer
    assert pushed[0].tolist() == coords.tolist() and pushed[1] == feats and len(scans) == 1


def test_sbs_pushes_down_when_the_table_has_no_sbs_coordinates(tmp_path, monkeypatch):
    p = _parquet(tmp_path); sv._well_table.cache_clear()
    old = tmp_path / "old.parquet"
    pd.read_parquet(p).drop(columns=["i_1", "j_1"]).to_parquet(old)
    sv._well_table(str(old))
    assert "i_1" not in sv._well_table(str(old)).columns              # optional columns stay optional
    scans = _count_scans(monkeypatch)
    assert sv.load_field_matches(old, 1, "SBS")[0].shape == (0, 2) and len(scans) == 1   # pushdown; no i_1 -> empty


def test_identity_lookup_comes_from_the_warm_table(tmp_path, monkeypatch):
    p = _parquet(tmp_path); sv._well_table.cache_clear()
    monkeypatch.setattr(sv, "WELL_TABLE_EAGER_ROWS", 0)
    cold = sv.load_phe_sbs_matches(p, 7)                      # pushdown
    sv._well_table(str(p))
    scans = _count_scans(monkeypatch)
    warm = sv.load_phe_sbs_matches(p, 7)
    assert scans == [] and warm[0].tolist() == cold[0].tolist() and warm[1] == cold[1]
    assert warm[1][1] == {"barcode": "b", "gene": "unmapped", "distance": 0.2}


def test_parquet_row_count_is_read_once(tmp_path, monkeypatch):
    p = _parquet(tmp_path); sv._parquet_rows.cache_clear()
    counts = []
    real = sv.ds.dataset

    class _C:
        def __init__(self, inner): self._inner = inner
        def count_rows(self): counts.append(1); return self._inner.count_rows()
        def __getattr__(self, name): return getattr(self._inner, name)
    monkeypatch.setattr(sv.ds, "dataset", lambda *a, **k: _C(real(*a, **k)))
    assert sv._well_table_is_small(p) and sv._well_table_is_small(p) and counts == [1]


# ── #100: end-to-end field load ceiling (fixture zarr, fake viewer, no Qt) ─────
@pytest.mark.skipif(not _HAVE_TESTDATA, reason="OME-Zarr testdata dir missing (gitignored)")
def test_field_load_stays_under_the_ceiling(monkeypatch):
    """Loose ceiling: guards against O(n) regressions (re-reading the parquet N
    times, eager image reads), not against xpra rendering latency."""
    from test_overlay import _RecordingViewer
    sbs_well = sv._open_well(sv.SBS_ZARR, sv.WELL)
    phe_well = sv._open_well(sv.PHE_ZARR, sv.WELL)
    viewer = _RecordingViewer()
    sv._load_field(viewer, sbs_well, phe_well, "0", show_sbs=True)        # warm the store handles
    t0 = time.perf_counter()
    for _ in range(3):
        sv._load_field(_RecordingViewer(), sbs_well, phe_well, "0", show_sbs=True)
    per_field = (time.perf_counter() - t0) / 3
    assert per_field < sv.FIELD_LOAD_CEILING_S, f"{per_field:.2f}s per field"
