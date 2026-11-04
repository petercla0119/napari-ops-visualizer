"""Tests for the PHE→SBS identity lookup functions (issue #4).

Pure functions under test:
  - load_phe_sbs_matches(parquet_path, field_id) -> (coords, identities)
  - build_label_identity_map(labels, coords, identities) -> dict[int, dict]
  - cell_identity_status(identity_map, label_id) -> str

Conventions mirror test_overlay.py: pyarrow parquet fixtures, the
`_HAVE_TESTDATA` skip guard, and `_RecordingViewer` for integration paths.

Run:
    python -m pytest -q test_identity.py
"""

import os
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

_TESTDATA = Path(__file__).parent / "testdata"
os.environ.setdefault("BRIEFLOW_OUTPUT", str(_TESTDATA))

import sync_viewer as sv  # noqa: E402

_HAVE_TESTDATA = (_TESTDATA / "phenotype" / "aligned_1.zarr").exists()


# ── fixture helpers ───────────────────────────────────────────────────────────

def _write_parquet(path, df):
    pq.write_table(pa.Table.from_pandas(df, preserve_index=False), str(path))
    return path


def _phe_sbs_df():
    """Synthetic merge table with both modality columns.

    tile 2 has two rows; tile 9 has one.
    Row 0 uses asymmetric (i_0=10, j_0=99) to catch coord-axis swaps.
    Row 1 has NaN gene_symbol_0 and NaN cell_barcode_0 (the primary call is absent).
    The _1 columns are brieflow's SECONDARY barcode call (#145), never the identity.
    Extra columns verify projection: they exist but must not break the read.
    """
    return pd.DataFrame(
        {
            "tile": [2, 2, 9],
            "site": [5, 5, 7],           # extra — not projected
            "i_0": [10.0, 20.0, 30.0],
            "j_0": [99.0, 88.0, 77.0],
            "i_1": [11.0, 21.0, 31.0],   # extra — not projected
            "j_1": [12.0, 22.0, 32.0],   # extra — not projected
            "cell_barcode_0": ["sbs_bc1", None, "sbs_bc3"],   # primary call = the identity
            "gene_symbol_0": ["GENE_A", None, "GENE_B"],
            "cell_barcode_1": ["second_1", "second_2", "second_3"],   # secondary call (#145): must be ignored
            "gene_symbol_1": ["WRONG_A", "WRONG_B", "WRONG_C"],
            "distance": [0.5, 1.5, 2.5],
        }
    )


@pytest.fixture
def phe_sbs_parquet(tmp_path):
    return _write_parquet(tmp_path / "merge_final.parquet", _phe_sbs_df())


# ════════════════════════════════════════════════════════════════════════════
# load_phe_sbs_matches — clear-cut
# ════════════════════════════════════════════════════════════════════════════

def test_phe_sbs_clear_coord_shape(phe_sbs_parquet):
    """tile 2 has 2 rows → coords must be (2, 2)."""
    coords, identities = sv.load_phe_sbs_matches(phe_sbs_parquet, "2")
    assert coords.shape == (2, 2)
    assert len(identities) == 2


def test_phe_sbs_clear_coord_order_not_swapped(phe_sbs_parquet):
    """i_0=10 is row, j_0=99 is col — must be (10, 99), not (99, 10)."""
    coords, _ = sv.load_phe_sbs_matches(phe_sbs_parquet, "2")
    assert tuple(coords[0]) == (10.0, 99.0)
    assert tuple(coords[1]) == (20.0, 88.0)


def test_phe_sbs_clear_identities_carry_sbs_fields(phe_sbs_parquet):
    """Identities carry the primary call (*_0 barcode / gene) and the distance (#145)."""
    _, identities = sv.load_phe_sbs_matches(phe_sbs_parquet, "9")
    assert len(identities) == 1
    assert identities[0]["barcode"] == "sbs_bc3"
    assert identities[0]["gene"] == "GENE_B"
    assert identities[0]["distance"] == pytest.approx(2.5)


def test_phe_sbs_clear_identity_keys_present(phe_sbs_parquet):
    """Each identity dict must have exactly the three expected keys."""
    _, identities = sv.load_phe_sbs_matches(phe_sbs_parquet, "2")
    for ident in identities:
        assert set(ident.keys()) == {"barcode", "gene", "distance"}


# ════════════════════════════════════════════════════════════════════════════
# load_phe_sbs_matches — edge cases
# ════════════════════════════════════════════════════════════════════════════

def test_phe_sbs_nan_gene_becomes_unmapped(phe_sbs_parquet):
    """Row with NaN gene_symbol_0 → gene == "unmapped" in identity dict."""
    _, identities = sv.load_phe_sbs_matches(phe_sbs_parquet, "2")
    # row 1 of tile 2 has NaN gene
    assert identities[1]["gene"] == "unmapped"
    assert "" not in [ident["gene"] for ident in identities]


def test_phe_sbs_nan_barcode_becomes_unmapped(phe_sbs_parquet):
    """Row with NaN cell_barcode_0 → barcode == "unmapped"."""
    _, identities = sv.load_phe_sbs_matches(phe_sbs_parquet, "2")
    assert identities[1]["barcode"] == "unmapped"


def test_phe_sbs_empty_string_gene_becomes_unmapped(tmp_path):
    """Empty-string gene_symbol_0 is also coerced to "unmapped"."""
    df = _phe_sbs_df()
    df.loc[0, "gene_symbol_0"] = ""   # not NaN, empty string
    p = _write_parquet(tmp_path / "m.parquet", df)
    _, identities = sv.load_phe_sbs_matches(p, "2")
    assert identities[0]["gene"] == "unmapped"


def test_phe_sbs_empty_string_barcode_becomes_unmapped(tmp_path):
    """Empty-string cell_barcode_0 is also coerced to "unmapped"."""
    df = _phe_sbs_df()
    df.loc[0, "cell_barcode_0"] = ""
    p = _write_parquet(tmp_path / "m.parquet", df)
    _, identities = sv.load_phe_sbs_matches(p, "2")
    assert identities[0]["barcode"] == "unmapped"


def test_phe_sbs_absent_field_returns_empty(phe_sbs_parquet):
    """Tile not in the parquet → empty coords + empty identities, no raise."""
    coords, identities = sv.load_phe_sbs_matches(phe_sbs_parquet, "999")
    assert coords.shape == (0, 2)
    assert identities == []


def test_phe_sbs_missing_file_returns_empty_no_raise(tmp_path):
    """Non-existent file → empty result, no exception."""
    coords, identities = sv.load_phe_sbs_matches(tmp_path / "nope.parquet", "2")
    assert coords.shape == (0, 2)
    assert identities == []


def test_phe_sbs_non_numeric_field_returns_empty(phe_sbs_parquet):
    coords, identities = sv.load_phe_sbs_matches(phe_sbs_parquet, "abc")
    assert coords.shape == (0, 2)
    assert identities == []


def test_phe_sbs_none_field_returns_empty(phe_sbs_parquet):
    coords, identities = sv.load_phe_sbs_matches(phe_sbs_parquet, None)
    assert coords.shape == (0, 2)
    assert identities == []


def test_phe_sbs_slim_parquet_only_needed_columns(tmp_path):
    """Works when the file contains ONLY the five projected columns."""
    df = pd.DataFrame(
        {
            "tile": [2, 9],
            "i_0": [10.0, 30.0],
            "j_0": [99.0, 77.0],
            "cell_barcode_0": ["bc_x", "bc_y"],
            "gene_symbol_0": ["GX", "GY"],
            "distance": [0.1, 0.2],
        }
    )
    p = _write_parquet(tmp_path / "slim.parquet", df)
    coords, identities = sv.load_phe_sbs_matches(p, "2")
    assert coords.shape == (1, 2)
    assert coords.tolist() == [[10.0, 99.0]]
    assert identities[0]["barcode"] == "bc_x"
    assert identities[0]["gene"] == "GX"


# ════════════════════════════════════════════════════════════════════════════
# build_label_identity_map — clear-cut
# ════════════════════════════════════════════════════════════════════════════

def _simple_labels():
    """4×4 label array with three distinct non-zero labels.

    Layout (row, col):
      label 1 at (0,0), label 2 at (2,3), label 3 at (3,1)
      all others are background (0).
    """
    arr = np.zeros((4, 4), dtype=np.int32)
    arr[0, 0] = 1
    arr[2, 3] = 2
    arr[3, 1] = 3
    return arr


def _id(b, g, d):
    return {"barcode": b, "gene": g, "distance": d}


def test_build_map_clear_distinct_labels():
    """Centroids on distinct labels → each gets mapped to its identity."""
    labels = _simple_labels()
    coords = np.array([[0.0, 0.0], [2.0, 3.0], [3.0, 1.0]])
    identities = [_id("b1", "G1", 0.1), _id("b2", "G2", 0.2), _id("b3", "G3", 0.3)]
    m = sv.build_label_identity_map(labels, coords, identities)
    assert set(m.keys()) == {1, 2, 3}
    assert m[1] == identities[0]
    assert m[2] == identities[1]
    assert m[3] == identities[2]


def test_build_map_clear_keys_are_label_pixel_values_not_row_indices():
    """The map keys come from labels[r,c], NOT from the row index k."""
    labels = np.zeros((5, 5), dtype=np.int32)
    labels[2, 2] = 42   # non-trivial label value
    coords = np.array([[2.0, 2.0]])
    identities = [_id("b", "G", 1.0)]
    m = sv.build_label_identity_map(labels, coords, identities)
    assert 42 in m
    assert 0 not in m
    assert 1 not in m


# ════════════════════════════════════════════════════════════════════════════
# build_label_identity_map — edge cases
# ════════════════════════════════════════════════════════════════════════════

def test_build_map_background_zero_skipped():
    """Centroid landing on label 0 (background) must not appear in the map."""
    labels = np.zeros((4, 4), dtype=np.int32)
    # centroid at (1,1) but labels[1,1] == 0
    coords = np.array([[1.0, 1.0]])
    identities = [_id("b", "G", 0.0)]
    m = sv.build_label_identity_map(labels, coords, identities)
    assert m == {}


def test_build_map_negative_out_of_bounds_skipped():
    labels = _simple_labels()
    coords = np.array([[-1.0, 0.0]])   # row -1 out of bounds
    identities = [_id("b", "G", 0.0)]
    m = sv.build_label_identity_map(labels, coords, identities)
    assert m == {}


def test_build_map_past_shape_out_of_bounds_skipped():
    labels = _simple_labels()   # shape (4,4)
    coords = np.array([[4.0, 0.0],   # row == h (out)
                       [0.0, 4.0]])  # col == w (out)
    identities = [_id("b1", "G1", 0.0), _id("b2", "G2", 0.0)]
    m = sv.build_label_identity_map(labels, coords, identities)
    assert m == {}


def test_build_map_empty_coords_returns_empty_dict():
    labels = _simple_labels()
    m = sv.build_label_identity_map(labels, np.empty((0, 2)), [])
    assert m == {}


def test_build_map_rounding_centroid():
    """2.6 rounds to index 3, not 2 — must land in the right pixel."""
    labels = np.zeros((5, 5), dtype=np.int32)
    labels[3, 3] = 7   # the rounded-to pixel
    labels[2, 2] = 8   # the truncated pixel (wrong)
    coords = np.array([[2.6, 2.6]])
    identities = [_id("br", "GR", 0.6)]
    m = sv.build_label_identity_map(labels, coords, identities)
    assert 7 in m          # rounded correctly
    assert 8 not in m


def test_build_map_collision_last_write_wins():
    """Two centroids in the same label cell → the last one's identity survives."""
    labels = np.ones((4, 4), dtype=np.int32)   # all cells are label 1
    coords = np.array([[0.0, 0.0], [1.0, 1.0]])
    id_first = _id("first", "GF", 0.0)
    id_last = _id("last", "GL", 9.9)
    m = sv.build_label_identity_map(labels, coords, [id_first, id_last])
    assert m[1] == id_last


# ════════════════════════════════════════════════════════════════════════════
# cell_identity_status — clear-cut
# ════════════════════════════════════════════════════════════════════════════

_SAMPLE_MAP = {
    5: {"barcode": "ACGT", "gene": "TP53", "distance": 3.14159},
}


def test_cell_identity_status_clear_present_label():
    """Present label_id → formatted string with gene, barcode, 2-decimal dist."""
    result = sv.cell_identity_status(_SAMPLE_MAP, 5)
    assert result == "cell 5: gene=TP53  barcode=ACGT  dist=3.14"


def test_cell_identity_status_clear_two_decimal_rounding():
    """distance 1.005 rounds to 1.00 or 1.01 — either way two decimal places."""
    m = {1: {"barcode": "B", "gene": "G", "distance": 1.005}}
    result = sv.cell_identity_status(m, 1)
    # just check the format, not the exact round-half value
    import re
    assert re.search(r"dist=\d+\.\d{2}$", result)


# ════════════════════════════════════════════════════════════════════════════
# cell_identity_status — edge cases (falsy label_id → "")
# ════════════════════════════════════════════════════════════════════════════

def test_cell_identity_status_zero_returns_empty():
    assert sv.cell_identity_status(_SAMPLE_MAP, 0) == ""


def test_cell_identity_status_none_returns_empty():
    assert sv.cell_identity_status(_SAMPLE_MAP, None) == ""


def test_cell_identity_status_empty_string_returns_empty():
    assert sv.cell_identity_status(_SAMPLE_MAP, "") == ""


def test_cell_identity_status_missing_label_returns_no_sbs_match():
    result = sv.cell_identity_status(_SAMPLE_MAP, 999)
    assert result == "cell 999: no SBS match"


def test_cell_identity_status_empty_map_missing():
    """An empty map still returns the "no SBS match" message for a non-zero id."""
    assert sv.cell_identity_status({}, 3) == "cell 3: no SBS match"


# ════════════════════════════════════════════════════════════════════════════
# Integration — real PHE labels + synthetic parquet (opt-in via testdata)
# ════════════════════════════════════════════════════════════════════════════

@pytest.mark.skipif(not _HAVE_TESTDATA, reason="OME-Zarr testdata dir missing (gitignored)")
def test_build_map_end_to_end_real_labels(tmp_path):
    """Load the real PHE cells labels array, plant synthetic centroids on known
    pixels, and verify build_label_identity_map produces the right label→identity
    mapping end-to-end.

    No real napari.Viewer — labels read directly from ngio.
    """
    from test_overlay import _RecordingViewer

    phe_well = sv._open_well(sv.PHE_ZARR, sv.WELL)
    viewer = _RecordingViewer()
    container = phe_well.get_image("0")
    sv._add_labels(viewer, container, "0", "PHE", visible=False)

    # Find the cells layer
    cells_layer = next(
        (ly for ly in viewer.layers if ly.name.startswith("PHE cells [")),
        None,
    )
    if cells_layer is None:
        pytest.skip("no 'cells' label found in testdata PHE field 0")

    labels = np.asarray(cells_layer.data)

    # Find two distinct non-zero label ids and their pixel locations.
    nonzero = np.argwhere(labels > 0)
    if len(nonzero) < 2:
        pytest.skip("not enough non-zero label pixels in testdata")

    # Pick two pixels with different label values.
    seen = {}
    for r, c in nonzero:
        lbl = int(labels[r, c])
        if lbl not in seen:
            seen[lbl] = (float(r), float(c))
        if len(seen) >= 2:
            break

    lbl_ids = list(seen.keys())
    synthetic_coords = np.array([seen[l] for l in lbl_ids])
    synthetic_identities = [
        {"barcode": f"bc_{l}", "gene": f"GENE_{l}", "distance": float(l) * 0.1}
        for l in lbl_ids
    ]

    m = sv.build_label_identity_map(labels, synthetic_coords, synthetic_identities)

    for i, lbl in enumerate(lbl_ids):
        assert lbl in m, f"label {lbl} not in map"
        assert m[lbl]["barcode"] == f"bc_{lbl}"
        assert m[lbl]["gene"] == f"GENE_{lbl}"
        assert m[lbl]["distance"] == pytest.approx(lbl * 0.1)

    # Also verify cell_identity_status on one of those labels works end-to-end.
    status = sv.cell_identity_status(m, lbl_ids[0])
    assert f"cell {lbl_ids[0]}:" in status
    assert "no SBS match" not in status


# ── #145: the identity is the PRIMARY call (_0); _1 is brieflow's secondary barcode ──
def test_identity_uses_the_primary_call_not_the_secondary(phe_sbs_parquet):
    # production: gene_symbol_1 is None on 62 % of merge_final rows; the mask hover said "unmapped" for them
    _, identities = sv.load_phe_sbs_matches(phe_sbs_parquet, 2)
    assert [d["gene"] for d in identities] == ["GENE_A", "unmapped"]
    assert [d["barcode"] for d in identities] == ["sbs_bc1", "unmapped"]
    assert not any(d["gene"].startswith("WRONG") or d["barcode"].startswith("second") for d in identities)


def test_modality_identity_columns_are_primary_for_both_sides():
    assert sv._MODALITY["PHE"][3:] == ("cell_barcode_0", "gene_symbol_0")
    assert sv._MODALITY["SBS"][3:] == ("cell_barcode_0", "gene_symbol_0")   # coordinates stay i_1/j_1
    assert sv._MODALITY["SBS"][:3] == ("site", "i_1", "j_1")
