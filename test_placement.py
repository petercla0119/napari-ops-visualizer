"""Vendored placement reader is pinned to brieflow's own numbers (plate 4 A1).

`fixtures/placement_fixture_4A1.csv` is 8 rows (4 tiles x 2 modalities) cut from the
`positions_placement.parquet` brieflow wrote for plate 4 well A1 (rot90=2, flipud=True,
threshold 5) on 2026-10-16. `fixtures/placement_reference_4A1.json` holds, per tile,
pixel coordinates and the um positions brieflow's `tile_pixel_to_um` returned for them
(brieflow `feat/positions-persist-placement @ e7a80eb`). If this test fails after a
brieflow change, re-copy the four functions in placement.py and regenerate the
reference -- never "fix" the vendored math by hand.

Run:
    python -m pytest -q test_placement.py
"""

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import placement as pl

FIX = Path(__file__).parent / "fixtures"


def _fixture_table():
    return pd.read_csv(FIX / "placement_fixture_4A1.csv")


def test_matches_brieflow_reference_to_1e9_um():
    placement = pl.placement_from_table(_fixture_table())
    ref = json.loads((FIX / "placement_reference_4A1.json").read_text())
    assert len(ref) == 8
    for key, case in ref.items():
        modality, tile = key.split(":")
        got = pl.tile_pixel_to_um(placement[modality], int(tile), case["pixels"])
        np.testing.assert_allclose(got, np.asarray(case["um"]), atol=1e-9, rtol=0)


def test_placement_shape_from_table():
    placement = pl.placement_from_table(_fixture_table())
    assert set(placement) == {"phenotype", "sbs"}
    phe = placement["phenotype"]
    assert phe["dimensions"] == (3200, 3200)
    assert phe["orientation"] == (True, False, 2)
    assert phe["matrix"].shape == (2, 2) and phe["radial"].shape == (2,)
    assert list(phe["tiles"].columns) == ["x_pos", "y_pos", "dx", "dy", "source"]
    assert phe["tiles"].index.name == "tile"


def test_load_placement_reads_parquet_via_fsspec(tmp_path):
    # Local path exercises the real fsspec LocalFileSystem branch end to end; gs://
    # takes the same code with token="cloud" (verified on the VM, not unit-testable here).
    pq = pytest.importorskip("pyarrow")
    path = tmp_path / "positions_placement.parquet"
    _fixture_table().to_parquet(path, index=False)
    placement = pl.load_placement(str(path))
    ref = json.loads((FIX / "placement_reference_4A1.json").read_text())
    case = ref["sbs:111"]
    np.testing.assert_allclose(
        pl.tile_pixel_to_um(placement["sbs"], 111, case["pixels"]),
        np.asarray(case["um"]),
        atol=1e-9,
        rtol=0,
    )
    assert pq is not None


# ── #32: SBS site → PHE tile registration ───────────────────────────────────────
def _full_fixture_placement():
    return pl.placement_from_table(pd.read_csv(FIX / "placement_fixture_4A1.csv"))


def test_sbs_to_phe_affine_pins_plate4_tile443_site135():
    import sync_viewer as sv
    aff = sv.sbs_to_phe_affine(_full_fixture_placement(), 443, 135)
    # computed from the real placement on the VM 2026-10-21 (proto32.py)
    exp = np.array([[3.722278, 0.04268, -1045.217867], [-0.040502, 3.721308, -1846.692409], [0, 0, 1]])
    np.testing.assert_allclose(aff, exp, atol=2e-3)
    # merge_final cell pairs (tile 443 / site 135): SBS centroid → PHE centroid within ~10 px
    pairs = np.array([[310.42, 2072.45, 353.47, 1055.05], [470.07, 1614.71, 396.86, 933.72],
                      [741.95, 1281.67, 471.03, 844.80], [2461.35, 2002.63, 929.97, 1043.76]])
    pred = np.column_stack([pairs[:, 2], pairs[:, 3], np.ones(4)]) @ aff[:2].T
    assert np.all(np.hypot(pred[:, 0] - pairs[:, 0], pred[:, 1] - pairs[:, 1]) < 10)


def test_sbs_to_phe_affine_is_consistent_with_both_placements():
    import sync_viewer as sv
    plc = _full_fixture_placement()
    aff = sv.sbs_to_phe_affine(plc, 443, 135)
    inv = np.linalg.inv(aff)
    # centre ~1.4 µm, corners up to ~5.6 µm: the un-fitted radial terms are the remainder
    for p, tol in (([1599.5, 1599.5], 2.0), ([0.0, 0.0], 7.0), ([3199.0, 0.0], 7.0),
                   ([0.0, 3199.0], 7.0), ([3199.0, 3199.0], 7.0)):
        s = (inv @ np.array([p[0], p[1], 1.0]))[:2]
        um_phe = pl.tile_pixel_to_um(plc["phenotype"], 443, [p])[0]
        um_sbs = pl.tile_pixel_to_um(plc["sbs"], 135, [s])[0]
        assert np.hypot(*(um_phe - um_sbs)) < tol


def test_affine_for_ndim_embeds_in_the_last_two_axes():
    import sync_viewer as sv
    aff = np.array([[2.0, 0.0, 5.0], [0.0, 3.0, 7.0], [0.0, 0.0, 1.0]])
    a3 = sv._affine_for_ndim(aff, 3)
    assert a3.shape == (4, 4) and a3[0, 0] == 1 and a3[1, 1] == 2 and a3[2, 2] == 3
    assert a3[1, 3] == 5 and a3[2, 3] == 7 and np.array_equal(sv._affine_for_ndim(aff, 2), aff)
    assert sv._affine_for_ndim(None, 3) is None


def test_sbs_registration_is_tolerant_and_wired_at_both_sbs_build_sites(monkeypatch):
    import inspect
    import sync_viewer as sv
    monkeypatch.setattr(sv, "PLACEMENT_PARQUET", "/nonexistent/positions_placement.parquet")
    sv._full_placement_for.cache_clear()
    assert sv.sbs_registration("443", "135") is None       # no placement → unregistered, no raise
    # #86: Show pheno masks no longer builds SBS masks; #115: both SBS build paths go through _build_sbs,
    # which registers every site once
    assert "sbs_registration(field, s)" in inspect.getsource(sv._build_sbs)
    assert "_build_sbs(" in inspect.getsource(sv._load_field) and "_build_sbs(" in inspect.getsource(sv.FieldNavigator._toggle_sbs)
    assert "sbs_registration" not in inspect.getsource(sv.FieldNavigator._toggle_masks)
