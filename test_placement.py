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
