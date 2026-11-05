"""Gene query (issue #6): cached well inputs, the gene filter, the marker layer, navigator wiring.

Same conventions as test_whole_well.py: fixture placement, a fake viewer instead of napari,
widget wiring checked by source inspection.

Run:
    python -m pytest -q test_gene_query.py
"""

import inspect
import re
import types
from pathlib import Path

import numpy as np
import pandas as pd

import pytest

import placement as pl
import sync_viewer as sv

FIX = Path(__file__).parent / "fixtures"
CANVAS = {"origin_um": [21659.717626835267, -37012.785751371506], "um_per_px": 0.325}


def _placement():
    return pl.placement_from_table(pd.read_csv(FIX / "placement_fixture_4A1.csv"))["phenotype"]


def _table():
    return pd.DataFrame({
        "tile": [320, 320, 959, 959, 999, 320],
        "site": [1, 1, 2, 2, 3, 1],
        "i_0": [100.0, 3000.0, 1600.0, 10.0, 5.0, 50.0],
        "j_0": [200.0, 10.0, 1600.0, 20.0, 5.0, 60.0],
        "cell_barcode_0": ["AAA", "CCC", "GGG", "TTT", "ACG", "CGT"],
        "gene_symbol_0": ["TP53", None, "tp53", "ATP6V1G3", "TP53", "[]"],
        "distance": [0.5, 1.5, 2.5, 3.5, 4.5, 5.5],
    })


@pytest.fixture(autouse=True)
def _fresh_caches():
    for fn in (sv._well_table, sv._placement_for, sv._canvas_for):
        fn.cache_clear()
    yield
    for fn in (sv._well_table, sv._placement_for, sv._canvas_for):
        fn.cache_clear()


# ── 1. gene filter ──────────────────────────────────────────────────────────────
def test_gene_matches_is_case_insensitive_and_trimmed():
    df = _table()
    hit = sv.gene_matches(df, " tp53 ")
    assert hit["cell_barcode_0"].tolist() == ["AAA", "GGG", "ACG"]
    assert sv.gene_matches(df, "ATP6V1G3")["tile"].tolist() == [959]
    assert len(sv.gene_matches(df, "NOPE")) == 0
    assert len(sv.gene_matches(df, "")) == 0 and len(sv.gene_matches(df, None)) == 0
    assert len(sv.gene_matches(df, "none")) == 0          # nulls never match by name
    assert len(sv.gene_matches(df.iloc[0:0], "TP53")) == 0


# ── 2. cached inputs ────────────────────────────────────────────────────────────
def test_well_inputs_are_read_once_and_failures_are_not_cached(tmp_path):
    merge = tmp_path / "merge_final.parquet"
    df = _table(); df["unrelated_wide_column"] = 0.0
    df.to_parquet(merge, index=False)
    t1 = sv._well_table(str(merge)); t2 = sv._well_table(str(merge))
    assert t1 is t2 and list(t1.columns) == sv._WELL_COLS and len(t1) == 6

    plc = tmp_path / "positions_placement.parquet"
    pd.read_csv(FIX / "placement_fixture_4A1.csv").to_parquet(plc, index=False)
    assert sv._placement_for(str(plc)) is sv._placement_for(str(plc))

    with pytest.raises(Exception):
        sv._well_table(str(tmp_path / "missing.parquet"))
    assert sv._well_table.cache_info().currsize == 1   # the failure was not stored

    # load_well_points still works and reuses the cache
    coords, feats, total = sv.load_well_points(merge, plc, CANVAS, limit=100)
    assert total == 6 and coords.shape == (5, 2)         # tile 999 is not in the placement
    assert sv._well_table.cache_info().hits >= 2


def test_canvas_for_requires_the_positions_canvas(monkeypatch):
    monkeypatch.setattr(sv, "_read_zarr_attrs", lambda url: {"positions_canvas": CANVAS})
    assert sv._canvas_for("gs://x/phenotype_well.zarr") is sv._canvas_for("gs://x/phenotype_well.zarr")
    monkeypatch.setattr(sv, "_read_zarr_attrs", lambda url: {})
    with pytest.raises(ValueError):
        sv._canvas_for("gs://x/other.zarr")


# ── 3. the ring layer on a fake viewer ──────────────────────────────────────────
class _Events:
    def __init__(self):
        self.current_size = self
        self.current_symbol = self

    def connect(self, fn):
        pass


class _FakeLayer:
    def __init__(self, coords, kw):
        self.coords, self.kw = coords, kw
        self.name = kw.get("name")
        self.events = _Events()
        self.mouse_move_callbacks = []
        self.mouse_drag_callbacks = []
        self.size = self.current_size = kw.get("size", 12)


class _Null:
    def __enter__(self):
        return self

    def __exit__(self, *a):
        return False


class _FakeViewer:
    def __init__(self):
        self.layers = []
        self.status = ""

    def add_points(self, coords, **kw):
        ly = _FakeLayer(coords, kw); self.layers.append(ly); return ly


def test_add_gene_layer_rings_every_hit_and_replaces_itself(monkeypatch):
    monkeypatch.setattr(sv, "_quiet_selection", lambda v: _Null())
    viewer = _FakeViewer()
    viewer.layers.append(_FakeLayer(np.zeros((1, 2)), {"name": "PHE well matches"}))
    df = _table(); placement = _placement()

    coords, tiles = sv._add_gene_layer(viewer, "tp53", sv.gene_matches(df, "tp53"), placement, CANVAS)
    assert [ly.name for ly in viewer.layers] == ["PHE well matches", "gene TP53"]
    assert tiles == [320, 959, 999] and coords.shape == (2, 2)    # tile 999 not in the placement
    exp, _, _ = sv.canvas_points(sv.gene_matches(df, "tp53"), placement, CANVAS)
    np.testing.assert_allclose(coords, exp)
    kw = viewer.layers[1].kw
    assert kw["symbol"] == "cross" and kw["canvas_size_limits"][0] >= 8
    assert kw["features"]["gene"] == ["TP53", "tp53"]
    assert len(viewer.layers[1].mouse_move_callbacks) == 1

    # a second query replaces the layer instead of stacking one more
    sv._add_gene_layer(viewer, "ATP6V1G3", sv.gene_matches(df, "ATP6V1G3"), placement, CANVAS)
    assert [ly.name for ly in viewer.layers] == ["PHE well matches", "gene ATP6V1G3"]

    # no hits: the old layer goes, nothing is added
    coords, tiles = sv._add_gene_layer(viewer, "NOPE", sv.gene_matches(df, "NOPE"), placement, CANVAS)
    assert [ly.name for ly in viewer.layers] == ["PHE well matches"]
    assert coords.shape == (0, 2) and tiles == []


# ── 4. navigator wiring ─────────────────────────────────────────────────────────
def test_field_navigator_wires_the_gene_query_and_keeps_it_out_of_per_field():
    src = inspect.getsource(sv.FieldNavigator)
    assert "self._find.clicked.connect(self._find_gene)" in src
    assert "self._next_hit.clicked.connect(self._go_next_hit)" in src
    assert "self._gene, self._find, self._prev_hit, self._next_hit" in src        # in the dock (#59)
    per_field = inspect.getsource(sv.FieldNavigator._per_field.fget)
    assert "_gene" not in per_field and "_find" not in per_field  # usable from field mode
    assert re.search(r"self\._labels\s*=", src) is None             # magicgui reserved name
    find = inspect.getsource(sv.FieldNavigator._find_gene)
    assert "self._show_well.value = True" not in find              # #33: Find stays in the current mode
    assert "gene_hits(" in find and "_draw_gene_rings()" in find
    toggle = inspect.getsource(sv.FieldNavigator._toggle_well)
    assert "_clear_hits()" not in toggle                           # #33: the query survives a mode switch
    assert toggle.count("_show_hit()") == 2                        # current hit stays in view both ways
    assert "_draw_gene_rings()" in inspect.getsource(sv.FieldNavigator._go_load)


# ── 5. both modes (#33) ─────────────────────────────────────────────────────────
def test_gene_hits_are_sorted_and_carry_canvas_positions_when_available():
    df = _table()
    hits, rows = sv.gene_hits(df, "tp53", _placement(), CANVAS)
    assert list(hits["tile"]) == sorted(hits["tile"]) == [320, 959, 999] and len(rows) == 3
    assert hits.loc[hits["tile"] != 999, ["row", "col"]].notna().all().all()
    assert hits.loc[hits["tile"] == 999, "row"].isna().all()   # tile 999 is not in the placement
    # without a canvas (no well image): same hits, no positions
    hits2, _ = sv.gene_hits(df, "tp53")
    assert list(hits2["tile"]) == list(hits["tile"]) and hits2["row"].isna().all()
    assert len(sv.gene_hits(df, "NOPE")[0]) == 0


def test_hit_target_per_mode():
    import pandas as pd
    hits = pd.DataFrame({"tile": [5, 7], "i_0": [10.0, 20.0], "j_0": [11.0, 21.0],
                         "row": [100.0, np.nan], "col": [200.0, np.nan]})
    assert sv.hit_target(hits, 0, True, "5") == ("well", 100.0, 200.0)
    assert sv.hit_target(hits, 1, True, "5") is None                       # no canvas position
    assert sv.hit_target(hits, 0, False, "5") == ("same", 10.0, 11.0)
    assert sv.hit_target(hits, 1, False, "5") == ("jump", "7", 20.0, 21.0)


def test_tile_gene_layer_rings_only_the_loaded_tile():
    import pandas as pd
    viewer = _FakeViewer()
    viewer.layers.append(_FakeLayer(np.empty((0, 2)), {"name": "PHE [tile 7]"}))
    hits = pd.DataFrame({"tile": [5, 7, 7], "i_0": [1.0, 2.0, 3.0], "j_0": [1.0, 2.0, 3.0]})
    assert sv._add_tile_gene_layer(viewer, "tp53", hits, "7") == 2
    assert [ly.name for ly in viewer.layers] == ["PHE [tile 7]", "gene TP53 [tile 7]"]
    assert len(viewer.layers[1].coords) == 2 and viewer.layers[1].kw["symbol"] == "cross"
    assert sv._add_tile_gene_layer(viewer, "tp53", hits, "9") == 0       # replaces, draws nothing
    assert [ly.name for ly in viewer.layers] == ["PHE [tile 7]"]


def test_tile_gene_cross_follows_the_size_slider():
    """#60: the tile-mode cross ignored the layer-controls size slider — only the
    well-mode layer had _mirror_current_style. Opacity worked, size did not."""
    import pandas as pd

    class _Emitter:
        def __init__(self):
            self.cbs = []

        def connect(self, fn):
            self.cbs.append(fn)

        def emit(self):
            for fn in self.cbs:
                fn(None)

    class _SliderLayer(_FakeLayer):
        def __init__(self, coords, kw):
            super().__init__(coords, kw)
            self.events = types.SimpleNamespace(current_size=_Emitter(), current_symbol=_Emitter())

    class _SliderViewer(_FakeViewer):
        def add_points(self, coords, **kw):
            ly = _SliderLayer(coords, kw); self.layers.append(ly); return ly

    viewer = _SliderViewer()
    hits = pd.DataFrame({"tile": [7], "i_0": [2.0], "j_0": [2.0]})
    assert sv._add_tile_gene_layer(viewer, "tp53", hits, "7") == 1
    ly = viewer.layers[0]
    ly.current_size = 90                    # drag the slider
    ly.events.current_size.emit()
    assert ly.size == 90


def test_gene_ring_default_is_three_point_sizes(monkeypatch):
    """#85: at 6x the rings of neighbouring hits overlapped at full-well zoom;
    3x matches the `PHE well matches` default. The slider still resizes (#60)."""
    monkeypatch.setattr(sv, "_quiet_selection", lambda v: _Null())
    viewer = _FakeViewer(); df = _table(); placement = _placement()
    sv._add_gene_layer(viewer, "tp53", sv.gene_matches(df, "tp53"), placement, CANVAS)
    assert viewer.layers[-1].kw["size"] == sv._GENE_POINT_SIZE == 20   # #156: a fixed default, not a multiple of the matches size


def test_tile_gene_cross_default_is_two_point_sizes(monkeypatch):
    """#85 (tile view): the 4x cross covered the neighbouring cells of a single hit;
    2x sits inside one cell at 0.325 µm/px. The slider still resizes (#60)."""
    import pandas as pd
    monkeypatch.setattr(sv, "_quiet_selection", lambda v: _Null())
    viewer = _FakeViewer()
    hits = pd.DataFrame({"tile": [7], "i_0": [2.0], "j_0": [2.0]})
    sv._add_tile_gene_layer(viewer, "tp53", hits, "7")
    assert viewer.layers[-1].kw["size"] == sv._GENE_POINT_SIZE == 20   # #156
