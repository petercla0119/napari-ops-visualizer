"""Whole-well mode (issues #3/#8): paths, pyramid squeeze, canvas mapping, points, hover, toggle.

brieflow's positions-rendered well image (merge/images/{plate}/{row}/{col}/phenotype_well.zarr,
PR #89) is opened as ONE multiscale layer; matched cells are mapped onto its canvas through
the vendored placement reader (placement.py, #23) and the store's `positions_canvas`
attribute. No live napari viewer here — the viewer-facing step is driven with a fake
viewer, like the rest of the suite; widget wiring is checked by source inspection as in
test_channels.py.

Run:
    python -m pytest -q test_whole_well.py
"""

import inspect
import re
from pathlib import Path

import dask.array as da
import numpy as np
import pandas as pd

import placement as pl
import sync_viewer as sv

FIX = Path(__file__).parent / "fixtures"
CANVAS = {"origin_um": [21659.717626835267, -37012.785751371506], "um_per_px": 0.325}


def _fixture_placement():
    return pl.placement_from_table(pd.read_csv(FIX / "placement_fixture_4A1.csv"))["phenotype"]


# ── 1. paths ────────────────────────────────────────────────────────────────────
def test_well_paths_gcs_and_local():
    img, plc = sv._well_paths("gs://bkt/run/brieflow_output", "4", "A", "1", True)
    assert img == "gs://bkt/run/brieflow_output/merge/images/4/A/1/phenotype_well.zarr"
    assert plc == "gs://bkt/run/brieflow_output/merge/parquets/4/A/1/positions_placement.parquet"
    img, plc = sv._well_paths("/mnt/brieflow", "4", "A", "1", False)
    assert img == "/mnt/brieflow/merge/images/4/A/1/phenotype_well.zarr"
    assert plc.endswith("/merge/parquets/4/A/1/positions_placement.parquet")
    # module defaults were derived through the same helper
    assert str(sv.WELL_IMAGE_ZARR).endswith("phenotype_well.zarr")
    assert str(sv.PLACEMENT_PARQUET).endswith("positions_placement.parquet")


# ── 2. pyramid squeeze ──────────────────────────────────────────────────────────
class _FakeImage:
    def __init__(self, arr):
        self._arr = arr

    def get_array(self, mode="dask"):
        return self._arr


class _FakeContainer:
    def __init__(self, arrays):
        self._arrays = arrays
        self.level_paths = [str(i) for i in range(len(arrays))]

    def get_image(self, path="0"):
        return _FakeImage(self._arrays[int(path)])


def test_pyramid_arrays_squeezes_5d_fields_and_3d_mosaics():
    field = _FakeContainer([da.zeros((1, 8, 1, 64, 64)), da.zeros((1, 8, 1, 32, 32))])
    levels = sv._pyramid_arrays(field)
    assert [lv.shape for lv in levels] == [(8, 64, 64), (8, 32, 32)]
    mosaic = _FakeContainer([da.zeros((1, 100, 90)), da.zeros((1, 50, 45)), da.zeros((1, 25, 22))])
    levels = sv._pyramid_arrays(mosaic)
    assert [lv.shape for lv in levels] == [(1, 100, 90), (1, 50, 45), (1, 25, 22)]
    assert all(hasattr(lv, "compute") for lv in levels)  # still lazy


# ── 3. canvas mapping ───────────────────────────────────────────────────────────
def test_canvas_points_follow_the_placement_and_drop_unknown_tiles():
    placement = _fixture_placement()
    df = pd.DataFrame({
        "tile": [320, 320, 959, 999],
        "i_0": [100.0, 3000.0, 1600.0, 5.0],
        "j_0": [200.0, 10.0, 1600.0, 5.0],
        "cell_barcode_0": ["AAA", "CCC", "GGG", "TTT"],
        "gene_symbol_0": ["TP53", None, "ATP6V1G3", "X"],
        "distance": [0.5, 1.5, 2.5, 3.5],
    })
    coords, feats, dropped = sv.canvas_points(df, placement, CANVAS)
    assert dropped == 1 and coords.shape == (3, 2)
    origin = np.asarray(CANVAS["origin_um"]); upp = CANVAS["um_per_px"]
    for (tile, i, j), rc in zip([(320, 100.0, 200.0), (320, 3000.0, 10.0), (959, 1600.0, 1600.0)], coords):
        xy = pl.tile_pixel_to_um(placement, tile, [[i, j]])[0]
        exp = ((xy - origin) / upp - 0.5)[::-1]  # (row, col)
        np.testing.assert_allclose(rc, exp, atol=1e-9)
    assert feats["gene"] == ["TP53", "unmapped", "ATP6V1G3"]
    assert feats["cell_barcode_0"] == ["AAA", "CCC", "GGG"]
    assert len(feats["distance"]) == 3


def test_canvas_points_empty_frame():
    coords, feats, dropped = sv.canvas_points(pd.DataFrame(columns=["tile", "i_0", "j_0", "cell_barcode_0", "gene_symbol_0", "distance"]), _fixture_placement(), CANVAS)
    assert coords.shape == (0, 2) and feats["gene"] == [] and dropped == 0


# ── 4. well points loader ───────────────────────────────────────────────────────
def test_load_well_points_samples_to_limit_and_tolerates_bad_paths(tmp_path):
    rng = np.random.default_rng(0)
    n = 300
    df = pd.DataFrame({
        "tile": rng.choice([0, 320, 640, 959], n),
        "site": rng.choice([1, 2], n),   # #115: `site` is a well-table column now
        "i_0": rng.uniform(0, 3199, n), "j_0": rng.uniform(0, 3199, n),
        "cell_barcode_0": ["ACGT"] * n, "gene_symbol_0": ["G"] * n, "distance": rng.uniform(0, 3, n),
        "unrelated_wide_column": np.zeros(n),
    })
    merge = tmp_path / "merge_final.parquet"; df.to_parquet(merge, index=False)
    placement_pq = tmp_path / "positions_placement.parquet"
    pd.read_csv(FIX / "placement_fixture_4A1.csv").to_parquet(placement_pq, index=False)

    coords, feats, total = sv.load_well_points(merge, placement_pq, CANVAS, limit=100)
    assert total == n and coords.shape == (100, 2) and len(feats["gene"]) == 100

    coords, feats, total = sv.load_well_points(merge, placement_pq, CANVAS, limit=1000)
    assert coords.shape == (n, 2)

    coords, feats, total = sv.load_well_points(tmp_path / "missing.parquet", placement_pq, CANVAS)
    assert coords.shape == (0, 2) and total == 0


# ── 5. hover ────────────────────────────────────────────────────────────────────
def test_well_hover_status():
    feats = {"gene": ["TP53", "unmapped"], "cell_barcode_0": ["AAA", "CCC"], "distance": [0.5, 1.25]}
    assert "TP53" in sv._well_hover_status(feats, 0) and "AAA" in sv._well_hover_status(feats, 0)
    assert sv._well_hover_status(feats, 1).startswith("gene=unmapped")
    assert sv._well_hover_status(feats, 2) == ""
    assert sv._well_hover_status(feats, None) == ""
    assert sv._well_hover_status(feats, "x") == ""


# ── 6. the viewer-facing step with a fake viewer ────────────────────────────────
class _Events:
    def __init__(self):
        self.current_size = self
        self.current_symbol = self

    def connect(self, fn):
        pass


class _FakeLayer:
    def __init__(self, name):
        self.name = name
        self.events = _Events()
        self.mouse_move_callbacks = []
        self.mouse_drag_callbacks = []
        self.size = self.current_size = 12


class _FakeLayers(list):
    def __init__(self):
        super().__init__()
        self.selection = type("S", (), {"active": None, "events": type("E", (), {"blocker": lambda *a, **k: _Null()})()})()


class _Null:
    def __enter__(self):
        return self

    def __exit__(self, *a):
        return False


class _FakeViewer:
    def __init__(self):
        self.layers = _FakeLayers()
        self.status = ""
        self.resets = 0

    def add_image(self, data, **kw):
        ly = _FakeLayer(kw.get("name")); ly.multiscale = kw.get("multiscale"); self.layers.append(ly); return ly

    def add_points(self, coords, **kw):
        ly = _FakeLayer(kw.get("name")); ly.n = len(coords); self.layers.append(ly); return ly

    def reset_view(self):
        self.resets += 1


def test_show_whole_well_builds_one_image_and_one_points_layer(monkeypatch):
    viewer = _FakeViewer()
    viewer.layers.append(_FakeLayer("PHE [tile 22]"))  # a field view to be replaced
    container = _FakeContainer([da.zeros((1, 400, 300)), da.zeros((1, 200, 150))])
    monkeypatch.setattr(sv, "_open_well_image", lambda url: (container, CANVAS))
    monkeypatch.setattr(sv, "_well_points_full", lambda *a, **k: (np.array([[1.0, 2.0], [3.0, 4.0]]), {"gene": np.array(["A", "B"]), "cell_barcode_0": np.array(["x", "y"]), "distance": np.array([0.1, 0.2])}, np.ones((2, 4), np.float32)))
    monkeypatch.setattr(sv, "_quiet_selection", lambda v: _Null())

    names, status = sv._show_whole_well(viewer, "gs://x/phenotype_well.zarr", "m.parquet", "p.parquet")

    assert [ly.name for ly in viewer.layers] == ["PHE well", "PHE well matches"]
    assert viewer.layers[0].multiscale is True
    assert names == ["PHE well", "PHE well matches"]
    assert "2 levels" in status and "2 of 2 matched" in status and "(400, 300)" in status
    assert viewer.resets == 1
    assert len(viewer.layers[1].mouse_move_callbacks) == 1  # hover attached


def test_show_whole_well_without_store_changes_nothing(monkeypatch):
    viewer = _FakeViewer()
    viewer.layers.append(_FakeLayer("PHE [tile 22]"))
    monkeypatch.setattr(sv, "_open_well_image", lambda url: None)
    names, status = sv._show_whole_well(viewer, "gs://x/none.zarr", "m", "p")
    assert names == [] and [ly.name for ly in viewer.layers] == ["PHE [tile 22]"]
    assert "no well image" in status.lower()


def test_field_navigator_has_whole_well_toggle_and_avoids_reserved_names():
    src = inspect.getsource(sv.FieldNavigator)
    assert "_show_well" in src and "_toggle_well" in src and "_show_whole_well(" in src
    # assignments only -- the class body legitimately *mentions* the reserved name in a comment
    assert re.search(r"self\._labels\s*=", src) is None
    assert re.search(r"self\._colors\s*=", src) is None


# ── 7. the image must ship the vendored reader ─────────────────────────────────
def test_dockerfile_ships_placement_module():
    """Dockerfile.gcp copies explicit files; the Whole-well toggle imports
    placement.py at runtime. Caught on the VM 2026-10-20: ModuleNotFoundError in
    the toggle callback because only sync_viewer.py was copied."""
    dockerfile = (Path(__file__).parent / "Dockerfile.gcp").read_text()
    copies = [ln for ln in dockerfile.splitlines() if ln.strip().startswith("COPY")]
    assert any("placement.py" in ln for ln in copies), copies


def test_gcp_launcher_forwards_the_points_cap():
    # #31: the browser loop relaunches with different caps; the launcher must pass it in.
    src = (Path(__file__).parent / "run-napari-gcp.sh").read_text()
    assert 'WELL_POINTS_MAX=${WELL_POINTS_MAX}' in src and '"${POINTS_ENV[@]}"' in src


def test_points_cap_default_is_the_measured_one():
    # #31: 150k judged responsive in the browser on 2026-10-21; env still overrides.
    assert sv.WELL_POINTS_MAX == 150000 or "WELL_POINTS_MAX" in __import__("os").environ


def test_symbol_and_size_controls_apply_to_all_points():
    # #22 (and #14): napari's current_symbol/current_size only restyle *selected*
    # points, so the GUI controls looked dead. Real layer, no viewer needed.
    from napari.layers import Points
    layer = Points(np.array([[1.0, 2.0], [3.0, 4.0], [5.0, 6.0]]), size=12)
    sv._mirror_current_style(layer)
    layer.current_symbol = "cross"
    layer.current_size = 20
    assert {str(s) for s in layer.symbol} == {"cross"}
    assert set(np.asarray(layer.size).ravel().tolist()) == {20.0}


# ── click-to-jump ───────────────────────────────────────────────────────────────
class _Evt:
    def __init__(self, pos, etype="mouse_press"):
        self.pos = pos; self.type = etype; self.button = 1
        self.position = (0.0, 0.0); self.view_direction = None; self.dims_displayed = [0, 1]


class _HitLayer:
    def __init__(self, idx):
        self._idx = idx

    def get_value(self, *a, **k):
        return self._idx


def _drive(cb, layer, events):
    gen = cb(layer, events[0])
    next(gen)
    for ev in events[1:]:
        events[0].type, events[0].pos = ev.type, ev.pos
        try:
            next(gen)
        except StopIteration:
            return


def test_canvas_points_features_carry_tile_and_centroid():
    placement = _fixture_placement()
    df = pd.DataFrame({"tile": [320], "i_0": [100.0], "j_0": [200.0],
                       "cell_barcode_0": ["AAA"], "gene_symbol_0": ["TP53"], "distance": [0.5]})
    _, feats, _ = sv.canvas_points(df, placement, CANVAS)
    assert feats["tile"] == [320] and feats["i_0"] == [100.0] and feats["j_0"] == [200.0]


def test_click_calls_on_cell_but_drag_does_not():
    feats = {"tile": [7, 320], "i_0": [1.0, 100.0], "j_0": [2.0, 200.0]}
    got = []
    cb = sv._well_click_callback(feats, lambda t, i, j: got.append((t, i, j)))
    # plain click: press + release at the same spot → jump to point index 1
    ev = _Evt((50.0, 50.0))
    _drive(cb, _HitLayer(1), [ev, _Evt((50.0, 51.0), "mouse_release")])
    assert got == [(320, 100.0, 200.0)]
    # pan: press, move far, release → nothing
    ev = _Evt((50.0, 50.0))
    _drive(cb, _HitLayer(1), [ev, _Evt((80.0, 50.0), "mouse_move"), _Evt((120.0, 50.0), "mouse_release")])
    assert got == [(320, 100.0, 200.0)]
    # click on empty canvas → nothing
    ev = _Evt((50.0, 50.0))
    _drive(cb, _HitLayer(None), [ev, _Evt((50.0, 50.0), "mouse_release")])
    assert got == [(320, 100.0, 200.0)]


def test_well_layers_get_a_click_callback_only_when_on_cell_given(monkeypatch):
    viewer = _FakeViewer()
    container = _FakeContainer([da.zeros((1, 400, 300)), da.zeros((1, 200, 150))])
    monkeypatch.setattr(sv, "_open_well_image", lambda url: (container, CANVAS))
    monkeypatch.setattr(sv, "_well_points_full", lambda *a, **k: (np.array([[1.0, 2.0]]), {"gene": np.array(["A"]), "cell_barcode_0": np.array(["x"]), "distance": np.array([0.1]), "tile": np.array([5]), "i_0": np.array([1.0]), "j_0": np.array([2.0])}, np.ones((1, 4), np.float32)))
    monkeypatch.setattr(sv, "_quiet_selection", lambda v: _Null())
    sv._show_whole_well(viewer, "gs://x/phenotype_well.zarr", "m.parquet", "p.parquet")
    assert viewer.layers[1].mouse_drag_callbacks == []
    sv._show_whole_well(viewer, "gs://x/phenotype_well.zarr", "m.parquet", "p.parquet", on_cell=lambda *a: None)
    assert len(viewer.layers[1].mouse_drag_callbacks) == 1


def test_navigator_jump_to_cell_is_wired():
    src = inspect.getsource(sv.FieldNavigator)
    assert "def jump_to_cell" in src
    assert src.count("on_cell=self.jump_to_cell") == 2   # whole-well matches + gene rings
    body = inspect.getsource(sv.FieldNavigator.jump_to_cell)
    assert "_set_well_checkbox_quietly(False)" in body and "_leave_well_mode(tile)" in body
    assert "_camera(self._viewer)" in body and "cam.center" in body   # #58: via the accessor



# ── viewport-limited points (#36) ───────────────────────────────────────────────
class _Cam:
    def __init__(self):
        self.center, self.zoom = (0.0, 500.0, 500.0), 0.01
        self.events = type("E", (), {"zoom": _Events(), "center": _Events()})()


class _SwapLayer:
    def __init__(self, n):
        self.data = np.zeros((n, 2)); self.face_color = np.zeros((n, 4)); self.features = {}
        self.metadata = {}; self.events = _Events(); self.refreshed = 0
        self.events.blocker_all = lambda: _Null()

    def refresh(self):
        self.refreshed += 1


class _Timer:
    def __init__(self, vp=None):
        self.started = 0
    def start(self):
        self.started += 1


def test_viewport_rows_and_padding():
    coords = np.array([[500.0, 500.0], [560.0, 500.0], [700.0, 500.0]])
    # canvas 100x100 screen px at zoom 1 → ±50 canvas px around (500, 500)
    assert list(sv.viewport_rows(coords, (0, 500.0, 500.0), 1.0, (100, 100))) == [True, False, False]
    assert list(sv.viewport_rows(coords, (0, 500.0, 500.0), 1.0, (100, 100), pad=0.5)) == [True, True, False]
    assert list(sv.viewport_rows(coords, (0, 500.0, 500.0), 0.25, (100, 100))) == [True, True, True]


def test_gene_rgba_cycles_palette_by_first_appearance():
    rgba = sv._gene_rgba(["b", "a", "b", "c"])
    assert rgba.shape == (4, 4) and np.allclose(rgba[0], rgba[2]) and not np.allclose(rgba[0], rgba[1])
    assert np.allclose(sv._gene_rgba(["x"] * 9)[0], sv._gene_rgba(["x"] * 9)[8])


def test_sample_indices_are_deterministic_and_capped():
    a, b = sv.sample_indices(1000, 100), sv.sample_indices(1000, 100)
    assert len(a) == 100 and np.array_equal(a, b) and np.array_equal(sv.sample_indices(50, 100), np.arange(50))


def _vp(budget=4, n=10):
    viewer = _FakeViewer(); viewer.camera = _Cam()
    layer = _SwapLayer(3); viewer.layers.append(layer)
    coords = np.column_stack([np.linspace(0, 900, n), np.full(n, 500.0)])      # cells along one row
    feats = {"gene": np.array([f"g{i}" for i in range(n)]), "tile": np.arange(n)}
    rgba = np.tile(np.arange(n, dtype=np.float32)[:, None], (1, 4))
    live = {"gene": feats["gene"][:3], "tile": feats["tile"][:3]}
    status = []
    vp = sv._ViewportPoints(viewer, layer, live, coords, feats, rgba, np.arange(3), budget,
                            on_status=status.append, canvas_size=(100.0, 100.0), timer=_Timer())
    return viewer, layer, live, vp, status


def test_viewport_points_swap_in_every_cell_in_view_and_back_to_the_sample():
    viewer, layer, live, vp, status = _vp(budget=4)
    # zoomed out: whole row (10 cells) in view > budget → stays the sample, no swap
    vp.refresh()
    assert vp.mode == "sample" and len(layer.data) == 3 and status == []
    # zoom in on (500, 500): canvas 100 px at zoom 1 → ±50 px; padded ±100 px → cells at 400,500,600
    viewer.camera.zoom = 1.0
    vp.refresh()
    assert vp.mode == "viewport" and len(layer.data) == 3
    assert sorted(live["tile"].tolist()) == [4, 5, 6] and layer.face_color[0, 0] == 4.0
    assert layer.refreshed == 1          # one explicit refresh per swap, events blocked meanwhile
    assert "every cell in view" in status[-1] and "3 loaded" in status[-1]
    # small pan inside the padded rect → nothing happens
    viewer.camera.center = (0.0, 500.0, 530.0); n_status = len(status)
    vp.refresh()
    assert len(status) == n_status
    # pan out of it → re-swap around the new centre
    viewer.camera.center = (0.0, 800.0, 500.0)   # cells run along rows
    vp.refresh()
    assert sorted(live["tile"].tolist()) == [7, 8, 9]
    # zoom back out → sample again, once
    viewer.camera.zoom = 0.01
    vp.refresh(); vp.refresh()
    assert vp.mode == "sample" and len(layer.data) == 3 and status[-1].startswith("Whole well: 3 of 10")
    assert sum(s.startswith("Whole well: 3 of 10") for s in status) == 1


def test_viewport_points_stop_when_the_layer_is_gone():
    viewer, layer, live, vp, status = _vp()
    viewer.layers.clear()
    viewer.camera.zoom = 1.0
    vp.refresh()
    assert vp.mode == "sample" and vp._connected == [] and status == []


def test_camera_moves_are_debounced_through_the_timer():
    viewer, layer, live, vp, status = _vp()
    vp._schedule(); vp._schedule()
    assert vp._timer.started == 2 and status == []   # nothing applied until the timer fires


def test_dock_is_compacted_and_capped(monkeypatch):
    # #45: rows for the buttons, short labels, a width cap applied to both the
    # container and the dock, status wraps, channel list scrolls. Source + a
    # tolerant _compact that swallows a missing native widget.
    src = inspect.getsource(sv.FieldNavigator.__init__)
    assert 'layout="horizontal"' in src and src.count("Container(widgets=[") == 3   # nav, gene, preset rows (#116)
    assert 'LineEdit(label="Field"' in src and 'label="Channels"' in src
    main = Path(sv.__file__).read_text()
    # #141: the dock starts at _DOCK_WIDTH and is resizable — no maximum cap, a minimum, an initial size
    assert "setMaximumWidth(_DOCK_WIDTH)" not in main
    assert "resizeDocks([dock], [_DOCK_WIDTH]" in main and "dock.setMinimumWidth(_DOCK_MIN_WIDTH)" in main
    assert 150 <= sv._DOCK_MIN_WIDTH < sv._DOCK_WIDTH <= 300
    sv._compact(object())   # no .native → prints 'compact dock skipped', no raise


def test_gcp_launcher_self_heals():
    # #49: xpra must exit with napari and Docker must restart the container.
    src = (Path(__file__).parent / "run-napari-gcp.sh").read_text()
    assert "--start-child=" in src and "--exit-with-children=yes" in src
    assert "--restart unless-stopped" in src and '/bin/sh -c "$XPRA_CMD"' in src


def test_compact_sets_a_minimum_width_not_a_maximum():
    # #141: _compact used to cap the navigator at _DOCK_WIDTH, which blocked the dock splitter
    src = inspect.getsource(sv._compact)
    assert "setMaximumWidth" not in src and "setMinimumWidth(_DOCK_MIN_WIDTH)" in src
