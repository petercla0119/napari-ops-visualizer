"""Tile numbers on the whole-well mosaic (issue #82).

Whole-well mode adds a third layer, `PHE tile labels`: one text label per PHE
tile at the tile's centre on the canvas, from the placement the viewer already
loads, so a region of the mosaic can be tied to a tile number (Go to field,
gene hits). Same lifecycle as the other well layers. Fake viewer, no Qt.

Run:
    python -m pytest -q test_tile_labels.py
"""
from pathlib import Path

import dask.array as da
import numpy as np
import pandas as pd

import placement as pl
import sync_viewer as sv

FIX = Path(__file__).parent / "fixtures"
CANVAS = {"origin_um": [21659.717626835267, -37012.785751371506], "um_per_px": 0.325}


def _placement():
    return pl.placement_from_table(pd.read_csv(FIX / "placement_fixture_4A1.csv"))["phenotype"]


def test_tile_centres_one_label_per_tile_at_the_pixel_centre():
    placement = _placement()
    coords, labels = sv.tile_centres(placement, CANVAS)
    tiles = [int(t) for t in placement["tiles"].index]
    assert labels == [str(t) for t in tiles] and coords.shape == (len(tiles), 2)
    h, w = placement["dimensions"]
    for t, rc in zip(tiles, coords):
        xy = pl.tile_pixel_to_um(placement, t, [[(h - 1) / 2, (w - 1) / 2]])[0]
        exp = ((xy - np.asarray(CANVAS["origin_um"])) / CANVAS["um_per_px"] - 0.5)[::-1]
        np.testing.assert_allclose(rc, exp, atol=1e-9)


class _Layer:
    def __init__(self, name, kw=None, n=0):
        self.name, self.kw, self.n = name, kw or {}, n
        self.mouse_move_callbacks, self.mouse_drag_callbacks = [], []
        self.events = type("E", (), {"current_size": _Em(), "current_symbol": _Em()})()
        self.size = self.current_size = 12
        self.metadata = {}


class _Em:
    def connect(self, cb): pass


class _Layers(list):
    def __init__(self):
        super().__init__()
        self.selection = type("S", (), {"active": None})()


class _Viewer:
    def __init__(self): self.layers, self.resets = _Layers(), 0
    def add_image(self, data, **kw):
        ly = _Layer(kw.get("name"), kw); self.layers.append(ly); return ly
    def add_points(self, coords, **kw):
        ly = _Layer(kw.get("name"), kw, len(coords)); self.layers.append(ly); return ly
    def reset_view(self): self.resets += 1


class _Null:
    def __enter__(self): return self
    def __exit__(self, *a): return False


class _Container:
    def __init__(self, arrays): self._arrays, self.level_paths = arrays, [str(i) for i in range(len(arrays))]
    def get_image(self, path="0"):
        arr = self._arrays[int(path)]
        return type("I", (), {"get_array": lambda self, mode="dask": arr})()


def test_show_whole_well_adds_a_tile_label_layer(monkeypatch):
    v = _Viewer()
    monkeypatch.setattr(sv, "_open_well_image", lambda url: (_Container([da.zeros((1, 40, 30))]), CANVAS))
    monkeypatch.setattr(sv, "_well_points_full", lambda *a, **k: (np.array([[1.0, 2.0]]), {"gene": np.array(["A"]), "cell_barcode_0": np.array(["x"]), "distance": np.array([0.1])}, np.ones((1, 4), np.float32)))
    monkeypatch.setattr(sv, "_quiet_selection", lambda vv: _Null())
    monkeypatch.setattr(sv, "_placement_for", lambda p: _placement())
    monkeypatch.setattr(sv, "_attach_well_points_behaviour", lambda *a, **k: None)
    monkeypatch.setattr(sv, "_ViewportPoints", lambda *a, **k: None)
    names, status = sv._show_whole_well(v, "gs://x/phenotype_well.zarr", "m.parquet", "p.parquet")
    assert names == ["PHE well", "PHE well matches", "PHE tile labels"]
    lab = v.layers[2]
    assert lab.n == len(_placement()["tiles"])
    assert lab.kw["text"]["string"] == "{tile}" and lab.kw["features"]["tile"][:2] == ["0", "320"]
    assert lab.kw["face_color"] == "transparent"                    # only the number shows


def test_tile_labels_are_skipped_when_the_placement_is_unreadable(monkeypatch):
    v = _Viewer()
    monkeypatch.setattr(sv, "_open_well_image", lambda url: (_Container([da.zeros((1, 40, 30))]), CANVAS))
    monkeypatch.setattr(sv, "_well_points_full", lambda *a, **k: (np.empty((0, 2)), {}, np.empty((0, 4), np.float32)))
    monkeypatch.setattr(sv, "_quiet_selection", lambda vv: _Null())
    monkeypatch.setattr(sv, "_placement_for", lambda p: (_ for _ in ()).throw(OSError("no placement")))
    names, _ = sv._show_whole_well(v, "gs://x/phenotype_well.zarr", "m.parquet", "p.parquet")
    assert names == ["PHE well"]


# ── Show tile numbers checkbox: only while Whole well is on ──────────────────────
import inspect


class _VisLayer:
    def __init__(self, name): self.name, self.visible = name, True


def test_toggle_tiles_flips_only_the_label_layer():
    nav = sv.FieldNavigator.__new__(sv.FieldNavigator)
    nav._viewer = type("V", (), {"layers": [_VisLayer("PHE well"), _VisLayer("PHE well matches"), _VisLayer("PHE tile labels")]})()
    nav._toggle_tiles(False)
    assert [ly.visible for ly in nav._viewer.layers] == [True, True, False]
    nav._toggle_tiles(True)
    assert all(ly.visible for ly in nav._viewer.layers)


def test_checkbox_is_wired_and_only_visible_in_well_mode():
    init = inspect.getsource(sv.FieldNavigator.__init__)
    assert 'CheckBox(text="Show PHE tile numbers", value=False, visible=False' in init   # #137: off by default
    assert "self._show_tiles.changed.connect(self._toggle_tiles)" in init
    assert "self._show_well, self._show_tiles," in init                      # right under Whole well in the dock
    on = inspect.getsource(sv.FieldNavigator._toggle_well)
    assert "self._show_tiles.visible = True" in on and "self._toggle_tiles(self._show_tiles.value)" in on
    assert "self._show_tiles.visible = False" in inspect.getsource(sv.FieldNavigator._leave_well_mode)
    assert "self._show_tiles" not in inspect.getsource(sv.FieldNavigator._per_field.fget)   # not a per-field control
