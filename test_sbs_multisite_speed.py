"""Cheaper multi-site Show SBS (issue #115, sub-issue of #84).

Per overlapping site the viewer built an image layer and a points layer (and
masks). Now: one `SBS matches [tile N]` points layer for every site, with each
site's points pre-registered through its affine; the site lookup reads the
in-memory well table when it is warm (`site` joined the well columns); the
best-matched site is built synchronously and the other sites' image layers
are deferred past the first paint; secondary-site masks come up hidden. Fake
viewer, no Qt.

Run:
    python -m pytest -q test_sbs_multisite_speed.py
"""
import inspect

import numpy as np
import pandas as pd

import sync_viewer as sv


class _Layer:
    def __init__(self, name, data=None, kw=None):
        self.name, self.data, self.kw, self.visible = name, data, kw or {}, kw.get("visible", True) if kw else True
        self.events = type("E", (), {"current_size": _Em(), "current_symbol": _Em()})()
        self.size = self.current_size = 12


class _Em:
    def connect(self, cb): pass


class _Viewer:
    def __init__(self): self.layers = []
    def add_points(self, coords, **kw):
        ly = _Layer(kw.get("name"), coords, kw); self.layers.append(ly); return ly


class _Null:
    def __enter__(self): return self
    def __exit__(self, *a): return False


def _T(di, dj): return np.array([[1.0, 0, di], [0, 1.0, dj], [0, 0, 1]])


def test_one_points_layer_for_all_sites_with_preregistered_coords(monkeypatch):
    rows = {"150": (np.array([[1.0, 2.0]]), {"cell_barcode_1": ["a"], "gene": ["G1"], "distance": [0.1]}),
            "151": (np.array([[3.0, 4.0], [5.0, 6.0]]), {"cell_barcode_1": ["b", "c"], "gene": ["G2", "G3"], "distance": [0.2, 0.3]})}
    monkeypatch.setattr(sv, "load_field_matches", lambda p, site, mod: rows[str(site)])
    v = _Viewer()
    sv._add_sbs_points(v, "419", ["150", "151"], [_T(10, 20), None])
    assert [ly.name for ly in v.layers] == ["SBS matches [tile 419]"]
    ly = v.layers[0]
    np.testing.assert_allclose(ly.data, [[11.0, 22.0], [3.0, 4.0], [5.0, 6.0]])      # site 150 shifted by its affine, 151 unregistered
    assert ly.kw["features"]["gene"] == ["G1", "G2", "G3"] and ly.kw["features"]["site"] == ["150", "151", "151"]
    assert ly.kw["affine"] is None                                                # already in tile pixels


def test_matched_sites_come_from_the_warm_well_table(tmp_path, monkeypatch):
    df = pd.DataFrame({"tile": [419, 419, 419, 7], "site": [151, 150, 150, 9], "i_0": 0.0, "j_0": 0.0,
                       "cell_barcode_0": "a", "gene_symbol_0": "G", "distance": 0.1})
    p = tmp_path / "merge_final.parquet"; df.to_parquet(p)
    sv._well_table.cache_clear(); sv._well_table(str(p))
    assert "site" in sv._WELL_COLS
    monkeypatch.setattr(sv.ds, "dataset", lambda *a, **k: (_ for _ in ()).throw(AssertionError("scanned")))
    assert sv.matched_sbs_sites(p, 419) == [150, 151]


def test_build_sbs_defers_secondary_images_and_hides_their_masks(monkeypatch):
    calls, deferred = [], []
    def fake_load(v, well, site, tag, visible=True, with_labels=False, affine=None, with_points=True, labels_visible=True):
        calls.append((site, with_labels, labels_visible, with_points)); return object()
    monkeypatch.setattr(sv, "_load_modality", fake_load)
    monkeypatch.setattr(sv, "_add_sbs_points", lambda v, f, sites, affs: calls.append(("points", tuple(sites))))
    monkeypatch.setattr(sv, "sbs_registration", lambda f, s: f"aff{s}")
    monkeypatch.setattr(sv, "_quiet_selection", lambda v: _Null())
    containers = {}
    sv._build_sbs(_Viewer(), object(), "419", ["150", "151", "152"], with_labels=True, containers=containers,
                  defer=lambda fn: deferred.append(fn))
    assert calls == [("150", True, True, False), ("points", ("150", "151", "152"))]      # primary + the single points layer, now
    assert len(deferred) == 1 and "SBS" in containers
    deferred[0]()                                                                        # after the first paint
    assert calls[2:] == [("151", True, False, False), ("152", True, False, False)]       # secondary masks hidden


def test_build_sbs_runs_inline_without_a_deferrer(monkeypatch):
    calls = []
    monkeypatch.setattr(sv, "_load_modality", lambda v, well, site, tag, **kw: calls.append(site) or object())
    monkeypatch.setattr(sv, "_add_sbs_points", lambda *a: calls.append("points"))
    monkeypatch.setattr(sv, "sbs_registration", lambda f, s: None)
    monkeypatch.setattr(sv, "_quiet_selection", lambda v: _Null())
    sv._build_sbs(_Viewer(), object(), "419", ["150", "151"], with_labels=False, containers={}, defer=None)
    assert calls == ["150", "points", "151"]


def test_load_field_and_toggle_use_build_sbs_with_the_gui_deferrer():
    assert "_build_sbs(" in inspect.getsource(sv._load_field)
    assert "_build_sbs(" in inspect.getsource(sv.FieldNavigator._toggle_sbs)
    assert "defer=self._deferred" in inspect.getsource(sv.FieldNavigator._toggle_sbs)   # #166/#165: wraps _gui_single_shot, then re-syncs
    assert "_gui_single_shot(run)" in inspect.getsource(sv.FieldNavigator._deferred)
    assert "_add_points(viewer, field, tag" in inspect.getsource(sv._load_modality) and "with_points" in inspect.getsource(sv._load_modality)
