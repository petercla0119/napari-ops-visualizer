"""Layer names say what the bracketed index is (issue #67).

`SBS nuclei [135]` was read as "135 objects"; the number is the SBS *site*
matched to the PHE tile. Every per-field layer name now carries the kind of
index: PHE-side layers end in `[tile N]`, SBS-side layers in `[site N]`;
whole-well layers are unchanged. One helper builds every name so prefixes
used for matching (`SBS [`, `PHE cells [`, `PHE [tile N]`) stay in one place.

Run:
    python -m pytest -q test_layer_names.py
"""
import inspect

import numpy as np
import dask.array as da

import sync_viewer as sv


def test_layer_name_helper():
    assert sv._layer_name("PHE", "443") == "PHE [tile 443]"
    assert sv._layer_name("SBS", "135") == "SBS [site 135]"
    assert sv._layer_name("PHE", "443", "cells") == "PHE cells [tile 443]"
    assert sv._layer_name("SBS", "135", "matches") == "SBS matches [site 135]"
    assert sv._layer_name("MAP2", "443", tag_kind="PHE") == "MAP2 [tile 443]"


class _Layer:
    def __init__(self, **kw): self.name = kw["name"]; self.kw = kw; self.visible = kw.get("visible", True); self.contour = 0; self.opacity = 0.5


class _Viewer:
    def __init__(self): self.layers = []
    def add_image(self, data, **kw): ly = _Layer(**kw); self.layers.append(ly); return ly
    def add_labels(self, data, **kw): ly = _Layer(**kw); self.layers.append(ly); return ly
    def add_points(self, coords, **kw): ly = _Layer(**kw); self.layers.append(ly); return ly


class _Well:
    def get_image(self, field):
        d = da.from_array(np.zeros((1, 2, 1, 4, 4), "uint16"), chunks=-1)
        img = type("I", (), {"get_array": lambda s, mode=None: d})()
        return type("C", (), {"get_image": lambda s: img, "list_labels": lambda s: ["cells"],
                              "get_label": lambda s, name: type("L", (), {"get_array": lambda s2: np.zeros((1, 1, 1, 4, 4), "uint32")})()})()


def test_every_per_field_layer_carries_tile_or_site(monkeypatch):
    v = _Viewer()
    monkeypatch.setattr(sv, "_pyramid_arrays", lambda c, kind=None: [da.zeros((2, 4, 4), chunks=-1)])   # 2 channels: the overlay picks channel 1 (#90)
    sv._add_store(v, _Well(), "443", "PHE")
    sv._add_store(v, _Well(), "135", "SBS")
    sv._add_labels(v, _Well().get_image("443"), "443", "PHE")
    sv._add_labels(v, _Well().get_image("135"), "135", "SBS")
    sv._add_channel_overlay(v, _Well(), "443", [1], ["DAPI", "MAP2"], [None, None])
    monkeypatch.setattr(sv, "load_field_matches", lambda p, f, m: (np.array([[1.0, 1.0]]), {"gene": ["A"], "cell_barcode_0": ["x"], "distance": [0.1]}))
    sv._add_points(v, "443", "PHE"); sv._add_points(v, "135", "SBS")
    assert [ly.name for ly in v.layers] == ["PHE [tile 443]", "SBS [site 135]", "PHE cells [tile 443]", "SBS cells [site 135]",
                                            "MAP2 [tile 443]", "PHE matches [tile 443]", "SBS matches [site 135]"]


class _Null:
    def __enter__(self): return self
    def __exit__(self, *a): return False


def test_gene_tile_layer_and_status_use_tile(monkeypatch):
    v = _Viewer()
    monkeypatch.setattr(sv, "_quiet_selection", lambda viewer: _Null())
    monkeypatch.setattr(sv, "_mirror_current_style", lambda layer, **kw: None)
    import pandas as pd
    hits = pd.DataFrame({"tile": [443, 443], "i_0": [1.0, 2.0], "j_0": [1.0, 2.0]})
    sv._add_tile_gene_layer(v, "fus", hits, "443")
    assert v.layers[-1].name == "gene FUS [tile 443]"
    assert 'f"Overlay: {picked} [tile {field}]"' in inspect.getsource(sv.FieldNavigator._rebuild_overlay)   # #103 moved the field into a local
    assert "PHE [tile 0]" in sv._WARM_STRINGS
