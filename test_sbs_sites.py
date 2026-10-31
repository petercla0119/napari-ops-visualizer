"""Show SBS cycles builds every SBS site that overlaps the PHE tile (issue #84).

A phenotype tile near a site boundary matches cells in more than one SBS site
(tile 419 ↔ sites 150 + 151). Only the best-matched site used to be built, so
part of the tile had no SBS image under it. Now `matched_sbs_sites` lists all
matched sites (most matches first) and `_load_field` / `_toggle_sbs` build one
registered SBS stack per site; layer names already carry `[site N]`. Fake
viewer, no Qt.

Run:
    python -m pytest -q test_sbs_sites.py
"""
import pandas as pd

import sync_viewer as sv


class _Layer:
    def __init__(self, name): self.name, self.visible = name, True


class _Null:
    def __enter__(self): return self
    def __exit__(self, *a): return False


def _merge(tmp_path):
    df = pd.DataFrame({"tile": [419] * 5 + [7], "site": [151, 150, 150, 151, 150, 9],
                       "i_0": 0.0, "j_0": 0.0, "cell_barcode_0": "a", "gene_symbol_0": "G", "distance": 0.1})
    p = tmp_path / "merge_final.parquet"; df.to_parquet(p); return p


def test_matched_sbs_sites_lists_every_site_most_matches_first(tmp_path):
    p = _merge(tmp_path)
    assert sv.matched_sbs_sites(p, 419) == [150, 151]          # 3 vs 2 matched cells
    assert sv.matched_sbs_sites(p, "7") == [9]
    assert sv.matched_sbs_sites(p, 1) == []                     # unmatched tile
    assert sv.matched_sbs_sites(tmp_path / "missing.parquet", 419) == []
    assert sv.matched_sbs_site(p, 419) == 150                   # the old single-site helper = first entry


def test_sbs_sites_for_falls_back_to_the_phe_index(monkeypatch):
    monkeypatch.setattr(sv, "matched_sbs_sites", lambda p, f: [150, 151])
    assert sv._sbs_sites_for("419") == ["150", "151"]
    monkeypatch.setattr(sv, "matched_sbs_sites", lambda p, f: [])
    assert sv._sbs_sites_for("22") == ["22"]


def _recorders(monkeypatch, sites):
    calls = []
    def fake_load(v, well, site, tag, visible=True, with_labels=False, affine=None):
        calls.append((tag, site, affine, with_labels))
        v.layers.append(_Layer(f"{tag} [{'site' if tag == 'SBS' else 'tile'} {site}]"))
        return object()
    monkeypatch.setattr(sv, "_load_modality", fake_load)
    monkeypatch.setattr(sv, "_sbs_sites_for", lambda field: list(sites))
    monkeypatch.setattr(sv, "sbs_registration", lambda f, s: f"aff {f}->{s}")
    monkeypatch.setattr(sv, "_quiet_selection", lambda v: _Null())
    return calls


def test_toggle_builds_one_registered_stack_per_overlapping_site(monkeypatch):
    nav = sv.FieldNavigator.__new__(sv.FieldNavigator)
    nav._viewer = type("V", (), {"layers": [_Layer("PHE [tile 419]")]})()
    nav._sbs, nav._fields, nav._idx, nav._containers = object(), ["419"], 0, {}
    nav._show_masks = type("CB", (), {"value": False})()
    calls = _recorders(monkeypatch, ["150", "151"])
    nav._toggle_sbs(True)
    assert calls == [("SBS", "150", "aff 419->150", False), ("SBS", "151", "aff 419->151", False)]
    assert [l.name for l in nav._viewer.layers] == ["PHE [tile 419]", "SBS [site 150]", "SBS [site 151]"]
    assert "SBS" in nav._containers
    nav._toggle_sbs(False)
    assert [l.visible for l in nav._viewer.layers] == [True, False, False]


def test_load_field_with_sbs_builds_every_site(monkeypatch):
    class _Layers(list):
        pass
    viewer = type("V", (), {"layers": _Layers(), "reset_view": lambda self: None})()
    calls = _recorders(monkeypatch, ["150", "151"])
    containers = {}
    sv._load_field(viewer, object(), object(), "419", show_sbs=True, containers=containers)
    assert [(c[0], c[1], c[2]) for c in calls] == [("PHE", "419", None), ("SBS", "150", "aff 419->150"), ("SBS", "151", "aff 419->151")]
    assert set(containers) == {"PHE", "SBS"}
