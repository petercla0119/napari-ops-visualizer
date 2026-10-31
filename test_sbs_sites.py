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
    def fake_load(v, well, site, tag, visible=True, with_labels=False, affine=None, clip=None):
        calls.append((tag, site, affine, with_labels))
        v.layers.append(_Layer(f"{tag} [{'site' if tag == 'SBS' else 'tile'} {site}]"))
        return object()
    monkeypatch.setattr(sv, "_load_modality", fake_load)
    monkeypatch.setattr(sv, "_site_shape", lambda container: (9, 9))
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


# ── overlap strips: a secondary site's pixels inside an already-drawn site are zeroed ──
import dask.array as da
import numpy as np


def _T(di, dj):
    """Site pixels -> PHE pixels: pure translation (test geometry)."""
    return np.array([[1.0, 0, di], [0, 1.0, dj], [0, 0, 1]])


def test_overlap_mask_marks_pixels_inside_an_already_drawn_site():
    # this site sits two columns to the right of the primary (identity, 4x4):
    # its columns 0-1 land on the primary's columns 2-3 -> overlap; columns 2-3 are clear
    mask = sv._overlap_mask((4, 4), _T(0, 2), [(_T(0, 0), (4, 4))])
    assert mask.dtype == bool and mask.shape == (4, 4)
    assert mask[:, :2].all() and not mask[:, 2:].any()
    assert not sv._overlap_mask((4, 4), _T(0, 10), [(_T(0, 0), (4, 4))]).any()      # no overlap at all
    assert sv._overlap_mask((4, 4), None, [(_T(0, 0), (4, 4))]) is None           # unregistered -> no clipping


def test_overlap_mask_scales_for_coarser_pyramid_levels():
    mask = sv._overlap_mask((2, 2), _T(0, 2), [(_T(0, 0), (4, 4))], level_scale=2.0)   # level-1 pixel = 2 level-0 px
    assert mask.tolist() == [[True, False], [True, False]]


class _Container:
    def __init__(self, levels):
        self.level_paths = [str(i) for i in range(len(levels))]; self._levels = levels
    def get_image(self, path="0"):
        arr = self._levels[int(path)]
        return type("Img", (), {"get_array": lambda self, mode=None: arr})()


class _Well:
    def __init__(self, levels): self._levels = levels
    def get_image(self, field): return _Container(self._levels)


class _V:
    def __init__(self): self.layers = []
    def add_image(self, data, **kw):
        ly = type("L", (), {"name": kw["name"], "data": data, "kw": kw})(); self.layers.append(ly); return ly


def test_add_store_zeroes_the_secondary_site_inside_the_primary_footprint():
    cyc = da.from_array(np.full((1, 2, 3, 4, 4), 7, dtype="uint16"), chunks=-1)        # (t, cycle, base, y, x)
    v = _V()
    sv._add_store(v, _Well([cyc]), "151", "SBS", affine=_T(0, 2), clip=[(_T(0, 0), (4, 4))])
    out = np.asarray(v.layers[0].data)
    assert out.shape == (2, 3, 4, 4)
    assert (out[..., :2] == 0).all() and (out[..., 2:] == 7).all()                    # overlap zeroed, rest intact
    v2 = _V()
    sv._add_store(v2, _Well([cyc]), "150", "SBS", affine=_T(0, 0))                     # primary: untouched
    assert (np.asarray(v2.layers[0].data) == 7).all()


def test_toggle_passes_each_earlier_site_as_clip_for_the_next(monkeypatch):
    nav = sv.FieldNavigator.__new__(sv.FieldNavigator)
    nav._viewer = type("V", (), {"layers": [_Layer("PHE [tile 419]")]})()
    nav._sbs, nav._fields, nav._idx, nav._containers = object(), ["419"], 0, {}
    nav._show_masks = type("CB", (), {"value": False})()
    calls = []
    def fake_load(v, well, site, tag, visible=True, with_labels=False, affine=None, clip=None):
        calls.append((site, affine, None if clip is None else [c[0] for c in clip]))
        v.layers.append(_Layer(f"SBS [site {site}]"))
        return type("C", (), {"shape": (9, 9)})()
    monkeypatch.setattr(sv, "_load_modality", fake_load)
    monkeypatch.setattr(sv, "_site_shape", lambda container: (9, 9))
    monkeypatch.setattr(sv, "_sbs_sites_for", lambda field: ["150", "151", "152"])
    monkeypatch.setattr(sv, "sbs_registration", lambda f, s: f"aff{s}")
    monkeypatch.setattr(sv, "_quiet_selection", lambda v: _Null())
    nav._toggle_sbs(True)
    assert calls == [("150", "aff150", None), ("151", "aff151", ["aff150"]), ("152", "aff152", ["aff150", "aff151"])]
