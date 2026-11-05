"""Show SBS must rebuild the SBS image when it is missing (issue #65).

Deleting `SBS [site]` (and `SBS matches`) in the layer list while the SBS mask
layers remain left `_toggle_sbs` thinking SBS was still built, because its check
was "any layer whose name starts with 'SBS '". Re-ticking must rebuild the full
SBS stack, removing leftovers first so nothing is duplicated. Fake viewer, no Qt.

Run:
    python -m pytest -q test_sbs_toggle.py
"""
import sync_viewer as sv


class _Layer:
    def __init__(self, name):
        self.name, self.visible = name, True


class _Null:
    def __enter__(self): return self
    def __exit__(self, *a): return False


class _Viewer:
    def __init__(self, names):
        self.layers = [_Layer(n) for n in names]


def _nav(viewer, monkeypatch, masks=False):
    nav = sv.FieldNavigator.__new__(sv.FieldNavigator)
    nav._viewer, nav._sbs, nav._fields, nav._idx, nav._containers = viewer, object(), ["443"], 0, {}
    nav._show_masks = nav._show_sbs_masks = type("CB", (), {"value": masks})()   # #166: the SBS build reads the SBS masks box
    calls = []
    def fake_load(v, well, site, tag, visible=True, with_labels=False, affine=None, with_points=True, labels_visible=True):
        calls.append((site, with_labels))
        v.layers.append(_Layer(f"SBS [site {site}]")); v.layers.append(_Layer(f"SBS matches [site {site}]"))
        if with_labels:
            v.layers.append(_Layer(f"SBS cells [site {site}]")); v.layers.append(_Layer(f"SBS nuclei [site {site}]"))
        return object()
    monkeypatch.setattr(sv, "_load_modality", fake_load)
    monkeypatch.setattr(sv, "_sbs_sites_for", lambda field: ["135"])   # #84: one site here
    monkeypatch.setattr(sv, "sbs_registration", lambda f, s: None)
    monkeypatch.setattr(sv, "_quiet_selection", lambda v: _Null())
    return nav, calls


def test_first_tick_builds_and_second_tick_only_flips_visibility(monkeypatch):
    viewer = _Viewer(["PHE [tile 443]"])
    nav, calls = _nav(viewer, monkeypatch)
    nav._toggle_sbs(True)
    assert calls == [("135", False)]
    assert [l.name for l in viewer.layers] == ["PHE [tile 443]", "SBS [site 135]", "SBS matches [site 135]"]
    nav._toggle_sbs(False)
    assert [l.visible for l in viewer.layers] == [True, False, False]
    nav._toggle_sbs(True)
    assert calls == [("135", False)] and [l.visible for l in viewer.layers] == [True, True, True]


def test_retick_rebuilds_when_the_sbs_image_was_deleted_but_masks_remain(monkeypatch):
    # Claire's path: masks on, SBS on, delete `SBS` + `SBS matches`, untick, re-tick.
    viewer = _Viewer(["PHE [tile 443]", "PHE cells [tile 443]", "SBS cells [site 135]", "SBS nuclei [site 135]"])
    nav, calls = _nav(viewer, monkeypatch, masks=True)
    nav._toggle_sbs(False)
    nav._toggle_sbs(True)
    assert calls == [("135", True)]                     # rebuilt, with labels because masks are on
    names = [l.name for l in viewer.layers]
    assert names == ["PHE [tile 443]", "PHE cells [tile 443]", "SBS [site 135]", "SBS matches [site 135]", "SBS cells [site 135]", "SBS nuclei [site 135]"]
    assert names.count("SBS nuclei [site 135]") == 1         # leftovers removed first, no duplicates
    assert "SBS" in nav._containers


def test_retick_rebuilds_when_only_the_points_layer_remains(monkeypatch):
    viewer = _Viewer(["PHE [tile 443]", "SBS matches [site 135]"])
    nav, calls = _nav(viewer, monkeypatch)
    nav._toggle_sbs(True)
    assert calls == [("135", False)]
    assert [l.name for l in viewer.layers] == ["PHE [tile 443]", "SBS [site 135]", "SBS matches [site 135]"]


def test_show_sbs_box_label_is_show_sbs():
    # #163: named like Show PHE; the box owns the whole SBS side now, not only the cycle stack
    import inspect
    import sync_viewer as sv
    init = inspect.getsource(sv.FieldNavigator.__init__)
    assert 'CheckBox(text="Show SBS", value=False)' in init
    assert 'text="Show SBS cycles"' not in init
