"""Show SBS matches checkbox (issue #150): a box directly under Show SBS cycles
that drives the visibility of the field's `SBS matches [tile N]` points layer
alone (the SBS mirror of Show PHE matches, #89). It respects the View radio
(View = PHE keeps the layer hidden whatever the box says) and applies to the
layer when Show SBS cycles builds it lazily. Fake viewer, no Qt.

Run:
    python -m pytest -q test_show_sbs_matches.py
"""
import inspect

import sync_viewer as sv


class _Em:
    def __init__(self): self.cbs = []
    def connect(self, cb): self.cbs.append(cb)


class _Layer:
    def __init__(self, name, visible=True):
        self.name, self.visible = name, visible
        self.events = type("E", (), {"visible": _Em()})()


def _nav(names, view="Both", box=True):
    nav = sv.FieldNavigator.__new__(sv.FieldNavigator)
    nav._viewer = type("V", (), {"layers": [_Layer(n) for n in names]})()
    nav._fields, nav._idx = ["443"], 0
    nav._show_well = type("CB", (), {"value": False})()
    nav._view = type("R", (), {"value": view})()
    nav._show_sbs_matches = type("CB", (), {"value": box, "changed": _Em()})()
    nav._sbs_matches_events_off = False
    return nav


def _vis(nav):
    return {ly.name: ly.visible for ly in nav._viewer.layers}


def test_toggle_hides_and_shows_the_sbs_matches_layer_only():
    nav = _nav(["PHE [tile 443]", "PHE matches [tile 443]", "SBS [site 135]", "SBS matches [tile 443]", "SBS_G [site 135]"])
    nav._toggle_sbs_matches(False)
    assert _vis(nav) == {"PHE [tile 443]": True, "PHE matches [tile 443]": True, "SBS [site 135]": True,
                         "SBS matches [tile 443]": False, "SBS_G [site 135]": True}
    nav._toggle_sbs_matches(True)
    assert all(ly.visible for ly in nav._viewer.layers)


def test_toggle_under_view_phe_does_not_reveal_the_layer():
    nav = _nav(["SBS matches [tile 443]"], view="PHE")
    nav._viewer.layers[0].visible = False                     # View = PHE hid it
    nav._toggle_sbs_matches(True)
    assert nav._viewer.layers[0].visible is False             # box remembered, layer stays hidden


def test_lazy_build_honors_the_box():
    # Show SBS cycles builds the layer visible; the box says hidden -> hidden right away
    nav = _nav(["SBS matches [tile 443]"], box=False)
    nav._sync_sbs_matches()
    assert nav._viewer.layers[0].visible is False
    assert len(nav._viewer.layers[0].events.visible.cbs) == 1   # eye icon follows the box afterwards


def test_box_follows_the_eye_icon():
    nav = _nav(["SBS matches [tile 443]"], box=True)
    nav._sync_sbs_matches()
    nav._viewer.layers[0].visible = False
    nav._sync_sbs_matches_box()
    assert nav._show_sbs_matches.value is False


def test_checkbox_is_wired_right_under_show_sbs_cycles():
    init = inspect.getsource(sv.FieldNavigator.__init__)
    assert 'CheckBox(text="Show SBS matches", value=True' in init
    assert "self._show_sbs_matches.changed.connect(self._toggle_sbs_matches)" in init
    assert "self._show_sbs, self._show_sbs_matches," in init          # directly under Show SBS cycles in the dock
    assert "_sync_sbs_matches" in inspect.getsource(sv.FieldNavigator._apply_view)   # View = Both brings it back per the box


def test_toggle_sbs_applies_the_box_after_the_view_radio_has_followed():
    # in-image 2026-11-04: View starts at PHE; Show SBS cycles flips it to Both via _sync_view_radio,
    # so the box must be applied AFTER that call or the PHE guard skips it and the points come up shown
    src = inspect.getsource(sv.FieldNavigator._toggle_sbs)
    assert src.index("_sync_view_radio()") < src.index("_sync_sbs_matches()")
