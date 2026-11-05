"""Show PHE matches checkbox (issue #89): hide/show the field's gene-coloured
`PHE matches [tile N]` points layer from the Field Navigator instead of deleting
it. SBS matches, images and masks are untouched; the box is off by default (#136)
and a field load applies the box to the rebuilt layer instead of forcing it on. Fake viewer, no Qt.

Run:
    python -m pytest -q test_show_matches.py
"""
import inspect

import sync_viewer as sv


class _Layer:
    def __init__(self, name): self.name, self.visible = name, True


def _nav(names):
    nav = sv.FieldNavigator.__new__(sv.FieldNavigator)
    nav._viewer = type("V", (), {"layers": [_Layer(n) for n in names]})()
    nav._fields, nav._idx = ["443"], 0
    nav._show_well = type("CB", (), {"value": False})()   # #121: tile mode
    return nav


def test_toggle_hides_and_shows_the_phe_matches_layer_only():
    nav = _nav(["PHE [tile 443]", "PHE matches [tile 443]", "PHE cells [tile 443]", "SBS [site 135]", "SBS matches [site 135]"])
    nav._toggle_matches(False)
    vis = {ly.name: ly.visible for ly in nav._viewer.layers}
    assert vis == {"PHE matches [tile 443]": False, "PHE [tile 443]": True, "PHE cells [tile 443]": True,
                   "SBS [site 135]": True, "SBS matches [site 135]": True}
    nav._toggle_matches(True)
    assert all(ly.visible for ly in nav._viewer.layers)


def test_toggle_ignores_other_fields_layers():
    nav = _nav(["PHE matches [tile 443]", "PHE matches [tile 100]"])
    nav._toggle_matches(False)
    assert [ly.visible for ly in nav._viewer.layers] == [False, True]


def test_checkbox_is_wired_and_resets_on_load():
    init = inspect.getsource(sv.FieldNavigator.__init__)
    assert 'CheckBox(text="Show PHE matches", value=False' in init   # #136: off by default
    assert "self._show_matches.changed.connect(self._toggle_matches)" in init
    assert "self._show_phe, self._show_matches," in init                 # right under Show PHE in the dock
    assert "self._show_matches" not in inspect.getsource(sv.FieldNavigator._per_field.fget)   # #121: enabled in Whole-well mode too
    assert "self._apply_view()" in inspect.getsource(sv.FieldNavigator._go_load)   # #136: a load applies the box, it does not force it on


# ── #140: box and layer must agree whichever side changes ────────────────────────
class _Em:
    def __init__(self): self.cbs = []
    def connect(self, cb): self.cbs.append(cb)


class _EchoLayer:
    """napari fires events.visible as soon as .visible is set (the eye icon path)."""
    def __init__(self, name):
        object.__setattr__(self, "name", name); object.__setattr__(self, "visible", True)
        object.__setattr__(self, "events", type("E", (), {"visible": _Em()})())
    def __setattr__(self, k, v):
        object.__setattr__(self, k, v)
        if k == "visible":
            for cb in self.events.visible.cbs: cb()


def _nav140(box=True, view="Both", names=("PHE [tile 443]", "PHE matches [tile 443]")):
    nav = sv.FieldNavigator.__new__(sv.FieldNavigator)
    nav._viewer = type("V", (), {"layers": [_EchoLayer(n) for n in names]})()
    nav._fields, nav._idx = ["443"], 0
    nav._show_well = type("CB", (), {"value": False})()
    nav._view = type("R", (), {"value": view})()
    nav._show_matches = type("CB", (), {"value": box, "changed": _Em()})()
    nav._phe_matches_events_off = False
    return nav


def test_eye_icon_on_phe_matches_updates_the_box():
    nav = _nav140(box=True)
    nav._sync_phe_matches()                                   # applies the box, hooks the eye once
    nav._viewer.layers[1].visible = False                     # user clicks the eye
    assert nav._show_matches.value is False
    nav._viewer.layers[1].visible = True
    assert nav._show_matches.value is True


def test_sync_phe_matches_applies_the_box_and_hooks_once():
    nav = _nav140(box=False)
    nav._sync_phe_matches(); nav._sync_phe_matches()
    ly = nav._viewer.layers[1]
    assert ly.visible is False and len(ly.events.visible.cbs) == 1
    assert nav._viewer.layers[0].visible is True              # the image layer is not touched


def test_sync_phe_matches_under_view_sbs_leaves_the_hidden_layer_alone():
    nav = _nav140(box=True, view="SBS")
    nav._viewer.layers[1].visible = False
    nav._sync_phe_matches()
    assert nav._viewer.layers[1].visible is False


def test_apply_view_uses_the_sync_and_guards_the_restore():
    src = inspect.getsource(sv.FieldNavigator._apply_view)
    assert "_sync_phe_matches()" in src and "_phe_matches_events_off = True" in src
