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
