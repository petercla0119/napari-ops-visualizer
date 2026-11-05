"""Show PHE checkbox (issue #69): hide/show the PHE image layers of the current
field from the Field Navigator without hunting through napari's layer list.
Affects the base `PHE [field]` layer only (#138 moved the channel-overlay layers
to their own `Show PHE channels` box); SBS, mask and points layers are untouched;
resets to checked on every field load. Fake viewer, no Qt.

Run:
    python -m pytest -q test_show_phe.py
"""
import inspect

import sync_viewer as sv


class _Layer:
    def __init__(self, name): self.name, self.visible = name, True


def _nav(names, overlay=()):
    nav = sv.FieldNavigator.__new__(sv.FieldNavigator)
    nav._viewer = type("V", (), {"layers": [_Layer(n) for n in names]})()
    nav._fields, nav._idx = ["443"], 0
    nav._overlay_names = list(overlay)
    nav._show_well = type("CB", (), {"value": False})()   # #121: tile mode
    return nav


def test_toggle_hides_and_shows_the_base_phe_layer_only():
    nav = _nav(["PHE [tile 443]", "PHE matches [tile 443]", "PHE cells [tile 443]", "SBS [site 135]", "SBS matches [site 135]",
                "DAPI [tile 443]", "MAP2 [tile 443]"], overlay=["DAPI [tile 443]", "MAP2 [tile 443]"])
    nav._toggle_phe(False)
    vis = {ly.name: ly.visible for ly in nav._viewer.layers}
    assert vis == {"PHE [tile 443]": False, "DAPI [tile 443]": True, "MAP2 [tile 443]": True,   # #138: overlays have their own box
                   "PHE matches [tile 443]": True, "PHE cells [tile 443]": True, "SBS [site 135]": True, "SBS matches [site 135]": True}
    nav._toggle_phe(True)
    assert all(ly.visible for ly in nav._viewer.layers)


def test_toggle_ignores_other_fields_layers():
    nav = _nav(["PHE [tile 443]", "PHE [tile 100]"])
    nav._toggle_phe(False)
    assert [ly.visible for ly in nav._viewer.layers] == [False, True]


def test_checkbox_is_wired_and_resets_on_load():
    init = inspect.getsource(sv.FieldNavigator.__init__)
    assert 'CheckBox(text="Show PHE", value=True' in init
    assert "self._show_phe.changed.connect(self._toggle_phe)" in init
    assert "nav_row, self._view, self._show_phe," in init          # near the field-load controls, after the View radio (#88)
    assert "self._show_phe" not in inspect.getsource(sv.FieldNavigator._per_field.fget)   # #121: enabled in Whole-well mode too
    load = inspect.getsource(sv.FieldNavigator._go_load)
    assert "self._set_phe_checkbox_quietly(self._vis_keep.get(\"PHE\", True))" in load   # #165: the box follows the base layer across Load
