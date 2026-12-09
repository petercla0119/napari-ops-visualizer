"""Show PHE and Show PHE matches also drive the whole-well layers (issue #121).

In tile mode the two boxes flip `PHE [tile N]` (+ overlays) and `PHE matches
[tile N]` (#69, #89). In Whole-well mode they now flip `PHE well` and `PHE well
matches` instead, stay enabled there, and reset to on when the well view is
built (its layers come up visible), as they do on a field load. Fake widgets.

Run:
    python -m pytest -q test_well_mode_phe_toggles.py
"""
import inspect

import sync_viewer as sv


class _Layer:
    def __init__(self, name): self.name, self.visible = name, True


def _nav(names, well_on):
    nav = sv.FieldNavigator.__new__(sv.FieldNavigator)
    nav._viewer = type("V", (), {"layers": [_Layer(n) for n in names]})()
    nav._fields, nav._idx, nav._overlay_names = ["443"], 0, []
    nav._show_well = type("CB", (), {"value": well_on})()
    return nav


WELL = ["PHE well", "PHE well matches", "PHE tile labels", "gene TP53"]


def test_show_phe_hides_the_well_mosaic_only_in_well_mode():
    nav = _nav(WELL, well_on=True)
    nav._toggle_phe(False)
    assert [ly.visible for ly in nav._viewer.layers] == [False, True, True, True]
    nav._toggle_phe(True)
    assert all(ly.visible for ly in nav._viewer.layers)


def test_show_phe_matches_hides_the_well_points_only_in_well_mode():
    nav = _nav(WELL, well_on=True)
    nav._toggle_matches(False)
    assert [ly.visible for ly in nav._viewer.layers] == [True, False, True, True]


def test_tile_mode_targets_are_unchanged():
    nav = _nav(["PHE [tile 443]", "PHE matches [tile 443]", "PHE well"], well_on=False)
    nav._toggle_phe(False); nav._toggle_matches(False)
    assert [ly.visible for ly in nav._viewer.layers] == [False, False, True]


def test_boxes_stay_enabled_in_well_mode_and_reset_when_it_opens():
    per_field = inspect.getsource(sv.FieldNavigator._per_field.fget)
    assert "self._show_phe" not in per_field and "self._show_matches" not in per_field
    on = inspect.getsource(sv.FieldNavigator._toggle_well)
    assert "self._set_phe_checkbox_quietly(True)" in on and "self._apply_view()" in on   # #136: the matches box decides on entry


def test_show_sbs_matches_is_disabled_in_well_mode():
    # #168: the well view has no SBS matches layer, so the box goes grey with Show SBS
    nav = sv.FieldNavigator.__new__(sv.FieldNavigator)
    names = ("_jump", "_prev", "_next", "_load", "_view", "_show_sbs", "_show_sbs_matches", "_show_masks",
             "_show_sbs_masks", "_outline", "_show_common", "_show_channels", "_lock", "_show_phe", "_show_matches")
    for n in names:
        setattr(nav, n, object())
    per_field = nav._per_field
    assert nav._show_sbs_matches in per_field and nav._show_sbs in per_field
    assert nav._show_phe not in per_field and nav._show_matches not in per_field
