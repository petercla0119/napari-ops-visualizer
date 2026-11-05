"""Keep layer visibility across Load (issue #165): the layers of the new field
come up with the visibility their namesakes had on the previous field — eye-icon
state included — and layers built after the first paint (#115) get the same
treatment. Fake viewer, no Qt.

Run:
    python -m pytest -q test_keep_visibility.py
"""
import inspect

import sync_viewer as sv


class _Em:
    def __init__(self): self.cbs = []
    def connect(self, cb): self.cbs.append(cb)
    def disconnect(self, cb): self.cbs.remove(cb)


class _Layer:
    def __init__(self, name, visible=True):
        self.name, self.visible = name, visible
        self.events = type("E", (), {"visible": _Em()})()


class _Box:
    def __init__(self, value):
        self.value, self.changed = value, _Em()


def test_layer_head_drops_the_field_bracket():
    h = sv.FieldNavigator._layer_head
    assert h("PHE cells [tile 443]") == "PHE cells"
    assert h("SBS [site 135]") == "SBS"
    assert h("SBS matches [tile 443]") == "SBS matches"
    assert h("MAP2 [tile 443]") == "MAP2"
    assert h("PHE well") == "PHE well"


def _nav(names, view="Both"):
    nav = sv.FieldNavigator.__new__(sv.FieldNavigator)
    nav._viewer = type("V", (), {"layers": [_Layer(n) for n in names]})()
    nav._view = _Box(view)
    nav._view_hidden = set()
    return nav


def test_snapshot_keys_by_head_and_counts_view_hidden_layers_as_visible():
    nav = _nav(["PHE [tile 443]", "PHE cells [tile 443]", "MAP2 [tile 443]", "SBS [site 135]", "SBS [site 136]", "SBS matches [tile 443]"])
    nav._viewer.layers[1].visible = False                      # eye icon off
    nav._viewer.layers[4].visible = False                      # a secondary site hidden by hand
    nav._viewer.layers[5].visible = False; nav._view_hidden = {"SBS matches [tile 443]"}   # View hid it
    assert nav._visibility_snapshot() == {"PHE": True, "PHE cells": False, "MAP2": True, "SBS": True, "SBS matches": True}


def test_restore_applies_the_snapshot_to_the_new_fields_layers():
    nav = _nav(["PHE [tile 444]", "PHE cells [tile 444]", "MAP2 [tile 444]", "SBS [site 140]", "NEW [tile 444]"])
    nav._vis_keep = {"PHE": True, "PHE cells": False, "MAP2": False, "SBS": True}
    nav._restore_visibility()
    assert {ly.name: ly.visible for ly in nav._viewer.layers} == {
        "PHE [tile 444]": True, "PHE cells [tile 444]": False, "MAP2 [tile 444]": False,
        "SBS [site 140]": True, "NEW [tile 444]": True}        # no namesake -> left as built


def _loader_nav(before, after_sync, after_deferred=()):
    """A navigator whose Load swaps the layer list for `after_sync` and builds
    `after_deferred` through the defer hook (inline: no QApplication in tests)."""
    nav = _nav(before)
    nav._fields, nav._idx = ["443", "444"], 0
    nav._jump = _Box("444")
    nav._sbs = nav._phe = object(); nav._containers = {}
    nav._show_sbs, nav._show_masks, nav._show_sbs_masks, nav._show_phe = _Box(True), _Box(True), _Box(True), _Box(True)
    nav._show_matches, nav._show_sbs_matches, nav._show_well = _Box(True), _Box(True), _Box(False)
    nav._show_sbs_ch = nav._show_phe_ch = _Box(True)
    nav._sbs_matches_events_off = nav._phe_matches_events_off = nav._sbs_masks_events_off = False
    nav._sbs_ch_events_off = nav._phe_ch_events_off = False
    nav._overlay_names = []
    for name in ("_update_status", "_attach_cell_identity", "_rebuild_overlay", "_lock_base_layer",
                 "_draw_gene_rings", "_kick_well_prefetch", "_sync_outline_box", "_sync_sbs_channels_box",
                 "_sync_phe_channels_box", "_sync_sbs_matches", "_sync_phe_matches", "_sync_sbs_masks"):
        setattr(nav, name, lambda *a, **k: None)
    nav._show_phe.changed.connect(nav._toggle_phe)
    return nav


def _fake_load(after_sync, after_deferred):
    def load(viewer, sbs, phe, field, show_sbs=False, show_masks=False, containers=None, defer=None, **kw):
        viewer.layers[:] = [_Layer(n) for n in after_sync]
        if after_deferred and defer is not None:
            defer(lambda: viewer.layers.extend(_Layer(n) for n in after_deferred))
    return load


def test_load_keeps_eye_icon_state_for_the_new_field(monkeypatch):
    nav = _loader_nav(["PHE [tile 443]", "PHE cells [tile 443]", "SBS [site 135]", "SBS matches [tile 443]"],
                      ["PHE [tile 444]", "PHE cells [tile 444]", "SBS [site 140]", "SBS matches [tile 444]"])
    nav._viewer.layers[1].visible = False                      # masks hidden by eye
    nav._viewer.layers[2].visible = False                      # SBS stack hidden by eye
    monkeypatch.setattr(sv, "_load_field", _fake_load(["PHE [tile 444]", "PHE cells [tile 444]", "SBS [site 140]", "SBS matches [tile 444]"], ()))
    nav._go_load()
    assert {ly.name: ly.visible for ly in nav._viewer.layers} == {
        "PHE [tile 444]": True, "PHE cells [tile 444]": False, "SBS [site 140]": False, "SBS matches [tile 444]": True}
    assert nav._show_phe.value is True


def test_load_keeps_a_hidden_phe_base_and_its_box(monkeypatch):
    nav = _loader_nav(["PHE [tile 443]", "SBS [site 135]"], ["PHE [tile 444]", "SBS [site 140]"])
    nav._viewer.layers[0].visible = False; nav._show_phe.value = False
    monkeypatch.setattr(sv, "_load_field", _fake_load(["PHE [tile 444]", "SBS [site 140]"], ()))
    nav._go_load()
    assert nav._viewer.layers[0].visible is False
    assert nav._show_phe.value is False                       # the box agrees with the layer (#69 kept honest)


def test_layers_built_after_the_first_paint_get_the_same_visibility(monkeypatch):
    nav = _loader_nav(["PHE [tile 443]", "SBS [site 135]", "SBS cells [site 135]", "SBS [site 136]", "SBS cells [site 136]"],
                      ["PHE [tile 444]", "SBS [site 140]", "SBS cells [site 140]"], ["SBS [site 141]", "SBS cells [site 141]"])
    for ly in nav._viewer.layers:
        if "cells" in ly.name: ly.visible = False              # all SBS masks hidden by eye before Load
    monkeypatch.setattr(sv, "_load_field", _fake_load(["PHE [tile 444]", "SBS [site 140]", "SBS cells [site 140]"],
                                                      ["SBS [site 141]", "SBS cells [site 141]"]))
    nav._go_load()
    assert {ly.name: ly.visible for ly in nav._viewer.layers} == {
        "PHE [tile 444]": True, "SBS [site 140]": True, "SBS cells [site 140]": False,
        "SBS [site 141]": True, "SBS cells [site 141]": False}


def test_load_wiring():
    src = inspect.getsource(sv.FieldNavigator._go_load)
    assert src.index("self._vis_keep = self._visibility_snapshot()") < src.index("_load_field(")
    assert src.index("self._restore_visibility()") < src.index("self._apply_view()")
    assert "self._set_phe_checkbox_quietly(True)" not in src
