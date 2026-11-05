"""Show SBS masks checkbox (issue #166): a box directly under Show PHE masks that
drives the SBS mask layers of the field alone — built on the first tick when the
SBS stack is on screen, flipped afterwards, and kept in sync with the eye icons.
Fake viewer, no Qt; wiring by source inspection.

Run:
    python -m pytest -q test_show_sbs_masks.py
"""
import inspect

import sync_viewer as sv


class _Em:
    def __init__(self): self.cbs = []
    def connect(self, cb): self.cbs.append(cb)
    def disconnect(self, cb): self.cbs.remove(cb)
    def fire(self):
        for cb in list(self.cbs): cb(None)


class _Layer:
    def __init__(self, name, visible=True):
        self.name, self.visible = name, visible
        self.events = type("E", (), {"visible": _Em()})()


class _Box:
    def __init__(self, value):
        self.value, self.changed = value, _Em()


def _nav(names, view="Both", box=False):
    nav = sv.FieldNavigator.__new__(sv.FieldNavigator)
    nav._viewer = type("V", (), {"layers": [_Layer(n) for n in names]})()
    nav._fields, nav._idx = ["443"], 0
    nav._sbs = object()
    nav._show_well = _Box(False)
    nav._view = _Box(view)
    nav._show_masks, nav._show_sbs_masks = _Box(False), _Box(box)
    nav._outline = _Box(False)
    nav._sbs_masks_events_off = False
    nav._show_sbs_masks.changed.connect(nav._toggle_sbs_masks)
    return nav


def _vis(nav):
    return {ly.name: ly.visible for ly in nav._viewer.layers}


SBS = ["PHE [tile 443]", "PHE cells [tile 443]", "SBS [site 135]", "SBS cells [site 135]", "SBS nuclei [site 135]",
       "SBS matches [tile 443]", "SBS_G [site 135]"]


def test_toggle_flips_the_sbs_mask_layers_only(monkeypatch):
    monkeypatch.setattr(sv, "MASKS_VISIBLE", None)
    nav = _nav(SBS, box=True)
    nav._toggle_sbs_masks(False)
    assert _vis(nav) == {"PHE [tile 443]": True, "PHE cells [tile 443]": True, "SBS [site 135]": True,
                         "SBS cells [site 135]": False, "SBS nuclei [site 135]": False,
                         "SBS matches [tile 443]": True, "SBS_G [site 135]": True}
    nav._toggle_sbs_masks(True)
    assert all(ly.visible for ly in nav._viewer.layers)


def test_toggle_respects_the_default_visible_mask_set(monkeypatch):
    monkeypatch.setattr(sv, "MASKS_VISIBLE", {"cells"})       # nuclei never shown by default (#54)
    nav = _nav(SBS, box=False)
    for ly in nav._viewer.layers:
        if "nuclei" in ly.name or "cells" in ly.name: ly.visible = False
    nav._toggle_sbs_masks(True)
    assert _vis(nav)["SBS cells [site 135]"] is True
    assert _vis(nav)["SBS nuclei [site 135]"] is False
    assert _vis(nav)["PHE cells [tile 443]"] is False         # the PHE box's business, not this one's


def test_first_tick_builds_the_masks_of_every_shown_site(monkeypatch):
    calls = []
    monkeypatch.setattr(sv, "_sbs_sites_for", lambda field: ["135", "136", "999"])   # 999 not built (deferred/failed)
    monkeypatch.setattr(sv, "sbs_registration", lambda field, site: f"aff {field}->{site}")
    monkeypatch.setattr(sv, "_add_labels", lambda viewer, container, field, tag, visible=True, affine=None:
                        (calls.append((container, field, tag, visible, affine)),
                         viewer.layers.append(_Layer(f"SBS cells [site {field}]"))))
    nav = _nav(["PHE [tile 443]", "SBS [site 135]", "SBS [site 136]", "SBS matches [tile 443]"])
    nav._sbs = type("W", (), {"get_image": lambda self, site: f"container {site}"})()
    nav._apply_view = lambda: None
    nav._toggle_sbs_masks(True)
    assert calls == [("container 135", "135", "SBS", True, "aff 443->135"),
                     ("container 136", "136", "SBS", True, "aff 443->136")]
    assert "SBS cells [site 135]" in _vis(nav) and "SBS cells [site 136]" in _vis(nav)
    # a second tick is a flip, not a rebuild
    nav._toggle_sbs_masks(False); nav._toggle_sbs_masks(True)
    assert len(calls) == 2


def test_tick_without_the_sbs_stack_builds_nothing_and_is_remembered(monkeypatch):
    monkeypatch.setattr(sv, "_add_labels", lambda *a, **k: (_ for _ in ()).throw(AssertionError("no build")))
    monkeypatch.setattr(sv, "_sbs_sites_for", lambda field: ["135"])
    nav = _nav(["PHE [tile 443]"])
    nav._show_sbs_masks.value = True
    nav._toggle_sbs_masks(True)                               # nothing to attach them to yet
    assert _vis(nav) == {"PHE [tile 443]": True}
    assert nav._show_sbs_masks.value is True                  # Show SBS builds them later with this box


def test_eye_icon_follows_into_the_box_and_the_box_applies_after_a_lazy_build(monkeypatch):
    monkeypatch.setattr(sv, "MASKS_VISIBLE", None)
    nav = _nav(SBS, box=False)
    nav._sync_sbs_masks()                                     # Show SBS built them visible; box says hidden
    assert _vis(nav)["SBS cells [site 135]"] is False and _vis(nav)["SBS nuclei [site 135]"] is False
    cells = nav._viewer.layers[3]
    cells.visible = True; cells.events.visible.fire()         # eye icon on -> box on
    assert nav._show_sbs_masks.value is True
    cells.visible = False; nav._viewer.layers[4].visible = False; cells.events.visible.fire()
    assert nav._show_sbs_masks.value is False                 # every SBS mask off -> box off


def test_view_phe_keeps_the_masks_hidden_whatever_the_box_says(monkeypatch):
    monkeypatch.setattr(sv, "MASKS_VISIBLE", None)
    nav = _nav(SBS, view="PHE", box=True)
    for ly in nav._viewer.layers:
        if ly.name.startswith("SBS"): ly.visible = False      # View = PHE hid the side
    nav._sync_sbs_masks()
    assert _vis(nav)["SBS cells [site 135]"] is False


def test_show_sbs_off_does_not_untick_the_masks_box(monkeypatch):
    # Show SBS hides every SBS layer under the events-off guard; the masks box is remembered
    monkeypatch.setattr(sv, "MASKS_VISIBLE", None)
    nav = _nav(SBS, box=True)
    nav._sync_sbs_masks()                                     # hooks the eye icons
    nav._sbs_masks_events_off = True
    for ly in nav._viewer.layers:
        if ly.name.startswith("SBS "): ly.visible = False; ly.events.visible.fire()
    nav._sbs_masks_events_off = False
    assert nav._show_sbs_masks.value is True


def test_load_field_builds_sbs_masks_from_its_own_flag(monkeypatch):
    calls = []
    def fake_load(v, well, site, tag, visible=True, with_labels=False, affine=None, with_points=True, labels_visible=True):
        calls.append((tag, site, with_labels)); return object()
    monkeypatch.setattr(sv, "_load_modality", fake_load)
    monkeypatch.setattr(sv, "_add_sbs_points", lambda *a, **k: None)
    monkeypatch.setattr(sv, "_sbs_sites_for", lambda field: ["135"])
    monkeypatch.setattr(sv, "sbs_registration", lambda field, site: None)
    monkeypatch.setattr(sv, "_tile_axis_labels", lambda: ())
    viewer = type("V", (), {"layers": type("L", (list,), {"clear": list.clear})(), "reset_view": lambda self: None,
                            "dims": type("D", (), {})()})()
    sv._load_field(viewer, object(), object(), "443", show_sbs=True, show_masks=True)
    assert calls == [("PHE", "443", True), ("SBS", "135", False)]     # the PHE box no longer reaches SBS masks
    calls.clear()
    sv._load_field(viewer, object(), object(), "443", show_sbs=True, show_masks=False, show_sbs_masks=True)
    assert calls == [("PHE", "443", False), ("SBS", "135", True)]


def test_checkbox_is_wired():
    init = inspect.getsource(sv.FieldNavigator.__init__)
    assert 'self._show_sbs_masks = CheckBox(text="Show SBS masks", value=False' in init
    assert "self._show_sbs_masks.changed.connect(self._toggle_sbs_masks)" in init
    assert "self._show_masks, self._show_sbs_masks, self._outline," in init     # directly under Show PHE masks
    assert "self._show_sbs_masks" in inspect.getsource(sv.FieldNavigator._per_field.fget)
    toggle = inspect.getsource(sv.FieldNavigator._toggle_sbs)
    assert "self._show_sbs_masks.value" in toggle and "self._show_masks.value" not in toggle
    assert "self._sync_sbs_masks()" in toggle
    assert "self._sync_sbs_masks()" in inspect.getsource(sv.FieldNavigator._apply_view)
    assert "show_sbs_masks=self._show_sbs_masks.value" in inspect.getsource(sv.FieldNavigator._go_load)
