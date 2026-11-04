"""View scope (#147) and Show PHE scope (#138).

`View = PHE` hides every SBS layer of the field (cycle stack, `SBS_<base>`
overlays, `SBS matches`, SBS masks); `View = SBS` hides every PHE layer (base
image, picked PHE channel overlays, `PHE matches`, PHE masks); `Both` restores
exactly what View hid, never a mask that was built hidden. A rebuild while a
side is hidden adds that side's layers hidden. `Show PHE` now drives the base
`PHE [tile N]` layer only; a new `Show PHE channels` box drives the picked PHE
channel overlay layers, appearing only while such layers exist. Fakes, no Qt.

Run:
    python -m pytest -q test_view_scope.py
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
    def __init__(self, value=True, visible=True): self.value, self.visible, self.changed = value, visible, _Em()


FIELD = ["PHE [tile 443]", "PHE matches [tile 443]", "PHE cells [tile 443]", "PHE nuclei [tile 443]",
         "DAPI [tile 443]", "MAP2 [tile 443]",
         "SBS [site 135]", "SBS matches [tile 443]", "SBS cells [site 135]", "SBS_G [site 135]", "SBS_T [site 135]"]
OVERLAY = ["DAPI [tile 443]", "MAP2 [tile 443]", "SBS_G [site 135]", "SBS_T [site 135]"]


def _nav(names=FIELD, overlay=OVERLAY, view="Both"):
    nav = sv.FieldNavigator.__new__(sv.FieldNavigator)
    nav._viewer = type("V", (), {"layers": [_Layer(n) for n in names]})()
    nav._fields, nav._idx = ["443"], 0
    nav._overlay_names = list(overlay)
    nav._show_well = _Box(False)
    nav._show_phe, nav._show_sbs, nav._show_matches = _Box(True), _Box(True), _Box(True)
    nav._show_sbs_ch, nav._show_phe_ch = _Box(True, True), _Box(True, True)
    nav._sbs_ch_events_off = nav._phe_ch_events_off = False
    nav._view = _Box(view)
    nav._view_events_off = False
    # the two image toggles are real methods; _toggle_sbs would try to build, so stub the flip part
    nav._toggle_sbs = lambda value, nav=nav: [setattr(ly, "visible", bool(value)) for ly in nav._viewer.layers if ly.name.startswith("SBS ")]
    nav._show_sbs.changed.connect(nav._toggle_sbs)
    return nav


def _vis(nav):
    return {ly.name: ly.visible for ly in nav._viewer.layers}


def _set_view(nav, value):
    nav._view.value = value
    nav._set_view(value)
    # the fake boxes do not fire handlers on assignment; mirror what magicgui does for the two image toggles
    nav._toggle_phe(nav._show_phe.value)
    nav._toggle_sbs(nav._show_sbs.value)
    nav._apply_view()


# ── #147 ─────────────────────────────────────────────────────────────────────────
def test_view_phe_hides_every_sbs_layer_and_keeps_every_phe_layer():
    nav = _nav()
    _set_view(nav, "PHE")
    v = _vis(nav)
    assert all(not v[n] for n in v if n.startswith("SBS")), v
    assert all(v[n] for n in v if not n.startswith("SBS")), v
    assert nav._show_sbs.value is False and nav._show_sbs_ch.value is False and nav._show_phe.value is True


def test_view_sbs_hides_every_phe_layer_and_keeps_every_sbs_layer():
    nav = _nav()
    _set_view(nav, "SBS")
    v = _vis(nav)
    assert all(v[n] for n in v if n.startswith("SBS")), v
    assert all(not v[n] for n in v if not n.startswith("SBS")), v
    assert nav._show_phe.value is False and nav._show_phe_ch.value is False
    assert nav._show_matches.value is True            # #136: View hides the layer but leaves the box alone; the box decides when PHE returns


def test_view_both_restores_only_what_view_hid():
    nav = _nav()
    nav._viewer.layers[3].visible = False          # PHE nuclei was built hidden (PHE_MASKS_VISIBLE default)
    _set_view(nav, "SBS")
    _set_view(nav, "Both")
    v = _vis(nav)
    assert v["PHE nuclei [tile 443]"] is False      # not resurrected
    assert all(v[n] for n in v if n != "PHE nuclei [tile 443]"), v
    assert nav._show_matches.value is True and nav._show_phe_ch.value is True


def test_rebuild_under_view_phe_adds_sbs_overlays_hidden(monkeypatch):
    nav = _nav(names=["PHE [tile 443]", "PHE matches [tile 443]"], overlay=[], view="PHE")
    nav._phe, nav._sbs, nav._ch_labels, nav._ch_colors = object(), object(), ["MAP2", "DAPI"], [None, None]
    nav._overlay_indices = [1, ("SBS", 1)]
    nav._style_lock = sv.ChannelStyleLock()
    nav._show_channels = _Box(True)
    nav._status = type("S", (), {"value": ""})()
    monkeypatch.setattr(sv, "_quiet_selection", lambda v: type("N", (), {"__enter__": lambda s: s, "__exit__": lambda s, *a: False})())
    monkeypatch.setattr(sv, "_sbs_sites_matched", lambda f: ["135"])
    def add(v, names):
        built = [_Layer(n) for n in names]; v.layers.extend(built); return names
    monkeypatch.setattr(sv, "_add_channel_overlay", lambda v, w, f, idx, labels, colors, lock=None: add(v, ["DAPI [tile 443]"]))
    monkeypatch.setattr(sv, "_add_sbs_base_overlay", lambda v, w, f, sites, bases, lock=None: add(v, ["SBS_G [site 135]"]))
    nav._rebuild_overlay()
    v = _vis(nav)
    assert v["DAPI [tile 443]"] is True and v["SBS_G [site 135]"] is False
    nav._view.value = "SBS"
    nav._rebuild_overlay()
    v = _vis(nav)
    assert v["DAPI [tile 443]"] is False and v["SBS_G [site 135]"] is True


# ── #138 ─────────────────────────────────────────────────────────────────────────
def test_show_phe_drives_the_base_layer_only():
    nav = _nav()
    nav._toggle_phe(False)
    v = _vis(nav)
    assert v["PHE [tile 443]"] is False
    assert all(v[n] for n in v if n != "PHE [tile 443]"), v


def test_show_phe_channels_drives_the_picked_phe_overlays_only():
    nav = _nav()
    nav._toggle_phe_channels(False)
    v = _vis(nav)
    assert v["DAPI [tile 443]"] is False and v["MAP2 [tile 443]"] is False
    assert all(v[n] for n in v if n not in ("DAPI [tile 443]", "MAP2 [tile 443]")), v


def test_phe_channels_box_appears_only_with_phe_overlays_and_tracks_their_eyes():
    nav = _nav(names=["PHE [tile 443]", "SBS_G [site 135]"], overlay=["SBS_G [site 135]"])
    nav._sync_phe_channels_box()
    assert nav._show_phe_ch.visible is False
    nav = _nav()
    nav._sync_phe_channels_box()
    assert nav._show_phe_ch.visible is True and nav._show_phe_ch.value is True
    nav._viewer.layers[4].visible = False          # DAPI hidden by its eye icon
    nav._sync_phe_channels_box()
    assert nav._show_phe_ch.value is False


def test_wiring():
    init = inspect.getsource(sv.FieldNavigator.__init__)
    assert 'CheckBox(text="Show PHE channels", value=True, visible=False' in init
    assert "self._show_phe_ch.changed.connect(self._toggle_phe_channels)" in init
    assert "self._show_sbs_ch, self._show_phe_ch," in init
    assert "_apply_view()" in inspect.getsource(sv.FieldNavigator._set_view)
    assert "_apply_view()" in inspect.getsource(sv.FieldNavigator._rebuild_overlay)
