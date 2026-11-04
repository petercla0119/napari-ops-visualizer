"""Show SBS channels group toggle (issue #118).

One checkbox under the Channels picker shows or hides every `SBS_<base> [site N]`
overlay layer (#103) at once. It only appears while such layers exist, and it
follows the layers' own eye icons (all shown = ticked, any hidden = unticked).
Fake widgets, no Qt.

Run:
    python -m pytest -q test_sbs_channels_toggle.py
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


class _Box:
    def __init__(self): self.value, self.visible, self.changed = True, False, _Em()


def _nav(names):
    nav = sv.FieldNavigator.__new__(sv.FieldNavigator)
    nav._viewer = type("V", (), {"layers": [_Layer(n) for n in names]})()
    nav._overlay_names = [n for n in names if n.startswith("SBS_") or n in ("DAPI [tile 443]",)]
    nav._show_sbs_ch = _Box()
    nav._sbs_ch_events_off = False
    nav._show_phe_ch, nav._phe_ch_events_off = _Box(), False                 # #138
    nav._view = type("R", (), {"value": "Both"})()                             # #147
    nav._show_matches = type("CB", (), {"value": True, "changed": _Em()})()
    return nav


def test_toggle_flips_every_sbs_base_layer_and_nothing_else():
    nav = _nav(["PHE [tile 443]", "DAPI [tile 443]", "SBS_G [site 39]", "SBS_T [site 39]", "SBS_G [site 40]", "SBS [site 39]"])
    nav._toggle_sbs_channels(False)
    assert [ly.visible for ly in nav._viewer.layers] == [True, True, False, False, False, True]
    nav._toggle_sbs_channels(True)
    assert all(ly.visible for ly in nav._viewer.layers)


def test_box_appears_only_when_sbs_base_layers_exist_and_tracks_their_eyes():
    nav = _nav(["PHE [tile 443]", "SBS_G [site 39]", "SBS_T [site 39]"])
    nav._sync_sbs_channels_box()
    assert nav._show_sbs_ch.visible is True and nav._show_sbs_ch.value is True
    nav._viewer.layers[2].visible = False                         # eye icon on one layer
    nav._sync_sbs_channels_box()
    assert nav._show_sbs_ch.value is False                         # any hidden -> unticked
    nav2 = _nav(["PHE [tile 443]", "DAPI [tile 443]"])
    nav2._sync_sbs_channels_box()
    assert nav2._show_sbs_ch.visible is False


def test_rebuild_hooks_the_layers_visible_events(monkeypatch):
    nav = _nav(["PHE [tile 443]"])
    nav._phe, nav._sbs, nav._fields, nav._idx = object(), object(), ["443"], 0
    nav._ch_labels, nav._ch_colors, nav._style_lock = [], [], sv.ChannelStyleLock()
    nav._overlay_indices, nav._overlay_names = [("SBS", 1)], []
    nav._show_channels = type("CB", (), {"value": True})()
    nav._status = type("S", (), {"value": ""})()
    built = [_Layer("SBS_G [site 39]")]
    class _Null:
        def __enter__(self): return self
        def __exit__(self, *a): return False
    monkeypatch.setattr(sv, "_quiet_selection", lambda v: _Null())
    monkeypatch.setattr(sv, "_sbs_sites_for", lambda f: ["39"])
    monkeypatch.setattr(sv, "_add_sbs_base_overlay", lambda v, w, f, sites, bases, lock=None: (nav._viewer.layers.extend(built), [l.name for l in built])[1])
    nav._rebuild_overlay()
    assert nav._show_sbs_ch.visible is True
    assert len(built[0].events.visible.cbs) == 1                   # eye-icon changes re-sync the box


def test_checkbox_is_wired():
    init = inspect.getsource(sv.FieldNavigator.__init__)
    assert 'CheckBox(text="Show SBS channels", value=True, visible=False' in init
    assert "self._show_sbs_ch.changed.connect(self._toggle_sbs_channels)" in init
    assert "self._show_channels, self._show_sbs_ch," in init           # under the overlay toggle
