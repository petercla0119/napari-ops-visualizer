"""SBS base channels in the channel picker (issue #103).

With #101 the SBS planes (DAPI, G, T, A, C) show one at a time through the
*SBS base* slider. The picker now also lists `SBS_DAPI / SBS_G / SBS_T / SBS_A /
SBS_C`; each pick is its own coloured, additively blended layer per overlapping
SBS site, shaped `(cycle, 1, y, x)` with the base axis stretched so it shows at
every base-slider position and still follows the cycle slider. Registered onto
the PHE tile like the SBS stack, Lock-aware like the PHE overlays. Fake viewer,
no Qt.

Run:
    python -m pytest -q test_sbs_bases.py
"""
import inspect

import dask.array as da
import numpy as np

import sync_viewer as sv


class _Layer:
    def __init__(self, data, kw):
        self.data, self.kw, self.name, self.visible = data, kw, kw.get("name"), True
        self.colormap, self.contrast_limits = kw.get("colormap"), kw.get("contrast_limits")
        self.contrast_limits_range = tuple(kw["contrast_limits"]) if kw.get("contrast_limits") is not None else None
        self.events = type("E", (), {"colormap": _Emitter(), "contrast_limits": _Emitter()})()


class _Emitter:
    def __init__(self): self.callbacks = []
    def connect(self, cb): self.callbacks.append(cb)


class _Viewer:
    def __init__(self): self.layers = []
    def add_image(self, data, **kw):
        ly = _Layer(data, kw); self.layers.append(ly); return ly


# SBS store: (t, c=cycle, z=base, y, x), two pyramid levels, 3 cycles, 5 bases
L0 = da.from_array(np.arange(3 * 5 * 16, dtype="uint16").reshape(1, 3, 5, 4, 4), chunks=-1)
L1 = da.from_array(np.arange(3 * 5 * 4, dtype="uint16").reshape(1, 3, 5, 2, 2), chunks=-1)


class _Container:
    def __init__(self, levels):
        self.level_paths = [str(i) for i in range(len(levels))]; self._levels = levels
    def get_image(self, path="0"):
        arr = self._levels[int(path)]
        return type("Img", (), {"get_array": lambda self, mode=None: arr})()


class _Well:
    def __init__(self, levels=(L0, L1)): self._levels = list(levels)
    def get_image(self, field): return _Container(self._levels)


class _Null:
    def __enter__(self): return self
    def __exit__(self, *a): return False


def test_picker_choices_list_phe_markers_then_sbs_bases():
    choices = sv._picker_choices(["MAP2", "DAPI"])
    assert choices[:2] == [("MAP2", 0), ("DAPI", 1)]
    assert choices[2:] == [(f"SBS_{b}", ("SBS", k)) for k, b in enumerate(sv.SBS_BASE_ORDER)]


def test_pick_label_names_phe_and_sbs_picks():
    assert sv._pick_label(1, ["MAP2", "DAPI"]) == "DAPI"
    assert sv._pick_label(("SBS", 1), ["MAP2"]) == "SBS_G"
    assert sv._pick_label(9, ["MAP2"]) == "c9"


def test_sbs_base_overlay_one_layer_per_site_and_base(monkeypatch):
    monkeypatch.setattr(sv, "sbs_registration", lambda f, s: np.array([[2.0, 0, 10], [0, 2.0, 20], [0, 0, 1]]))
    v = _Viewer()
    names = sv._add_sbs_base_overlay(v, _Well(), "419", ["150", "151"], [1, 4])
    assert names == ["SBS_G [site 150]", "SBS_C [site 150]", "SBS_G [site 151]", "SBS_C [site 151]"]
    g150 = v.layers[0]
    assert g150.kw["multiscale"] is True
    assert [a.shape for a in g150.data] == [(3, 1, 4, 4), (3, 1, 2, 2)]            # (cycle, 1, y, x) per level
    np.testing.assert_array_equal(np.asarray(g150.data[0]), np.asarray(L0[0, :, 1:2]))
    assert g150.kw["scale"] == (1, sv._BROADCAST_SCALE, 1, 1)                      # shows at every base-slider value
    assert g150.kw["blending"] == "additive" and g150.kw["colormap"] == sv._SBS_BASE_COLORS["G"]
    aff = g150.kw["affine"]
    assert aff.shape == (5, 5) and aff[2, 2] == 2.0 and aff[2, 4] == 10 and aff[3, 4] == 20   # registered on y, x only
    assert g150.kw["contrast_limits"] == sv._contrast_limits(L0[0, :, 1:2])            # finest level (#202)


def test_sbs_base_overlay_respects_the_lock(monkeypatch):
    monkeypatch.setattr(sv, "sbs_registration", lambda f, s: None)
    v, lock = _Viewer(), sv.ChannelStyleLock()
    lock.on = True
    lock.remember("SBS_T", "magma", (3.0, 9.0))
    sv._add_sbs_base_overlay(v, _Well(), "419", ["150"], [2], lock=lock)
    ly = v.layers[0]
    assert ly.kw["colormap"] == "magma" and ly.kw["contrast_limits"] == (3.0, 9.0) and ly.kw["affine"] is None
    assert len(ly.events.contrast_limits.callbacks) == 1                           # adjustments follow the lock


def test_rebuild_overlay_routes_phe_and_sbs_picks(monkeypatch):
    nav = sv.FieldNavigator.__new__(sv.FieldNavigator)
    nav._viewer = type("V", (), {"layers": []})()
    nav._phe, nav._sbs, nav._fields, nav._idx = object(), object(), ["419"], 0
    nav._ch_labels, nav._ch_colors = ["MAP2", "DAPI"], [None, None]
    nav._overlay_indices, nav._overlay_names = [1, ("SBS", 1), ("SBS", 4)], []
    nav._style_lock = sv.ChannelStyleLock()
    nav._show_channels = type("CB", (), {"value": True})()
    nav._show_sbs_ch = type("CB", (), {"value": True, "visible": False, "changed": _Emitter()})()   # #118 group box
    nav._sbs_ch_events_off = False
    nav._show_phe_ch = type("CB", (), {"value": True, "visible": False, "changed": _Emitter()})()   # #138 PHE channels box
    nav._phe_ch_events_off = False
    nav._view = type("R", (), {"value": "Both"})()                                              # #147 View scope
    nav._show_matches = type("CB", (), {"value": True, "changed": _Emitter()})()
    nav._status = type("S", (), {"value": ""})()
    calls = []
    monkeypatch.setattr(sv, "_quiet_selection", lambda v: _Null())
    monkeypatch.setattr(sv, "_sbs_sites_matched", lambda f: ["150", "151"])   # #143: matched sites only
    monkeypatch.setattr(sv, "_add_channel_overlay", lambda v, w, f, idx, labels, colors, lock=None: (calls.append(("PHE", idx)), ["DAPI [tile 419]"])[1])
    monkeypatch.setattr(sv, "_add_sbs_base_overlay", lambda v, w, f, sites, bases, lock=None: (calls.append(("SBS", sites, bases)), ["SBS_G [site 150]", "SBS_C [site 150]"])[1])
    nav._rebuild_overlay()
    assert calls == [("PHE", [1]), ("SBS", ["150", "151"], [1, 4])]
    assert nav._overlay_names == ["DAPI [tile 419]", "SBS_G [site 150]", "SBS_C [site 150]"]
    assert nav._status.value == "Overlay: DAPI, SBS_G, SBS_C [tile 419]"


def test_show_phe_leaves_sbs_base_overlays_alone():
    nav = sv.FieldNavigator.__new__(sv.FieldNavigator)
    nav._fields, nav._idx = ["419"], 0
    nav._overlay_names = ["DAPI [tile 419]", "SBS_G [site 150]"]
    nav._show_well = type("CB", (), {"value": False})()   # #121: tile mode
    assert nav._phe_image_names() == {"PHE [tile 419]"}                 # #138: overlays moved to Show PHE channels
    assert nav._phe_channel_names() == {"DAPI [tile 419]"}


def test_picker_is_built_from_picker_choices():
    assert "_picker_choices(self._ch_labels)" in inspect.getsource(sv.FieldNavigator.__init__)


def test_sbs_base_overlay_clips_later_sites_to_new_ground(monkeypatch):
    """The per-base overlays stay additive (all four colours at once), so across
    sites they still need the overlap mask the translucent stack no longer uses:
    a later site's pixels inside an earlier site's footprint are zeroed."""
    T = lambda di, dj: np.array([[1.0, 0, di], [0, 1.0, dj], [0, 0, 1]])
    monkeypatch.setattr(sv, "sbs_registration", lambda f, s: T(0, 0) if s == "150" else T(0, 2))
    v = _Viewer()
    names = sv._add_sbs_base_overlay(v, _Well([L0]), "419", ["150", "151"], [1])
    assert names == ["SBS_G [site 150]", "SBS_G [site 151]"]
    first, second = (np.asarray(ly.data) for ly in v.layers)
    assert (first == np.asarray(L0[0, :, 1:2])).all()                       # primary untouched
    assert (second[..., :2] == 0).all() and (second[..., 2:] == np.asarray(L0[0, :, 1:2])[..., 2:]).all()


# ── #143: an SBS pick that builds nothing must say why, and never fall back to the PHE index ──
def _nav_for_143(monkeypatch, sites, built):
    nav = sv.FieldNavigator.__new__(sv.FieldNavigator)
    nav._viewer = type("V", (), {"layers": []})()
    nav._phe, nav._sbs, nav._fields, nav._idx = object(), object(), ["26"], 0
    nav._ch_labels, nav._ch_colors = ["MAP2", "DAPI"], [None, None]
    nav._overlay_indices, nav._overlay_names = [("SBS", 1)], []
    nav._style_lock = sv.ChannelStyleLock()
    nav._show_channels = type("CB", (), {"value": True})()
    nav._show_sbs_ch = type("CB", (), {"value": True, "visible": False, "changed": _Emitter()})()
    nav._sbs_ch_events_off = False
    nav._show_phe_ch = type("CB", (), {"value": True, "visible": False, "changed": _Emitter()})()   # #138 PHE channels box
    nav._phe_ch_events_off = False
    nav._view = type("R", (), {"value": "Both"})()                                              # #147 View scope
    nav._show_matches = type("CB", (), {"value": True, "changed": _Emitter()})()
    nav._status = type("S", (), {"value": ""})()
    calls = []
    monkeypatch.setattr(sv, "_quiet_selection", lambda v: _Null())
    monkeypatch.setattr(sv, "_sbs_sites_matched", lambda f: sites)
    monkeypatch.setattr(sv, "_add_sbs_base_overlay", lambda v, w, f, st, bases, lock=None: (calls.append(st), list(built))[1])
    return nav, calls


def test_unmatched_tile_builds_no_sbs_layer_and_the_status_says_so(monkeypatch):
    # 2026-11-04: tile 26 (0 PHE matches) — the picker built nothing but said "Overlay: SBS_G [tile 26]"
    nav, calls = _nav_for_143(monkeypatch, sites=[], built=[])
    nav._rebuild_overlay()
    assert nav._overlay_names == []
    assert "no matched SBS site" in nav._status.value and "tile 26" in nav._status.value
    assert not nav._status.value.startswith("Overlay:")
    assert calls in ([], [[]])                                  # no PHE-index fallback site was ever requested


def test_unreadable_matched_site_is_named_in_the_status(monkeypatch):
    nav, _ = _nav_for_143(monkeypatch, sites=["26"], built=[])
    nav._rebuild_overlay()
    assert "site 26" in nav._status.value and "could not be opened" in nav._status.value


def test_rebuild_overlay_does_not_use_the_phe_index_fallback():
    src = inspect.getsource(sv.FieldNavigator._rebuild_overlay)
    assert "_sbs_sites_for(" not in src and "_sbs_sites_matched(" in src


def test_sbs_sites_matched_is_the_merge_table_only(monkeypatch):
    monkeypatch.setattr(sv, "matched_sbs_sites", lambda p, f: [150, 151])
    assert sv._sbs_sites_matched("419") == ["150", "151"]
    monkeypatch.setattr(sv, "matched_sbs_sites", lambda p, f: [])
    assert sv._sbs_sites_matched("26") == []                     # [] — not ["26"]


def test_base_overlay_skips_a_site_that_fails_to_open_and_builds_the_rest(monkeypatch):
    class _BadWell(_Well):
        def get_image(self, field):
            if field == "26":
                raise ValueError("Failed to decode NGIO NgioImageMeta metadata")
            return super().get_image(field)
    monkeypatch.setattr(sv, "sbs_registration", lambda f, s: None)
    v = _Viewer()
    names = sv._add_sbs_base_overlay(v, _BadWell(), "26", ["26", "135"], [1])
    assert names == ["SBS_G [site 135]"] and [ly.name for ly in v.layers] == names


def test_sbs_base_overlay_reads_each_site_once_for_all_bases(monkeypatch):
    """#206: one level-0 chunk holds every cycle and base, so one contrast read per
    site serves every picked base; a locked base is left out of the read."""
    monkeypatch.setattr(sv, "sbs_registration", lambda f, s: None)
    reads = []
    real = sv._contrast_windows
    monkeypatch.setattr(sv, "_contrast_windows", lambda level, idx: reads.append((level.shape, list(idx))) or real(level, idx))
    monkeypatch.setattr(sv, "_contrast_limits", lambda *_: (_ for _ in ()).throw(AssertionError("per-base read")))
    lock = sv.ChannelStyleLock()
    lock.on = True
    lock.remember("SBS_T", "magma", (3.0, 9.0))
    v = _Viewer()
    sv._add_sbs_base_overlay(v, _Well(), "419", ["150", "151"], [0, 1, 2, 4], lock=lock)
    assert reads == [((5, 4, 4), [0, 1, 4])] * 2                  # cycle 0 of level 0, T (locked) skipped
    by_name = {ly.name: ly.kw["contrast_limits"] for ly in v.layers}
    for k, b in ((0, "DAPI"), (1, "G"), (4, "C")):
        plane = np.asarray(L0[0, 0, k])
        assert by_name[f"SBS_{b} [site 150]"] == [float(plane.min()), float(plane.max())]
    assert by_name["SBS_T [site 150]"] == (3.0, 9.0)
