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
    assert g150.kw["contrast_limits"] == sv._contrast_limits(L1[0, :, 1:2])            # coarsest level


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
    nav._status = type("S", (), {"value": ""})()
    calls = []
    monkeypatch.setattr(sv, "_quiet_selection", lambda v: _Null())
    monkeypatch.setattr(sv, "_sbs_sites_for", lambda f: ["150", "151"])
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
    assert nav._phe_image_names() == {"PHE [tile 419]", "DAPI [tile 419]"}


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
