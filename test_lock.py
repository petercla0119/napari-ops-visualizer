"""Lock channel style (issue #62): per-marker colormap + contrast limits remembered
while a Lock checkbox is on and reapplied whenever that marker's overlay layer is
rebuilt (next/prev field, go-to, overlay toggled, picker rebuild).

Pure core: `ChannelStyleLock` — no Qt, no napari. Integration: `_add_channel_overlay`
consults the lock for the style and hooks the layer's colormap / contrast_limits
events so adjustments follow the lock. Widget wiring checked by source inspection,
as in test_channels.py.

Run:
    python -m pytest -q test_lock.py
"""
import inspect

import dask.array as da
import numpy as np

import sync_viewer as sv


# ── fakes (same shape as test_whole_well / test_gene_query) ──────────────────────
class _Emitter:
    def __init__(self):
        self.callbacks = []

    def connect(self, cb):
        self.callbacks.append(cb)

    def __call__(self, **kw):
        for cb in self.callbacks:
            cb(type("Ev", (), kw)())


class _Events:
    def __init__(self):
        self.colormap = _Emitter()
        self.contrast_limits = _Emitter()


class _FakeLayer:
    def __init__(self, **kw):
        self.name = kw.get("name")
        self.colormap = kw.get("colormap")
        self.contrast_limits = kw.get("contrast_limits")
        # napari sets the slider range to the explicit limits when they are passed
        self.contrast_limits_range = tuple(kw["contrast_limits"]) if kw.get("contrast_limits") is not None else None
        self.events = _Events()
        self.kw = kw


class _FakeViewer:
    def __init__(self):
        self.layers = []

    def add_image(self, data, **kw):
        ly = _FakeLayer(**kw)
        self.layers.append(ly)
        return ly


class _FakeWell:
    """get_image(field).get_image().get_array(mode='dask') -> (t,c,z,y,x)."""
    def __init__(self, n_channels=2):
        arr = np.arange(n_channels * 16, dtype="uint16").reshape(1, n_channels, 1, 4, 4)
        self._data = da.from_array(arr, chunks=-1)

    def get_image(self, field):
        data = self._data
        img = type("Img", (), {"get_array": lambda self, mode=None: data})()
        # ngio-like: one pyramid level, addressed by path (#90)
        return type("Container", (), {"level_paths": ["0"], "get_image": lambda self, path=None: img})()


# ── 1. pure lock semantics ───────────────────────────────────────────────────────
def test_lock_off_remembers_nothing_and_returns_defaults():
    lock = sv.ChannelStyleLock()
    lock.remember("MAP2", "green", (10, 200))
    assert lock.style_for("MAP2") == (None, None)
    assert lock.styles == {}


def test_lock_on_remembers_per_marker_and_follows_adjustments():
    lock = sv.ChannelStyleLock()
    lock.on = True
    lock.remember("MAP2", "green", (10, 200))
    lock.remember("DAPI", "blue", (0, 900))
    assert lock.style_for("MAP2") == ("green", (10, 200))
    assert lock.style_for("DAPI") == ("blue", (0, 900))
    assert lock.style_for("TDP43") == (None, None)        # never styled -> defaults
    lock.remember("MAP2", "magma", (20, 150))              # lock follows you
    assert lock.style_for("MAP2") == ("magma", (20, 150))


def test_unlock_clears_styles_so_new_layers_use_defaults():
    lock = sv.ChannelStyleLock()
    lock.on = True
    lock.remember("MAP2", "green", (10, 200))
    lock.on = False
    assert lock.style_for("MAP2") == (None, None)
    assert lock.styles == {}


# ── 2. overlay builder consults the lock and hooks the layer ─────────────────────
def test_overlay_uses_defaults_when_unlocked_and_hooks_events():
    viewer, lock = _FakeViewer(), sv.ChannelStyleLock()
    names = sv._add_channel_overlay(viewer, _FakeWell(), "22", [1], ["DAPI", "MAP2"], [None, None], lock=lock)
    ly = viewer.layers[0]
    assert names == ["MAP2 [tile 22]"]
    assert ly.kw["colormap"] == sv._PALETTE[0]
    assert ly.kw["contrast_limits"] == [16.0, 31.0]       # channel 1's own pixel range
    assert len(ly.events.colormap.callbacks) == 1 and len(ly.events.contrast_limits.callbacks) == 1


def test_overlay_reapplies_locked_style_per_marker():
    viewer, lock = _FakeViewer(), sv.ChannelStyleLock()
    lock.on = True
    lock.remember("MAP2", "green", (5.0, 50.0))
    sv._add_channel_overlay(viewer, _FakeWell(), "23", [0, 1], ["DAPI", "MAP2"], [None, None], lock=lock)
    dapi, map2 = viewer.layers
    assert map2.kw["colormap"] == "green" and map2.kw["contrast_limits"] == (5.0, 50.0)
    assert dapi.kw["colormap"] == sv._PALETTE[0] and dapi.kw["contrast_limits"] == [0.0, 15.0]  # unstyled marker


def test_adjusting_a_layer_while_locked_updates_the_lock():
    viewer, lock = _FakeViewer(), sv.ChannelStyleLock()
    lock.on = True
    sv._add_channel_overlay(viewer, _FakeWell(), "22", [1], ["DAPI", "MAP2"], [None, None], lock=lock)
    ly = viewer.layers[0]
    ly.colormap, ly.contrast_limits = "magma", [3.0, 9.0]
    ly.events.contrast_limits()                              # napari fires after the change
    assert lock.style_for("MAP2") == ("magma", (3.0, 9.0))
    lock.on = False
    ly.events.colormap()                                     # adjustments while unlocked are not remembered
    assert lock.styles == {}


def test_overlay_without_a_lock_is_unchanged():
    viewer = _FakeViewer()
    names = sv._add_channel_overlay(viewer, _FakeWell(), "22", [0], ["DAPI", "MAP2"], [None, None])
    assert names == ["DAPI [tile 22]"] and viewer.layers[0].kw["colormap"] == sv._PALETTE[0]


# ── 3. navigator wiring (source inspection, like test_channels) ──────────────────
def test_navigator_lock_checkbox_is_wired():
    init = inspect.getsource(sv.FieldNavigator.__init__)
    assert 'CheckBox(text="Lock channel style"' in init
    assert "self._lock.changed.connect(self._toggle_lock)" in init
    assert "self._style_lock = sv.ChannelStyleLock()" in init.replace("ChannelStyleLock()", "sv.ChannelStyleLock()")
    assert "lock=self._style_lock" in inspect.getsource(sv.FieldNavigator._rebuild_overlay)
    assert "self._lock" in inspect.getsource(sv.FieldNavigator._per_field.fget)   # disabled in Whole-well mode


def test_ticking_lock_captures_the_current_overlay_layers():
    """Tick Lock after MAP2 looks right -> its current style is remembered without a further adjustment."""
    nav = sv.FieldNavigator.__new__(sv.FieldNavigator)
    nav._style_lock = sv.ChannelStyleLock()
    nav._viewer = _FakeViewer()
    ly = nav._viewer.add_image(None, name="MAP2 [tile 22]", colormap="green", contrast_limits=[7.0, 70.0])
    nav._viewer.add_image(None, name="PHE [tile 22]", colormap="gray", contrast_limits=[0.0, 1.0])  # not an overlay layer
    nav._overlay_names = ["MAP2 [tile 22]"]
    nav._fields, nav._idx = ["22"], 0                           # #91: the base layer is looked up by field
    nav._toggle_lock(True)
    assert nav._style_lock.style_for("MAP2") == ("green", (7.0, 70.0))
    assert "PHE" not in nav._style_lock.styles                 # the base layer is keyed per channel (#91), never by marker
    nav._toggle_lock(False)
    assert nav._style_lock.styles == {} and nav._style_lock.on is False


# ── 4. the slider range travels with the limits (Claire's browser check 2026-10-29) ──
def test_lock_remembers_the_slider_range_and_reapplies_it():
    """napari sets contrast_limits_range = contrast_limits when limits are passed
    explicitly, so a rebuilt layer's slider sat at both ends and read as 'reset'
    even though the rendering was right. The lock must carry the range too."""
    lock = sv.ChannelStyleLock()
    lock.on = True
    lock.remember("MAP2", "green", (5.0, 50.0), contrast_limits_range=(0.0, 999.0))
    assert lock.style_for("MAP2") == ("green", (5.0, 50.0))
    assert lock.range_for("MAP2") == (0.0, 999.0)
    viewer = _FakeViewer()
    sv._add_channel_overlay(viewer, _FakeWell(), "913", [1], ["DAPI", "MAP2"], [None, None], lock=lock)
    ly = viewer.layers[0]
    assert ly.contrast_limits_range == (0.0, 999.0)        # slider spans the original data range
    assert ly.kw["contrast_limits"] == (5.0, 50.0)          # handles where the user left them


def test_adjusting_a_layer_captures_its_range_too():
    viewer, lock = _FakeViewer(), sv.ChannelStyleLock()
    lock.on = True
    sv._add_channel_overlay(viewer, _FakeWell(), "22", [1], ["DAPI", "MAP2"], [None, None], lock=lock)
    ly = viewer.layers[0]
    ly.contrast_limits_range = (0.0, 4095.0)
    ly.contrast_limits = [3.0, 9.0]
    ly.events.contrast_limits()
    assert lock.range_for("MAP2") == (0.0, 4095.0)


def test_ticking_lock_captures_the_range_of_current_layers():
    nav = sv.FieldNavigator.__new__(sv.FieldNavigator)
    nav._style_lock = sv.ChannelStyleLock()
    nav._viewer = _FakeViewer()
    ly = nav._viewer.add_image(None, name="MAP2 [tile 22]", colormap="green", contrast_limits=[7.0, 70.0])
    ly.contrast_limits_range = (0.0, 500.0)
    nav._overlay_names = ["MAP2 [tile 22]"]
    nav._fields, nav._idx = ["22"], 0
    nav._toggle_lock(True)
    assert nav._style_lock.range_for("MAP2") == (0.0, 500.0)
