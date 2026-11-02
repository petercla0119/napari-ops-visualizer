"""Lock channel style covers the base PHE layer, per channel index (issue #91).

`PHE [tile N]` is one multi-channel layer with a channel slider, so napari keeps
a single colormap / contrast per layer. With Lock on, the viewer now remembers
the style under the slider position (`PHE ch <k>`): adjusting while channel 4
is shown stores a ch-4 style, moving the slider to a channel with a stored
style reapplies it, and a fresh field's PHE layer comes up with the stored
style of the channel currently shown. Pure lock + fakes, no Qt.

Run:
    python -m pytest -q test_lock_base_phe.py
"""
import inspect

import sync_viewer as sv


class _Em:
    def __init__(self): self.cbs = []
    def connect(self, cb): self.cbs.append(cb)
    def disconnect(self, cb): self.cbs.remove(cb)
    def __call__(self, **kw):
        for cb in list(self.cbs): cb(type("Ev", (), kw)())


class _Layer:
    def __init__(self, name="PHE [tile 443]"):
        self.name, self.colormap, self.contrast_limits, self.contrast_limits_range = name, "gray", [0.0, 100.0], (0.0, 100.0)
        self.events = type("E", (), {"colormap": _Em(), "contrast_limits": _Em()})()


class _Viewer:
    def __init__(self, step=4):
        self.dims = type("D", (), {})()
        self.dims.current_step = (step, 0, 0, 0, 0)          # (PHE ch, SBS cycle, SBS base, y, x)
        self.dims.events = type("E", (), {"current_step": _Em()})()
    def slide(self, ch):
        self.dims.current_step = (ch,) + tuple(self.dims.current_step[1:]); self.dims.events.current_step()


def test_base_style_is_remembered_per_channel_and_reapplied_on_slider_moves():
    lock, v, ly = sv.ChannelStyleLock(), _Viewer(step=4), _Layer()
    lock.on = True
    lock.attach_base(ly, v)
    ly.colormap, ly.contrast_limits, ly.contrast_limits_range = "magma", [10.0, 50.0], (0.0, 999.0)
    ly.events.contrast_limits()                                   # user dragged the handles on channel 4
    assert lock.style_for(sv.ChannelStyleLock.base_key(4)) == ("magma", (10.0, 50.0))
    v.slide(0)                                                    # no style for channel 0 -> layer left alone
    assert ly.colormap == "magma"
    ly.colormap = "green"; ly.events.colormap()                   # styled channel 0
    v.slide(4)                                                    # back to 4 -> its style comes back
    assert (ly.colormap, ly.contrast_limits, ly.contrast_limits_range) == ("magma", (10.0, 50.0), (0.0, 999.0))
    assert lock.style_for(sv.ChannelStyleLock.base_key(0)) == ("green", (10.0, 50.0))   # the reapply did not overwrite ch 0


def test_apply_base_styles_a_fresh_layer_for_the_shown_channel():
    lock, v = sv.ChannelStyleLock(), _Viewer(step=2)
    lock.on = True
    lock.remember(sv.ChannelStyleLock.base_key(2), "viridis", (1.0, 2.0), (0.0, 9.0))
    fresh = _Layer()
    lock.apply_base(fresh, 2)
    assert (fresh.colormap, fresh.contrast_limits, fresh.contrast_limits_range) == ("viridis", (1.0, 2.0), (0.0, 9.0))
    other = _Layer(); lock.apply_base(other, 5)
    assert other.colormap == "gray"                               # nothing stored for channel 5
    lock.on = False
    untouched = _Layer(); lock.apply_base(untouched, 2)
    assert untouched.colormap == "gray"                           # lock off -> defaults


def test_reattaching_a_new_field_layer_drops_the_old_one():
    lock, v = sv.ChannelStyleLock(), _Viewer(step=4)
    lock.on = True
    old, new = _Layer("PHE [tile 443]"), _Layer("PHE [tile 100]")
    lock.attach_base(old, v); lock.attach_base(new, v)
    assert len(v.dims.events.current_step.cbs) == 1               # one slider hook, for the current layer
    lock.remember(sv.ChannelStyleLock.base_key(1), "magma", (3.0, 4.0))
    v.slide(1)
    assert new.colormap == "magma" and old.colormap == "gray"


def test_navigator_wires_the_base_layer():
    assert "self._lock_base_layer()" in inspect.getsource(sv.FieldNavigator._go_load)
    src = inspect.getsource(sv.FieldNavigator._toggle_lock)
    assert "base_key(" in src and "_phe_base_layer()" in src       # ticking the box captures the shown channel's style
