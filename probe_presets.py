"""In-image probe for #116/#117 (HOWTO rung 2): drive the real FieldNavigator on
the VM image's napari with plate 4 data under Xvfb — export from one session,
import into a second, check the style lands on the shown layers, persists to the
next field, and that an unknown channel is skipped. Not part of the suite."""
import json
import os

os.environ.setdefault("NAPARI_STYLE_PRESETS", "/tmp/presets")
import napari                                   # noqa: E402
from qtpy.QtWidgets import QApplication         # noqa: E402

import sync_viewer as sv                        # noqa: E402

phe = sv._open_well(sv.PHE_ZARR, sv.WELL)
sbs = sv._open_well(sv.SBS_ZARR, sv.WELL)
fields = sv._field_paths(phe)
n = phe.get_image(fields[0]).get_image().get_array(mode="dask").shape[1]
f0 = f"{str(sv.PHE_ZARR).rstrip('/')}/{sv._MW_ROW}/{sv._MW_COL}/{fields[0]}"
labels, colors = sv._channel_display(sv.PHE_ZARR, f0, n, metadata_parquet=sv.PHE_METADATA_PARQUET)
print("labels:", labels)


def session(field, picks):
    v = napari.Viewer(show=False)
    nav = sv.FieldNavigator(v, sbs, phe, fields, labels=labels, colors=colors)
    nav._jump.value = str(field)
    nav._go_load(); QApplication.processEvents()
    nav._channels.value = picks; QApplication.processEvents()
    print(f"field {field} layers:", [ly.name for ly in v.layers])
    return v, nav


def layer(v, prefix):
    return next(ly for ly in v.layers if ly.name.startswith(prefix))


# ── session 1: style, export ─────────────────────────────────────────────────────
v1, nav1 = session(443, [labels.index("MAP2"), ("SBS", 1)])
map2, sbsg, base = layer(v1, "MAP2 ["), layer(v1, "SBS_G ["), nav1._phe_base_layer()
assert hasattr(map2.events, "gamma"), "napari in the image has no gamma event"
step = int(v1.dims.current_step[0]); bkey = sv.ChannelStyleLock.base_key(step)   # napari opens on the middle channel
print("base channel shown:", step, bkey)
map2.colormap, map2.contrast_limits, map2.gamma = "magma", [100.0, 3000.0], 0.6
sbsg.gamma = 0.8
base.contrast_limits, base.gamma = [50.0, 900.0], 1.4
QApplication.processEvents()
nav1._preset.value = "probe"
nav1._export_style()
print("export:", nav1._status.value)
data = json.load(open("/tmp/presets/probe.json"))
print(json.dumps(data)[:600])
ch = data["channels"]
assert ch["MAP2"]["gamma"] == 0.6 and ch["MAP2"]["colormap"]["name"] == "magma" and ch["MAP2"]["contrast_limits"] == [100.0, 3000.0]
assert ch["SBS_G"]["gamma"] == 0.8 and ch[bkey]["gamma"] == 1.4 and ch[bkey]["contrast_limits"] == [50.0, 900.0]

# ── session 2: a fresh navigator on another field, import ───────────────────────
ch["GHOST"] = dict(ch["MAP2"])                                   # a channel this data does not have
json.dump(data, open("/tmp/presets/probe.json", "w"))
v2, nav2 = session(100, [labels.index("MAP2")])
v2.dims.set_current_step(0, step); QApplication.processEvents()   # same base channel shown as at export
assert nav2._lock.value is False
nav2._preset.value = "probe"
nav2._import_style()
print("import:", nav2._status.value)
m2, b2 = layer(v2, "MAP2 ["), nav2._phe_base_layer()
print("MAP2 now:", m2.colormap.name, list(m2.contrast_limits), m2.gamma, "| base:", list(b2.contrast_limits), b2.gamma)
assert nav2._lock.value is True
assert m2.colormap.name == "magma" and m2.gamma == 0.6 and [round(x) for x in m2.contrast_limits] == [100, 3000]
assert b2.gamma == 1.4 and [round(x) for x in b2.contrast_limits] == [50, 900]
assert "GHOST" in nav2._status.value and "SBS_G" not in nav2._status.value   # SBS_G is known, just not shown

# the SBS_G style waits in the store for when it is picked
nav2._channels.value = [labels.index("MAP2"), ("SBS", 1)]; QApplication.processEvents()
print("SBS_G after pick:", layer(v2, "SBS_G [").gamma)
assert layer(v2, "SBS_G [").gamma == 0.8

# the imported style follows to the next field (the lock is on)
nav2._jump.value = "101"; nav2._go_load(); QApplication.processEvents()   # another field: the lock carries the preset
m3 = layer(v2, "MAP2 [")
print("next field:", m3.name, m3.colormap.name, m3.gamma, "| base:", nav2._phe_base_layer().gamma)
assert m3.colormap.name == "magma" and m3.gamma == 0.6 and nav2._phe_base_layer().gamma == 1.4

# a missing name lists what is saved
nav2._preset.value = "nope"
nav2._import_style()
print("missing:", nav2._status.value)
assert "probe" in nav2._status.value
print("PROBE OK")
