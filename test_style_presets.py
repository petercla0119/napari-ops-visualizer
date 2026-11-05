"""Export / import channel display settings as a named JSON preset (issues #116,
#117), on the Lock channel style store (#62 / #91).

Pure core: `ChannelStyleLock.snapshot` (live layers win, the store fills in the
markers not shown) and `ChannelStyleLock.load` (turns the lock on, remembers the
known markers, reports the unknown ones). Gamma joins colormap + contrast in the
store. Widget wiring checked by source inspection, as in test_channels.py.

Run:
    python -m pytest -q test_style_presets.py
"""
import inspect
import json
from pathlib import Path

import sync_viewer as sv


class _Em:
    def __init__(self): self.cbs = []
    def connect(self, cb): self.cbs.append(cb)
    def __call__(self, **kw):
        for cb in list(self.cbs): cb(type("Ev", (), kw)())


class _Layer:
    def __init__(self, colormap="gray", limits=(0.0, 100.0), gamma=1.0):
        self.colormap, self.contrast_limits, self.contrast_limits_range, self.gamma = colormap, list(limits), tuple(limits), gamma
        self.events = type("E", (), {"colormap": _Em(), "contrast_limits": _Em(), "gamma": _Em()})()


# ── gamma joins the store ───────────────────────────────────────────────────────
def test_remember_and_apply_carry_gamma():
    lock = sv.ChannelStyleLock(); lock.on = True
    lock.remember("MAP2", "green", (10.0, 200.0), (0.0, 999.0), gamma=0.6)
    assert lock.gamma_for("MAP2") == 0.6
    ly = _Layer()
    assert lock.apply(ly, "MAP2")
    assert (ly.colormap, ly.contrast_limits, ly.contrast_limits_range, ly.gamma) == ("green", (10.0, 200.0), (0.0, 999.0), 0.6)
    lock.remember("TDP43", "red", (1.0, 2.0))               # no gamma stored -> the layer's gamma is left alone
    other = _Layer(gamma=1.3); lock.apply(other, "TDP43")
    assert other.gamma == 1.3 and lock.gamma_for("TDP43") is None


def test_attach_tracks_gamma_changes():
    lock = sv.ChannelStyleLock(); lock.on = True
    ly = _Layer(); lock.attach(ly, "MAP2")
    ly.gamma = 0.4; ly.events.gamma()
    assert lock.gamma_for("MAP2") == 0.4
    assert lock.style_for("MAP2") == ("gray", (0.0, 100.0))


class _EchoLayer(_Layer):
    """napari fires the colormap / contrast events as soon as the attribute is set."""
    def __setattr__(self, k, v):
        object.__setattr__(self, k, v)
        if k in ("colormap", "contrast_limits", "gamma") and hasattr(self, "events"):
            getattr(self.events, k)()


def test_apply_on_an_attached_layer_is_not_overwritten_by_its_own_echo():
    # in-image 2026-11-04: import set the colormap + contrast on MAP2 but gamma stayed 1.0 —
    # each set fired the capture hook, which stored the layer's OLD gamma before apply reached it
    lock = sv.ChannelStyleLock(); lock.on = True
    ly = _EchoLayer(); lock.attach(ly, "MAP2")
    lock.remember("MAP2", "magma", (100.0, 3000.0), (0.0, 5502.0), gamma=0.6)
    assert lock.apply(ly, "MAP2")
    assert (ly.colormap, ly.gamma) == ("magma", 0.6)
    assert lock.gamma_for("MAP2") == 0.6                   # the store kept the imported value
    ly.gamma = 0.3                                          # a real user change still tracks
    assert lock.gamma_for("MAP2") == 0.3


# ── snapshot (export) ───────────────────────────────────────────────────────────
def test_snapshot_live_layers_win_and_the_store_fills_the_rest():
    lock = sv.ChannelStyleLock(); lock.on = True
    lock.remember("TDP43", "red", (1.0, 2.0), (0.0, 9.0), gamma=0.9)       # styled earlier, not shown now
    lock.remember("MAP2", "gray", (0.0, 1.0))                              # stale: the live layer wins
    live = {"MAP2": _Layer("green", (10.0, 200.0), gamma=0.7)}
    data = lock.snapshot(live)
    assert data["version"] == 1
    assert data["channels"]["MAP2"] == {"colormap": {"name": "green"}, "contrast_limits": [10.0, 200.0],
                                        "contrast_limits_range": [10.0, 200.0], "gamma": 0.7}
    assert data["channels"]["TDP43"] == {"colormap": {"name": "red"}, "contrast_limits": [1.0, 2.0],
                                         "contrast_limits_range": [0.0, 9.0], "gamma": 0.9}
    json.dumps(data)                                                       # JSON-ready as is


def test_snapshot_works_with_the_lock_off():
    lock = sv.ChannelStyleLock()                                           # off: nothing stored
    data = lock.snapshot({"DAPI": _Layer("blue", (3.0, 4.0), gamma=1.0)})
    assert list(data["channels"]) == ["DAPI"]


def test_custom_colormap_round_trips_through_json():
    from napari.utils.colormaps import Colormap
    cmap = Colormap([[0, 0, 0], [0.2, 0.4, 1.0]], name="FUS")             # as _hex_to_colormap builds
    lock = sv.ChannelStyleLock(); lock.on = True
    text = json.dumps(lock.snapshot({"FUS": _Layer(cmap, (0.0, 50.0))}))
    back = sv.ChannelStyleLock(); back.load(json.loads(text), known={"FUS"})
    got, limits = back.style_for("FUS")
    assert limits == (0.0, 50.0)
    assert [list(c) for c in got.colors] == [list(c) for c in cmap.colors]
    assert back.style_for("none")[0] is None
    # a napari-registered name stays a name
    text = json.dumps(lock.snapshot({"MAP2": _Layer("magma", (0.0, 1.0))}))
    back = sv.ChannelStyleLock(); back.load(json.loads(text), known={"MAP2"})
    assert back.style_for("MAP2")[0] == "magma"


def test_registered_custom_ramp_still_exports_its_colors():
    # napari registers a custom Colormap under its name when it is set on a layer, so an
    # in-process "is it available?" test said yes and the export dropped the colors
    from napari.utils.colormaps import AVAILABLE_COLORMAPS, ensure_colormap
    cmap = sv._hex_to_colormap("3366ff", "FUS_test")
    ensure_colormap(cmap)                                      # what Image.colormap = cmap does
    assert "FUS_test" in AVAILABLE_COLORMAPS
    j = sv._colormap_to_json(cmap)
    assert j["name"] == "FUS_test" and len(j["colors"]) == 2
    assert sv._colormap_to_json(ensure_colormap("magma")) == {"name": "magma"}   # shipped ones stay by name


# ── load (import) ───────────────────────────────────────────────────────────────
def _preset():
    return {"version": 1, "channels": {
        "MAP2": {"colormap": {"name": "green"}, "contrast_limits": [10, 200], "contrast_limits_range": [0, 999], "gamma": 0.8},
        "PHE ch 3": {"colormap": {"name": "gray"}, "contrast_limits": [5, 50], "contrast_limits_range": None, "gamma": None},
        "GHOST": {"colormap": {"name": "red"}, "contrast_limits": [0, 1], "contrast_limits_range": None, "gamma": None},
    }}


def test_load_turns_the_lock_on_remembers_known_and_skips_unknown():
    lock = sv.ChannelStyleLock()
    applied, skipped = lock.load(_preset(), known={"MAP2", "PHE ch 3", "TDP43"})
    assert lock.on
    assert (applied, skipped) == (["MAP2", "PHE ch 3"], ["GHOST"])
    assert lock.style_for("MAP2") == ("green", (10.0, 200.0)) and lock.range_for("MAP2") == (0.0, 999.0) and lock.gamma_for("MAP2") == 0.8
    assert lock.style_for("PHE ch 3") == ("gray", (5.0, 50.0)) and lock.range_for("PHE ch 3") is None
    assert lock.style_for("GHOST") == (None, None)


def test_load_without_a_known_set_takes_everything_and_rejects_other_versions():
    lock = sv.ChannelStyleLock()
    applied, skipped = lock.load(_preset())
    assert len(applied) == 3 and skipped == []
    try:
        sv.ChannelStyleLock().load({"version": 2, "channels": {}})
    except ValueError:
        pass
    else:
        raise AssertionError("an unknown preset version must be refused, not half-applied")


# ── preset files ────────────────────────────────────────────────────────────────
def test_preset_path_sanitizes_the_name(monkeypatch, tmp_path):
    monkeypatch.setattr(sv, "STYLE_PRESET_DIR", tmp_path)
    assert sv._preset_path("my preset/1") == tmp_path / "my_preset_1.json"
    assert sv._preset_path("   ") == tmp_path / "default.json"


# ── widget wiring ───────────────────────────────────────────────────────────────
def test_navigator_has_the_preset_box_and_the_two_buttons_next_to_lock():
    src = inspect.getsource(sv.FieldNavigator.__init__)
    assert 'LineEdit(label="Preset"' in src
    assert "self._export.clicked.connect(self._export_style)" in src
    assert "self._import.clicked.connect(self._import_style)" in src
    assert "self._lock, self._preset, self._preset_pick, self._import_scope, preset_row" in src   # name box, saved list, scope, buttons under the Lock box (#144)


def test_import_ticks_lock_before_loading_so_the_capture_does_not_clobber_the_file():
    src = inspect.getsource(sv.FieldNavigator._import_style)
    assert src.index("self._lock.value = True") < src.index(".load(")
    assert "known=" in src                                      # #117: unknown channels are skipped, not fatal


def test_launcher_mounts_a_presets_dir():
    sh = Path(sv.__file__).with_name("run-napari-gcp.sh").read_text()
    assert "NAPARI_STYLE_PRESETS=/presets" in sh and ":/presets" in sh


# ── #151: ticking Lock after a gamma adjustment must capture the gamma ──────────
def test_ticking_lock_captures_the_current_gamma():
    import inspect
    nav = sv.FieldNavigator.__new__(sv.FieldNavigator)
    ly = _Layer("green", (10.0, 200.0), gamma=0.6); ly.name = "MAP2 [tile 443]"
    nav._viewer = type("V", (), {"layers": [ly], "dims": type("D", (), {"current_step": (3, 0, 0, 0, 0)})()})()
    nav._overlay_names = ["MAP2 [tile 443]"]
    nav._style_lock = sv.ChannelStyleLock()
    nav._fields, nav._idx = ["443"], 0
    nav._toggle_lock(True)
    assert nav._style_lock.gamma_for("MAP2") == 0.6             # was None: remember() got no gamma
    assert "gamma" in inspect.getsource(sv.FieldNavigator._toggle_lock)


# ── #144: list the saved presets, show what each covers, choose PHE / SBS / both ──
def test_preset_groups_split_keys_by_prefix():
    data = {"version": 1, "channels": {"MAP2": {}, "PHE ch 3": {}, "SBS_G": {}, "SBS_T": {}, "TDP43": {}}}
    assert sv._preset_groups(data) == (["MAP2", "PHE ch 3", "TDP43"], ["SBS_G", "SBS_T"])
    assert sv._preset_coverage(data) == "PHE: MAP2, PHE ch 3, TDP43 · SBS: SBS_G, SBS_T"
    assert sv._preset_coverage({"version": 1, "channels": {"MAP2": {}}}) == "PHE: MAP2 · SBS: none"


def test_preset_names_lists_the_json_stems_sorted(monkeypatch, tmp_path):
    monkeypatch.setattr(sv, "STYLE_PRESET_DIR", tmp_path)
    assert sv._preset_names() == []
    for n in ("zeta", "alpha", "map-tomm"):
        (tmp_path / f"{n}.json").write_text("{}")
    (tmp_path / "notes.txt").write_text("x")
    assert sv._preset_names() == ["alpha", "map-tomm", "zeta"]
    assert sv._preset_names(object()) == ["alpha", "map-tomm", "zeta"]   # magicgui passes the widget to a choices callable (in-image crash 2026-11-05)


def test_scope_filter_keeps_only_the_chosen_group():
    data = {"version": 1, "channels": {"MAP2": {"a": 1}, "SBS_G": {"b": 2}, "PHE ch 0": {"c": 3}}}
    assert set(sv._preset_scoped(data, "PHE")["channels"]) == {"MAP2", "PHE ch 0"}
    assert set(sv._preset_scoped(data, "SBS")["channels"]) == {"SBS_G"}
    assert sv._preset_scoped(data, "Both") == data


def test_loading_only_phe_does_not_report_sbs_keys_as_missing():
    lock = sv.ChannelStyleLock()
    data = sv._preset_scoped({"version": 1, "channels": {
        "MAP2": {"colormap": {"name": "green"}, "contrast_limits": [1, 2], "contrast_limits_range": None, "gamma": None},
        "SBS_G": {"colormap": {"name": "red"}, "contrast_limits": [3, 4], "contrast_limits_range": None, "gamma": None}}}, "PHE")
    applied, skipped = lock.load(data, known={"MAP2", "SBS_G"})
    assert (applied, skipped) == (["MAP2"], [])                 # SBS_G was not asked for, so it is not "missing"
    assert lock.style_for("SBS_G") == (None, None)


def test_navigator_has_the_saved_picker_and_scope_radio():
    src = inspect.getsource(sv.FieldNavigator.__init__)
    assert 'ComboBox(label="Saved"' in src and "choices=_preset_names" in src
    assert 'RadioButtons(choices=["Both", "PHE", "SBS"]' in src and 'label="Load"' in src
    assert "self._preset_pick.changed.connect(self._pick_preset)" in src
    assert "self._preset, self._preset_pick, self._import_scope, preset_row" in src   # name box, saved list, scope, buttons
    exp = inspect.getsource(sv.FieldNavigator._export_style)
    imp = inspect.getsource(sv.FieldNavigator._import_style)
    assert "_refresh_presets(" in exp and "reset_choices" in inspect.getsource(sv.FieldNavigator._refresh_presets)   # the list refreshes after an export
    assert "_preset_scoped(" in imp and "_preset_coverage(" in exp
