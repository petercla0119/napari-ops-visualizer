"""Issue #92: switch plate and well inside the running viewer. `_WellPaths` derives
the six per-well paths from (base, plate, row, col); `_bind_well` points the module
globals at them and drops every per-well cache; plates and wells are discovered by
listing the zarrs; the dock gets Plate / Well / Go to well; `_go_to_well` reopens the
stores, resets the per-well state, keeps the Lock style store, and loads field 0.
Fakes, no Qt; wiring by source inspection.

Run:
    python -m pytest -q test_plate_well_switch.py
"""
import inspect
from pathlib import Path

import sync_viewer as sv

GS = "gs://bucket/run/brieflow_output"


# ── paths ──────────────────────────────────────────────────────────────────────────
def test_wellpaths_reproduces_the_module_paths_for_gcs_and_local():
    p = sv._WellPaths(GS, "4", "B", "2", True)
    assert (p.phe_zarr, p.sbs_zarr) == sv._aligned_paths(GS, "4", True)
    assert (p.well_image_zarr, p.placement_parquet) == sv._well_paths(GS, "4", "B", "2", True)
    assert p.merge_parquet == f"{GS}/merge/parquets/4/B/2/merge_final.parquet"
    assert p.metadata_parquet == sv._metadata_path(GS, "4", "B", "2", True)
    assert (p.plate, p.row, p.col, p.well) == ("4", "B", "2", "B/2")
    q = sv._WellPaths(Path("/data/out"), "1", "A", "1", False)
    assert q.merge_parquet == str(Path("/data/out") / "merge" / "parquets" / "1" / "A" / "1" / "merge_final.parquet")
    assert q.phe_zarr == str(Path("/data/out") / "phenotype" / "aligned_1.zarr")


def test_bind_well_rebinds_every_global_and_drops_the_caches(monkeypatch):
    monkeypatch.setattr(sv, "IS_GCS", True)
    before = {n: getattr(sv, n) for n in ("WELL", "_MW_ROW", "_MW_COL", "_PLATE", "PHE_ZARR", "SBS_ZARR", "MERGE_PARQUET",
                                           "PLACEMENT_PARQUET", "WELL_IMAGE_ZARR", "PHE_METADATA_PARQUET")}
    sv._WELL_COARSE["old"] = object()
    sv._open_well_image("/nonexistent/well.zarr")                 # a cached miss
    assert sv._open_well_image.cache_info().currsize == 1
    try:
        p = sv._WellPaths(GS, "7", "C", "3", True)
        sv._bind_well(p)
        assert (sv.WELL, sv._MW_ROW, sv._MW_COL, sv._PLATE) == ("C/3", "C", "3", "7")
        assert (sv.PHE_ZARR, sv.SBS_ZARR, sv.MERGE_PARQUET) == (p.phe_zarr, p.sbs_zarr, p.merge_parquet)
        assert (sv.PLACEMENT_PARQUET, sv.WELL_IMAGE_ZARR, sv.PHE_METADATA_PARQUET) == (p.placement_parquet, p.well_image_zarr, p.metadata_parquet)
        assert sv._WELL_COARSE == {} and sv._open_well_image.cache_info().currsize == 0
    finally:
        for n, v in before.items():
            setattr(sv, n, v)


def test_bind_well_keeps_path_objects_for_local_stores(monkeypatch):
    monkeypatch.setattr(sv, "IS_GCS", False)
    before = {n: getattr(sv, n) for n in ("WELL", "_MW_ROW", "_MW_COL", "_PLATE", "PHE_ZARR", "SBS_ZARR", "MERGE_PARQUET",
                                           "PLACEMENT_PARQUET", "WELL_IMAGE_ZARR", "PHE_METADATA_PARQUET")}
    try:
        sv._bind_well(sv._WellPaths(Path("/data/out"), "1", "A", "2", False))
        assert isinstance(sv.PHE_ZARR, Path) and isinstance(sv.MERGE_PARQUET, Path)   # as the startup block makes them
        assert sv.PHE_ZARR == Path("/data/out") / "phenotype" / "aligned_1.zarr"
    finally:
        for n, v in before.items():
            setattr(sv, n, v)


# ── discovery ──────────────────────────────────────────────────────────────────────
class _FS:
    """gcsfs-like: ls(prefix) -> full paths of the children recorded for that prefix."""
    def __init__(self, tree, existing=()):
        self._tree, self._existing = tree, set(existing)
    def ls(self, prefix):
        return [f"{prefix.rstrip('/')}/{c}" for c in self._tree.get(prefix.rstrip("/"), [])]
    def exists(self, path):
        return path in self._existing


def test_discover_plates_lists_aligned_zarrs_numerically():
    fs = _FS({"bucket/run/brieflow_output/phenotype": ["aligned_10.zarr", "aligned_4.zarr", "aligned_1.zarr", "image_4.zarr", ".hcs_done", "aligned_x.zarr"]})
    assert sv._discover_plates("bucket/run/brieflow_output", fs=fs) == ["1", "4", "10"]


def test_discover_wells_lists_rows_then_columns():
    fs = _FS({"bucket/run/brieflow_output/phenotype/aligned_4.zarr": ["A", "B", "zarr.json", "labels"],
              "bucket/run/brieflow_output/phenotype/aligned_4.zarr/A": ["1", "10", "2", "zarr.json"],
              "bucket/run/brieflow_output/phenotype/aligned_4.zarr/B": ["3"]})
    assert sv._discover_wells("bucket/run/brieflow_output/phenotype/aligned_4.zarr", fs=fs) == ["A/1", "A/2", "A/10", "B/3"]


def test_well_choices_mark_wells_without_a_merge_table_or_a_placement():
    # 2026-11-06: run 260827 has positions_placement.parquet for plate 4 A/1 only, so the SBS
    # sites of every other well load at native scale; the list says so up front
    fs = _FS({}, existing={"bucket/run/brieflow_output/merge/parquets/4/A/1/merge_final.parquet",
                           "bucket/run/brieflow_output/merge/parquets/4/A/1/positions_placement.parquet",
                           "bucket/run/brieflow_output/merge/parquets/4/A/2/merge_final.parquet"})
    choices = sv._well_choices("bucket/run/brieflow_output", "4", ["A/1", "A/2", "A/3"], True, fs=fs)
    assert choices == [("A/1", "A/1"), ("A/2  (no SBS registration)", "A/2"), ("A/3  (no merge table, no SBS registration)", "A/3")]


def test_show_sbs_says_when_the_sites_are_unregistered(monkeypatch):
    monkeypatch.setattr(sv, "_build_sbs", lambda *a, **k: None)
    monkeypatch.setattr(sv, "_sbs_sites_for", lambda field: ["36", "49"])
    monkeypatch.setattr(sv, "_placement_available", lambda: False)
    monkeypatch.setattr(sv, "_PLATE", "4"); monkeypatch.setattr(sv, "WELL", "B/2")
    nav = sv.FieldNavigator.__new__(sv.FieldNavigator)
    nav._viewer = type("V", (), {"layers": []})()
    nav._fields, nav._idx, nav._sbs, nav._containers = ["138"], 0, object(), {}
    nav._show_sbs_masks, nav._status = _Box(False), _Box("")
    nav._sync_view_radio = nav._sync_sbs_matches = nav._sync_sbs_masks = nav._sync_outline_box = lambda *a, **k: None
    nav._toggle_sbs(True)
    assert "no positions placement" in nav._status.value and "plate 4 well B/2" in nav._status.value


# ── the switch ─────────────────────────────────────────────────────────────────────
class _Em:
    def __init__(self): self.cbs = []
    def connect(self, cb): self.cbs.append(cb)
    def disconnect(self, cb): self.cbs.remove(cb)


class _Box:
    def __init__(self, value=None, choices=()):
        self.value, self.choices, self.changed, self.enabled, self.visible = value, list(choices), _Em(), True, True


class _Well:
    def __init__(self, fields): self._fields = fields
    def paths(self): return list(self._fields)
    def get_image(self, field):
        import numpy as np
        arr = np.zeros((1, 3, 1, 4, 4), "uint16")
        return type("C", (), {"get_image": lambda self: type("I", (), {"get_array": lambda self, mode=None: arr})()})()


def _nav(labels, overlay=(0, 2)):
    nav = sv.FieldNavigator.__new__(sv.FieldNavigator)
    nav._viewer = type("V", (), {"layers": []})()
    nav._sbs, nav._phe, nav._fields, nav._idx = object(), object(), ["443", "444"], 1
    nav._containers, nav._map, nav._phe_counts, nav._prefetched, nav._genes = {"PHE": 1}, {1: 2}, {"443": 3}, True, ["TP53"]
    nav._ch_labels, nav._ch_colors = list(labels), [None] * len(labels)
    nav._overlay_indices, nav._overlay_names = list(overlay), []
    nav._style_lock = object()
    nav._status, nav._jump, nav._gene = _Box(""), _Box("444"), _Box("TP53")
    nav._plate, nav._well = _Box("4", [("4", "4"), ("7", "7")]), _Box("B/2", [("A/1", "A/1"), ("B/2", "B/2")])
    nav._channels = _Box([], sv._picker_choices(labels))
    nav._show_well, nav._show_tiles = _Box(False), _Box(False)
    for name in ("_prev", "_next", "_load", "_view", "_show_sbs", "_show_sbs_matches", "_show_masks",
                 "_show_sbs_masks", "_outline", "_show_common", "_show_channels", "_lock"):
        setattr(nav, name, _Box(True))                               # the real _per_field reads these
    nav._well_names = ["PHE well"]
    nav.calls = []
    for name in ("_go_load", "_start_match_count_scan", "_clear_hits", "_set_well_checkbox_quietly", "_update_status"):
        setattr(nav, name, (lambda n: (lambda *a, **k: nav.calls.append(n)))(name))
    return nav


def _patch(monkeypatch, labels_after, sbs_ok=True):
    bound = []
    monkeypatch.setattr(sv, "BASE", GS); monkeypatch.setattr(sv, "IS_GCS", True)
    monkeypatch.setattr(sv, "_PLATE", "4"); monkeypatch.setattr(sv, "WELL", "A/1")
    monkeypatch.setattr(sv, "_bind_well", lambda p: bound.append((p.plate, p.well)))
    def open_well(zarr, well):
        if "sbs" in str(zarr) and not sbs_ok: raise RuntimeError("no sbs")
        return _Well(["7", "3", "12"])
    monkeypatch.setattr(sv, "_open_well", open_well)
    monkeypatch.setattr(sv, "_channel_display", lambda root, url, n, metadata_parquet=None: (list(labels_after), [None] * len(labels_after)))
    return bound


def test_go_to_well_reopens_resets_and_loads_field_zero_keeping_the_style_lock(monkeypatch):
    nav = _nav(["MAP2", "DAPI", "TDP43"])
    lock = nav._style_lock
    bound = _patch(monkeypatch, ["MAP2", "DAPI", "TDP43"])
    nav._plate.value, nav._well.value = "7", "B/2"
    nav._go_to_well()
    assert bound == [("7", "B/2")]
    assert nav._fields == ["3", "7", "12"] and nav._idx == 0 and nav._jump.value == "3"
    assert isinstance(nav._phe, _Well) and isinstance(nav._sbs, _Well)
    assert nav._containers == {} and nav._map == {} and nav._phe_counts is None and nav._prefetched is False and nav._genes is None
    assert nav._style_lock is lock                                     # decision 2026-11-05: the Lock store survives a switch
    assert nav._overlay_indices == [0, 2]                              # same labels -> the pick is kept
    assert nav.calls == ["_clear_hits", "_go_load", "_start_match_count_scan"]
    assert nav._gene.value == ""
    assert "Loaded" in nav._status.value or "plate 7" in nav._status.value


def test_go_to_well_leaves_whole_well_mode_and_tolerates_a_missing_sbs_store(monkeypatch):
    nav = _nav(["MAP2", "DAPI", "TDP43"])
    nav._show_well.value = True
    for w in nav._per_field: w.enabled = False
    nav._show_tiles.visible = True
    _patch(monkeypatch, ["MAP2", "DAPI", "TDP43"], sbs_ok=False)
    nav._plate.value, nav._well.value = "7", "A/1"
    nav._go_to_well()
    assert nav._sbs is None
    assert "_set_well_checkbox_quietly" in nav.calls and all(w.enabled for w in nav._per_field)
    assert nav._show_tiles.visible is False and nav._well_names == []
    assert nav.calls.index("_set_well_checkbox_quietly") < nav.calls.index("_go_load")


def test_go_to_well_refreshes_the_channel_picker_when_the_labels_change(monkeypatch):
    nav = _nav(["MAP2", "DAPI", "TDP43"])
    _patch(monkeypatch, ["GFP", "DAPI"])
    nav._plate.value, nav._well.value = "7", "B/2"
    nav._go_to_well()
    assert nav._ch_labels == ["GFP", "DAPI"]
    assert nav._channels.choices == sv._picker_choices(["GFP", "DAPI"])
    assert nav._overlay_indices == []                                  # a pick for other markers is dropped
    assert "channel" in nav._status.value.lower() or nav.calls[-1] == "_start_match_count_scan"


def test_go_to_well_that_cannot_open_changes_nothing(monkeypatch):
    nav = _nav(["MAP2", "DAPI", "TDP43"])
    bound = _patch(monkeypatch, ["MAP2", "DAPI", "TDP43"])
    monkeypatch.setattr(sv, "_open_well", lambda zarr, well: (_ for _ in ()).throw(RuntimeError("boom")))
    nav._plate.value, nav._well.value = "7", "B/2"
    nav._go_to_well()
    assert bound == [] and nav._fields == ["443", "444"] and nav.calls == []
    assert "Cannot open" in nav._status.value


def test_dock_wiring():
    init = inspect.getsource(sv.FieldNavigator.__init__)
    assert 'Select(label="Plate"' in init and 'Select(label="Well"' in init and 'PushButton(text="Go to well"' in init   # inline lists, no popups (2026-11-06)
    assert "_single_select(self._plate, rows=3)" in init and "_single_select(self._well, rows=3)" in init
    assert "self._goto_well.clicked.connect(self._go_to_well)" in init
    assert "self._plate.changed.connect(self._on_plate_change)" in init
    assert "widgets=[self._status, self._plate, self._well, self._goto_well, self._jump," in init
    per_field = inspect.getsource(sv.FieldNavigator._per_field.fget)
    assert "self._plate" not in per_field and "self._well" not in per_field and "self._goto_well" not in per_field


# ── stale listings (2026-11-06: the Well box showed only A/1 after a plate round-trip) ──
def _listing_nav():
    nav = sv.FieldNavigator.__new__(sv.FieldNavigator)
    nav._plate = _Box("4", ["4", "1", "11"])
    nav._well = _Box("A/1", ["A/1", "A/2", "A/3"])
    nav._status = _Box("")
    nav._view_events_off = False
    nav._pending_wells = None
    nav._wells_plate = "4"
    nav.requested = []
    nav._list_wells_async = lambda plate, plates=False: nav.requested.append(plate)
    return nav


def test_a_listing_for_a_plate_no_longer_selected_is_dropped_and_the_shown_plate_relisted(monkeypatch):
    monkeypatch.setattr(sv, "_PLATE", "4"); monkeypatch.setattr(sv, "WELL", "A/1")
    nav = _listing_nav()
    nav._on_plate_change("11")                      # user picks 11 ...
    assert nav.requested == ["11"]
    nav._plate.value = "4"
    nav._on_plate_change("4")                       # ... and goes back to 4 before 11 has landed
    assert nav.requested == ["11", "4"]             # must relist 4: the last *landed* plate is not the point
    nav._pending_wells = ("11", [("A/1", "A/1")], None)   # 11 lands late
    nav._wells_landed()
    assert nav._well.choices == ["A/1", "A/2", "A/3"]   # untouched: the box shows plate 4
    assert nav._listed_plate() == "4"
    nav._pending_wells = ("4", [("A/1", "A/1"), ("A/2", "A/2"), ("B/1", "B/1")], None)
    nav._wells_landed()
    assert [v for _, v in nav._well.choices] == ["A/1", "A/2", "B/1"] and nav._well.value == "A/1"


def test_plates_result_fills_the_plate_list_without_moving_the_users_selection(monkeypatch):
    monkeypatch.setattr(sv, "_PLATE", "4"); monkeypatch.setattr(sv, "WELL", "A/1")
    nav = _listing_nav()
    nav._plate.value = "1"                          # the user moved the box while the first listing ran
    nav._wells_plate = None
    nav._pending_wells = ("4", [("A/1", "A/1"), ("A/2", "A/2")], ["1", "4", "11"])
    nav._wells_landed()
    assert [v for _, v in nav._plate.choices] == ["1", "4", "11"]
    assert nav._plate.value == "1"                  # not clobbered back to 4
    assert nav._well.choices == ["A/1", "A/2", "A/3"]   # plate 4's wells not applied: the box shows 1
    assert nav.requested == ["1"]                   # and plate 1 gets listed


# ── inline lists (2026-11-06): a Select carries a list value and emits [] on refill ──
def test_first_reads_select_lists_and_scalars():
    assert sv._first(["4"]) == "4" and sv._first([]) is None and sv._first("4") == "4" and sv._first(None) is None


def test_plate_change_ignores_the_empty_emit_of_a_refill_and_reads_list_values(monkeypatch):
    monkeypatch.setattr(sv, "_PLATE", "4"); monkeypatch.setattr(sv, "WELL", "A/1")
    nav = _listing_nav()
    nav._on_plate_change([])                        # magicgui emits [] when choices are reset
    assert nav.requested == []
    nav._on_plate_change(["11"])
    assert nav.requested == ["11"]


def test_wells_landed_reselects_in_list_valued_boxes(monkeypatch):
    monkeypatch.setattr(sv, "_PLATE", "4"); monkeypatch.setattr(sv, "WELL", "A/1")
    nav = _listing_nav()
    nav._plate.value, nav._well.value = ["4"], ["A/1"]          # Select-style values
    nav._pending_wells = ("4", [("A/1", "A/1"), ("B/2", "B/2")], ["1", "4"])
    nav._wells_landed()
    assert nav._plate.value == ["4"] and nav._well.value == ["A/1"]
    nav._plate.value = ["1"]; nav._on_plate_change(["1"])
    nav._pending_wells = ("1", [("A/1", "A/1"), ("A/2", "A/2")], None)
    nav._wells_landed()
    assert nav._well.value == ["A/1"] and nav._listed_plate() == "1"
    nav._well.value = ["A/2"]
    assert (sv._first(nav._plate.value), sv._first(nav._well.value)) == ("1", "A/2")


# ── napari resets every magicgui list on a layer event; Plate / Well must not lose the pick (2026-11-06) ──
class _ResetBox(_Box):
    def __init__(self, *a, **k):
        super().__init__(*a, **k); self.resets = 0
    def reset_choices(self, *_): self.resets += 1; self.value = []


def test_reset_choices_skips_plate_well_and_view_but_resets_the_rest():
    nav = sv.FieldNavigator.__new__(sv.FieldNavigator)
    nav._plate, nav._well, other = _ResetBox(["4"]), _ResetBox(["A/2"]), _ResetBox(["x"])
    nav._view = _ResetBox("SBS")                                  # the View radio re-emits on refill -> _set_view("PHE")
    nav._children = [nav._plate, nav._well, nav._view, other, _Box("plain")]
    nav.__iter__ = None
    sv.FieldNavigator.__iter__ = lambda self: iter(self._children)      # the Container iterates its widgets
    try:
        nav.reset_choices()
    finally:
        del sv.FieldNavigator.__iter__
    assert (nav._plate.value, nav._well.value) == (["4"], ["A/2"]) and nav._plate.resets == 0 and nav._well.resets == 0
    assert nav._view.value == "SBS" and nav._view.resets == 0
    assert other.resets == 1


def test_wells_landed_keeps_the_users_pick_when_it_is_still_listed(monkeypatch):
    monkeypatch.setattr(sv, "_PLATE", "4"); monkeypatch.setattr(sv, "WELL", "A/1")
    nav = _listing_nav()
    nav._plate.value, nav._well.value = ["4"], ["A/2"]           # the user clicked A/2 before the (re)listing landed
    nav._pending_wells = ("4", [("A/1", "A/1"), ("A/2", "A/2"), ("B/1", "B/1")], None)
    nav._wells_landed()
    assert nav._well.value == ["A/2"]
