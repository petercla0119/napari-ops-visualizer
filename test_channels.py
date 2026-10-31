"""Tests for the issue #7 channel picker label/metadata resolution.

Two things must hold, on real stores and the ones that predate brieflow #10/#42:
  1. `_channel_labels` — PURE marker->full_label->name->c{i} preference order,
     mirroring brieflow's `_marker_labels_by_index`.
  2. `_channel_display` — prefers plate-root `channels_metadata`, but GRACEFULLY
     FALLS BACK to the per-field `ome.omero.channels` labels+colors when the
     plate root has no `channels_metadata` (the case for ALL current data), and
     never crashes when neither is present.

Uses real tmp_path zarr.json files (no fake fs) so `_read_zarr_attrs` exercises
the actual fsspec LocalFileSystem path end to end, like test_local.py.

Run:
    python -m pytest -q test_channels.py
"""

import json
import os

import pytest

import sync_viewer as sv


# ── 1. pure label mapping ────────────────────────────────────────────────────
def test_channel_labels_marker_preference():
    # marker wins; unlisted indices fill with c{i} (plan example)
    cm = [{"name": "COXIV", "index": 1, "biological_annotation": {"marker": "COXIV"}}]
    assert sv._channel_labels(cm, 3) == ["c0", "COXIV", "c2"]


def test_channel_labels_full_label_then_name_fallback():
    cm = [
        {"index": 0, "name": "DAPI", "biological_annotation": {"full_label": "DNA (DAPI)"}},
        {"index": 1, "name": "GFP"},  # no biological_annotation -> name
        {"index": 2, "name": "x", "biological_annotation": {}},  # empty ann -> name
    ]
    assert sv._channel_labels(cm, 3) == ["DNA (DAPI)", "GFP", "x"]


def test_channel_labels_empty_and_out_of_range():
    assert sv._channel_labels([], 2) == ["c0", "c1"]
    # index outside 0..n is ignored, no crash
    assert sv._channel_labels([{"index": 9, "name": "z"}], 2) == ["c0", "c1"]


# ── 2. metadata resolution + fallback ────────────────────────────────────────
def _write_attrs(path, attrs):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps({"zarr_format": 3, "attributes": attrs}))


def test_channel_display_prefers_plate_metadata(tmp_path):
    root = tmp_path / "aligned_4.zarr"
    _write_attrs(root / "zarr.json", {"channels_metadata": [
        {"index": 0, "name": "DAPI", "color": "0000FF",
         "biological_annotation": {"marker": "DAPI"}},
        {"index": 1, "name": "c1", "color": "00FF00",
         "biological_annotation": {"marker": "COXIV"}},
    ]})
    field_url = str(root / "A" / "1" / "0")  # no omero written -> must not be needed
    labels, colors = sv._channel_display(str(root), field_url, 2)
    assert labels == ["DAPI", "COXIV"]
    assert colors == ["0000FF", "00FF00"]


def test_channel_display_falls_back_to_omero_when_metadata_missing(tmp_path):
    # Plate root has NO channels_metadata (all current stores) -> use omero labels.
    root = tmp_path / "aligned_4.zarr"
    _write_attrs(root / "zarr.json", {"ome": {"version": "0.5"}})  # sibling, no channels_metadata
    field_url = root / "A" / "1" / "0"
    _write_attrs(field_url / "zarr.json", {"ome": {"omero": {"channels": [
        {"label": "c0", "color": "0000FF"},
        {"label": "c1", "color": "00FF00"},
        {"label": "c2", "color": "FF0000"},
        {"label": "c3", "color": "FF00FF"},
    ]}}})
    labels, colors = sv._channel_display(str(root), str(field_url), 4)
    # yields the omero labels (generic c0..c3 today), not a crash
    assert labels == ["c0", "c1", "c2", "c3"]
    assert colors == ["0000FF", "00FF00", "FF0000", "FF00FF"]


def test_channel_display_no_metadata_no_omero(tmp_path):
    # Neither plate channels_metadata nor field omero -> generic c{i}, never raises.
    root = tmp_path / "aligned_4.zarr"
    _write_attrs(root / "zarr.json", {})
    field_url = root / "A" / "1" / "0"
    _write_attrs(field_url / "zarr.json", {})
    labels, colors = sv._channel_display(str(root), str(field_url), 3)
    assert labels == ["c0", "c1", "c2"]
    assert colors == [None, None, None]


def test_channels_metadata_missing_returns_empty(tmp_path):
    # Missing zarr.json entirely -> [] (tolerant), no raise.
    assert sv._channels_metadata(str(tmp_path / "nope.zarr")) == []


def test_field_navigator_does_not_use_reserved_labels_attr():
    # Regression: magicgui Container.__init__ owns `self._labels` (a bool for
    # label visibility) and clobbers it in super().__init__, so storing channel
    # labels there made _rebuild_overlay pass labels=True -> 'bool' not
    # subscriptable. Channel state must live under a non-reserved name.
    import inspect
    src = inspect.getsource(sv.FieldNavigator)
    assert "self._labels =" not in src and "self._colors =" not in src, (
        "FieldNavigator assigns channel labels/colors to a name magicgui "
        "Container reserves; use self._ch_labels/self._ch_colors"
    )


if __name__ == "__main__":
    import tempfile
    from pathlib import Path

    test_channel_labels_marker_preference()
    test_channel_labels_full_label_then_name_fallback()
    test_channel_labels_empty_and_out_of_range()
    d = Path(tempfile.mkdtemp())
    test_channel_display_prefers_plate_metadata(d / "a")
    test_channel_display_falls_back_to_omero_when_metadata_missing(d / "b")
    test_channel_display_no_metadata_no_omero(d / "c")
    test_channels_metadata_missing_returns_empty(d / "d")
    test_field_navigator_does_not_use_reserved_labels_attr()
    print("ok")


# ── env override: marker names from the brieflow config ────────────────────────
def test_env_channel_labels_win_over_store_metadata(tmp_path, monkeypatch):
    """PHE_CHANNEL_LABELS (comma list, from preprocess.phenotype_channels_metadata in
    the brieflow config) beats plate-root channels_metadata and omero labels. Our
    current stores predate brieflow #42 and only carry c0..c7."""
    monkeypatch.setattr(sv, "PHE_CHANNEL_LABELS", ["MAP2", "STMN2_CE", "STMN2_FL", "TDP43", "DAPI", "TOMM20", "FUS", "DAPI_round2"])
    labels, colors = sv._channel_display(tmp_path / "none.zarr", tmp_path / "none" / "0", 8)
    assert labels == ["MAP2", "STMN2_CE", "STMN2_FL", "TDP43", "DAPI", "TOMM20", "FUS", "DAPI_round2"]
    assert len(colors) == 8


def test_env_channel_labels_pad_and_truncate_to_channel_count(monkeypatch, tmp_path):
    monkeypatch.setattr(sv, "PHE_CHANNEL_LABELS", ["A", "B"])
    labels, _ = sv._channel_display(tmp_path / "none.zarr", tmp_path / "none" / "0", 4)
    assert labels == ["A", "B", "c2", "c3"]
    monkeypatch.setattr(sv, "PHE_CHANNEL_LABELS", ["A", "B", "C", "D", "E"])
    labels, _ = sv._channel_display(tmp_path / "none.zarr", tmp_path / "none" / "0", 3)
    assert labels == ["A", "B", "C"]


def test_parse_channel_labels_env():
    assert sv._parse_channel_labels("MAP2, STMN2_CE,,DAPI ") == ["MAP2", "STMN2_CE", "DAPI"]
    assert sv._parse_channel_labels("") == []
    assert sv._parse_channel_labels(None) == []


def test_overlay_cap_default_is_the_measured_eight():
    # #34: 8 channels measured at ~1.2 s/layer add and a 60 ms frame in the image; env overrides.
    import os
    assert sv.CAP == 8 or "PHE_OVERLAY_CAP" in os.environ


def test_picking_a_channel_turns_the_overlay_on_and_reports_it():
    # #46: a selection used to be silently remembered until the checkbox was ticked.
    import inspect
    sel = inspect.getsource(sv.FieldNavigator._on_channel_select)
    assert "self._show_channels.value = True" in sel and "return" in sel
    assert "Overlay: " in inspect.getsource(sv.FieldNavigator._rebuild_overlay)


# ── #51: controls panel must follow the layer added under _quiet_selection ──
def _real_layerlist():
    from napari.components import LayerList
    from napari.layers import Image
    import numpy as np
    return LayerList(), lambda n: Image(np.zeros((4, 4), dtype="uint8"), name=n)


def test_quiet_selection_emits_active_once_after_block():
    import types
    layers, img = _real_layerlist()
    viewer = types.SimpleNamespace(layers=layers)
    seen, changed = [], []
    layers.selection.events.active.connect(lambda e: seen.append(e.value))
    layers.selection.events.changed.connect(lambda e: changed.append(e))
    with sv._quiet_selection(viewer):
        a, b = img("A"), img("B")
        layers.append(a)
        layers.append(b)
        assert seen == [] and changed == []   # cascade suppressed during the adds
    assert seen == [b]                    # exactly one `active`, for the final active layer
    assert len(changed) == 1              # and one `changed` (what napari 0.9's panel listens to)
    assert layers.selection.active is b
    # #66: the `changed` payload must be the real diff — napari's Qt layer list
    # syncs its own selection model from `added` / `removed`, so empty sets left
    # the view highlighting the OLD layer and the first click on it was a no-op.
    assert set(changed[0].added) == {b} and set(changed[0].removed) == set()


def test_quiet_selection_changed_payload_is_the_real_diff():
    import types
    layers, img = _real_layerlist()
    a = img("A"); layers.append(a)            # selected before the block
    viewer = types.SimpleNamespace(layers=layers)
    changed = []
    layers.selection.events.changed.connect(lambda e: changed.append(e))
    with sv._quiet_selection(viewer):
        b = img("B"); layers.append(b)
    assert layers.selection.active is b
    assert len(changed) == 1
    assert set(changed[0].added) == {b} and set(changed[0].removed) == {a}


def test_quiet_selection_silent_when_nothing_changed():
    import types
    layers, img = _real_layerlist()
    layers.append(img("A"))
    viewer = types.SimpleNamespace(layers=layers)
    seen = []
    layers.selection.events.active.connect(lambda e: seen.append(e.value))
    with sv._quiet_selection(viewer):
        pass
    assert seen == []


def test_quiet_selection_falls_back_without_a_selection_api():
    import types
    viewer = types.SimpleNamespace(layers=[])  # test stubs have no .selection
    with sv._quiet_selection(viewer):
        viewer.layers.append("x")
    assert viewer.layers == ["x"]


@pytest.mark.skipif(
    os.environ.get("NAPARI_REAL_VIEWER") != "1",
    reason="real Qt opt-in: set NAPARI_REAL_VIEWER=1 on a box with a GL backend "
           "(e.g. inside napari-gcp:dev under xvfb-run) — guards against the napari "
           "version wiring the controls panel to a different selection event",
)
def test_real_viewer_controls_panel_follows_layer_added_under_quiet_selection():
    import numpy as np
    import napari
    from qtpy.QtWidgets import QApplication

    viewer = napari.Viewer(show=False)
    try:
        controls = viewer.window._qt_viewer.controls
        viewer.add_image(np.zeros((4, 4)), name="stale")
        QApplication.processEvents()
        with sv._quiet_selection(viewer):
            viewer.add_image(np.zeros((4, 4)), name="fresh")
        QApplication.processEvents()
        assert controls.currentWidget().layer.name == "fresh"
    finally:
        viewer.close()


@pytest.mark.skipif(
    os.environ.get("NAPARI_REAL_VIEWER") != "1",
    reason="real Qt opt-in (inside napari-gcp:dev under xvfb-run)",
)
def test_real_viewer_layer_list_selection_matches_active_after_quiet_block():
    """#66: after a quiet bulk add, the Qt layer list must highlight the same layer
    napari calls active; otherwise the first click on the previously selected
    layer is swallowed and the controls panel stays on the wrong layer."""
    import numpy as np
    import napari
    from qtpy.QtCore import Qt
    from qtpy.QtWidgets import QApplication

    viewer = napari.Viewer(show=False)
    try:
        qtv = viewer.window._qt_viewer
        phe = viewer.add_image(np.zeros((4, 4)), name="PHE [tile 1]")
        QApplication.processEvents()
        with sv._quiet_selection(viewer):
            viewer.add_image(np.zeros((4, 4)), name="SBS [site 1]")
            viewer.add_points(np.array([[1.0, 1.0]]), name="SBS matches [site 1]")
        QApplication.processEvents()
        m = qtv.layers.model()
        qt_selected = {str(m.data(i, Qt.ItemDataRole.DisplayRole)) for i in qtv.layers.selectionModel().selectedIndexes()}
        assert qt_selected == {viewer.layers.selection.active.name}
        assert "PHE [tile 1]" not in qt_selected
    finally:
        viewer.close()
