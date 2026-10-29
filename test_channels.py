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
