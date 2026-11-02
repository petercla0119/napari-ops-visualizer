"""Whole-well view: the Channels picker drives the `PHE well` channel slider
(issue #94, viewer half).

The well mosaic carries a subset of the phenotype channels (its
`positions_canvas.channel_indices`, e.g. [4, 0] = DAPI, MAP2). In Whole-well
mode the picker stays enabled; picking a marker that is in the mosaic moves the
viewer's channel slider to that plane, picking one that is not reports which
channels the mosaic has. Nothing is built. Fake viewer, no Qt.

Run:
    python -m pytest -q test_well_channel_picker.py
"""
import inspect

import sync_viewer as sv

CANVAS = {"channels": ["DAPI", "MAP2"], "channel_indices": [4, 0]}


def test_well_channel_plane_maps_a_phe_channel_index_to_the_mosaic_plane():
    assert sv._well_channel_plane(CANVAS, 4) == 0
    assert sv._well_channel_plane(CANVAS, 0) == 1
    assert sv._well_channel_plane(CANVAS, 3) is None
    assert sv._well_channel_plane({}, 4) is None                   # old mosaic without the attrs


def _nav(monkeypatch, well_on=True):
    nav = sv.FieldNavigator.__new__(sv.FieldNavigator)
    steps = []
    nav._viewer = type("V", (), {"dims": type("D", (), {"set_current_step": lambda self, ax, v: steps.append((ax, v))})()})()
    nav._show_well = type("CB", (), {"value": well_on})()
    nav._show_channels = type("CB", (), {"value": False})()
    nav._status = type("S", (), {"value": ""})()
    nav._ch_labels = ["MAP2", "STMN2_CE", "STMN2_FL", "TDP43", "DAPI"]
    nav._overlay_indices = []
    monkeypatch.setattr(sv, "_canvas_for", lambda url: CANVAS)
    monkeypatch.setattr(sv.FieldNavigator, "_rebuild_overlay", lambda self: steps.append("rebuild"))
    return nav, steps


def test_picking_a_mosaic_channel_in_well_mode_moves_the_slider(monkeypatch):
    nav, steps = _nav(monkeypatch)
    nav._on_channel_select([4])                                     # DAPI -> mosaic plane 0
    assert steps == [(0, 0)] and nav._status.value == "Whole well: DAPI"
    nav._on_channel_select([4, 0])                                  # last pick wins: MAP2 -> plane 1
    assert steps[-1] == (0, 1) and nav._status.value == "Whole well: MAP2"
    assert nav._show_channels.value is False                        # no overlay built in well mode


def test_picking_a_channel_the_mosaic_lacks_reports_it(monkeypatch):
    nav, steps = _nav(monkeypatch)
    nav._on_channel_select([3])                                     # TDP43 is not rendered into the mosaic
    assert steps == [] and nav._status.value == "TDP43 is not in the well mosaic (DAPI, MAP2)"


def test_tile_mode_behaviour_unchanged(monkeypatch):
    nav, steps = _nav(monkeypatch, well_on=False)
    nav._on_channel_select([3])
    assert nav._show_channels.value is True and nav._overlay_indices == [3]   # turns the overlay on, as before


def test_picker_stays_enabled_in_well_mode():
    src = inspect.getsource(sv.FieldNavigator._per_field.fget)
    assert "self._channels" not in src and "self._show_channels" in src
