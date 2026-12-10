"""Opt-in CONTRAST_LEVEL (#207): contrast windows from a coarser pyramid level.

Default 0 keeps #203 (finest level). 1 reads about a quarter of the bytes at a lower
max. Clamped to the coarsest level a store has, so single-level stores never change.
Fake stores, no Qt.

Run:
    python -m pytest -q test_contrast_level.py
"""
from pathlib import Path

import numpy as np

import sync_viewer as sv
from test_perf import _RecViewer, _smoothed_pyramid, _well_from_cyx, _well_from_levels
from test_sbs_bases import L1, _Viewer, _Well


def _pyramid():
    rng = np.random.default_rng(1)
    cyx = rng.normal(1000, 50, (2, 64, 64)).clip(0).astype(np.uint16)
    cyx[0, 10, 17] = 15870                                   # a lone bright pixel sets the level-0 max
    return _smoothed_pyramid(cyx)


def _window(a):
    return [float(a.min()), float(a.max())]


def test_default_is_the_finest_level(monkeypatch):
    monkeypatch.setattr(sv, "CONTRAST_LEVEL", 0)
    levels = _pyramid()
    assert sv._window_level(levels) is levels[0]


def test_level_one_window_for_the_base_layer(monkeypatch):
    monkeypatch.setattr(sv, "CONTRAST_LEVEL", 1)
    levels = _pyramid()
    v = _RecViewer()
    sv._add_store(v, _well_from_levels(levels), "0", "PHE")
    assert v.added[0][1]["contrast_limits"] == _window(levels[1][0])
    assert v.added[0][1]["contrast_limits"][1] < _window(levels[0][0])[1]     # the documented trade-off: lower max


def test_single_level_store_is_unchanged_whatever_the_setting(monkeypatch):
    monkeypatch.setattr(sv, "CONTRAST_LEVEL", 3)
    cyx = _pyramid()[0]
    v = _RecViewer()
    sv._add_store(v, _well_from_cyx(cyx), "0", "PHE")
    assert v.added[0][1]["contrast_limits"] == _window(cyx[0])


def test_level_is_clamped_to_the_coarsest(monkeypatch):
    monkeypatch.setattr(sv, "CONTRAST_LEVEL", 9)
    levels = _pyramid()
    assert sv._window_level(levels) is levels[-1]


def test_channel_overlay_follows_the_setting(monkeypatch):
    monkeypatch.setattr(sv, "CONTRAST_LEVEL", 1)
    levels = _pyramid()
    v = _Viewer()
    sv._add_channel_overlay(v, _well_from_levels(levels), "0", [0, 1], ["A", "B"], [None, None])
    assert [ly.kw["contrast_limits"] for ly in v.layers] == [_window(levels[1][0]), _window(levels[1][1])]


def test_sbs_base_overlay_follows_the_setting(monkeypatch):
    monkeypatch.setattr(sv, "CONTRAST_LEVEL", 1)
    monkeypatch.setattr(sv, "sbs_registration", lambda f, s: None)
    v = _Viewer()
    sv._add_sbs_base_overlay(v, _Well(), "419", ["150"], [1])
    assert v.layers[0].kw["contrast_limits"] == _window(np.asarray(L1[0, 0, 1]))


def test_launcher_forwards_it_only_when_set():
    src = (Path(__file__).parent / "run-napari-gcp.sh").read_text()
    assert '[ -n "${CONTRAST_LEVEL:-}" ] && POINTS_ENV+=(-e "CONTRAST_LEVEL=${CONTRAST_LEVEL}")' in src
