"""PHE match counts off the UI thread (issue #97).

The per-tile match count in the status line came from a column scan of the
merge parquet on the first prev/next/load, blocking the UI. Now the scan runs
in a daemon thread started with the navigator; the status shows "…" until it
lands, then refreshes once (a GUI-thread timer polls the result, no cross-thread
Qt calls). When the whole-well table is already in memory (#96) the counts come
from it directly. Fake widgets, no Qt.

Run:
    python -m pytest -q test_match_counts_background.py
"""
import inspect
import threading

import pandas as pd

import sync_viewer as sv


def _merge(tmp_path):
    df = pd.DataFrame({"tile": [7, 7, 8], "site": [1, 1, 2], "i_0": 0.0, "j_0": 0.0, "cell_barcode_0": "a",
                       "gene_symbol_0": "G", "distance": 0.1})
    p = tmp_path / "merge_final.parquet"; df.to_parquet(p); return p


def test_counts_come_from_the_warm_well_table_without_a_scan(tmp_path, monkeypatch):
    p = _merge(tmp_path); sv._well_table.cache_clear(); sv._well_table(str(p))
    monkeypatch.setattr(sv.ds, "dataset", lambda *a, **k: (_ for _ in ()).throw(AssertionError("scanned")))
    assert sv._phe_match_counts(p) == {7: 2, 8: 1}


def test_counts_fall_back_to_the_column_scan_when_cold(tmp_path):
    p = _merge(tmp_path); sv._well_table.cache_clear()
    assert sv._phe_match_counts(p) == {7: 2, 8: 1}


class _Timer:
    def __init__(self): self.started, self.stopped, self.cb = False, False, None
    def setInterval(self, ms): self.ms = ms
    def timeout_connect(self, cb): self.cb = cb
    def start(self): self.started = True
    def stop(self): self.stopped = True


def _nav():
    nav = sv.FieldNavigator.__new__(sv.FieldNavigator)
    nav._fields, nav._idx, nav._phe_counts = ["443", "100"], 0, None
    nav._status = type("S", (), {"value": ""})()
    nav._jump = type("J", (), {"value": ""})()
    return nav


def test_status_shows_ellipsis_until_the_counts_land():
    nav = _nav()
    nav._update_status()
    assert nav._status.value == "Field: 443  (1/2)  —  … PHE matches"
    nav._phe_counts = {443: 1280}
    nav._update_status()
    assert nav._status.value == "Field: 443  (1/2)  —  1280 PHE matches"


def test_scan_runs_in_a_thread_and_the_poll_refreshes_once(monkeypatch):
    nav = _nav()
    done = threading.Event()
    monkeypatch.setattr(sv, "_phe_match_counts", lambda p: (done.wait(1), {443: 5})[1])
    timer = _Timer()
    monkeypatch.setattr(sv, "_gui_timer", lambda cb, ms: (timer.timeout_connect(cb), timer.setInterval(ms), timer.start(), timer)[3])
    th = nav._start_match_count_scan()
    assert nav._phe_counts is None and timer.started           # not blocked: the scan is still waiting
    done.set(); th.join(2)
    assert nav._phe_counts == {443: 5}
    timer.cb()                                                 # GUI-thread poll sees the result
    assert timer.stopped and nav._status.value.endswith("5 PHE matches")


def test_navigator_starts_the_scan_and_never_scans_inline():
    init = inspect.getsource(sv.FieldNavigator.__init__)
    assert "self._start_match_count_scan()" in init
    assert "_phe_match_counts(" not in inspect.getsource(sv.FieldNavigator._phe_match_count)
