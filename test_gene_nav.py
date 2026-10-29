"""Gene row = Find gene · ◀ Previous · Next ▶ (issue #59).

`_go_prev_hit` mirrors `_go_next_hit` with the opposite wrap, both call the same
`_show_hit`, and Previous is enabled/disabled wherever Next is. Widget wiring is
checked by source inspection, as in test_gene_query.py.

Run:
    python -m pytest -q test_gene_nav.py
"""
import inspect

import sync_viewer as sv


def _nav_with_hits(n):
    nav = sv.FieldNavigator.__new__(sv.FieldNavigator)
    nav._gene_hits = list(range(n))        # only len() is used by the steppers
    nav._hit = -1
    nav.shown = []
    nav._show_hit = lambda: nav.shown.append(nav._hit)
    return nav


def test_previous_wraps_to_the_last_hit_from_the_start():
    nav = _nav_with_hits(3)
    nav._go_prev_hit()
    assert nav._hit == 2 and nav.shown == [2]
    nav._go_prev_hit()
    assert nav._hit == 1 and nav.shown == [2, 1]


def test_previous_and_next_are_inverses():
    nav = _nav_with_hits(4)
    nav._go_next_hit(); nav._go_next_hit()      # 0, 1
    nav._go_prev_hit()                           # back to 0
    assert nav._hit == 0 and nav.shown == [0, 1, 0]


def test_previous_is_a_noop_without_a_query():
    nav = _nav_with_hits(0)
    nav._gene_hits = None
    nav._go_prev_hit()
    assert nav._hit == -1 and nav.shown == []


def test_clear_hits_disables_both_buttons():
    nav = sv.FieldNavigator.__new__(sv.FieldNavigator)
    nav._next_hit = type("B", (), {"enabled": True})()
    nav._prev_hit = type("B", (), {"enabled": True})()
    nav._clear_hits()
    assert nav._next_hit.enabled is False and nav._prev_hit.enabled is False


def test_gene_row_wiring_and_labels():
    init = inspect.getsource(sv.FieldNavigator.__init__)
    assert 'PushButton(text="◀ Previous", enabled=False)' in init
    assert 'PushButton(text="Next ▶", enabled=False)' in init
    assert "Next hit" not in init
    assert "self._prev_hit.clicked.connect(self._go_prev_hit)" in init
    assert "widgets=[self._find, self._prev_hit, self._next_hit]" in init
    find = inspect.getsource(sv.FieldNavigator._find_gene)
    assert "self._prev_hit.enabled = len(hits) > 0" in find
    assert "Next walks the rest" in find and "Next hit" not in find
