"""Gene suggestions as an embedded list (issue #74, second cut).

The QCompleter popup is a separate top-level window the browser-side xpra client
did not show, and inline completion was rejected. So the matches live *in the
dock*: a Select list directly under the Gene box, filled with the genes whose
symbol starts with the typed text (case-insensitive, capped), shown while there
are matches, hidden otherwise; clicking a row puts that gene in the box. Pure
helper + fake widgets; wiring by source inspection.

Run:
    python -m pytest -q test_gene_suggestions.py
"""
import inspect

import sync_viewer as sv

GENES = ["ACTB", "FUBP1", "FUBP3", "FUCA1", "FUS", "TDP43", "fusb"]


def test_prefix_match_case_insensitive_sorted_and_capped():
    assert sv.gene_suggestions(GENES, "fu") == ["FUBP1", "FUBP3", "FUCA1", "FUS", "fusb"]
    assert sv.gene_suggestions(GENES, "FUB") == ["FUBP1", "FUBP3"]
    assert sv.gene_suggestions(GENES, "fu", limit=2) == ["FUBP1", "FUBP3"]
    assert sv.gene_suggestions(GENES, "bp1") == []          # prefix only, by design
    assert sv.gene_suggestions(GENES, "") == [] and sv.gene_suggestions(GENES, "   ") == []


class _Sig:
    def __init__(self): self.cbs = []
    def connect(self, cb): self.cbs.append(cb)
    def disconnect(self, cb): self.cbs.remove(cb)


class _W:
    def __init__(self, value=""):
        self.value, self.choices, self.visible, self.changed = value, (), True, _Sig()


def _nav():
    nav = sv.FieldNavigator.__new__(sv.FieldNavigator)
    nav._gene, nav._gene_list = _W(""), _W([])
    nav._gene_list.visible = False
    nav._genes = GENES
    nav._gene_events_off = False
    return nav


def test_typing_fills_and_shows_the_list():
    nav = _nav()
    nav._on_gene_text("fu")
    assert list(nav._gene_list.choices) == ["FUBP1", "FUBP3", "FUCA1", "FUS", "fusb"]
    assert nav._gene_list.visible is True


def test_no_match_or_empty_text_hides_the_list():
    nav = _nav()
    nav._on_gene_text("fu"); nav._on_gene_text("zz")
    assert nav._gene_list.visible is False and list(nav._gene_list.choices) == []
    nav._on_gene_text("fu"); nav._on_gene_text("")
    assert nav._gene_list.visible is False


def test_picking_a_row_fills_the_gene_box_and_hides_the_list():
    nav = _nav()
    nav._on_gene_text("fu")
    nav._pick_gene(["FUBP3"])                 # magicgui Select emits a list
    assert nav._gene.value == "FUBP3" and nav._gene_list.visible is False
    nav._pick_gene([])                        # deselect: nothing happens
    assert nav._gene.value == "FUBP3"


def test_wiring_and_no_completer_left():
    init = inspect.getsource(sv.FieldNavigator.__init__)
    assert 'Select(choices=[], label="", visible=False' in init
    assert "self._gene.changed.connect(self._on_gene_text)" in init
    assert "self._gene_list.changed.connect(self._pick_gene)" in init
    assert "self._gene, self._gene_list, gene_row" in init     # list sits right under the box
    src = inspect.getsource(sv)
    assert "QCompleter" not in src and "InlineCompletion" not in src and "_install_gene_completer" not in src
