"""Gene box completion is inline, not a popup (issue #74).

The QCompleter popup window did not show up in the browser (xpra HTML5 client),
although it worked in-image under Xvfb. Inline completion draws the suggestion
inside the QLineEdit itself, so nothing depends on a popup window being mapped
and forwarded. Inline completion can only complete a prefix, so the filter is
MatchStartsWith (case-insensitive); Tab/Enter accepts. Source inspection only —
the suite stays Qt-free; the real-Qt check runs in-image before deploy.

Run:
    python -m pytest -q test_gene_completer.py
"""
import inspect

import sync_viewer as sv


def test_completer_is_inline_prefix_case_insensitive():
    src = inspect.getsource(sv.FieldNavigator._install_gene_completer)
    assert "QCompleter.CompletionMode.InlineCompletion" in src
    assert "Qt.MatchFlag.MatchStartsWith" in src
    assert "Qt.CaseSensitivity.CaseInsensitive" in src
    assert "MatchContains" not in src and "PopupCompletion" not in src
