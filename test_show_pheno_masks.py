"""*Show masks* -> *Show pheno masks* (issue #86): the box is scoped to the
phenotype masks. Off hides the PHE default-visible masks (`PHE cells [...]` by
default, #54) and leaves SBS label layers and hand-shown PHE masks alone; on
shows the same set again. The first switch-on builds phenotype masks only; SBS
masks come with the Show SBS cycles path. Fake viewer, no Qt.

Run:
    python -m pytest -q test_show_pheno_masks.py
"""
import inspect

import sync_viewer as sv


class Labels:                       # type(ly).__name__ == "Labels" is what the toggle keys on
    def __init__(self, name, visible): self.name, self.visible = name, visible


class _Null:
    def __enter__(self): return self
    def __exit__(self, *a): return False


def _nav(layers):
    nav = sv.FieldNavigator.__new__(sv.FieldNavigator)
    nav._viewer = type("V", (), {"layers": list(layers)})()
    nav._fields, nav._idx = ["443"], 0
    return nav


def test_checkbox_is_renamed():
    assert 'CheckBox(text="Show pheno masks", value=False)' in inspect.getsource(sv.FieldNavigator.__init__)


def test_toggle_touches_only_the_phe_default_masks(monkeypatch):
    monkeypatch.setattr(sv, "MASKS_VISIBLE", {"cells"})
    nav = _nav([Labels("PHE cells [tile 443]", True), Labels("PHE nuclei [tile 443]", True),   # nuclei shown by hand
                Labels("SBS cells [site 135]", True), Labels("SBS nuclei [site 135]", False)])
    nav._toggle_masks(False)
    assert [ly.visible for ly in nav._viewer.layers] == [False, True, True, False]
    nav._toggle_masks(True)
    assert [ly.visible for ly in nav._viewer.layers] == [True, True, True, False]


def test_first_switch_on_builds_phenotype_masks_only(monkeypatch):
    calls = []
    monkeypatch.setattr(sv, "_quiet_selection", lambda v: _Null())
    monkeypatch.setattr(sv, "_add_labels", lambda viewer, container, field, tag, **kw: calls.append((tag, field)))
    nav = _nav([])
    nav._containers = {"PHE": object(), "SBS": object()}
    nav._attach_cell_identity = lambda: None
    nav._toggle_masks(True)
    assert calls == [("PHE", "443")]
