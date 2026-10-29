"""Camera access goes through `_camera(viewer)` (issue #58).

napari 0.9 deprecates `viewer.camera` in favour of `viewer.scene.camera` and
surfaces the DeprecationWarning as an in-window notification on every use, so
each Next hit / click-to-jump / whole-well viewport update popped a yellow
banner. `_camera` returns `viewer.scene.camera` when a scene exists (napari >=
0.9) and `viewer.camera` otherwise (napari 0.6 in the local env, and the test
fakes), so one code path serves both.

Run:
    python -m pytest -q test_camera.py
"""
import inspect
import re

import sync_viewer as sv


class _Cam:
    def __init__(self, tag):
        self.tag = tag


def test_camera_prefers_scene_camera_when_present():
    """napari >= 0.9 shape: viewer.scene.camera exists; viewer.camera is the deprecated alias."""
    viewer = type("V", (), {})()
    viewer.scene = type("S", (), {"camera": _Cam("scene")})()
    viewer.camera = _Cam("legacy")
    assert sv._camera(viewer).tag == "scene"


def test_camera_falls_back_to_viewer_camera_without_a_scene():
    """napari 0.6 and the fake viewers used across the suite."""
    viewer = type("V", (), {"camera": _Cam("legacy")})()
    assert sv._camera(viewer).tag == "legacy"


def test_no_direct_viewer_camera_access_remains():
    """Every camera read/write in the viewer goes through _camera(); a stray
    `viewer.camera` would bring the deprecation banner back on napari 0.9."""
    src = inspect.getsource(sv)
    helper = inspect.getsource(sv._camera)
    rest = src.replace(helper, "")
    stray = [m.group(0) for m in re.finditer(r"\b\w*viewer\.camera\b", rest)]
    assert stray == [], stray
