"""Dataset profiles (datasets/<name>.env) and the launcher knobs that read them.

The viewer itself is dataset-agnostic; what differs between BIG1 and TDP-GWS is
configuration (data root, plate index, channel names). A profile is a shell file of
defaults sourced by the launchers, so a test is: source it in a clean shell and read
the variables back, then prove that an already-set variable wins.

Run:
    python -m pytest -q test_dataset_profiles.py
"""
import os
import subprocess
from pathlib import Path

import pytest

HERE = Path(__file__).parent
PROFILES = sorted((HERE / "datasets").glob("*.env"))


def _source(profile, env=None):
    """Variables exported after sourcing `profile` in a clean bash."""
    cmd = f'. "{profile}" && for v in BRIEFLOW_OUTPUT PLATE WELL PHE_CHANNEL_LABELS; do echo "$v=${{!v:-}}"; done'
    out = subprocess.run(["bash", "-c", cmd], env={"PATH": os.environ["PATH"], **(env or {})},
                         capture_output=True, text=True, check=True).stdout
    return dict(line.split("=", 1) for line in out.strip().splitlines())


def test_profiles_exist():
    assert [p.name for p in PROFILES] == ["big1.env", "tdp-gws.env"]


def test_big1_profile_values():
    v = _source(HERE / "datasets" / "big1.env")
    assert v["BRIEFLOW_OUTPUT"].endswith("big1_analysis/1.5.0/test-brieflow-analysis/analysis/brieflow_output")
    assert (v["PLATE"], v["WELL"]) == ("1", "A/1")
    labels = v["PHE_CHANNEL_LABELS"].split(",")
    assert len(labels) == 16                                   # 4 rounds x 4 channels on the aligned zarr's c axis
    assert [i for i, l in enumerate(labels) if l.startswith("DAPI")] == [2, 6, 10, 14]   # config dapi_index 2 + one per round


def test_tdp_gws_profile_matches_launcher_defaults():
    v = _source(HERE / "datasets" / "tdp-gws.env")
    launcher = (HERE / "run-napari-gcp.sh").read_text()
    assert f"BRIEFLOW_OUTPUT=${{BRIEFLOW_OUTPUT:-{v['BRIEFLOW_OUTPUT']}}}" in launcher
    assert f"PLATE=${{PLATE:-{v['PLATE']}}}" in launcher and v["WELL"] == "A/1"
    assert v["PHE_CHANNEL_LABELS"] == ""                       # names come from the acquisition metadata (#53)


@pytest.mark.parametrize("profile", PROFILES, ids=lambda p: p.stem)
def test_environment_wins_over_profile(profile):
    v = _source(profile, env={"BRIEFLOW_OUTPUT": "gs://elsewhere/out", "PLATE": "9", "PHE_CHANNEL_LABELS": "A,B"})
    assert (v["BRIEFLOW_OUTPUT"], v["PLATE"], v["PHE_CHANNEL_LABELS"]) == ("gs://elsewhere/out", "9", "A,B")


def test_launchers_parse_and_reject_unknown_profile(tmp_path):
    for script in ("run-napari-dev.sh", "run-napari-gcp.sh"):
        subprocess.run(["bash", "-n", str(HERE / script)], check=True)
    # the dev launcher resolves the profile next to VIEWER; an unknown name must stop before sbatch work
    r = subprocess.run(["bash", str(HERE / "run-napari-dev.sh")], capture_output=True, text=True,
                       env={"PATH": os.environ["PATH"], "DATASET": "nope", "VIEWER": str(HERE / "sync_viewer.py"), "USER": "x"})
    assert r.returncode == 1 and "No dataset profile" in r.stdout
