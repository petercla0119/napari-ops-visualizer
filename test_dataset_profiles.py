"""Launcher config: the user config file, DATASET profiles, required values, and the
SLURM launcher's thread caps, version and xpra access options.

Both launchers run for real against stub `docker` / `singularity` executables that
record their arguments and environment, with HOME pointed at a temporary directory,
so every branch of the config resolution is exercised without Docker, SLURM or a
cluster. The viewer's own version line and BRIEFLOW_OUTPUT check run as a subprocess.

Run:
    python -m pytest -q test_dataset_profiles.py
"""
import os
import subprocess
import sys
from pathlib import Path

import pytest

HERE = Path(__file__).parent
GCP = HERE / "run-napari-gcp.sh"
DEV = HERE / "run-napari-dev.sh"

STUB = """#!/bin/bash
{ echo "ARGS $*"; env | grep -E '^(SINGULARITYENV_|OMP_|MKL_|OPENBLAS_|NUMEXPR_|NAPARI_OPS_VERSION=)' | sed 's/^/ENV /'; } >> "$STUB_LOG"
"""


@pytest.fixture
def box(tmp_path):
    """A temporary HOME with ~/.config/napari-ops/, stub executables on PATH, and a run() helper."""
    home = tmp_path / "home"
    cfg = home / ".config" / "napari-ops"
    (cfg / "datasets").mkdir(parents=True)
    bin_ = tmp_path / "bin"
    bin_.mkdir()
    for name in ("docker", "singularity"):
        (bin_ / name).write_text(STUB)
        (bin_ / name).chmod(0o755)
    log = tmp_path / "stub.log"

    class Box:
        pass

    b = Box()
    b.home, b.cfg, b.log, b.tmp = home, cfg, log, tmp_path

    def run(script, **env):
        base = {"PATH": f"{bin_}:{os.environ['PATH']}", "HOME": str(home), "USER": "u", "STUB_LOG": str(log)}
        r = subprocess.run(["bash", str(script)], env={**base, **env}, capture_output=True, text=True)
        r.calls = log.read_text() if log.exists() else ""
        return r

    b.run = run
    return b


def _write(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return path


def _docker_run(calls):
    """The `docker run -d` line the GCP launcher issued."""
    return next(l for l in calls.splitlines() if l.startswith("ARGS run -d"))


# ── datasets/ ships only the commented template ────────────────────────────────────
def test_only_the_example_profile_ships():
    assert [p.name for p in (HERE / "datasets").glob("*.env")] == ["example.env"]


def test_example_profile_sets_nothing():
    probe = 'before=$(env | sort); set -a; . "$1"; set +a; [ "$before" = "$(env | sort)" ] && echo SAME'
    out = subprocess.run(["bash", "-c", probe, "_", str(HERE / "datasets" / "example.env")],
                         capture_output=True, text=True, env={"PATH": os.environ["PATH"]}).stdout
    assert out.strip() == "SAME"


# ── run-napari-gcp.sh ──────────────────────────────────────────────────────────────
def test_gcp_config_file_supplies_the_site_values(box):
    _write(box.cfg / "viewer.env", "BRIEFLOW_OUTPUT=gs://cfg/out\nPLATE=4\nWELL=A/1\nPROJECT=p\nZONE=z\nVM=v\n")
    r = box.run(GCP)
    assert r.returncode == 0, r.stderr
    run = _docker_run(r.calls)
    for kv in ("BRIEFLOW_OUTPUT=gs://cfg/out", "PLATE=4", "WELL=A/1", "PHE_ZARR=gs://cfg/out/phenotype/aligned_4.zarr",
               "MERGE_PARQUET=gs://cfg/out/merge/parquets/4/A/1/merge_final.parquet", "127.0.0.1:9877:9877"):
        assert kv in run
    assert "gcloud compute ssh v --project=p --zone=z" in r.stdout


def test_gcp_environment_beats_profile_beats_config(box):
    _write(box.cfg / "viewer.env", "BRIEFLOW_OUTPUT=gs://cfg/out\nPLATE=4\nWELL=A/1\n")
    _write(box.cfg / "datasets" / "other.env", "BRIEFLOW_OUTPUT=gs://profile/out\nPLATE=7\nWELL=B/2\n")
    run = _docker_run(box.run(GCP, DATASET="other", PLATE="9").calls)
    assert "BRIEFLOW_OUTPUT=gs://profile/out" in run      # profile over config
    assert "WELL=B/2" in run
    assert "PLATE=9" in run                               # environment over profile


def test_gcp_dataset_as_a_path(box):
    prof = _write(box.tmp / "elsewhere" / "mine.env", "BRIEFLOW_OUTPUT=gs://path/out\nPLATE=2\n")
    run = _docker_run(box.run(GCP, DATASET=str(prof)).calls)
    assert "BRIEFLOW_OUTPUT=gs://path/out" in run and "PLATE=2" in run


def test_gcp_named_dataset_prefers_the_user_dir_over_the_repo(box):
    # the repo's datasets/example.env sets nothing; a user file of the same name wins
    _write(box.cfg / "viewer.env", "BRIEFLOW_OUTPUT=gs://cfg/out\nPLATE=4\n")
    assert "BRIEFLOW_OUTPUT=gs://cfg/out" in _docker_run(box.run(GCP, DATASET="example").calls)   # repo fallback
    box.log.unlink()
    _write(box.cfg / "datasets" / "example.env", "BRIEFLOW_OUTPUT=gs://user/out\n")
    assert "BRIEFLOW_OUTPUT=gs://user/out" in _docker_run(box.run(GCP, DATASET="example").calls)


def test_gcp_nondefault_config_file(box):
    alt = _write(box.tmp / "alt.env", "BRIEFLOW_OUTPUT=/local/out\nPLATE=1\n")
    run = _docker_run(box.run(GCP, NAPARI_OPS_ENV=str(alt)).calls)
    assert "BRIEFLOW_OUTPUT=/local/out" in run and "/local/out:/local/out:ro" in run   # a directory is bind-mounted
    r = box.run(GCP, NAPARI_OPS_ENV=str(box.tmp / "missing.env"))
    assert r.returncode == 1 and "does not exist" in r.stderr


@pytest.mark.parametrize("cfg, missing", [("", "BRIEFLOW_OUTPUT"), ("BRIEFLOW_OUTPUT=gs://x/out\n", "PLATE")])
def test_gcp_missing_value_fails_before_docker(box, cfg, missing):
    _write(box.cfg / "viewer.env", cfg)
    r = box.run(GCP)
    assert r.returncode == 1
    assert r.stderr.strip().splitlines() == [r.stderr.strip()]          # one line
    assert f"{missing} is not set" in r.stderr
    assert r.calls == ""                                               # docker never ran


def test_unknown_dataset_fails(box):
    _write(box.cfg / "viewer.env", "BRIEFLOW_OUTPUT=gs://x/out\nPLATE=1\nNAPARI_DIR=%s\nNAPARI_SIF=%s\n" % (box.tmp, box.tmp / "x.sif"))
    for script in (GCP, DEV):
        r = box.run(script, DATASET="nope")
        assert r.returncode == 1 and "no dataset profile for DATASET=nope" in r.stderr, script


# ── run-napari-dev.sh ──────────────────────────────────────────────────────────────
@pytest.fixture
def hpc(box):
    work = box.tmp / "work"
    _write(work / "code" / "sync_viewer.py", "")
    _write(work / "img.sif", "")
    _write(box.cfg / "viewer.env",
           f"NAPARI_DIR={work}\nNAPARI_SIF={work}/img.sif\nNAPARI_BINDS=/data/a,/data/b\nNAPARI_LOGIN_HOST=login.example\n")
    box.work = work
    box.slurm = {"SLURM_JOB_ID": "42", "SLURM_JOB_NAME": "napari-dev", "SLURM_CPUS_PER_TASK": "6"}
    return box


def _singularity(calls):
    args = next(l for l in calls.splitlines() if l.startswith("ARGS exec"))
    env = dict(l[4:].split("=", 1) for l in calls.splitlines() if l.startswith("ENV "))
    return args, env


def test_dev_defaults_unchanged_and_values_reach_the_container(hpc):
    _write(hpc.cfg / "datasets" / "d1.env", "BRIEFLOW_OUTPUT=/data/a/out\nPLATE=1\nPHE_CHANNEL_LABELS=A,B\n")
    r = hpc.run(DEV, DATASET="d1", **hpc.slurm)
    assert r.returncode == 0, r.stderr
    args, env = _singularity(r.calls)
    assert "-B /data/a:/data/a -B /data/b:/data/b" in args
    assert "--bind-tcp=0.0.0.0:9877" in args and "--tcp-auth" not in args      # opt-in only
    assert f"--start=python3 -X faulthandler -u {hpc.work}/code/sync_viewer.py" in args   # #219
    for v, want in [("BRIEFLOW_OUTPUT", "/data/a/out"), ("PLATE", "1"), ("PHE_CHANNEL_LABELS", "A,B"),
                    ("OMP_NUM_THREADS", "6"), ("MKL_NUM_THREADS", "6"), ("OPENBLAS_NUM_THREADS", "6"),
                    ("NUMEXPR_MAX_THREADS", "6"), ("NAPARI_OPS_VERSION", "unknown")]:
        assert env.get(f"SINGULARITYENV_{v}") == want, v
    assert env["OMP_NUM_THREADS"] == "6"
    connect = (hpc.work / "napari_dev_connect_42.txt").read_text()
    assert "ssh -L 9877:" in connect and "u@login.example" in connect


def test_dev_repo_profile_next_to_the_viewer(hpc):
    _write(hpc.work / "code" / "datasets" / "repo1.env", "BRIEFLOW_OUTPUT=/data/b/out\n")
    _, env = _singularity(hpc.run(DEV, DATASET="repo1", **hpc.slurm).calls)
    assert env["SINGULARITYENV_BRIEFLOW_OUTPUT"] == "/data/b/out"


def test_dev_version_from_the_viewer_checkout(hpc):
    git = ["git", "-c", "user.name=t", "-c", "user.email=t@t", "-c", "commit.gpgsign=false"]
    code = hpc.work / "code"
    subprocess.run(git + ["init", "-q", str(code)], check=True)
    subprocess.run(git + ["-C", str(code), "add", "."], check=True)
    subprocess.run(git + ["-C", str(code), "commit", "-qm", "x"], check=True)
    sha = subprocess.run(["git", "-C", str(code), "rev-parse", "--short", "HEAD"], capture_output=True, text=True).stdout.strip()
    _, env = _singularity(hpc.run(DEV, BRIEFLOW_OUTPUT="/data/a/out", **hpc.slurm).calls)
    assert env["SINGULARITYENV_NAPARI_OPS_VERSION"].startswith(sha[:7])


def test_dev_viewer_inside_the_image_keeps_the_image_version(hpc):
    """#186: VIEWER=/workspace/... exists only in the container; no host version may shadow the image's."""
    r = hpc.run(DEV, BRIEFLOW_OUTPUT="/data/a/out", VIEWER="/nonexistent-image-path/sync_viewer.py", **hpc.slurm)
    assert r.returncode == 0, r.stderr
    args, env = _singularity(r.calls)
    assert "--start=python3 -X faulthandler -u /nonexistent-image-path/sync_viewer.py" in args
    assert "NAPARI_OPS_VERSION" not in env and "SINGULARITYENV_NAPARI_OPS_VERSION" not in env
    assert "(version from the image)" in (hpc.work / "napari_dev_connect_42.txt").read_text()

def test_dev_access_control_opt_in(hpc):
    pw = _write(hpc.home / "pw", "secret\n")
    r = hpc.run(DEV, BRIEFLOW_OUTPUT="/data/a/out", XPRA_BIND="127.0.0.1", XPRA_PASSWORD_FILE=str(pw), **hpc.slurm)
    args, _ = _singularity(r.calls)
    assert "--bind-tcp=127.0.0.1:9877" in args and f"--tcp-auth=file:filename={pw}" in args
    connect = (hpc.work / "napari_dev_connect_42.txt").read_text()
    assert "ssh -L 9877:localhost:9877 -J u@login.example" in connect and "password required" in connect
    r = hpc.run(DEV, BRIEFLOW_OUTPUT="/data/a/out", XPRA_PASSWORD_FILE=str(hpc.tmp / "none"), **hpc.slurm)
    assert r.returncode == 1 and "not readable" in r.stderr




def test_dev_keeps_user_site_packages_out_of_the_image(hpc):
    # Singularity bind-mounts $HOME, so ~/.local site-packages would shadow the image's pins.
    _, env = _singularity(hpc.run(DEV, BRIEFLOW_OUTPUT="/data/a/out", **hpc.slurm).calls)
    assert env.get("SINGULARITYENV_PYTHONNOUSERSITE") == "1"

def test_dev_local_port_changes_only_the_laptop_side(hpc):
    r = hpc.run(DEV, BRIEFLOW_OUTPUT="/data/a/out", LOCAL_PORT="9879", **hpc.slurm)
    assert r.returncode == 0, r.stderr
    args, _ = _singularity(r.calls)
    assert "--bind-tcp=0.0.0.0:9877" in args                       # the job keeps PORT
    connect = (hpc.work / "napari_dev_connect_42.txt").read_text()
    assert "ssh -L 9879:" in connect and ":9877 u@login.example" in connect
    assert "ssh -L 9879:localhost:9877 -J u@login.example" in connect
    assert "http://localhost:9879" in connect and "http://localhost:9877" not in connect

@pytest.mark.parametrize("drop, missing", [("NAPARI_DIR", "NAPARI_DIR"), ("NAPARI_SIF", "NAPARI_SIF"), (None, "BRIEFLOW_OUTPUT")])
def test_dev_missing_value_fails_before_singularity(hpc, drop, missing):
    cfg = hpc.cfg / "viewer.env"
    if drop:
        cfg.write_text("".join(l + "\n" for l in cfg.read_text().splitlines() if not l.startswith(drop + "=")))
    r = hpc.run(DEV, **({} if drop is None else {"BRIEFLOW_OUTPUT": "/data/a/out"}), **hpc.slurm)
    assert r.returncode == 1 and f"{missing} is not set" in r.stderr
    assert r.calls == ""


def test_dev_environment_beats_config(hpc):
    _, env = _singularity(hpc.run(DEV, BRIEFLOW_OUTPUT="/data/a/out", OMP_NUM_THREADS="2", **hpc.slurm).calls)
    assert env["SINGULARITYENV_OMP_NUM_THREADS"] == "2" and env["SINGULARITYENV_MKL_NUM_THREADS"] == "2"


# ── the viewer's version line and data-root check ──────────────────────────────────
def test_viewer_prints_version_and_requires_brieflow_output():
    env = {k: v for k, v in os.environ.items() if k != "BRIEFLOW_OUTPUT"}
    env["NAPARI_OPS_VERSION"] = "v9.9.9-test"
    r = subprocess.run([sys.executable, str(HERE / "sync_viewer.py")], env=env, capture_output=True, text=True, timeout=300)
    assert r.returncode == 1
    assert r.stdout.splitlines()[0] == "napari-ops-visualizer v9.9.9-test"
    assert "BRIEFLOW_OUTPUT is not set" in r.stderr


def test_app_version(monkeypatch):
    import sync_viewer as sv
    monkeypatch.setenv("NAPARI_OPS_VERSION", "abc1234")
    assert sv.app_version() == "abc1234"
    monkeypatch.delenv("NAPARI_OPS_VERSION")
    assert sv.app_version() == "dev"
    assert 'napari.Viewer(title=f"brieflow sync viewer {app_version()}")' in Path(sv.__file__).read_text()
