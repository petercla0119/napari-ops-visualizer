"""Tests for the metadata-less field-enumeration path (Phase 5 port).

A brieflow zarr with no plate/well group metadata (gs:// or local) makes
sync_viewer open each field container directly and enumerate fields by listing
the well prefix. The only non-trivial new logic is `_FieldWell.paths()` —
filter to numeric field folders, drop stray metadata objects — feeding
`_field_paths()`'s int sort.

`fs` is injected (a fake) for the gs:// cases so they need no network, no
gcsfs, no ngio call; the local case (test_local.py) uses a real tmp_path store.

Run:
    python -m pytest -q test_gcs.py
"""

import sync_viewer as sv


class _FakeFS:
    """Minimal gcsfs stand-in: .ls returns full paths under a prefix."""
    def __init__(self, children):
        self._children = children

    def ls(self, prefix):
        return [f"{prefix}/{c}" for c in self._children]


def test_gcs_well_paths_filters_and_sorts():
    # well listing mixes numeric field folders with metadata objects
    fs = _FakeFS(["2", "10", "1", "labels", ".zgroup", "zarr.json"])
    well = sv._FieldWell("gs://b/x.zarr", "A", "1", fs=fs)
    # trailing-slash-tolerant, scheme stripped for gcsfs
    assert well._prefix == "b/x.zarr/A/1"
    # numeric only, and _field_paths sorts by int (not lexicographically)
    assert sv._field_paths(well) == ["1", "2", "10"]


def test_gcs_well_empty():
    well = sv._FieldWell("gs://b/x.zarr", "A", "1", fs=_FakeFS(["labels", "zarr.json"]))
    assert well.paths() == []


def test_aligned_paths_follow_the_plate_knob():
    # #11: one knob → both aligned zarrs, GCS and local
    phe, sbs = sv._aligned_paths("gs://b/run/brieflow_output", "5", True)
    assert phe == "gs://b/run/brieflow_output/phenotype/aligned_5.zarr"
    assert sbs == "gs://b/run/brieflow_output/sbs/aligned_5.zarr"
    phe, sbs = sv._aligned_paths("/mnt/brieflow", "4", False)
    assert phe.endswith("/phenotype/aligned_4.zarr") and sbs.endswith("/sbs/aligned_4.zarr")


def test_plate_env_drives_all_three_paths(monkeypatch):
    # #11 acceptance: PLATE=5 alone → aligned_5 zarrs + plate-5 merge; overrides still win.
    import importlib
    import os
    # #112: the final reload below must see the suite's real environment again
    # (conftest's fixture path), not an emptied one, or every later module sees
    # the launcher default paths.
    orig = {k: os.environ.get(k) for k in ("PHE_ZARR", "SBS_ZARR", "MERGE_PARQUET", "PLATE", "BRIEFLOW_OUTPUT")}
    for k in ("PHE_ZARR", "SBS_ZARR", "MERGE_PARQUET", "PLATE"):
        monkeypatch.delenv(k, raising=False)
    monkeypatch.setenv("BRIEFLOW_OUTPUT", "gs://bkt/run/brieflow_output")
    monkeypatch.setenv("PLATE", "5")
    mod = importlib.reload(sv)
    try:
        assert mod.PHE_ZARR.endswith("/phenotype/aligned_5.zarr")
        assert mod.SBS_ZARR.endswith("/sbs/aligned_5.zarr")
        assert mod.MERGE_PARQUET == "gs://bkt/run/brieflow_output/merge/parquets/5/A/1/merge_final.parquet"
        assert mod._PLATE == "5"
        monkeypatch.setenv("PHE_ZARR", "gs://bkt/other/phenotype/aligned_7.zarr")
        mod = importlib.reload(sv)
        assert mod.PHE_ZARR.endswith("aligned_7.zarr")          # explicit override wins
        assert mod.MERGE_PARQUET.endswith("/parquets/5/A/1/merge_final.parquet")  # PLATE still owns merge
        monkeypatch.delenv("PLATE")
        mod = importlib.reload(sv)
        assert mod._PLATE == "7"                                 # no PLATE → derived from the zarr name
    finally:
        for k, v in orig.items():
            if v is None:
                monkeypatch.delenv(k, raising=False)
            else:
                monkeypatch.setenv(k, v)
        importlib.reload(sv)


def test_plate_from_zarr():
    # plate index tracks the aligned index (aligned_4 ↔ merge/parquets/4)
    assert sv._plate_from_zarr("gs://b/phenotype/aligned_4.zarr") == "4"
    assert sv._plate_from_zarr("phenotype/aligned_1.zarr/") == "1"
    assert sv._plate_from_zarr("aligned_45.zarr") == "45"
    assert sv._plate_from_zarr("no_digits.zarr") == "1"  # fallback


if __name__ == "__main__":
    test_gcs_well_paths_filters_and_sorts()
    test_gcs_well_empty()
    test_plate_from_zarr()
    print("ok")
