"""Tests for the GCS field-enumeration path (Phase 5 port).

The GCS brieflow zarr has no plate/well group metadata, so sync_viewer opens
each field container directly and enumerates fields by listing the well prefix.
The only non-trivial new logic is `_GcsWell.paths()` — filter to numeric field
folders, drop stray metadata objects — feeding `_field_paths()`'s int sort.

`fs` is injected (a fake) so this needs no network, no gcsfs, no ngio call.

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
    well = sv._GcsWell("gs://b/x.zarr", "A", "1", fs=fs)
    # trailing-slash-tolerant, scheme stripped for gcsfs
    assert well._prefix == "b/x.zarr/A/1"
    # numeric only, and _field_paths sorts by int (not lexicographically)
    assert sv._field_paths(well) == ["1", "2", "10"]


def test_gcs_well_empty():
    well = sv._GcsWell("gs://b/x.zarr", "A", "1", fs=_FakeFS(["labels", "zarr.json"]))
    assert well.paths() == []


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
