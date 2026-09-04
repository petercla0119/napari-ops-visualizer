"""Regression test for issue #1: labels present but labels/zarr.json ABSENT.

Given label arrays present but the labels group index missing, _list_label_dirs
finds the names and _read_label_direct reads the pixels -- no write, no ngio, no
Qt.

Run: python test_issue1_labels.py   (or: python -m pytest -q test_issue1_labels.py)
"""
import os
import tempfile

import numpy as np
import zarr

import sync_viewer as sv


class _FakeFS:
    def __init__(self, children):
        self._children = children

    def ls(self, prefix):
        return [f"{prefix}/{c}" for c in self._children]


def _make_store_without_index(root):
    labels_root = os.path.join(root, "labels")
    expected = {
        "cells": np.arange(16, dtype="i4").reshape(4, 4),
        "identified_cytoplasms": np.arange(16, dtype="i4").reshape(4, 4) % 3,
        "nuclei": np.eye(4, dtype="i4"),
    }
    for name, data in expected.items():
        z = zarr.open_array(os.path.join(labels_root, name, "0"), mode="w",
                            shape=data.shape, dtype=data.dtype)
        z[:] = data
    assert not os.path.exists(os.path.join(labels_root, "zarr.json"))
    return labels_root, expected


def test_list_label_dirs_local_without_index():
    with tempfile.TemporaryDirectory() as root:
        labels_root, expected = _make_store_without_index(root)
        assert sv._list_label_dirs(labels_root) == sorted(expected)


def test_read_label_direct_local_without_index():
    with tempfile.TemporaryDirectory() as root:
        labels_root, expected = _make_store_without_index(root)
        for name, data in expected.items():
            arr = sv._read_label_direct(labels_root, name)
            assert arr is not None, name
            assert arr.shape == data.shape
            np.testing.assert_array_equal(arr, data)


def test_list_label_dirs_filters_metadata():
    fs = _FakeFS(["cells", "nuclei", "zarr.json", ".zgroup"])
    assert sv._list_label_dirs("gs://b/x.zarr/A/1/0/labels", fs=fs) == ["cells", "nuclei"]


def test_labels_root_paths():
    saved = (sv.WELL, sv.PHE_ZARR)
    try:
        sv.WELL = "A/1"
        sv.PHE_ZARR = "/data/x/phenotype/aligned_1.zarr"
        assert sv._labels_root("PHE", "7") == "/data/x/phenotype/aligned_1.zarr/A/1/7/labels"
        sv.PHE_ZARR = "gs://bucket/phenotype/aligned_4.zarr"
        assert sv._labels_root("PHE", "7") == "gs://bucket/phenotype/aligned_4.zarr/A/1/7/labels"
    finally:
        sv.WELL, sv.PHE_ZARR = saved


if __name__ == "__main__":
    test_list_label_dirs_local_without_index()
    test_read_label_direct_local_without_index()
    test_list_label_dirs_filters_metadata()
    test_labels_root_paths()
    print("ok")
