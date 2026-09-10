"""Local metadata-less store falls back to the duck-well (feat/local-disk-reader).

Two brieflow plates were copied to local disk with the SAME metadata-less layout
as the gs:// stores (field image groups at <zarr>/<row>/<col>/<field>, no
plate/well group index). A local path doesn't start with gs://, so the reader
must gate on metadata presence, not URL scheme: `open_ome_zarr_plate` raises
NgioFileNotFoundError -> fall back to `_FieldWell`, which lists fields itself.

Uses a real tmp_path store (no fake fs) so it exercises the actual fsspec
LocalFileSystem path end to end. Needs ngio installed.

Run:
    python -m pytest -q test_local.py
"""

import sync_viewer as sv


def _make_metadataless_plate(tmp_path):
    """Plate dir with row/col/field dirs (each a zarr.json) but NO plate-level
    metadata group -- exactly the store `open_ome_zarr_plate` can't index."""
    plate = tmp_path / "aligned_1.zarr"
    for field in ("2", "10", "1"):
        fdir = plate / "A" / "1" / field
        fdir.mkdir(parents=True)
        (fdir / "zarr.json").write_text("{}")
    return plate


def test_local_metadataless_falls_back_and_enumerates(tmp_path):
    plate = _make_metadataless_plate(tmp_path)
    well = sv._open_well(str(plate), "A/1")
    # gated on missing metadata, not the URL scheme -> duck-well for a local path
    assert isinstance(well, sv._FieldWell)
    # numeric field dirs enumerated and int-sorted (not lexicographic)
    assert sv._field_paths(well) == ["1", "2", "10"]


def test_local_list_label_dirs(tmp_path):
    # _list_label_dirs reads sub-group dirs off a local store, dropping metadata
    labels = tmp_path / "labels"
    for name in ("cells", "nuclei"):
        (labels / name).mkdir(parents=True)
    (labels / "zarr.json").write_text("{}")
    (labels / ".zattrs").write_text("{}")
    assert sv._list_label_dirs(str(labels)) == ["cells", "nuclei"]


if __name__ == "__main__":
    import tempfile
    from pathlib import Path

    d = Path(tempfile.mkdtemp())
    (d / "a").mkdir()
    (d / "b").mkdir()
    test_local_metadataless_falls_back_and_enumerates(d / "a")
    test_local_list_label_dirs(d / "b")
    print("ok")
