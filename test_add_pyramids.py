"""Tests for add_pyramids.py (issue #198) on synthetic local zarr v3 stores.

The stores are built from real brieflow metadata (fixtures/pyramid_zarr_json/,
fetched from the TDP-GWS bucket): same group/array zarr.json, codecs, chunking
and real Y/X sizes (3200 phenotype, 1480 SBS); only the channel/z counts are
cut down to keep the suite fast.
"""

import json
import os
import shutil
from pathlib import Path

import numpy as np
import pytest
import zarr

import add_pyramids as ap

FIX = Path(__file__).parent / "fixtures" / "pyramid_zarr_json"
PHE_SHAPE = (1, 2, 1, 3200, 3200)
SBS_SHAPE = (1, 2, 2, 1480, 1480)
PHE_LEVELS = [1600, 800, 400, 200]
SBS_LEVELS = [740, 370, 185, 93]


def _fix(name):
    return json.loads((FIX / name).read_text())


def _write_array(path, meta_fixture, shape, data=None):
    meta = _fix(meta_fixture)
    meta["shape"] = list(shape)
    meta["chunk_grid"]["configuration"]["chunk_shape"] = [
        min(c, s) for c, s in zip(meta["chunk_grid"]["configuration"]["chunk_shape"], shape)
    ]
    path.mkdir(parents=True, exist_ok=True)
    (path / "zarr.json").write_text(json.dumps(meta, indent=2))
    if data is not None:
        zarr.open_array(str(path), mode="r+")[...] = data


def _image(shape, seed):
    rng = np.random.default_rng(seed)
    yy, xx = np.mgrid[: shape[-2], : shape[-1]]
    base = (1000 + 800 * np.sin(yy / 37.0) * np.cos(xx / 53.0)).astype(np.float64)
    out = np.empty(shape, np.uint16)
    for idx in np.ndindex(shape[:-2]):
        out[idx] = np.clip(base * (1 + 0.3 * sum(idx)) + rng.normal(0, 50, shape[-2:]), 0, 65535)
    return out


def _labels(shape, seed):
    """Blocky cell-like labels with large, sparse IDs (like brieflow's uint32 masks)."""
    rng = np.random.default_rng(seed)
    ny, nx = shape[-2:]
    lab = np.zeros((ny, nx), np.uint32)
    for i in range(400):
        y, x = rng.integers(0, ny - 40), rng.integers(0, nx - 40)
        h, w = rng.integers(3, 40, 2)
        lab[y : y + h, x : x + w] = 1000 + 7 * i
    return lab.reshape(shape)


def build_store(root):
    """aligned_4.zarr with: phenotype-like field A/1/1, SBS-like site A/1/2,
    an empty SBS site A/1/0 (no chunks), a site with no OME metadata A/1/3 and
    an SBS site A/1/4 with data but an empty `cells` label (most real SBS sites)."""
    root.mkdir(parents=True)
    (root / "zarr.json").write_text('{"zarr_format":3,"node_type":"group","attributes":{}}')
    phe = root / "A/1/1"
    phe.mkdir(parents=True)
    (phe / "zarr.json").write_text((FIX / "phe_group.json").read_text())
    _write_array(phe / "0", "phe_level0.json", PHE_SHAPE, _image(PHE_SHAPE, 1))
    (phe / "labels").mkdir()
    (phe / "labels/zarr.json").write_text((FIX / "phe_labels_index.json").read_text())
    lshape = (1, 1, 1) + PHE_SHAPE[-2:]
    for i, name in enumerate(("cells", "identified_cytoplasms", "nuclei")):
        (phe / "labels" / name).mkdir()
        (phe / "labels" / name / "zarr.json").write_text((FIX / "phe_label_group.json").read_text())
        _write_array(phe / "labels" / name / "0", "phe_label_level0.json", lshape, _labels(lshape, 10 + i))

    sbs = root / "A/1/2"
    sbs.mkdir(parents=True)
    (sbs / "zarr.json").write_text((FIX / "sbs_group.json").read_text())
    _write_array(sbs / "0", "sbs_level0.json", SBS_SHAPE, _image(SBS_SHAPE, 2))
    sshape = (1, 1, 1) + SBS_SHAPE[-2:]
    for i, name in enumerate(("cells", "nuclei")):
        (sbs / "labels" / name).mkdir(parents=True)
        (sbs / "labels" / name / "zarr.json").write_text((FIX / "sbs_label_group.json").read_text())
        _write_array(sbs / "labels" / name / "0", "sbs_label_level0.json", sshape, _labels(sshape, 20 + i))
    (sbs / "labels/zarr.json").write_text(
        '{"zarr_format":3,"node_type":"group","attributes":{"ome":{"version":"0.5","labels":["cells","nuclei"]}}}'
    )

    empty = root / "A/1/0"  # like sbs/aligned_4.zarr/A/1/0: metadata, no chunks
    empty.mkdir(parents=True)
    (empty / "zarr.json").write_text((FIX / "sbs_group.json").read_text())
    _write_array(empty / "0", "sbs_level0.json", SBS_SHAPE)
    (empty / "labels/cells").mkdir(parents=True)
    (empty / "labels/cells/zarr.json").write_text((FIX / "sbs_label_group.json").read_text())
    _write_array(empty / "labels/cells/0", "sbs_label_level0.json", sshape)

    no_ome = root / "A/1/3"  # like sbs/aligned_4.zarr/A/1/1: group attributes {}
    no_ome.mkdir(parents=True)
    (no_ome / "zarr.json").write_text((FIX / "sbs_group_no_ome.json").read_text())
    _write_array(no_ome / "0", "sbs_level0.json", (1, 1, 1, 64, 64), _image((1, 1, 1, 64, 64), 3))
    (no_ome / "labels/cells").mkdir(parents=True)
    (no_ome / "labels/cells/zarr.json").write_text((FIX / "sbs_label_group.json").read_text())
    _write_array(no_ome / "labels/cells/0", "sbs_label_level0.json", (1, 1, 1, 64, 64), _labels((1, 1, 1, 64, 64), 4))

    mixed = root / "A/1/4"  # like sbs/aligned_4.zarr/A/1/100: data, empty cells, non-empty nuclei
    mixed.mkdir(parents=True)
    (mixed / "zarr.json").write_text((FIX / "sbs_group.json").read_text())
    _write_array(mixed / "0", "sbs_level0.json", SBS_SHAPE, _image(SBS_SHAPE, 5))
    for name, data in (("cells", None), ("nuclei", _labels(sshape, 6))):
        (mixed / "labels" / name).mkdir(parents=True)
        (mixed / "labels" / name / "zarr.json").write_text((FIX / "sbs_label_group.json").read_text())
        _write_array(mixed / "labels" / name / "0", "sbs_label_level0.json", sshape, data)
    (mixed / "labels/zarr.json").write_text((sbs / "labels/zarr.json").read_text())
    return root


def tree(root):
    """{relpath: (mtime_ns, bytes)} for every file under root."""
    out = {}
    for dirpath, _, files in os.walk(root):
        for f in files:
            p = os.path.join(dirpath, f)
            out[os.path.relpath(p, root)] = (os.stat(p).st_mtime_ns, Path(p).read_bytes())
    return out


def nearest_ref(a):
    """Reference nearest level: skimage resize(order=0) per YX plane (Scaler.nearest's math)."""
    from skimage.transform import resize

    oy, ox = -(-a.shape[-2] // 2), -(-a.shape[-1] // 2)
    out = np.empty(a.shape[:-2] + (oy, ox), a.dtype)
    for idx in np.ndindex(a.shape[:-2]):
        out[idx] = resize(a[idx], (oy, ox), order=0, preserve_range=True, anti_aliasing=False).astype(a.dtype)
    return out


@pytest.fixture(scope="module")
def migrated(tmp_path_factory):
    tmp = tmp_path_factory.mktemp("pyr")
    store = build_store(tmp / "sbs" / "aligned_4.zarr")
    before_tree = tree(store)
    snap0 = tmp / "before.tsv"
    assert ap.main(["snapshot", str(store), "--out", str(snap0)]) == 0
    backup = tmp / "_pyramid_backup"
    manifest = tmp / "manifest.jsonl"
    rc = ap.main(["run", str(store), "--apply", "--backup-prefix", str(backup), "--manifest", str(manifest)])
    snap1 = tmp / "after.tsv"
    assert ap.main(["snapshot", str(store), "--out", str(snap1)]) == 0
    return dict(store=store, tmp=tmp, before=before_tree, snap0=snap0, snap1=snap1, backup=backup,
                manifest=manifest, rc=rc)


def test_dry_run_writes_nothing(tmp_path, capsys):
    store = build_store(tmp_path / "phenotype" / "aligned_4.zarr")
    before = tree(store)
    assert ap.main(["run", str(store), "--manifest", str(tmp_path / "m.jsonl")]) == 0
    assert tree(store) == before
    out = capsys.readouterr().out
    assert "[dry-run] WOULD WRITE" in out and "A/1/1/4 shape=[1, 2, 1, 200, 200]" in out
    recs = [json.loads(line) for line in open(tmp_path / "m.jsonl")]
    assert {r["status"] for r in recs} >= {"planned", "skipped"} and all(r["dry_run"] for r in recs)


def test_apply_requires_backup_prefix(tmp_path):
    with pytest.raises(SystemExit):
        ap.main(["run", str(tmp_path), "--apply"])


@pytest.mark.parametrize("group,shape0,sizes,kind", [
    ("A/1/1", PHE_SHAPE, PHE_LEVELS, "image"),
    ("A/1/1/labels/cells", (1, 1, 1, 3200, 3200), PHE_LEVELS, "label"),
    ("A/1/1/labels/identified_cytoplasms", (1, 1, 1, 3200, 3200), PHE_LEVELS, "label"),
    ("A/1/2", SBS_SHAPE, SBS_LEVELS, "image"),
    ("A/1/2/labels/nuclei", (1, 1, 1, 1480, 1480), SBS_LEVELS, "label"),
])
def test_levels_shape_dtype_codecs_chunks(migrated, group, shape0, sizes, kind):
    g = migrated["store"] / group
    meta0 = json.loads((g / "0/zarr.json").read_text())
    a0 = zarr.open_array(str(g / "0"), mode="r")
    for i, n in enumerate(sizes, start=1):
        meta = json.loads((g / str(i) / "zarr.json").read_text())
        arr = zarr.open_array(str(g / str(i)), mode="r")
        assert arr.shape == shape0[:-2] + (n, n)          # non-YX axes unchanged
        assert arr.dtype == a0.dtype
        assert meta["codecs"] == meta0["codecs"] and any(c["name"] == "zstd" for c in meta["codecs"])
        assert meta["fill_value"] == meta0["fill_value"]
        assert meta["dimension_names"] == meta0["dimension_names"]
        c0 = meta0["chunk_grid"]["configuration"]["chunk_shape"]
        assert meta["chunk_grid"]["configuration"]["chunk_shape"] == [min(c, s) for c, s in zip(c0, arr.shape)]


@pytest.mark.parametrize("group", ["A/1/1/labels/cells", "A/1/1/labels/nuclei", "A/1/2/labels/cells"])
def test_labels_nearest_no_new_values(migrated, group):
    g = migrated["store"] / group
    prev = zarr.open_array(str(g / "0"), mode="r")[...]
    values0 = set(np.unique(prev))
    for i in ap.NEW_LEVELS:
        lvl = zarr.open_array(str(g / i), mode="r")[...]
        assert set(np.unique(lvl)) <= values0
        np.testing.assert_array_equal(lvl, nearest_ref(prev))
        prev = lvl


def test_image_levels_match_gaussian(migrated):
    from skimage.transform import pyramid_reduce

    g = migrated["store"] / "A/1/2"
    prev = zarr.open_array(str(g / "0"), mode="r")[...]
    for i in ap.NEW_LEVELS:
        lvl = zarr.open_array(str(g / i), mode="r")[...]
        for idx in np.ndindex(prev.shape[:-2]):
            ref = np.rint(pyramid_reduce(prev[idx], downscale=2, preserve_range=True)).astype(prev.dtype)
            np.testing.assert_array_equal(lvl[idx], ref)
        assert lvl.mean() == pytest.approx(prev.mean(), rel=0.02)   # intensities kept (not rescaled to 0..1)
        prev = lvl


def test_image_cast_rounds_not_truncates():
    a = np.full((64, 64), 1000, np.uint16)
    a[::2, ::2] = 1003                        # mean 1000.75; truncation gave ~1000.0
    assert abs(ap.downsample(a, "gaussian").mean() - 1000.75) < 0.3
    sat = ap.downsample(np.full((16, 16), 65535, np.uint16), "gaussian")
    assert (sat == 65535).all()               # float noise past the max must not wrap to 0


def test_empty_label_gets_metadata_only_levels(migrated):
    g = migrated["store"] / "A/1/4/labels/cells"
    gm = json.loads((g / "zarr.json").read_text())
    assert [d["path"] for d in ap.ms_holder(gm["attributes"])["multiscales"][0]["datasets"]] == ["0", *ap.NEW_LEVELS]
    for i, n in zip(ap.NEW_LEVELS, SBS_LEVELS):
        assert sorted(p.name for p in (g / i).iterdir()) == ["zarr.json"]    # zero chunk objects
        arr = zarr.open_array(str(g / i), mode="r")
        assert arr.shape == (1, 1, 1, n, n)
        assert (arr[...] == arr.fill_value).all()
    assert json.loads((g / "4/zarr.json").read_text())["fill_value"] == \
        json.loads((g / "0/zarr.json").read_text())["fill_value"]


def _n_levels(group):
    return len(ap.ms_holder(json.loads((group / "zarr.json").read_text())["attributes"])["multiscales"][0]["datasets"])


@pytest.mark.parametrize("field", ["A/1/1", "A/1/2", "A/1/4"])
def test_label_levels_match_image(migrated, field):
    g = migrated["store"] / field
    assert _n_levels(g) == 5
    assert all(_n_levels(lab) == 5 for lab in (g / "labels").iterdir() if lab.is_dir())


def test_mixed_empty_labels_validate_ome_zarr_models(migrated):
    image = pytest.importorskip("ome_zarr_models.v05.image")
    image.Image.from_zarr(zarr.open_group(str(migrated["store"] / "A/1/4"), mode="r"))
    image.Image.from_zarr(zarr.open_group(str(migrated["store"] / "A/1/2"), mode="r"))


def test_gaussian_matches_ome_zarr_scaler():
    """Our per-plane step equals ome_zarr Scaler.gaussian (on a 2-D float plane,
    where Scaler's dtype round trip and all-axes downscale do not bite)."""
    scale = pytest.importorskip("ome_zarr.scale")
    plane = np.random.default_rng(0).random((185, 370))
    ref = scale.Scaler(method="gaussian", max_layer=4).gaussian(plane)
    lvl = plane
    for i in range(1, 5):
        lvl = ap.downsample(lvl, "gaussian")
        np.testing.assert_array_equal(lvl, ref[i])


def test_nearest_index_matches_skimage_on_real_sizes():
    for n in (3200, 1600, 800, 400, 1480, 740, 370, 185, 9, 3):
        a = np.arange(n * n, dtype=np.uint32).reshape(n, n)
        np.testing.assert_array_equal(ap.downsample(a, "nearest"), nearest_ref(a))


@pytest.mark.parametrize("group,method", [
    ("A/1/1", "gaussian"), ("A/1/1/labels/cells", "nearest"), ("A/1/2", "gaussian"), ("A/1/2/labels/nuclei", "nearest"),
])
def test_group_metadata(migrated, group, method):
    g = migrated["store"] / group
    new = json.loads((g / "zarr.json").read_text())
    rel = str(g.relative_to(migrated["store"]))
    orig = json.loads((migrated["backup"] / "sbs" / "aligned_4.zarr" / rel / "zarr.json").read_text())
    ms = new["attributes"]["ome"]["multiscales"][0]
    assert [d["path"] for d in ms["datasets"]] == ["0", "1", "2", "3", "4"]
    for i, d in enumerate(ms["datasets"]):
        assert d["coordinateTransformations"] == [{"scale": [1.0, 1.0, 1.0, 2.0**i, 2.0**i], "type": "scale"}]
    assert ms["downsamplingMethod"] == method
    # everything except datasets/downsamplingMethod is untouched
    for d in (new, orig):
        d["attributes"]["ome"]["multiscales"][0].pop("datasets")
        d["attributes"]["ome"]["multiscales"][0].pop("downsamplingMethod")
    assert new == orig
    assert "omero" in new["attributes"]["ome"]


def test_level0_unchanged(migrated):
    assert migrated["rc"] == 0
    assert ap.main(["compare", str(migrated["snap0"]), str(migrated["snap1"])]) == 0
    after = tree(migrated["store"])
    level0 = [p for p in migrated["before"] if ap.LEVEL0_RE.match(p)]
    assert level0 and all(after[p] == migrated["before"][p] for p in level0)
    # the only pre-existing files that changed are migrated group zarr.json files
    changed = {p for p in migrated["before"] if after[p] != migrated["before"][p]}
    assert changed and all(p.endswith("zarr.json") and "/0/" not in p for p in changed)


def test_skips_and_manifest(migrated):
    recs = {r["field"]: r for r in map(json.loads, open(migrated["manifest"]))}
    assert set(recs) == {"A/1/0", "A/1/1", "A/1/2", "A/1/3", "A/1/4"}
    groups = {g["group"]: g for r in recs.values() for g in r["groups"]}
    assert groups["A/1/0"]["reason"] == "empty-level0"
    assert groups["A/1/0/labels/cells"]["reason"] == "image-not-migrated"
    assert groups["A/1/3"]["reason"] == "no-multiscales"
    assert groups["A/1/3/labels/cells"]["reason"] == "image-not-migrated"   # labels follow the image
    assert not (migrated["store"] / "A/1/3/labels/cells/1").exists()
    assert groups["A/1/4/labels/cells"]["status"] == "done" and groups["A/1/4/labels/cells"]["metadata_only"]
    assert recs["A/1/1"]["status"] == "done" and recs["A/1/0"]["status"] == "skipped"
    done = groups["A/1/1"]
    assert {"t_read", "t_compute", "t_write", "seconds"} <= set(done)
    assert not (migrated["store"] / "A/1/0/1").exists() and not (migrated["store"] / "A/1/3/1").exists()


def test_idempotent(migrated, tmp_path):
    before = tree(migrated["store"])
    m = tmp_path / "m2.jsonl"
    assert ap.main(["run", str(migrated["store"]), "--apply", "--backup-prefix", str(migrated["backup"]),
                    "--manifest", str(m)]) == 0
    assert tree(migrated["store"]) == before
    groups = [g for r in map(json.loads, open(m)) for g in r["groups"]]
    assert {g["status"] for g in groups} == {"skipped"}
    assert sum(g["reason"] == "already-has-levels" for g in groups) == 10


def test_ngio_reads_five_levels(migrated):
    ngio = pytest.importorskip("ngio")
    c = ngio.open_ome_zarr_container(str(migrated["store"] / "A/1/1"))
    assert c.levels == 5
    img = c.get_image(path="4")
    assert tuple(img.shape)[-2:] == (200, 200)
    assert "cells" in c.list_labels()
    lab = c.get_label("cells", path="4")
    assert tuple(lab.shape)[-2:] == (200, 200)
    s = ngio.open_ome_zarr_container(str(migrated["store"] / "A/1/2"))
    assert s.levels == 5 and tuple(s.get_image(path="4").shape)[-2:] == (93, 93)
    e = ngio.open_ome_zarr_container(str(migrated["store"] / "A/1/4"))     # empty `cells` label
    assert tuple(e.get_label("cells", path="1").shape)[-2:] == (740, 740)


def test_compare_detects_level0_change(migrated, tmp_path):
    store = tmp_path / "copy.zarr"
    shutil.copytree(migrated["store"], store)
    a = tmp_path / "a.tsv"
    b = tmp_path / "b.tsv"
    ap.main(["snapshot", str(store), "--out", str(a)])
    chunk = next((store / "A/1/1/labels/nuclei/0/c").rglob("*"))
    while chunk.is_dir():
        chunk = next(chunk.iterdir())
    chunk.write_bytes(chunk.read_bytes())          # same bytes, new write
    ap.main(["snapshot", str(store), "--out", str(b)])
    assert ap.main(["compare", str(a), str(b)]) == 1
    c = tmp_path / "c.tsv"
    ap.main(["snapshot", str(store), "--out", str(c), "--wells", "A/1", "--fields", "1"])
    rows = c.read_text().splitlines()[1:]
    # field A/1/1: image 0/ and three label 0/ arrays (zarr.json + chunks each); no level 1-4 objects
    assert rows and all("/A/1/1/" in r and "/0/" in r for r in rows)
    assert not any(re_level in r for r in rows for re_level in ("/1/c/", "/4/zarr.json"))


def test_rollback_restores_original(tmp_path):
    store = build_store(tmp_path / "phenotype" / "aligned_4.zarr")
    original = tree(store)
    backup = tmp_path / "bk"
    args = [str(store), "--backup-prefix", str(backup)]
    assert ap.main(["run", *args, "--apply", "--manifest", str(tmp_path / "m.jsonl"), "--wells", "A/1",
                    "--fields", "1,2,3"]) == 0
    assert (store / "A/1/1/4").exists()
    dry = tree(store)
    assert ap.main(["rollback", *args]) == 0            # dry run
    assert tree(store) == dry
    assert ap.main(["rollback", *args, "--apply"]) == 0
    after = tree(store)
    assert set(after) == set(original)                  # arrays 1-4 gone, nothing else
    assert all(after[p][1] == original[p][1] for p in original)   # every byte back
    assert all(after[p] == original[p] for p in original if ap.LEVEL0_RE.match(p))  # level 0 never rewritten


def test_workers_and_filters(tmp_path):
    store = build_store(tmp_path / "phenotype" / "aligned_4.zarr")
    m = tmp_path / "m.jsonl"
    assert ap.main(["run", str(store), "--apply", "--backup-prefix", str(tmp_path / "bk"), "--manifest", str(m),
                    "--workers", "2", "--fields", "2,3"]) == 0
    assert {r["field"] for r in map(json.loads, open(m))} == {"A/1/2", "A/1/3"}
    assert (store / "A/1/2/4").exists() and not (store / "A/1/1/1").exists()
    assert ap.main(["run", str(store), "--plates", "5", "--manifest", str(m)]) == 0   # filtered out: no-op
