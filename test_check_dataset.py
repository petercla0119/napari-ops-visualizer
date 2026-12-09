"""Dataset preflight (check_dataset.py): the input contract as tests.

Clear-cut cases are what BIG1 and TDP-GWS actually look like (2026-11-11 measurements);
edge cases are the ways a new dataset has broken, or could break, the viewer: a 4-D field,
z planes, a cycle / base mismatch, a channel-name count mismatch or color names, labels of
the wrong shape, a merge table with missing columns, foreign tile ids, out-of-range or
transposed i/j, an unsorted huge table, a placement with the wrong tile size or a different
orientation per modality. Unit tests drive the pure checks; the integration tests build a
small but complete synthetic brieflow_output on disk and run the whole preflight, then the
real fixture when testdata/ is present.

Run:
    python -m pytest -q test_check_dataset.py
"""
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import zarr

import check_dataset as cd

HERE = Path(__file__).parent
TESTDATA = HERE / "testdata"


# ── unit: field shape ────────────────────────────────────────────────────────────
def test_field_shape_big1_and_tdp_gws_pass():
    assert cd.check_field_shape((1, 16, 1, 2400, 2400), "uint16", "PHE")[0].level == "PASS"      # BIG1
    assert cd.check_field_shape((1, 8, 1, 3200, 3200), "uint16", "PHE")[0].level == "PASS"        # TDP-GWS
    assert cd.check_field_shape((1, 13, 5, 1480, 1480), "uint16", "SBS")[0].level == "PASS"       # BIG1: 13 cycles
    assert cd.check_field_shape((1, 15, 5, 1480, 1480), "uint16", "SBS")[0].level == "PASS"       # TDP-GWS: 15 cycles


@pytest.mark.parametrize("shape,kind,code", [
    ((16, 2400, 2400), "PHE", "PHE_NDIM"),            # a plain (c, y, x) array
    ((1, 16, 3, 2400, 2400), "PHE", "PHE_Z"),          # z stack kept
    ((1, 13, 4, 1480, 1480), "SBS", "SBS_BASES"),      # 4 bases vs the 5 names
    ((1, 13, 5, 8, 8), "SBS", "SBS_SHAPE"),            # degenerate
])
def test_field_shape_failures(shape, kind, code):
    out = cd.check_field_shape(shape, "uint16", kind)
    assert any(f.level == "FAIL" and f.code == code for f in out), out


def test_field_shape_axes_and_dtype():
    assert cd.check_field_shape((1, 2, 1, 64, 64), "uint16", "PHE", dim_names=["c", "t", "z", "y", "x"])[0].code == "PHE_AXES"
    out = cd.check_field_shape((1, 2, 1, 64, 64), "float32", "PHE")
    assert [f.level for f in out] == ["WARN"] and out[0].code == "PHE_DTYPE"
    assert cd.check_field_shape((1, 13, 4, 1480, 1480), "uint16", "SBS", n_bases=4)[0].level == "PASS"   # SBS_BASE_ORDER with 4 names


# ── unit: channel names ──────────────────────────────────────────────────────────
BIG1 = "pTDP43,HDGFL2-CE,DAPI_r1,PGRN,TGN46,TDP43,DAPI_r2,TOMM20,Tuj1,LAMP1,DAPI_r3,CytoC,PEX14,FUS,DAPI_r4,NCAM1".split(",")
TDP = "MAP2,STMN2_CE,STMN2_FL,TDP43,DAPI,TOMM20,FUS,DAPI_round2".split(",")


def test_channel_labels():
    assert cd.check_channel_labels(BIG1, 16, "profile")[0].level == "PASS"
    assert cd.check_channel_labels(TDP, 8, "metadata")[0].level == "PASS"
    assert cd.check_channel_labels(TDP, 16, "metadata")[0].code == "CH_COUNT"                  # TDP names on a BIG1 store
    assert cd.check_channel_labels([f"c{i}" for i in range(16)], 16, "store")[0].code == "CH_GENERIC"
    assert cd.check_channel_labels([], 16, "store")[0].code == "CH_NO_LABELS"
    big1_from_nd2 = ["Green", "Far Red", "Blue", "Red"] + [f"{c}_round{r}" for r in (2, 3, 4) for c in ("Green", "Far Red", "Blue", "Red")]
    assert cd.check_channel_labels(big1_from_nd2, 16, "metadata")[0].code == "CH_COLOR_NAMES"  # what #53 derives on BIG1


# ── unit: labels ────────────────────────────────────────────────────────────────
def test_labels():
    ok = {"cells": ((2400, 2400), "uint32", 928), "nuclei": ((2400, 2400), "uint32", 928), "identified_cytoplasms": ((2400, 2400), "uint32", 900)}
    assert cd.check_labels(ok, (2400, 2400), "PHE")[0].level == "PASS"
    assert cd.check_labels({}, (2400, 2400), "PHE")[0].code == "PHE_NO_LABELS"
    assert any(f.code == "PHE_LABEL_SHAPE" for f in cd.check_labels({"cells": ((1480, 1480), "uint32", 5)}, (2400, 2400), "PHE"))
    assert any(f.code == "PHE_LABEL_DTYPE" for f in cd.check_labels({"cells": ((64, 64), "float32", 5)}, (64, 64), "PHE"))
    assert any(f.code == "SBS_NO_CELLS_LABEL" for f in cd.check_labels({"nuclei": ((64, 64), "int32", 5)}, (64, 64), "SBS"))
    assert any(f.code == "PHE_LABEL_EMPTY" and f.level == "WARN" for f in cd.check_labels({"cells": ((64, 64), "int32", 0)}, (64, 64), "PHE"))


# ── unit: merge table ───────────────────────────────────────────────────────────
def test_merge_schema_and_ids():
    cols = cd.REQUIRED_MERGE + cd.OPTIONAL_MERGE + ["plate", "well", "nucleus_area"]
    assert cd.check_merge_schema(cols)[0].level == "PASS"
    assert cd.check_merge_schema([c for c in cols if c != "gene_symbol_0"])[0].code == "MERGE_COLS"
    assert any(f.code == "MERGE_OPTIONAL" for f in cd.check_merge_schema(cd.REQUIRED_MERGE))
    out = cd.check_merge_ids([100, 101], ["100", "101", "102"], [41], ["41"])
    assert all(f.level == "PASS" for f in out)
    assert any(f.level == "FAIL" and f.code == "MERGE_TILE_IDS" for f in cd.check_merge_ids([5000], ["0", "1"], [0], ["0"]))   # PLATE mismatch
    assert any(f.level == "WARN" and f.code == "MERGE_SITE_IDS" for f in cd.check_merge_ids([0], ["0"], [0, 999], ["0"]))
    assert cd.check_merge_ids([0], ["0"], [0], None) == [f for f in cd.check_merge_ids([0], ["0"], [0], None) if f.code == "MERGE_TILE_IDS"]   # no SBS store: site check skipped


def test_coords_range():
    df = pd.DataFrame({"i_0": [10.0, 2399.0], "j_0": [5.0, 0.0], "i_1": [3.0, 1479.0], "j_1": [1.0, 2.0]})
    assert all(f.level == "PASS" for f in cd.check_coords(df, (2400, 2400), (1480, 1480)))
    bad = df.assign(i_0=[10.0, 3200.0])                          # TDP-GWS-sized coordinates on a BIG1 tile
    assert any(f.code == "PHE_COORD_RANGE" and f.level == "FAIL" for f in cd.check_coords(bad, (2400, 2400), (1480, 1480)))


def _labels_with_cells(n=6, size=64):
    lab = np.zeros((size, size), dtype=np.int32); cent = []
    for k in range(n):
        r, c = 8 + 9 * k, 40 - 5 * k
        lab[r - 2:r + 3, c - 2:c + 3] = k + 1; cent.append((r, c))
    return lab, np.array(cent, float)


def test_centroid_labels_pass_swapped_and_offset():
    lab, cent = _labels_with_cells()
    ids = np.arange(1, len(cent) + 1)
    assert cd.check_centroid_labels(lab, cent[:, 0], cent[:, 1], ids, "PHE")[0].level == "PASS"
    sw = cd.check_centroid_labels(lab, cent[:, 1], cent[:, 0], ids, "PHE")[0]           # i/j transposed
    assert sw.level == "FAIL" and "transposed" in sw.message
    off = cd.check_centroid_labels(lab, cent[:, 0] + 4, cent[:, 1], ids, "PHE")[0]      # systematic offset off the cells
    assert off.level == "FAIL" and "transposed" not in off.message
    assert cd.check_centroid_labels(lab, cent[:, 0], cent[:, 1], None, "PHE")[0].level == "PASS"   # no cell id column: nonzero label
    assert cd.check_centroid_labels(lab, cent[:2, 0], cent[:2, 1], ids[:2], "PHE")[0].level == "WARN"  # too few to judge


def test_rowgroups():
    assert cd.check_rowgroups_tile_sorted([], 593_334)[0].code == "MERGE_SIZE"                       # TDP-GWS: eager table
    big_sorted = [(k * 250, k * 250 + 249) for k in range(56)]                                        # BIG1 shape
    assert cd.check_rowgroups_tile_sorted(big_sorted, 7_421_546)[0].code == "MERGE_SORTED"
    touching = [(k * 250, k * 250 + 250) for k in range(56)]                                          # a tile straddles each boundary (BIG1 does this)
    assert cd.check_rowgroups_tile_sorted(touching, 7_421_546)[0].code == "MERGE_SORTED"
    assert cd.check_rowgroups_tile_sorted([(0, 14000), (0, 14000)], 7_421_546)[0].code == "MERGE_UNSORTED"
    shuffled = [(k * 250, k * 250 + 249) for k in (3, 0, 5, 1, 4, 2)] * 9                             # ranges repeat: every tile in 9 groups of 54
    assert cd.check_rowgroups_tile_sorted(shuffled, 7_421_546)[0].code == "MERGE_SORTED"              # 9/54 = 17 % of the table per field: acceptable
    assert cd.check_rowgroups_tile_sorted([(0, 14000)] * 3 + [(0, 100)], 7_421_546)[0].code == "MERGE_UNSORTED"
    assert cd.check_rowgroups_tile_sorted([(None, None)], 7_421_546)[0].code == "MERGE_STATS"


# ── unit: placement ─────────────────────────────────────────────────────────────
def _placement_df(ph_dims=(2400, 2400), sbs_dims=(1480, 1480), ph_tiles=(0, 1), sbs_tiles=(0,), sbs_orient=(False, True, 0), ph_px=0.325, sbs_px=1.2085):
    rows = []
    for mod, dims, tiles, px, o in (("phenotype", ph_dims, ph_tiles, ph_px, (False, True, 0)), ("sbs", sbs_dims, sbs_tiles, sbs_px, sbs_orient)):
        for k, t in enumerate(tiles):
            rows.append(dict(modality=mod, tile=t, x_pos=1000.0 * k, y_pos=0.0, dx=0.0, dy=0.0, source="own", pixel_size=px, height=dims[0], width=dims[1],
                             flipud=o[0], fliplr=o[1], rot90=o[2], m00=px, m01=0.0, m10=0.0, m11=px, r2=0.0, r4=0.0, offset_x=0.0, offset_y=0.0))
    return pd.DataFrame(rows)


def test_placement_table():
    assert cd.check_placement_table(_placement_df(), (2400, 2400), (1480, 1480), ["0", "1"], ["0"])[0].level == "PASS"
    per_mod = cd.check_placement_table(_placement_df(sbs_orient=(True, True, 0)), (2400, 2400), (1480, 1480))[0]
    assert per_mod.level == "PASS" and "sbs (True, True, 0)" in per_mod.message                     # orientation may differ per modality
    assert any(f.code == "PLACEMENT_DIMS" for f in cd.check_placement_table(_placement_df(ph_dims=(3200, 3200)), (2400, 2400), (1480, 1480)))  # TDP placement on BIG1
    assert any(f.code == "PLACEMENT_MODALITY" for f in cd.check_placement_table(_placement_df()[lambda d: d.modality == "phenotype"], (2400, 2400), (1480, 1480)))
    assert any(f.code == "PLACEMENT_COVERAGE" for f in cd.check_placement_table(_placement_df(ph_tiles=(0,)), (2400, 2400), (1480, 1480), [str(k) for k in range(10)], ["0"]))
    assert cd.check_placement_table(_placement_df().drop(columns=["r4"]), None, None)[0].code == "PLACEMENT_COLS"


def _um_to_px(place, tile, um):
    """Inverse of placement.tile_pixel_to_um for a placement without radial terms (affine in i, j):
    fit the affine on three probe pixels and invert it. Test helper only."""
    import placement as pl
    probes = np.array([[0.0, 0.0], [0.0, 1.0], [1.0, 0.0]])
    out = pl.tile_pixel_to_um(place, tile, probes)
    A = np.column_stack([out[1] - out[0], out[2] - out[0]])          # columns: d(um)/dj, d(um)/di
    ji = np.linalg.solve(A, (np.asarray(um, float) - out[0]).T).T    # (n, 2) -> (j, i)
    return ji[:, ::-1]


def test_registration_residual():
    import placement as pl
    table = _placement_df(ph_tiles=(0,), sbs_tiles=(0,))
    table.loc[table.modality == "sbs", ["x_pos", "y_pos"]] = 0.0
    P = pl.placement_from_table(table)
    rng = np.random.default_rng(1)
    ij0 = rng.uniform(100, 2300, (50, 2))
    um = pl.tile_pixel_to_um(P["phenotype"], 0, ij0)
    ij1 = _um_to_px(P["sbs"], 0, um)                                            # exact matches by construction
    pairs = pd.DataFrame({"tile": 0, "site": 0, "i_0": ij0[:, 0], "j_0": ij0[:, 1], "i_1": ij1[:, 0], "j_1": ij1[:, 1]})
    assert cd.check_registration(P, pairs)[0].level == "PASS"
    assert cd.check_registration(P, pairs.assign(i_1=pairs.i_1 + 30))[0].level == "FAIL"       # 30 SBS px = 36 um off
    assert cd.check_registration(P, pairs.assign(site=7))[0].level == "WARN"                   # site not in the placement


# ── integration: a complete synthetic brieflow_output ───────────────────────────
def _write_field(path, data, labels=None, index=True, omero_labels=None):
    """One brieflow-style field: <path>/0 array (t,c,z,y,x) plus labels/<name>/0."""
    a = zarr.open_array(f"{path}/0", mode="w", shape=data.shape, dtype=data.dtype, zarr_format=3, dimension_names=["t", "c", "z", "y", "x"])
    a[:] = data
    attrs = {"ome": {"version": "0.5", "multiscales": [{"axes": [{"name": n} for n in "tczyx"], "datasets": [{"path": "0"}]}]}}
    if omero_labels:
        attrs["ome"]["omero"] = {"channels": [{"label": l} for l in omero_labels]}
    g = zarr.open_group(path, mode="a", zarr_format=3); g.attrs.update(attrs)
    for name, lab in (labels or {}).items():
        la = zarr.open_array(f"{path}/labels/{name}/0", mode="w", shape=(1, 1, 1) + lab.shape, dtype=lab.dtype, zarr_format=3)
        la[0, 0, 0] = lab
    if labels and index:
        zarr.open_group(f"{path}/labels", mode="a", zarr_format=3).attrs.update({"ome": {"version": "0.5", "labels": sorted(labels)}})


def build_dataset(root, *, plate="1", phe_tiles=2, sbs_sites=1, n_ch=4, n_cycles=3, n_bases=5, size=64, ssize=48,
                  labels_index=True, with_sbs=True, with_merge=True, with_placement=True, merge_tweak=None, sbs_labels=True):
    """Small, complete brieflow_output: fields + labels, a merge table whose centroids sit on
    the labeled cells, and a placement that maps the matched cells onto each other."""
    import placement as pl
    root = Path(root); row, col = "A", "1"
    phe_lab, cent = _labels_with_cells(5, size)
    rng = np.random.default_rng(0)
    for t in range(phe_tiles):
        img = rng.integers(100, 2000, (1, n_ch, 1, size, size), dtype=np.uint16)
        _write_field(root / "phenotype" / f"aligned_{plate}.zarr" / row / col / str(t), img, {"cells": phe_lab, "nuclei": phe_lab}, labels_index, [f"c{k}" for k in range(n_ch)])
    table = _placement_df((size, size), (ssize, ssize), tuple(range(phe_tiles)), tuple(range(sbs_sites)), ph_px=0.325, sbs_px=1.2085)
    table.loc[table.modality == "sbs", ["x_pos", "y_pos"]] = 0.0
    P = pl.placement_from_table(table)
    rows = []
    for t in range(phe_tiles):
        um = pl.tile_pixel_to_um(P["phenotype"], t, cent)
        ij1 = _um_to_px(P["sbs"], 0, um)
        for k in range(len(cent)):
            rows.append(dict(plate=int(plate), well="A1", tile=t, cell_0=k + 1, i_0=cent[k, 0], j_0=cent[k, 1], site=0, cell_1=10 * t + k + 1,
                             i_1=ij1[k, 0], j_1=ij1[k, 1], distance=0.5, cell_barcode_0="ACGT", gene_symbol_0="GENE", cell_barcode_1=None,
                             gene_symbol_1=None, mapped_single_gene=True))
    merge = pd.DataFrame(rows)
    if with_sbs:
        slab = np.zeros((ssize, ssize), dtype=np.uint32)
        for t in range(phe_tiles):
            g = merge[merge.tile == t]
            for _, r in g.iterrows():
                i, j = int(round(r.i_1)), int(round(r.j_1))
                if 0 <= i < ssize and 0 <= j < ssize:
                    slab[max(i - 1, 0):i + 2, max(j - 1, 0):j + 2] = int(r.cell_1)
        for s in range(sbs_sites):
            simg = rng.integers(100, 2000, (1, n_cycles, n_bases, ssize, ssize), dtype=np.uint16)
            _write_field(root / "sbs" / f"aligned_{plate}.zarr" / row / col / str(s), simg, {"cells": slab, "nuclei": slab} if sbs_labels else None, labels_index)
    if merge_tweak:
        merge = merge_tweak(merge)
    mdir = root / "merge" / "parquets" / plate / row / col; mdir.mkdir(parents=True, exist_ok=True)
    if with_merge:
        merge.to_parquet(mdir / "merge_final.parquet", index=False)
    if with_placement:
        table.to_parquet(mdir / "positions_placement.parquet", index=False)
    return dict(base=str(root), plate=plate, well="A/1", phe_zarr=str(root / "phenotype" / f"aligned_{plate}.zarr"),
                sbs_zarr=str(root / "sbs" / f"aligned_{plate}.zarr"), merge_parquet=str(mdir / "merge_final.parquet"),
                placement_parquet=str(mdir / "positions_placement.parquet"), phe_channel_labels=[f"M{k}" for k in range(n_ch)])


def test_integration_complete_dataset_passes(tmp_path):
    rep = cd.run_checks(**build_dataset(tmp_path))
    assert rep.ok, str(rep)
    assert not rep.codes("WARN"), str(rep)
    for code in ("PHE_SHAPE", "SBS_SHAPE", "CH_LABELS", "PHE_LABELS", "SBS_LABELS", "PHE_CENTROID_LABEL", "SBS_CENTROID_LABEL", "MERGE_TILE_IDS", "PLACEMENT", "REGISTRATION"):
        assert code in rep.codes("PASS"), (code, str(rep))


def test_integration_labels_without_group_index_still_pass(tmp_path):       # the TDP-GWS layout (issue #1)
    rep = cd.run_checks(**build_dataset(tmp_path, labels_index=False))
    assert rep.ok and "PHE_LABELS" in rep.codes("PASS"), str(rep)


def test_integration_degrades_without_sbs_merge_or_placement(tmp_path):
    rep = cd.run_checks(**build_dataset(tmp_path, with_sbs=False, with_merge=False, with_placement=False))
    assert rep.ok, str(rep)
    assert {"SBS_STORE", "MERGE_MISSING", "PLACEMENT_MISSING"} <= set(rep.codes("WARN")), str(rep)


def test_integration_sbs_without_labels_warns(tmp_path):
    rep = cd.run_checks(**build_dataset(tmp_path, sbs_labels=False))
    assert rep.ok and "SBS_NO_LABELS" in rep.codes("WARN"), str(rep)


def test_integration_wrong_channel_names_fail(tmp_path):
    env = build_dataset(tmp_path); env["phe_channel_labels"] = TDP                   # 8 names on a 4-channel store
    rep = cd.run_checks(**env)
    assert not rep.ok and "CH_COUNT" in rep.codes("FAIL"), str(rep)


def test_integration_store_channel_names_fallback_warns(tmp_path):
    env = build_dataset(tmp_path); env["phe_channel_labels"] = []
    rep = cd.run_checks(**env)
    assert "CH_GENERIC" in rep.codes("WARN"), str(rep)


def test_integration_transposed_merge_coordinates_fail(tmp_path):
    env = build_dataset(tmp_path, merge_tweak=lambda m: m.assign(i_0=m.j_0, j_0=m.i_0))
    rep = cd.run_checks(**env)
    f = [x for x in rep.findings if x.code == "PHE_CENTROID_LABEL"][0]
    assert f.level == "FAIL" and "transposed" in f.message, str(rep)


def test_integration_merge_from_another_plate_fails(tmp_path):
    env = build_dataset(tmp_path, merge_tweak=lambda m: m.assign(tile=m.tile + 500))
    rep = cd.run_checks(**env, tile=500)
    assert "MERGE_TILE_IDS" in rep.codes("FAIL"), str(rep)


def test_integration_missing_merge_column_fails(tmp_path):
    env = build_dataset(tmp_path, merge_tweak=lambda m: m.drop(columns=["gene_symbol_0"]))
    rep = cd.run_checks(**env)
    assert "MERGE_COLS" in rep.codes("FAIL"), str(rep)


def test_integration_sbs_base_count_mismatch_fails(tmp_path):
    env = build_dataset(tmp_path, n_bases=4)
    assert "SBS_BASES" in cd.run_checks(**env).codes("FAIL")
    assert cd.run_checks(**env, sbs_bases=["DAPI", "G", "T", "A"]).ok                    # SBS_BASE_ORDER set to match


def test_integration_four_d_phenotype_field_fails(tmp_path):
    env = build_dataset(tmp_path)
    p = Path(env["phe_zarr"]) / "A" / "1" / "0" / "0"
    data = zarr.open_array(str(p), mode="r")[:]
    import shutil; shutil.rmtree(p)
    a = zarr.open_array(str(p), mode="w", shape=data.shape[1:], dtype=data.dtype, zarr_format=3); a[:] = data[0]
    assert "PHE_NDIM" in cd.run_checks(**env).codes("FAIL")


def test_integration_placement_of_other_dataset_fails(tmp_path):
    env = build_dataset(tmp_path)
    _placement_df(ph_dims=(3200, 3200)).to_parquet(env["placement_parquet"], index=False)   # TDP-GWS tile size on this store
    assert "PLACEMENT_DIMS" in cd.run_checks(**env).codes("FAIL")


def test_env_paths_follow_the_viewer(monkeypatch):
    monkeypatch.setenv("BRIEFLOW_OUTPUT", "gs://bucket/run/brieflow_output/"); monkeypatch.delenv("PLATE", raising=False); monkeypatch.setenv("WELL", "B/3")
    for k in ("PHE_ZARR", "SBS_ZARR", "MERGE_PARQUET", "PLACEMENT_PARQUET", "PHE_CHANNEL_LABELS", "SBS_BASE_ORDER"):
        monkeypatch.delenv(k, raising=False)
    p = cd._env_paths()
    assert p["plate"] == "4" and p["phe_zarr"] == "gs://bucket/run/brieflow_output/phenotype/aligned_4.zarr"     # gs:// keeps its double slash
    assert p["merge_parquet"].endswith("/merge/parquets/4/B/3/merge_final.parquet") and p["sbs_bases"] is None
    monkeypatch.setenv("BRIEFLOW_OUTPUT", "/data/x"); monkeypatch.setenv("PHE_CHANNEL_LABELS", "A, B,,C")
    p = cd._env_paths(); assert p["plate"] == "1" and p["phe_channel_labels"] == ["A", "B", "C"]


@pytest.mark.skipif(not (TESTDATA / "phenotype").exists(), reason="real BIG1 fixture (testdata/) not present")
def test_real_big1_fixture():
    rep = cd.run_checks(base=str(TESTDATA), plate="1", well="A/1", phe_zarr=str(TESTDATA / "phenotype/aligned_1.zarr"), sbs_zarr=str(TESTDATA / "sbs/aligned_1.zarr"),
                        merge_parquet=str(TESTDATA / "merge/parquets/1/A/1/merge_final.parquet"), placement_parquet=None, phe_channel_labels=BIG1, tile=0)
    assert rep.ok, str(rep)
    assert "PHE_SHAPE" in rep.codes("PASS") and "SBS_SHAPE" in rep.codes("PASS") and "CH_LABELS" in rep.codes("PASS"), str(rep)
    assert "MERGE_MISSING" in rep.codes("WARN")          # the fixture ships images only


def test_env_paths_require_brieflow_output(monkeypatch):
    monkeypatch.delenv("BRIEFLOW_OUTPUT", raising=False)
    with pytest.raises(SystemExit, match="BRIEFLOW_OUTPUT is not set"):
        cd._env_paths()
