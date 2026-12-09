"""Preflight: does a brieflow_output dataset meet the viewer's input contract?

Run it before pointing a container at a new dataset. It reads the same environment the
viewer reads (BRIEFLOW_OUTPUT, PLATE, WELL, PHE_CHANNEL_LABELS, SBS_BASE_ORDER, and the
per-file overrides), opens one phenotype tile, one SBS site and the merge table, and reports
one line per check: PASS, WARN (the viewer degrades, as documented in chapter 1) or FAIL
(something will be wrong or empty). Exit status 1 on any FAIL.

    set -a; . ~/.config/napari-ops/datasets/big1.env; set +a; python3 check_dataset.py   # a profile's values
    python3 check_dataset.py --tile 100 --sample 2000     # a tile with matches; cells to sample

Needs numpy, pandas, pyarrow, zarr, fsspec (gcsfs for gs://) and placement.py; not napari or
ngio, so it also runs on the launch host. The checks are pure functions over small values so
test_check_dataset.py can drive them on synthetic stores.

Lessons behind each check (2026-11-11, BIG1 vs TDP-GWS):
- a store may or may not carry plate / well metadata and the labels group index
- the channel count varies (8 vs 16) and names can be color names from the ND2 filenames
- SBS fields are (cycle, base, y, x) with 13 or 15 cycles and 5 bases
- merge tables range from 11 GB to 435 GB; per-tile reads stay fast only when the row groups
  are tile-sorted; i/j are (row, col) and must land on the matching cell label
- a placement may be absent (SBS unregistered) or carry a different orientation per modality
"""
import argparse
import json
import os
import re
import sys
from dataclasses import dataclass, field

import numpy as np
import pandas as pd

REQUIRED_MERGE = ["tile", "site", "i_0", "j_0", "i_1", "j_1", "cell_barcode_0", "gene_symbol_0", "distance"]
OPTIONAL_MERGE = ["cell_0", "cell_1", "cell_barcode_1", "gene_symbol_1", "mapped_single_gene"]
PLACEMENT_COLS = ["modality", "tile", "x_pos", "y_pos", "dx", "dy", "source", "pixel_size", "height", "width",
                  "flipud", "fliplr", "rot90", "m00", "m01", "m10", "m11", "r2", "r4", "offset_x", "offset_y"]
COLOR_NAMES = {"green", "red", "blue", "far red", "farred", "cy3", "cy5", "cy7", "fitc", "dapi", "tritc", "texas red"}
DEFAULT_BASES = ["DAPI", "G", "T", "A", "C"]
EAGER_ROWS = 2_000_000          # = sync_viewer.WELL_TABLE_EAGER_ROWS


@dataclass
class Finding:
    level: str      # PASS | WARN | FAIL
    code: str
    message: str

    def __str__(self):
        return f"{self.level:4s} {self.code:<22s} {self.message}"


@dataclass
class Report:
    findings: list = field(default_factory=list)

    def add(self, level, code, message):
        self.findings.append(Finding(level, code, message))

    def extend(self, items):
        self.findings.extend(items)

    @property
    def ok(self):
        return not any(f.level == "FAIL" for f in self.findings)

    def codes(self, level=None):
        return [f.code for f in self.findings if level is None or f.level == level]

    def __str__(self):
        n = {lv: sum(f.level == lv for f in self.findings) for lv in ("PASS", "WARN", "FAIL")}
        return "\n".join(str(f) for f in self.findings) + f"\n{n['PASS']} pass, {n['WARN']} warn, {n['FAIL']} fail -> {'OK' if self.ok else 'NOT OK'}"


# ── pure checks ────────────────────────────────────────────────────────────────
def check_field_shape(shape, dtype, kind, n_bases=5, dim_names=None):
    """One field array: (t, c, z, y, x); PHE needs z == 1, SBS needs z == number of bases."""
    out, shape = [], tuple(int(n) for n in shape)
    if len(shape) != 5:
        return [Finding("FAIL", f"{kind}_NDIM", f"{kind} field is {len(shape)}-D {shape}; the viewer indexes (t, c, z, y, x)")]
    if dim_names and list(dim_names) != ["t", "c", "z", "y", "x"]:
        out.append(Finding("FAIL", f"{kind}_AXES", f"{kind} dimension_names {list(dim_names)}; expected t, c, z, y, x"))
    t, c, z, y, x = shape
    if kind == "PHE" and z != 1:
        out.append(Finding("FAIL", "PHE_Z", f"phenotype field has z = {z}; the viewer shows z index 0 only"))
    if kind == "SBS" and z != n_bases:
        out.append(Finding("FAIL", "SBS_BASES", f"SBS field has {z} bases on the z axis but SBS_BASE_ORDER names {n_bases}"))
    if kind == "SBS" and c < 2:
        out.append(Finding("WARN", "SBS_CYCLES", f"SBS field has {c} cycle(s) on the c axis"))
    if c < 1 or y < 16 or x < 16:
        out.append(Finding("FAIL", f"{kind}_SHAPE", f"{kind} field shape {shape} is degenerate"))
    if str(dtype) != "uint16":
        out.append(Finding("WARN", f"{kind}_DTYPE", f"{kind} field dtype {dtype}; brieflow writes uint16 (contrast window still measured)"))
    if not out:
        out.append(Finding("PASS", f"{kind}_SHAPE", f"{kind} field {shape} {dtype}" + (f", {c} cycles x {z} bases" if kind == "SBS" else f", {c} channels")))
    return out


def check_channel_labels(labels, n_channels, source):
    """Picker names vs the c axis: a count mismatch mislabels every channel."""
    labels = list(labels or [])
    if not labels:
        return [Finding("WARN", "CH_NO_LABELS", f"no channel names ({source}); the picker shows c0..c{n_channels - 1}")]
    if len(labels) != n_channels:
        return [Finding("FAIL", "CH_COUNT", f"{len(labels)} channel names from {source} but the field has {n_channels} channels: {labels}")]
    if all(re.fullmatch(r"c\d+", l) for l in labels):
        return [Finding("WARN", "CH_GENERIC", f"channel names are generic ({labels[:3]}...); set PHE_CHANNEL_LABELS")]
    color = [l for l in labels if re.sub(r"_round\d+$", "", l).strip().lower() in COLOR_NAMES and l.upper() != "DAPI"]
    if len(color) >= max(2, n_channels // 2):
        return [Finding("WARN", "CH_COLOR_NAMES", f"channel names look like acquisition colors, not markers ({color[:4]}...): set PHE_CHANNEL_LABELS from the run's config")]
    return [Finding("PASS", "CH_LABELS", f"{n_channels} channel names from {source}: {labels}")]


def check_labels(label_info, image_yx, kind):
    """`label_info` = {name: (shape, dtype, max)} for the label arrays found under a field."""
    if not label_info:
        return [Finding("WARN", f"{kind}_NO_LABELS", f"no label arrays under the {kind} field; masks and hover identity unavailable")]
    out = []
    for name, (shape, dtype, mx) in label_info.items():
        yx = tuple(int(n) for n in shape[-2:])
        if yx != tuple(image_yx):
            out.append(Finding("FAIL", f"{kind}_LABEL_SHAPE", f"{kind} label '{name}' is {yx} but the image is {tuple(image_yx)}"))
        if not np.issubdtype(np.dtype(dtype), np.integer):
            out.append(Finding("FAIL", f"{kind}_LABEL_DTYPE", f"{kind} label '{name}' dtype {dtype} is not integer"))
        if mx == 0:
            out.append(Finding("WARN", f"{kind}_LABEL_EMPTY", f"{kind} label '{name}' has no objects on this field"))
    if "cells" not in label_info:
        out.append(Finding("WARN", f"{kind}_NO_CELLS_LABEL", f"{kind} labels {sorted(label_info)} have no 'cells'; hover identity needs it"))
    if not out:
        out.append(Finding("PASS", f"{kind}_LABELS", f"{kind} labels {sorted(label_info)}: shapes and dtypes match the image"))
    return out


def check_merge_schema(columns):
    missing = [c for c in REQUIRED_MERGE if c not in columns]
    if missing:
        return [Finding("FAIL", "MERGE_COLS", f"merge table lacks {missing}")]
    out = [Finding("PASS", "MERGE_COLS", f"merge table has the {len(REQUIRED_MERGE)} columns the viewer reads")]
    opt = [c for c in OPTIONAL_MERGE if c not in columns]
    if opt:
        out.append(Finding("WARN", "MERGE_OPTIONAL", f"merge table lacks optional {opt} (identity labels / secondary call)"))
    return out


def check_merge_ids(table_tiles, phe_fields, table_sites, sbs_fields):
    """Tile / site ids in the table must be fields of the stores; the join is by id."""
    out = []
    for what, ids, fields in (("tile", table_tiles, phe_fields), ("site", table_sites, sbs_fields)):
        if fields is None:
            continue
        ids, fields = set(int(i) for i in ids), set(int(f) for f in fields)
        if not ids:
            out.append(Finding("WARN", f"MERGE_NO_{what.upper()}S", f"no {what} ids in the sampled merge rows"))
        elif not ids & fields:
            out.append(Finding("FAIL", f"MERGE_{what.upper()}_IDS", f"none of the {len(ids)} {what} ids in the merge table is a field of the store (PLATE mismatch?)"))
        elif ids - fields:
            out.append(Finding("WARN", f"MERGE_{what.upper()}_IDS", f"{len(ids - fields)} {what} ids in the merge table have no field in the store (e.g. {sorted(ids - fields)[:3]})"))
        else:
            out.append(Finding("PASS", f"MERGE_{what.upper()}_IDS", f"all {len(ids)} {what} ids in the sample are fields of the store"))
    return out


def check_coords(df, phe_dims, sbs_dims):
    out = []
    for i_col, j_col, dims, kind in (("i_0", "j_0", phe_dims, "PHE"), ("i_1", "j_1", sbs_dims, "SBS")):
        if dims is None or i_col not in df:
            continue
        i, j = df[i_col].to_numpy(float), df[j_col].to_numpy(float)
        bad = np.mean((i < 0) | (i >= dims[0]) | (j < 0) | (j >= dims[1]))
        if bad > 0.01:
            out.append(Finding("FAIL", f"{kind}_COORD_RANGE", f"{bad:.1%} of {kind} centroids fall outside the {dims} tile (unit or axis mismatch)"))
        else:
            out.append(Finding("PASS", f"{kind}_COORD_RANGE", f"{kind} centroids within {dims}"))
    return out


def check_centroid_labels(labels2d, i, j, cell_ids, kind):
    """(i, j) = (row, col) must land on the cell whose id the table names; the swapped
    control catches an i/j transpose."""
    labels2d = np.asarray(labels2d)
    i, j = np.round(np.asarray(i, float)).astype(int), np.round(np.asarray(j, float)).astype(int)
    h, w = labels2d.shape
    inside = (i >= 0) & (i < h) & (j >= 0) & (j < w)
    if inside.sum() < 5:
        return [Finding("WARN", f"{kind}_CENTROID_LABEL", f"too few {kind} centroids inside the field to check ({inside.sum()})")]
    ids = np.asarray(cell_ids)[inside] if cell_ids is not None else None
    hit = labels2d[i[inside], j[inside]]
    ok = np.mean(hit == ids) if ids is not None else np.mean(hit > 0)
    sw_inside = (j >= 0) & (j < h) & (i >= 0) & (i < w)
    swapped = np.mean(labels2d[j[sw_inside], i[sw_inside]] == (np.asarray(cell_ids)[sw_inside] if ids is not None else 0)) if sw_inside.sum() >= 5 and ids is not None else 0.0
    what = "label == cell id" if ids is not None else "nonzero label"
    if ok < 0.5:
        hint = "; the swapped (j, i) control scores higher: i/j are transposed" if swapped > ok else ""
        return [Finding("FAIL", f"{kind}_CENTROID_LABEL", f"only {ok:.1%} of {kind} centroids land on their cell ({what}){hint}")]
    if ok < 0.95:
        return [Finding("WARN", f"{kind}_CENTROID_LABEL", f"{ok:.1%} of {kind} centroids land on their cell ({what}); expected ~100 %")]
    return [Finding("PASS", f"{kind}_CENTROID_LABEL", f"{ok:.1%} of {inside.sum()} {kind} centroids land on their cell ({what})")]


def check_rowgroups_tile_sorted(tile_min_max, n_rows):
    """Per-row-group (min, max) of `tile`. Above EAGER_ROWS the viewer reads one tile at a
    time with pushdown, which skips a row group only when its tile statistics exclude the
    tile; the cost per field is the share of row groups whose range covers a tile. BIG1
    (56 groups, each a tile range, neighbors touching) reads 1-2 groups per tile."""
    if n_rows <= EAGER_ROWS:
        return [Finding("PASS", "MERGE_SIZE", f"merge table has {n_rows:,} rows; read once into memory")]
    if not tile_min_max or any(m is None for mm in tile_min_max for m in mm):
        return [Finding("WARN", "MERGE_STATS", f"merge table has {n_rows:,} rows and no tile statistics per row group; every field read scans the table")]
    lo = np.array([m[0] for m in tile_min_max], float); hi = np.array([m[1] for m in tile_min_max], float)
    probes = np.unique(np.concatenate([lo, hi, (lo + hi) / 2]))
    share = float(np.mean([(np.sum((lo <= t) & (t <= hi))) / len(lo) for t in probes]))
    if share > 0.25:
        return [Finding("WARN", "MERGE_UNSORTED", f"merge table has {n_rows:,} rows in {len(lo)} row groups whose tile ranges overlap: a field read touches {share:.0%} of the table")]
    return [Finding("PASS", "MERGE_SORTED", f"merge table has {n_rows:,} rows in {len(lo)} tile-sorted row groups; a field read touches {share:.0%} of them")]


def check_placement_table(df, phe_dims, sbs_dims, phe_fields=None, sbs_fields=None):
    out = []
    missing = [c for c in PLACEMENT_COLS if c not in df.columns]
    if missing:
        return [Finding("FAIL", "PLACEMENT_COLS", f"positions_placement lacks {missing}")]
    for mod, dims, fields in (("phenotype", phe_dims, phe_fields), ("sbs", sbs_dims, sbs_fields)):
        rows = df[df["modality"] == mod]
        if rows.empty:
            out.append(Finding("FAIL", "PLACEMENT_MODALITY", f"positions_placement has no '{mod}' rows"))
            continue
        hw = (int(rows["height"].iloc[0]), int(rows["width"].iloc[0]))
        if dims is not None and hw != tuple(dims):
            out.append(Finding("FAIL", "PLACEMENT_DIMS", f"{mod} placement tile size {hw} differs from the image {tuple(dims)}"))
        if not (rows["pixel_size"] > 0).all():
            out.append(Finding("FAIL", "PLACEMENT_PIXEL", f"{mod} placement pixel_size must be positive"))
        if fields is not None:
            cover = len(set(rows["tile"].astype(int)) & set(int(f) for f in fields)) / max(len(fields), 1)
            if cover < 0.5:
                out.append(Finding("WARN", "PLACEMENT_COVERAGE", f"{mod} placement covers {cover:.0%} of the fields; uncovered fields show SBS unregistered"))
    if not out:
        o = {m: (bool(r["flipud"]), bool(r["fliplr"]), int(r["rot90"])) for m in ("phenotype", "sbs") for r in [df[df.modality == m].iloc[0]]}
        out.append(Finding("PASS", "PLACEMENT", f"positions_placement: both modalities, orientation phenotype {o['phenotype']} / sbs {o['sbs']}"))
    return out


def check_registration(placement, pairs, phe_pixel_size=None):
    """Matched cells mapped through the placement must coincide (um)."""
    import placement as _pl
    res = []
    for (t, s), g in pairs.groupby(["tile", "site"]):
        try:
            um0 = _pl.tile_pixel_to_um(placement["phenotype"], int(t), g[["i_0", "j_0"]].to_numpy(float))
            um1 = _pl.tile_pixel_to_um(placement["sbs"], int(s), g[["i_1", "j_1"]].to_numpy(float))
        except KeyError:
            continue
        res.append(np.hypot(*(um0 - um1).T))
    if not res:
        return [Finding("WARN", "REGISTRATION", "no matched pair of the sample has both its tile and site in the placement")]
    r = np.concatenate(res); med = float(np.median(r))
    if med > 20:
        return [Finding("FAIL", "REGISTRATION", f"matched cells land {med:.1f} um apart through the placement (median); orientation or plate mismatch")]
    if med > 5:
        return [Finding("WARN", "REGISTRATION", f"matched cells land {med:.1f} um apart through the placement (median)")]
    return [Finding("PASS", "REGISTRATION", f"matched cells land {med:.2f} um apart through the placement (median of {len(r)})")]


# ── data access (fsspec + zarr; no ngio / napari) ──────────────────────────────
def _fs(url):
    import fsspec
    so = {"token": "cloud"} if str(url).startswith("gs://") else {}
    return fsspec.core.url_to_fs(str(url), **so)


def _leaf(p):
    return str(p).rstrip("/").split("/")[-1]


def list_fields(zarr_url, row, col):
    fs, root = _fs(f"{str(zarr_url).rstrip('/')}/{row}/{col}")
    if not fs.exists(root):
        return None
    return sorted((n for p in fs.ls(root) if (n := _leaf(p)).isdigit()), key=int)


def read_json(url):
    try:
        fs, path = _fs(url)
        with fs.open(path) as f:
            return json.load(f)
    except Exception:
        return {}


def open_array(url):
    import zarr
    kw = {"storage_options": {"token": "cloud"}} if str(url).startswith("gs://") else {}
    return zarr.open_array(str(url), mode="r", **kw)


def label_info(field_url):
    """{name: (shape, dtype, max)} of the label arrays under <field>/labels, with the
    group index or without it (both layouts exist)."""
    fs, root = _fs(f"{field_url}/labels")
    if not fs.exists(root):
        return {}, {}
    names = sorted(n for p in fs.ls(root) if not (n := _leaf(p)).startswith(".") and n != "zarr.json")
    info, arrays = {}, {}
    for n in names:
        for target in (f"{field_url}/labels/{n}/0", f"{field_url}/labels/{n}"):
            try:
                a = open_array(target)
                data = np.asarray(a[:]).squeeze()
                while data.ndim > 2:
                    data = data[0]
                info[n] = (data.shape, str(a.dtype), int(data.max()) if data.size else 0)
                arrays[n] = data
                break
            except Exception:
                continue
    return info, arrays


def run_checks(base, plate, well, phe_zarr, sbs_zarr, merge_parquet, placement_parquet=None,
               phe_channel_labels=None, sbs_bases=None, tile=None, sample=2000):
    """Open the dataset like the viewer does and run every check. Returns a Report."""
    import pyarrow.dataset as ds
    import pyarrow.parquet as pq
    rep = Report()
    row, col = str(well).split("/")
    sbs_bases = sbs_bases or DEFAULT_BASES

    phe_fields = list_fields(phe_zarr, row, col)
    if not phe_fields:
        rep.add("FAIL", "PHE_STORE", f"no numeric field folders under {phe_zarr}/{row}/{col}")
        return rep
    rep.add("PASS", "PHE_STORE", f"{len(phe_fields)} phenotype fields under {phe_zarr}/{row}/{col}")
    sbs_fields = list_fields(sbs_zarr, row, col) if sbs_zarr else None
    if sbs_fields:
        rep.add("PASS", "SBS_STORE", f"{len(sbs_fields)} SBS fields under {sbs_zarr}/{row}/{col}")
    else:
        rep.add("WARN", "SBS_STORE", f"no SBS fields under {sbs_zarr}; Show SBS will be empty")

    # merge table: schema, size, a tile with matches
    df, columns, n_rows = None, [], 0
    try:
        pf = pq.ParquetFile(_fs(merge_parquet)[0].open(_fs(merge_parquet)[1], "rb"))
        columns, n_rows = pf.schema_arrow.names, pf.metadata.num_rows
        rep.extend(check_merge_schema(columns))
        ci = {n: k for k, n in enumerate(columns)}
        stats = []
        if "tile" in ci:
            for g in range(pf.metadata.num_row_groups):
                st = pf.metadata.row_group(g).column(ci["tile"]).statistics
                stats.append((st.min, st.max) if st is not None and st.has_min_max else (None, None))
        rep.extend(check_rowgroups_tile_sorted(stats, n_rows))
    except Exception as e:
        rep.add("WARN", "MERGE_MISSING", f"merge table unreadable at {merge_parquet} ({e}); gene overlays and hover identity will be empty")
    if columns and not [c for c in REQUIRED_MERGE if c not in columns]:
        cols = [c for c in REQUIRED_MERGE + OPTIONAL_MERGE if c in columns]
        if tile is None:
            head = ds.dataset(str(merge_parquet)).head(200_000, columns=["tile"]).to_pandas()["tile"]
            tile = int(head.value_counts().idxmax()) if len(head) else None
        if tile is not None:
            df = ds.dataset(str(merge_parquet)).to_table(filter=(ds.field("tile") == int(tile)), columns=cols).to_pandas()
            if df.empty:
                rep.add("WARN", "MERGE_TILE_EMPTY", f"tile {tile} has no rows in the merge table (try --tile with a matched tile)")
                df = None
            else:
                rep.add("PASS", "MERGE_TILE", f"tile {tile}: {len(df):,} matched cells, sites {sorted(df['site'].unique().tolist())[:5]}")
    if df is not None:
        rep.extend(check_merge_ids(df["tile"].unique(), phe_fields, df["site"].unique(), sbs_fields))
    if tile is None or str(tile) not in phe_fields:
        if tile is not None:
            rep.add("WARN", "TILE_NOT_A_FIELD", f"tile {tile} is not a field of the store; opening field {phe_fields[0]} for the image checks")
            df = None
        tile = int(phe_fields[0])

    # phenotype field
    field_url = f"{str(phe_zarr).rstrip('/')}/{row}/{col}/{tile}"
    try:
        arr = open_array(f"{field_url}/0")
    except Exception as e:
        rep.add("FAIL", "PHE_FIELD", f"cannot open {field_url}/0 ({e})")
        return rep
    dim_names = read_json(f"{field_url}/0/zarr.json").get("dimension_names")
    rep.extend(check_field_shape(arr.shape, arr.dtype, "PHE", dim_names=dim_names))
    phe_dims = tuple(int(n) for n in arr.shape[-2:]) if len(arr.shape) >= 2 else None
    n_ch = int(arr.shape[1]) if len(arr.shape) == 5 else 0
    labels_src = "PHE_CHANNEL_LABELS" if phe_channel_labels else "store"
    if not phe_channel_labels:
        ome = (read_json(f"{field_url}/zarr.json").get("attributes", {}) or {}).get("ome", {}) or {}
        phe_channel_labels = [c.get("label", f"c{k}") for k, c in enumerate((ome.get("omero", {}) or {}).get("channels", []) or [])]
    rep.extend(check_channel_labels(phe_channel_labels, n_ch, labels_src))
    info, arrays = label_info(field_url)
    rep.extend(check_labels(info, phe_dims, "PHE"))
    if df is not None and "cells" in arrays:
        rep.extend(check_centroid_labels(arrays["cells"], df["i_0"], df["j_0"], df["cell_0"] if "cell_0" in df else None, "PHE"))

    # SBS field: the site the merge table pairs with this tile, else the same index
    sbs_dims = None
    if sbs_fields:
        site = int(df["site"].value_counts().idxmax()) if df is not None else int(sbs_fields[0])
        site_url = f"{str(sbs_zarr).rstrip('/')}/{row}/{col}/{site}"
        try:
            sarr = open_array(f"{site_url}/0")
            rep.extend(check_field_shape(sarr.shape, sarr.dtype, "SBS", n_bases=len(sbs_bases), dim_names=read_json(f"{site_url}/0/zarr.json").get("dimension_names")))
            sbs_dims = tuple(int(n) for n in sarr.shape[-2:])
            sinfo, sarrays = label_info(site_url)
            rep.extend(check_labels(sinfo, sbs_dims, "SBS"))
            if df is not None and "cells" in sarrays:
                g = df[df["site"] == site]
                rep.extend(check_centroid_labels(sarrays["cells"], g["i_1"], g["j_1"], g["cell_1"] if "cell_1" in g else None, "SBS"))
        except Exception as e:
            rep.add("FAIL", "SBS_FIELD", f"cannot open {site_url}/0 ({e})")
    if df is not None:
        rep.extend(check_coords(df, phe_dims, sbs_dims))

    # placement (optional)
    if placement_parquet:
        try:
            fs, path = _fs(placement_parquet)
            if fs.exists(path):
                import placement as _pl
                table = pd.read_parquet(fs.open(path, "rb"))
                rep.extend(check_placement_table(table, phe_dims, sbs_dims, phe_fields, sbs_fields))
                if df is not None and not [f for f in rep.findings if f.code.startswith("PLACEMENT") and f.level == "FAIL"]:
                    rep.extend(check_registration(_pl.placement_from_table(table), df.head(sample)))
            else:
                rep.add("WARN", "PLACEMENT_MISSING", "no positions_placement.parquet: SBS sites are shown unregistered, no Whole-well mode")
        except Exception as e:
            rep.add("FAIL", "PLACEMENT_READ", f"positions_placement unreadable ({e})")
    return rep


def _env_paths():
    """The same derivation as sync_viewer's startup block, without importing napari."""
    base = os.environ.get("BRIEFLOW_OUTPUT", "").rstrip("/")
    if not base:
        raise SystemExit("BRIEFLOW_OUTPUT is not set: point it at a brieflow_output directory or gs:// path")
    gcs = base.startswith("gs://")
    plate = os.environ.get("PLATE") or ("4" if gcs else "1")
    well = os.environ.get("WELL", "A/1"); row, col = well.split("/")
    j = (lambda *p: "/".join(p))
    return dict(base=base, plate=plate, well=well,
                phe_zarr=os.environ.get("PHE_ZARR", j(base, "phenotype", f"aligned_{plate}.zarr")),
                sbs_zarr=os.environ.get("SBS_ZARR", j(base, "sbs", f"aligned_{plate}.zarr")),
                merge_parquet=os.environ.get("MERGE_PARQUET", j(base, "merge", "parquets", plate, row, col, "merge_final.parquet")),
                placement_parquet=os.environ.get("PLACEMENT_PARQUET", j(base, "merge", "parquets", plate, row, col, "positions_placement.parquet")),
                phe_channel_labels=[v.strip() for v in os.environ.get("PHE_CHANNEL_LABELS", "").split(",") if v.strip()],
                sbs_bases=[v.strip() for v in os.environ.get("SBS_BASE_ORDER", "").split(",") if v.strip()] or None)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--tile", type=int, default=None, help="phenotype tile to open (default: the most matched tile in the first merge rows)")
    ap.add_argument("--sample", type=int, default=2000, help="matched cells to map through the placement")
    a = ap.parse_args(argv)
    p = _env_paths()
    print(f"dataset: {p['base']}  plate {p['plate']}  well {p['well']}")
    rep = run_checks(**p, tile=a.tile, sample=a.sample)
    print(rep)
    return 0 if rep.ok else 1


if __name__ == "__main__":
    sys.exit(main())
