#!/usr/bin/env python3
"""Add OME-Zarr pyramid levels 1-4 to single-level brieflow aligned fields, in place.

Issue #198. brieflow's align/segment steps write one resolution level per field
(`<store>/<row>/<col>/<field>/0` plus `labels/<name>/0`). This tool writes levels
1-4 beside level 0 and then extends each group's OME `multiscales`. Level 0 is
only ever opened read-only; nothing under `<group>/0/` is written or deleted.

Per group (the field image group and each label group):
  - x2 coarsening on Y/X only, ceil size (3200 -> 1600 -> 800 -> 400 -> 200,
    1480 -> 740 -> 370 -> 185 -> 93); every other axis unchanged
  - images: Gaussian (skimage `pyramid_reduce`, the per-level math of
    ome_zarr `Scaler(method="gaussian")`), applied per YX plane
  - labels: nearest (the index pattern of ome_zarr `Scaler.nearest` /
    skimage `resize(order=0)`); output values are a subset of level 0
  - array metadata (dtype, codecs, fill value, dimension names, chunk key
    encoding) copied from that group's own level 0; chunks min(level0, size)
  - arrays 1-4 first, group `zarr.json` LAST, so a reader never sees metadata
    pointing at a missing level
  - label groups follow their field image: migrated only when the image is
    (or already was), so label and image level counts always match (strict
    OME-Zarr 0.5 rule). An empty label level 0 (no stored chunks) gets levels
    1-4 as array metadata only: no chunk objects, reads return the fill value,
    exactly what level 0 holds. An empty IMAGE level 0 is skipped.

`ome-zarr` is not in the viewer image and `ome_zarr.writer.write_image` is unsafe
on this zarr-v3 stack (drops the compressor / corrupts level 0), so the
downsampling is done with scikit-image directly and each level written explicitly.

Subcommands (all default to a dry run where they would write):
  run       add levels; dry-run prints planned writes; --apply writes
  snapshot  TSV of every level-0 object (images + labels, incl. zarr.json) with
            its GCS generation (local: mtime + sha256)
  compare   diff two snapshots; exit 1 on any change
  rollback  restore backed-up group zarr.json, delete arrays 1-4

    python add_pyramids.py run gs://b/.../phenotype/aligned_4.zarr --wells A/1 --fields 1
    python add_pyramids.py run gs://b/.../phenotype/aligned_4.zarr --wells A/1 \\
        --backup-prefix gs://b/.../_pyramid_backup --apply --workers 16
"""

from __future__ import annotations

import argparse
import copy
import hashlib
import json
import multiprocessing as mp
import os
import re
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

NEW_LEVELS = ("1", "2", "3", "4")
N_LEVELS = 1 + len(NEW_LEVELS)
METHOD = {"image": "gaussian", "label": "nearest"}
# rel path (from the store root) of a level-0 object: <row>/<col>/<field>/[labels/<name>/]0/...
LEVEL0_RE = re.compile(r"^([^/]+/[^/]+/[^/]+)/(?:labels/[^/]+/)?0/")


# --- filesystem ------------------------------------------------------------


def get_fs(url, token="cloud"):
    """(fsspec filesystem, path without scheme) for a gs:// URL or local path."""
    if url.startswith("gs://"):
        import gcsfs

        return gcsfs.GCSFileSystem(token=token), url[len("gs://"):].rstrip("/")
    import fsspec

    return fsspec.filesystem("file"), os.path.abspath(url).rstrip("/")


def _url(fs, path):
    return path if _is_local(fs) else "gs://" + path


def _is_local(fs):
    return "file" in (fs.protocol if isinstance(fs.protocol, tuple) else (fs.protocol,))


def read_json(fs, path):
    try:
        return json.loads(fs.cat_file(path))
    except FileNotFoundError:
        return None


def write_json(fs, path, obj):
    if _is_local(fs):
        fs.makedirs(os.path.dirname(path), exist_ok=True)
    fs.pipe_file(path, json.dumps(obj, indent=2).encode())


def subdirs(fs, path):
    try:
        entries = fs.ls(path, detail=True)
    except FileNotFoundError:
        return []
    return sorted(e["name"].rstrip("/").rsplit("/", 1)[-1] for e in entries if e["type"] == "directory")


def open_array(fs, path, mode, token):
    import zarr

    if _is_local(fs):
        return zarr.open_array(path, mode=mode)
    return zarr.open_array("gs://" + path, mode=mode, storage_options={"token": token})


# --- discovery ---------------------------------------------------------------


def plate_of(store_url):
    m = re.search(r"aligned_(\d+)\.zarr", store_url)
    return m.group(1) if m else None


def iter_fields(fs, root, wells=None, fields=None):
    """Yield '<row>/<col>/<field>' under a store, filtered."""
    if wells:
        well_list = sorted(wells)
    else:
        well_list = [f"{r}/{c}" for r in subdirs(fs, root) for c in subdirs(fs, f"{root}/{r}")]
    for well in well_list:
        for f in subdirs(fs, f"{root}/{well}"):
            if not fields or f in fields:
                yield f"{well}/{f}"


def field_groups(fs, field_path):
    """[(kind, group_path)]: the image group, then each label group."""
    labels = f"{field_path}/labels"
    return [("image", field_path)] + [("label", f"{labels}/{n}") for n in subdirs(fs, labels)]


# --- metadata ------------------------------------------------------------------


def ms_holder(attrs):
    """The dict holding `multiscales`: attributes.ome (OME 0.5) or attributes (0.4)."""
    ome = attrs.get("ome")
    if isinstance(ome, dict) and ome.get("multiscales"):
        return ome
    if attrs.get("multiscales"):
        return attrs
    return None


def level_shapes(shape0):
    shapes, s = [], list(shape0)
    for _ in NEW_LEVELS:
        s = s[:-2] + [-(-s[-2] // 2), -(-s[-1] // 2)]
        shapes.append(tuple(s))
    return shapes


def level_meta(meta0, shape):
    """Level-0 array metadata with a new shape; chunks min(level0 chunk, size)."""
    m = copy.deepcopy(meta0)
    chunks0 = meta0["chunk_grid"]["configuration"]["chunk_shape"]
    m["shape"] = list(shape)
    m["chunk_grid"]["configuration"]["chunk_shape"] = [min(c, s) for c, s in zip(chunks0, shape)]
    return m


def migrated_group(gmeta, method):
    """Group zarr.json with datasets 0-4 (scale x2^i on Y/X); everything else kept."""
    g = copy.deepcopy(gmeta)
    ms = ms_holder(g["attributes"])["multiscales"][0]
    names = [(a["name"] if isinstance(a, dict) else a).lower() for a in ms["axes"]]
    iy, ix = names.index("y"), names.index("x")
    d0 = ms["datasets"][0]
    base = d0["coordinateTransformations"][0]["scale"]
    datasets = [d0]
    for i, path in enumerate(NEW_LEVELS, start=1):
        s = list(base)
        s[iy] *= 2**i
        s[ix] *= 2**i
        datasets.append({"path": path, "coordinateTransformations": [{"scale": s, "type": "scale"}]})
    ms["datasets"] = datasets
    ms["downsamplingMethod"] = method
    return g


def check_group(fs, g, gmeta, meta0):
    """None if the group is a migratable single-level group, else a skip reason."""
    if gmeta is None:
        return "no-group-metadata"
    holder = ms_holder(gmeta.get("attributes", {}))
    if holder is None:
        return "no-multiscales"
    ms = holder["multiscales"][0]
    datasets = ms.get("datasets", [])
    if len(datasets) >= N_LEVELS:
        return "already-has-levels"
    if [d.get("path") for d in datasets] != ["0"]:
        return "unexpected-datasets"
    if meta0 is None:
        return "missing-level0"
    names = [(a["name"] if isinstance(a, dict) else a).lower() for a in ms.get("axes", [])]
    if len(names) != len(meta0["shape"]) or names[-2:] != ["y", "x"]:
        return "unexpected-axes"
    cts = datasets[0].get("coordinateTransformations", [])
    if len(cts) != 1 or cts[0].get("type") != "scale":
        return "unexpected-transforms"
    if meta0.get("chunk_grid", {}).get("name") != "regular" or any(
        c.get("name") == "sharding_indexed" for c in meta0.get("codecs", [])
    ):
        return "unsupported-chunking"
    return None


def _has_chunks(fs, array_path):
    """True if the array has any stored chunk (anything besides zarr.json)."""
    try:
        return any(not e.rstrip("/").endswith("/zarr.json") for e in fs.ls(array_path, detail=False))
    except FileNotFoundError:
        return False


# --- downsampling ------------------------------------------------------------------


def downsample(a, method):
    """One x2 level on the last two axes (ceil size), dtype preserved.

    nearest: output pixel i takes input floor((2i+1)*n_in / (2*n_out)), the pixel
             skimage `resize(order=0)` (ome_zarr `Scaler.nearest`) picks; values
             are always a subset of the input.
    gaussian: skimage `pyramid_reduce` per YX plane with preserve_range (sigma 2/3,
             bilinear), the per-level step of ome_zarr `Scaler.gaussian`, rounded
             back to the input dtype.
    """
    ny, nx = a.shape[-2:]
    oy, ox = -(-ny // 2), -(-nx // 2)
    if method == "nearest":
        iy = ((2 * np.arange(oy) + 1) * ny) // (2 * oy)
        ix = ((2 * np.arange(ox) + 1) * nx) // (2 * ox)
        return a[..., iy[:, None], ix[None, :]]
    from skimage.transform import pyramid_reduce

    # round, not truncate, back to an integer dtype (truncation drifts the mean down
    # by ~0.5 count per level); clip because float noise can land just past the
    # dtype max (65535 -> 65535.000000000015, which rint would wrap to 0)
    if np.issubdtype(a.dtype, np.integer):
        info = np.iinfo(a.dtype)
        cast = lambda x: np.clip(np.rint(x), info.min, info.max)  # noqa: E731
    else:
        cast = lambda x: x  # noqa: E731
    out = np.empty(a.shape[:-2] + (oy, ox), dtype=a.dtype)
    for idx in np.ndindex(a.shape[:-2]):
        out[idx] = cast(pyramid_reduce(a[idx], downscale=2, preserve_range=True))
    return out


# --- per group / per field -------------------------------------------------------


def backup_path(backup_root, store_root, g):
    """<backup>/<store parent>/<store>/<group rel>/zarr.json, e.g.
    _pyramid_backup/phenotype/aligned_4.zarr/A/1/1/labels/cells/zarr.json"""
    tail = "/".join(store_root.split("/")[-2:])
    return f"{backup_root}/{tail}/{g[len(store_root) + 1:]}/zarr.json"


def process_group(fs, token, store_root, g, kind, apply, backup_root):
    t0 = time.time()
    gmeta = read_json(fs, f"{g}/zarr.json")
    meta0 = read_json(fs, f"{g}/0/zarr.json")
    reason = check_group(fs, g, gmeta, meta0)
    if reason:
        return {"status": "skipped", "reason": reason}
    empty = not _has_chunks(fs, f"{g}/0")
    if empty and kind == "image":
        return {"status": "skipped", "reason": "empty-level0"}
    method = METHOD[kind]
    shapes = level_shapes(meta0["shape"])
    metas = [level_meta(meta0, s) for s in shapes]
    new_gmeta = migrated_group(gmeta, method)
    bpath = backup_path(backup_root, store_root, g) if backup_root else None
    rec = {"kind": kind, "method": method, "shape0": meta0["shape"], "levels": [list(s) for s in shapes]}
    if empty:
        rec["metadata_only"] = True
    if not apply:
        codecs = [c["name"] for c in meta0.get("codecs", [])]
        rec["planned"] = [
            f"{_url(fs, g)}/{p} shape={m['shape']} chunks={m['chunk_grid']['configuration']['chunk_shape']} "
            f"dtype={m['data_type']} codecs={codecs}" + (" (metadata only, empty level 0)" if empty else "")
            for p, m in zip(NEW_LEVELS, metas)
        ] + [f"{_url(fs, g)}/zarr.json datasets 0-4 downsamplingMethod={method}"
             + (f" (backup -> {_url(fs, bpath)})" if bpath else "")]
        return dict(rec, status="planned")

    # 1. backup the original group zarr.json (never overwrite an earlier backup)
    if bpath and not fs.exists(bpath):
        write_json(fs, bpath, gmeta)
    # 2. read level 0 read-only (an empty label level 0 is all fill: nothing to read)
    t1 = time.time()
    data = None if empty else open_array(fs, f"{g}/0", "r", token)[...]
    t2 = time.time()
    # 3. levels 1-4
    t_compute = t_write = 0.0
    for path, meta in zip(NEW_LEVELS, metas):
        if empty:  # array zarr.json only, no chunks: reads return fill, like level 0
            assert path in NEW_LEVELS
            tw = time.time()
            write_json(fs, f"{g}/{path}/zarr.json", meta)
            t_write += time.time() - tw
            continue
        tc = time.time()
        data = downsample(data, method)
        tw = time.time()
        assert path in NEW_LEVELS and tuple(data.shape) == tuple(meta["shape"])
        write_json(fs, f"{g}/{path}/zarr.json", meta)
        open_array(fs, f"{g}/{path}", "r+", token)[...] = data
        t_compute += tw - tc
        t_write += time.time() - tw
    # 4. group metadata LAST
    write_json(fs, f"{g}/zarr.json", new_gmeta)
    return dict(rec, status="done", t_read=round(t2 - t1, 3), t_compute=round(t_compute, 3),
                t_write=round(t_write, 3), seconds=round(time.time() - t0, 3))


def run_field(store_url, token, field, apply, backup_url):
    fs, root = get_fs(store_url, token)
    backup_root = get_fs(backup_url, token)[1] if backup_url else None
    t0 = time.time()
    groups = []
    try:
        kinds = field_groups(fs, f"{root}/{field}")
    except Exception as e:  # listing failed: record it, keep the run going
        kinds = []
        groups.append({"group": field, "status": "error", "error": f"{type(e).__name__}: {e}"})
    image_ok = False  # labels follow the image so their level counts match it
    for kind, g in kinds:
        try:
            if kind == "label" and not image_ok:
                r = {"status": "skipped", "reason": "image-not-migrated"}
            else:
                r = process_group(fs, token, root, g, kind, apply, backup_root)
        except Exception as e:  # keep going; the manifest records it
            r = {"status": "error", "error": f"{type(e).__name__}: {e}"}
        if kind == "image":
            image_ok = r["status"] in ("done", "planned") or r.get("reason") == "already-has-levels"
        groups.append(dict(r, group=g[len(root) + 1:]))
    statuses = {r["status"] for r in groups}
    status = next((s for s in ("error", "done", "planned") if s in statuses), "skipped")
    return {"store": store_url, "field": field, "status": status, "dry_run": not apply,
            "seconds": round(time.time() - t0, 3), "utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "groups": groups}


def _tasks(args):
    for store in args.stores:
        if args.plates and plate_of(store) not in args.plates:
            continue
        fs, root = get_fs(store, args.token)
        for field in iter_fields(fs, root, args.wells, args.fields):
            yield store, field


def _map(fn, tasks, workers):
    if workers <= 1:
        for t in tasks:
            yield fn(*t)
        return
    # spawn: gcsfs keeps an event loop thread that does not survive fork
    with ProcessPoolExecutor(workers, mp_context=mp.get_context("spawn")) as pool:
        yield from pool.map(_star, [(fn, t) for t in tasks], chunksize=1)


def _star(ft):
    fn, t = ft
    return fn(*t)


def cmd_run(args):
    if args.apply and not args.backup_prefix:
        sys.exit("--apply needs --backup-prefix (rollback restores from it)")
    if args.backup_prefix and args.backup_prefix.startswith("gs://") != all(s.startswith("gs://") for s in args.stores):
        sys.exit("--backup-prefix must be on the same filesystem as the stores")
    tasks = [(s, args.token, f, args.apply, args.backup_prefix) for s, f in _tasks(args)]
    counts, errors = {}, 0
    with open(args.manifest, "a") as man:
        for rec in _map(run_field, tasks, args.workers):
            man.write(json.dumps(rec) + "\n")
            man.flush()
            for r in rec["groups"]:
                key = r["status"] + (f":{r['reason']}" if "reason" in r else "")
                counts[key] = counts.get(key, 0) + 1
                where = f"{rec['store']}/{r['group']}"
                if r["status"] == "planned":
                    for line in r["planned"]:
                        print(f"[dry-run] WOULD WRITE {line}")
                elif r["status"] == "skipped":
                    print(f"skip ({r['reason']}) {where}")
                elif r["status"] == "error":
                    errors += 1
                    print(f"ERROR {where}: {r['error']}", file=sys.stderr)
                else:
                    print(f"done {where} {r['seconds']}s")
    print(f"\n{len(tasks)} field(s); groups: {json.dumps(counts, sort_keys=True)}; manifest {args.manifest}")
    if not args.apply and counts.get("planned"):
        print("Dry run: nothing written. Re-run with --apply --backup-prefix ... to write.")
    return 1 if errors else 0


# --- snapshot / compare --------------------------------------------------------------


def _local_generation(path):
    st = os.stat(path)
    with open(path, "rb") as fh:
        return f"{st.st_mtime_ns}:{hashlib.sha256(fh.read()).hexdigest()}"


def cmd_snapshot(args):
    n = 0
    with open(args.out, "w") as out:
        out.write("path\tsize\tgeneration\n")
        for store in args.stores:
            if args.plates and plate_of(store) not in args.plates:
                continue
            fs, root = get_fs(store, args.token)
            prefixes = [f"{root}/{w}" for w in sorted(args.wells)] if args.wells else [root]
            for prefix in prefixes:
                for path, info in sorted(fs.find(prefix, detail=True).items()):
                    m = LEVEL0_RE.match(path[len(root) + 1:])
                    if not m:
                        continue
                    well, fld = m.group(1).rsplit("/", 1)
                    if (args.wells and well not in args.wells) or (args.fields and fld not in args.fields):
                        continue
                    gen = _local_generation(path) if _is_local(fs) else info.get("generation")
                    out.write(f"{_url(fs, path)}\t{info.get('size')}\t{gen}\n")
                    n += 1
    print(f"{n} level-0 object(s) -> {args.out}")
    return 0


def _load_snapshot(path):
    with open(path) as fh:
        next(fh)
        return {p: (s, g) for p, s, g in (line.rstrip("\n").split("\t") for line in fh)}


def cmd_compare(args):
    a, b = _load_snapshot(args.before), _load_snapshot(args.after)
    removed = sorted(set(a) - set(b))
    added = sorted(set(b) - set(a))
    changed = sorted(p for p in set(a) & set(b) if a[p] != b[p])
    for label, paths in (("REMOVED", removed), ("ADDED", added), ("CHANGED", changed)):
        for p in paths[:50]:
            print(f"{label} {p}")
        if len(paths) > 50:
            print(f"... {len(paths) - 50} more {label}")
    print(f"{len(a)} before, {len(b)} after: {len(removed)} removed, {len(added)} added, {len(changed)} changed")
    if removed or added or changed:
        print("FAIL: level-0 objects differ")
        return 1
    print("OK: level-0 objects identical")
    return 0


# --- rollback ------------------------------------------------------------------------


def rollback_field(store_url, token, field, apply, backup_url):
    fs, root = get_fs(store_url, token)
    backup_root = get_fs(backup_url, token)[1]
    groups = []
    for kind, g in field_groups(fs, f"{root}/{field}"):
        rel = g[len(root) + 1:]
        try:
            bpath = backup_path(backup_root, root, g)
            backup = fs.cat_file(bpath) if fs.exists(bpath) else None
            current = fs.cat_file(f"{g}/zarr.json") if fs.exists(f"{g}/zarr.json") else None
            levels = [p for p in NEW_LEVELS if fs.exists(f"{g}/{p}")]
            holder = ms_holder(json.loads(current).get("attributes", {})) if current else None
            n = len(holder["multiscales"][0]["datasets"]) if holder else 0
            restore = backup is not None and backup != current
            if n > 1 and backup is None:
                groups.append({"group": rel, "status": "error", "error": "group lists levels but no backup"})
                continue
            if not restore and not levels:
                groups.append({"group": rel, "status": "skipped", "reason": "nothing-to-roll-back"})
                continue
            if apply:
                if restore:  # metadata first, so it never points at a deleted level
                    fs.pipe_file(f"{g}/zarr.json", backup)
                for p in levels:
                    assert p in NEW_LEVELS
                    fs.rm(f"{g}/{p}", recursive=True)
            groups.append({"group": rel, "status": "done" if apply else "planned",
                           "restore_metadata": restore, "delete": levels})
        except Exception as e:
            groups.append({"group": rel, "status": "error", "error": f"{type(e).__name__}: {e}"})
    return {"store": store_url, "field": field, "groups": groups}


def cmd_rollback(args):
    errors = 0
    for store, field in _tasks(args):
        rec = rollback_field(store, args.token, field, args.apply, args.backup_prefix)
        for r in rec["groups"]:
            where = f"{store}/{r['group']}"
            if r["status"] == "error":
                errors += 1
                print(f"ERROR {where}: {r['error']}", file=sys.stderr)
            elif r["status"] == "skipped":
                print(f"skip ({r['reason']}) {where}")
            else:
                verb = "restored" if args.apply else "[dry-run] WOULD restore"
                print(f"{verb} {where}: metadata={r['restore_metadata']} delete={r['delete']}")
    return 1 if errors else 0


# --- CLI -------------------------------------------------------------------------------


def _csv(s):
    return set(x for x in s.split(",") if x)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)

    sel = argparse.ArgumentParser(add_help=False)
    sel.add_argument("stores", nargs="+", help="aligned_N.zarr store URLs (gs:// or local)")
    sel.add_argument("--plates", type=_csv, help="only stores named aligned_<N>.zarr for these N, e.g. 4,5")
    sel.add_argument("--wells", type=_csv, help="row/col list, e.g. A/1,B/2")
    sel.add_argument("--fields", type=_csv, help="field (site) names, e.g. 0,1,2")
    sel.add_argument("--token", default="cloud", help="gcsfs token (default: VM metadata credentials)")

    p = sub.add_parser("run", parents=[sel], help="add levels 1-4 (dry run unless --apply)")
    p.add_argument("--apply", action="store_true", help="write (default: dry run)")
    p.add_argument("--backup-prefix", help="where original group zarr.json files are copied (required with --apply)")
    p.add_argument("--workers", type=int, default=1, help="parallel fields (processes)")
    p.add_argument("--manifest", default="add_pyramids_manifest.jsonl", help="per-field JSONL, appended")
    p.set_defaults(fn=cmd_run)

    p = sub.add_parser("snapshot", parents=[sel], help="TSV of every level-0 object + generation")
    p.add_argument("--out", required=True)
    p.set_defaults(fn=cmd_snapshot)

    p = sub.add_parser("compare", help="diff two snapshots; exit 1 on any change")
    p.add_argument("before")
    p.add_argument("after")
    p.set_defaults(fn=cmd_compare)

    p = sub.add_parser("rollback", parents=[sel], help="restore group zarr.json from backup, delete levels 1-4")
    p.add_argument("--backup-prefix", required=True)
    p.add_argument("--apply", action="store_true", help="write (default: dry run)")
    p.set_defaults(fn=cmd_rollback)

    args = ap.parse_args(argv)
    return args.fn(args)


if __name__ == "__main__":
    sys.exit(main())
