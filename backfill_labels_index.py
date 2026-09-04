#!/usr/bin/env python3
"""Backfill the missing OME-Zarr labels *group index* (labels/zarr.json).

Issue #1: brieflow's aligned OME-Zarr export writes label ARRAYS
(cells / identified_cytoplasms / nuclei) under each field's ``labels/`` group
but does NOT write the group index file ``labels/zarr.json``. With ngio 0.5.12
the missing index makes ``list_labels()`` return ``[]`` and ``get_label()``
raise, so the viewer sees no segmentation.

This script is ADDITIVE and IDEMPOTENT: for every ``labels/`` group that has
label arrays but no ``labels/zarr.json``, it writes an OME 0.5 group index
listing ONLY the arrays that actually exist on disk. It never deletes or
rewrites an existing index and never touches the label arrays themselves.

Works on a local / Cheaha filesystem path OR a ``gs://`` path (via gcsfs,
token="cloud"). Defaults to --dry-run; only writes with --apply.

    python backfill_labels_index.py /path/to/aligned_4.zarr            # dry-run
    python backfill_labels_index.py gs://bucket/.../aligned_4.zarr --apply

The self-check lives in test_backfill_labels_index.py (assert-based, stdlib).
"""

from __future__ import annotations

import argparse
import json
import os

# The three label arrays brieflow may emit. Discovery only writes the ones
# that actually exist as arrays under a given labels/ group.
LABEL_NAMES = ("cells", "identified_cytoplasms", "nuclei")
INDEX_NAME = "zarr.json"          # zarr v3 group/array metadata file
OME_VERSION = "0.5"


def build_index(present_labels):
    """OME 0.5 labels group index listing exactly `present_labels`."""
    return {
        "zarr_format": 3,
        "node_type": "group",
        "attributes": {"ome": {"version": OME_VERSION, "labels": list(present_labels)}},
    }


# --- filesystem backends -------------------------------------------------
# Two tiny duck-typed backends so the local path (and the test) need no cloud
# deps, while gs:// paths go through gcsfs.
# ponytail: two small backends instead of pulling fsspec into the test path.


class LocalFS:
    def exists(self, path):
        return os.path.exists(path)

    def find_labels_dirs(self, root):
        return sorted(
            os.path.join(dirpath, "labels")
            for dirpath, dirnames, _ in os.walk(root)
            if "labels" in dirnames
        )

    def read_text(self, path):
        with open(path, "r") as fh:
            return fh.read()

    def write_text(self, path, text):
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, "w") as fh:
            fh.write(text)


class GCSFS:
    def __init__(self):
        import gcsfs  # imported lazily so local use needs no cloud deps

        self.fs = gcsfs.GCSFileSystem(token="cloud")

    def exists(self, path):
        return self.fs.exists(path)

    def find_labels_dirs(self, root):
        # ponytail: recursive glob scans the whole store; fine for a one-time
        # backfill. Narrow `root` (e.g. .../A/1) if a full store is too slow.
        hits = self.fs.glob(root.rstrip("/") + "/**/labels")
        return sorted(h for h in hits if self.fs.isdir(h))

    def read_text(self, path):
        with self.fs.open(path, "r") as fh:
            return fh.read()

    def write_text(self, path, text):
        with self.fs.open(path, "w") as fh:
            fh.write(text)


def get_backend(store):
    """Return (backend, root) for a local path or gs:// URL."""
    if store.startswith("gs://"):
        return GCSFS(), store[len("gs://"):]
    return LocalFS(), os.path.abspath(store)


# --- core logic ----------------------------------------------------------


def _join(*parts):
    # Backend-neutral join. Preserves a leading '/' on the first part so
    # absolute local paths survive; GCS keys ("bucket/key") have none anyway.
    parts = [p for p in parts if p != ""]
    if not parts:
        return ""
    first = parts[0].rstrip("/")
    rest = [p.strip("/") for p in parts[1:]]
    return "/".join([first] + rest)


def plan(backend, labels_dirs):
    """For each labels dir, decide: write / skip-has-index / skip-no-arrays.

    Returns list of (labels_dir, present_labels, action).
    """
    out = []
    for d in labels_dirs:
        d = d.rstrip("/")
        if backend.exists(_join(d, INDEX_NAME)):
            out.append((d, None, "skip-has-index"))
            continue
        present = [
            name for name in LABEL_NAMES
            if backend.exists(_join(d, name, INDEX_NAME))
        ]
        if not present:
            out.append((d, [], "skip-no-arrays"))
        else:
            out.append((d, present, "write"))
    return out


def apply_plan(backend, plans):
    written = 0
    for d, present, action in plans:
        if action == "write":
            backend.write_text(
                _join(d, INDEX_NAME),
                json.dumps(build_index(present), separators=(",", ":")),
            )
            written += 1
    return written


def run(store, apply=False):
    backend, root = get_backend(store)
    labels_dirs = backend.find_labels_dirs(root)
    plans = plan(backend, labels_dirs)
    if apply:
        apply_plan(backend, plans)
    return plans


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("store", help="Local path or gs:// URL to the .zarr store")
    ap.add_argument("--apply", action="store_true",
                    help="Actually write labels/zarr.json (default: dry-run)")
    ap.add_argument("--dry-run", action="store_true", default=True,
                    help="Print what would be written; do not write (default)")
    args = ap.parse_args(argv)

    backend, root = get_backend(args.store)
    labels_dirs = backend.find_labels_dirs(root)
    plans = plan(backend, labels_dirs)

    to_write = [p for p in plans if p[2] == "write"]
    verb = "WRITING" if args.apply else "[dry-run] WOULD WRITE"
    for d, present, action in plans:
        if action == "write":
            print(f"{verb} {d}/{INDEX_NAME}  labels={present}")
        elif action == "skip-has-index":
            print(f"skip (already indexed) {d}")
        else:
            print(f"skip (no label arrays) {d}")

    print(f"\n{len(labels_dirs)} labels group(s); {len(to_write)} need index.")
    if args.apply and to_write:
        n = apply_plan(backend, plans)
        print(f"Wrote {n} labels/zarr.json file(s).")
    elif to_write:
        print("Re-run with --apply to write. (VM SA is read-only; writes need approval.)")


if __name__ == "__main__":
    main()
