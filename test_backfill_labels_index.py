#!/usr/bin/env python3
"""Assert-based self-check for backfill_labels_index.py (no test framework).

Builds a fake local zarr store with:
  - field 0: labels/{cells,nuclei} arrays, NO labels/zarr.json  -> needs backfill
  - field 1: labels/{cells,identified_cytoplasms,nuclei} arrays
             AND an existing labels/zarr.json                    -> must be skipped

Asserts the script detects the missing index, lists exactly the present labels,
and is idempotent on the already-indexed field (and after applying).

    python test_backfill_labels_index.py
"""

import json
import os
import tempfile

import backfill_labels_index as bl


def _make_array(path):
    """A zarr v3 array = a dir with a zarr.json (array metadata)."""
    os.makedirs(path, exist_ok=True)
    with open(os.path.join(path, "zarr.json"), "w") as fh:
        json.dump({"zarr_format": 3, "node_type": "array"}, fh)


def build_store(root):
    # field 0: arrays present, no group index -> should be backfilled
    for name in ("cells", "nuclei"):
        _make_array(os.path.join(root, "A", "1", "0", "labels", name))
    # field 1: all three arrays + an existing group index -> should be skipped
    for name in ("cells", "identified_cytoplasms", "nuclei"):
        _make_array(os.path.join(root, "A", "1", "1", "labels", name))
    with open(os.path.join(root, "A", "1", "1", "labels", "zarr.json"), "w") as fh:
        json.dump(bl.build_index(["cells", "identified_cytoplasms", "nuclei"]), fh)


def by_dir(plans):
    return {os.path.basename(os.path.dirname(d)): (present, action)
            for d, present, action in plans}


def main():
    with tempfile.TemporaryDirectory() as tmp:
        store = os.path.join(tmp, "aligned_4.zarr")
        build_store(store)

        # 1. dry-run plan
        plans = bl.run(store, apply=False)
        m = by_dir(plans)
        assert set(m) == {"0", "1"}, f"expected fields 0 and 1, got {set(m)}"

        # field 0: missing index detected, present labels correct (order preserved)
        present0, action0 = m["0"]
        assert action0 == "write", f"field 0 should need write, got {action0}"
        assert present0 == ["cells", "nuclei"], f"field 0 labels wrong: {present0}"

        # field 1: already indexed -> skipped, nothing written on dry-run
        _, action1 = m["1"]
        assert action1 == "skip-has-index", f"field 1 should skip, got {action1}"
        assert not os.path.exists(os.path.join(store, "A", "1", "0", "labels", "zarr.json")), \
            "dry-run must NOT write"

        # 2. apply: writes field 0 only
        plans = bl.run(store, apply=True)
        idx0 = os.path.join(store, "A", "1", "0", "labels", "zarr.json")
        assert os.path.exists(idx0), "field 0 index should now exist"
        content = json.loads(open(idx0).read())
        assert content == bl.build_index(["cells", "nuclei"]), \
            f"written index wrong: {content}"

        # 3. idempotent: re-run finds nothing to write
        plans = bl.run(store, apply=False)
        m = by_dir(plans)
        assert m["0"][1] == "skip-has-index", "field 0 should be idempotent after apply"
        assert m["1"][1] == "skip-has-index", "field 1 should stay skipped"
        assert not any(a == "write" for _, _, a in plans), "nothing left to write"

    print("OK: all backfill self-checks passed")


if __name__ == "__main__":
    main()
