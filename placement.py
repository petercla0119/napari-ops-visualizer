"""Read brieflow's persisted `positions` placement and map tile pixels to the well frame.

brieflow's `positions` merge (fork PR #84) writes `positions_placement.parquet` next to
the merge table: one row per modality and tile with the stage position, fitted per-tile
shift, camera matrix, radial terms, PHE->SBS offset, orientation, tile size and pixel
size. This module is the viewer-side reader so a whole-well view can place tiles
without importing brieflow.

Vendored, not depended on (decision 2026-10-16): the four functions below are copied
verbatim from `brieflow/workflow/lib/merge/positions_merge.py` on
`feat/positions-persist-placement @ e7a80eb` and pinned by `test_placement.py` against
values computed by brieflow on plate 4 A1. If brieflow changes the math, re-copy and
re-pin -- do not edit here.

    placement = load_placement("gs://.../merge/parquets/4/A/1/positions_placement.parquet")
    xy_um = tile_pixel_to_um(placement["phenotype"], tile=22, pixels=[[i, j], ...])
"""

import numpy as np
import pandas as pd


def load_placement(url):
    """Read `positions_placement.parquet` (local path or gs://) into the placement dict.

    Same fsspec pattern as the rest of the viewer: `url_to_fs` picks the backend,
    token="cloud" only for gs:// (the VM's read-only SA).
    """
    import fsspec
    import pyarrow.parquet as pq

    so = {"token": "cloud"} if str(url).startswith("gs://") else {}
    fs, path = fsspec.core.url_to_fs(str(url), **so)
    with fs.open(path, "rb") as f:
        table = pq.read_table(f).to_pandas()
    return placement_from_table(table)


# ---- vendored from brieflow positions_merge.py @ e7a80eb (do not edit) ----------------


def orient_local(i, j, dimensions, flipud=False, fliplr=False, rot90=0):
    """Map local pixel coordinates the way `augment_tile` maps the tile image.

    Applies the vertical flip, then the horizontal flip, then `rot90` counterclockwise
    quarter turns (`numpy.rot90`), so positions and stitched previews agree.

    Args:
        i (numpy.ndarray): Row coordinates.
        j (numpy.ndarray): Column coordinates.
        dimensions (tuple): Tile (height, width) before transformation.
        flipud (bool): Flip rows.
        fliplr (bool): Flip columns.
        rot90 (int): Counterclockwise quarter turns.

    Returns:
        tuple: (i, j, (height, width)) after transformation.
    """
    i = np.asarray(i, dtype=float)
    j = np.asarray(j, dtype=float)
    height, width = dimensions
    if flipud:
        i = height - 1 - i
    if fliplr:
        j = width - 1 - j
    for _ in range(int(rot90) % 4):
        i, j = width - 1 - j, i
        height, width = width, height
    return i, j, (height, width)


def _radial_terms(u, half, pixel_size):
    """(n, 2, 2) radial basis: per cell and axis, p u r^2 and p u r^4."""
    r2 = np.sum((u / max(half)) ** 2, axis=1)
    return pixel_size * np.stack([u * r2[:, None], u * (r2**2)[:, None]], axis=2)


def tile_pixel_to_um(placement, tile, pixels):
    """Map raw pixel coordinates (i, j) of one tile to the shared frame in um.

    Args:
        placement (dict): One modality's entry of the placement returned by `positions_merge`.
        tile (int): Tile id.
        pixels (numpy.ndarray): (n, 2) raw (i, j) coordinates.

    Returns:
        numpy.ndarray: (n, 2) x/y positions in um.
    """
    pixels = np.atleast_2d(np.asarray(pixels, dtype=float))
    i, j, (height, width) = orient_local(
        pixels[:, 0], pixels[:, 1], placement["dimensions"], *placement["orientation"]
    )
    half = np.array([(width - 1) / 2, (height - 1) / 2])
    u = np.column_stack([j, i]) - half
    xy = u @ placement["matrix"].T
    xy = xy + _radial_terms(u, half, placement["pixel_size"]) @ placement["radial"]
    row = placement["tiles"].loc[tile]
    return (
        xy
        + np.array([row["x_pos"] + row["dx"], row["y_pos"] + row["dy"]])
        + placement["offset"]
    )


def placement_from_table(table):
    """Rebuild the `positions_merge` placement from `placement_to_table` output.

    Args:
        table (pandas.DataFrame): `PLACEMENT_COLUMNS` rows.

    Returns:
        dict: Per modality, the placement dict `tile_pixel_to_um` expects.
    """
    placement = {}
    for name, rows in table.groupby("modality", sort=False):
        first = rows.iloc[0]
        tiles = rows[["tile", "x_pos", "y_pos", "dx", "dy", "source"]].copy()
        tiles["tile"] = tiles["tile"].astype("int64")
        placement[name] = {
            "pixel_size": float(first["pixel_size"]),
            "dimensions": (int(first["height"]), int(first["width"])),
            "orientation": (
                bool(first["flipud"]),
                bool(first["fliplr"]),
                int(first["rot90"]),
            ),
            "matrix": np.array(
                [[first["m00"], first["m01"]], [first["m10"], first["m11"]]],
                dtype=float,
            ),
            "radial": np.array([first["r2"], first["r4"]], dtype=float),
            "offset": np.array([first["offset_x"], first["offset_y"]], dtype=float),
            "tiles": tiles.set_index("tile"),
        }
    return placement
