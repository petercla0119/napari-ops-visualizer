"""Phase 0 benchmark for issue #31: what the Whole-well Points layer costs vs N.

Measures, per point count N and per layer variant, inside the napari-gcp image
under a bare Xvfb (no xpra, so these are napari/vispy/CPU costs only):

  build   load_well_points(limit=N): sample + canvas_points + features lists
  add     viewer.add_points(...)      (napari layer construction, no draw)
  render  median synchronous canvas draw after a camera zoom change
  pan     median synchronous canvas draw after a camera centre change (no zoom)
  hover   one layer.get_value() call = what the hover callback pays per mouse move
  rss     process max RSS after the variant (GB)

Variants:
  current   exactly what _show_whole_well builds today (gene colour cycle, borders, list features)
  gene      gene colour kept, border_width=0, features as arrays
  flat      one colour, border_width=0, features as arrays   (Phase 1 candidate)
  square    flat + symbol="square", antialiasing=0            (cheapest fragment path)

Run on the VM (data from the bucket, PYTHONPATH so the image's sync_viewer is used):
  docker run --rm --entrypoint bash -e PYTHONPATH=/workspace \
    -e BRIEFLOW_OUTPUT=gs://broad-brieflow-output-us-c1/260827/brieflow_output \
    -v "$PWD":/bench napari-gcp:dev -c \
    'Xvfb :99 -screen 0 1920x1080x24 >/dev/null 2>&1 & sleep 1; DISPLAY=:99 python -u /bench/bench_well_points.py 50000 100000 200000 400000 all'
"""
import os
import resource
import statistics
import sys
import time

import numpy as np

import napari
import sync_viewer as sv

T = time.perf_counter


def _rss_gb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6  # Linux: KB


def _variant_kwargs(variant, feats):
    arrays = {k: np.asarray(v) for k, v in feats.items()}
    if variant == "current":
        return dict(features=feats, face_color="gene", face_color_cycle=sv._PALETTE)
    if variant == "gene":
        return dict(features=arrays, face_color="gene", face_color_cycle=sv._PALETTE, border_width=0)
    if variant == "flat":
        return dict(features=arrays, face_color="cyan", border_width=0)
    if variant == "square":
        return dict(features=arrays, face_color="cyan", border_width=0, symbol="square",
                    antialiasing=0)
    raise ValueError(variant)


def bench_variant(viewer, coords, feats, variant):
    viewer.layers.clear()
    t0 = T()
    layer = viewer.add_points(coords, name="bench", size=sv._POINT_SIZE * 3,
                              **_variant_kwargs(variant, feats))
    t_add = T() - t0
    viewer.reset_view()
    viewer.screenshot(canvas_only=True)  # warm: first draw compiles shaders / uploads buffers
    draws = []
    for z in (2.0, 0.5, 8.0, 0.25):      # zoom in/out: whole well and a few-tile view
        viewer.camera.zoom *= z
        t0 = T()
        viewer.screenshot(canvas_only=True)
        draws.append(T() - t0)
    pans = []
    for _ in range(4):                   # pan at the current zoom: no size/scale change
        c = viewer.camera.center
        viewer.camera.center = (c[0], c[1] + 500.0, c[2]) if len(c) == 3 else (c[0], c[1] + 500.0)
        t0 = T()
        viewer.screenshot(canvas_only=True)
        pans.append(T() - t0)
    pos = coords.mean(axis=0)
    t0 = T()
    for _ in range(3):
        layer.get_value(pos, view_direction=None, dims_displayed=[0, 1], world=True)
    t_hover = (T() - t0) / 3
    return t_add, statistics.median(draws), max(draws), statistics.median(pans), t_hover


def main(sizes):
    canvas = sv._canvas_for(sv.WELL_IMAGE_ZARR)
    t0 = T()
    table = sv._well_table(str(sv.MERGE_PARQUET))
    print(f"well table: {len(table):,} rows read in {T() - t0:.1f}s")
    viewer = napari.Viewer(show=True)
    variants = [v for v in VARIANTS if v in ("current", "gene", "flat", "square")]
    print("| N | variant | build s | add s | zoom-draw med s | zoom-draw max s | pan-draw med s | hover s | rss GB |")
    print("|---|---|---|---|---|---|---|---|---|")
    for size in sizes:
        limit = len(table) if size == "all" else int(size)
        t0 = T()
        coords, feats, total = sv.load_well_points(sv.MERGE_PARQUET, sv.PLACEMENT_PARQUET,
                                                   canvas, limit=limit)
        t_build = T() - t0
        for variant in variants:
            t_add, r_med, r_max, p_med, t_hover = bench_variant(viewer, coords, feats, variant)
            print(f"| {len(coords):,} | {variant} | {t_build:.2f} | {t_add:.2f} | {r_med:.3f} "
                  f"| {r_max:.3f} | {p_med:.3f} | {t_hover:.3f} | {_rss_gb():.1f} |", flush=True)
    viewer.close()


VARIANTS = [v for v in os.environ.get("BENCH_VARIANTS", "current,gene,flat,square").split(",") if v]

if __name__ == "__main__":
    main(sys.argv[1:] or ["50000", "all"])
