"""
Synchronized SBS+Phenotype viewer for brieflow output.

Loads a selected field (tile) from both SBS and phenotype aligned zarrs
into a single napari viewer. Field navigation via prev/next buttons.

Runs against the napari-xpra dev container on Cheaha (ngio 0.5.12).

Usage:
    python sync_viewer.py
Env (BRIEFLOW_OUTPUT required, the rest optional):
    BRIEFLOW_OUTPUT   brieflow_output directory or gs:// path
    NAPARI_OPS_VERSION version shown in the log and window title (set by the image / launcher)
    PLATE             aligned plate index N: phenotype/aligned_N + sbs/aligned_N +
                      merge/parquets/N together (default 4 on GCS, 1 locally);
                      PHE_ZARR / SBS_ZARR / MERGE_PARQUET still override individually
    WELL_IMAGE_ZARR   positions-rendered well mosaic (default merge/images/<plate>/<row>/<col>/phenotype_well.zarr)
    PLACEMENT_PARQUET positions placement for the well (default merge/parquets/<plate>/<row>/<col>/positions_placement.parquet)
    WELL_POINTS_MAX   max matched cells drawn in Whole-well mode (default 150000)
    PHE_OVERLAY_CAP   max channels in the tile-mode channel overlay (default 8)
    CONTRAST_LEVEL    pyramid level the contrast windows are read from (default 0 = finest;
                      1 reads ~1/4 of the bytes, at a lower max: see #207)
    PHE_CHANNEL_LABELS comma list of phenotype channel names (marker names from the
                      brieflow config's preprocess.phenotype_channels_metadata); wins
                      over store metadata, which predates brieflow #42 on current data
    WELL              well id as "row/col" (default "A/1")
"""

import contextlib
import functools
import gc
import json
import logging
import os
import re
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from time import perf_counter

import dask.array as da
import napari
import ngio
import numpy as np
import pyarrow.dataset as ds
from ngio.utils import NgioFileNotFoundError
from magicgui.widgets import CheckBox, ComboBox, Container, Label, LineEdit, PushButton, RadioButtons, Select

# ── paths ──────────────────────────────────────────────────────────────────────
# BRIEFLOW_OUTPUT has no default: the launchers fill it from the user's config or a
# DATASET profile, and __main__ refuses to start without it. A gs:// value switches
# the viewer to reading brieflow output straight from a GCS bucket (see
# run-napari-gcp.sh); any other value is a filesystem path.
RAW_BASE = os.environ.get("BRIEFLOW_OUTPUT", "")
IS_GCS = RAW_BASE.startswith("gs://")
WELL = os.environ.get("WELL", "A/1")
_MW_ROW, _MW_COL = WELL.split("/")


def _plate_from_zarr(zarr_name) -> str:
    """Merge plate index for an aligned zarr. brieflow couples them:
    ``phenotype/aligned_4.zarr`` ↔ ``merge/parquets/4/...``. Pull the digits from
    the zarr basename so the two can't drift; fall back to "1" if none.
    """
    base = str(zarr_name).rstrip("/").split("/")[-1]  # e.g. aligned_4.zarr
    return "".join(c for c in base if c.isdigit()) or "1"


def _well_paths(base, plate, row, col, is_gcs):
    """(well image zarr, positions placement parquet) for one well — the two files
    brieflow's positions chain writes next to the merge outputs (brieflow #84/#89).
    Same string-join vs Path split as the merge parquet below."""
    if is_gcs:
        b = str(base).rstrip("/")
        return (f"{b}/merge/images/{plate}/{row}/{col}/phenotype_well.zarr",
                f"{b}/merge/parquets/{plate}/{row}/{col}/positions_placement.parquet")
    b = Path(base)
    return (str(b / "merge" / "images" / plate / row / col / "phenotype_well.zarr"),
            str(b / "merge" / "parquets" / plate / row / col / "positions_placement.parquet"))

def _metadata_path(base, plate, row, col, is_gcs):
    """brieflow's per-well phenotype acquisition metadata (#53): the ND2 filenames
    in it carry the channel names in acquisition order."""
    if is_gcs:
        return f"{str(base).rstrip('/')}/preprocess/metadata/phenotype/{plate}/{row}/{col}/combined_metadata.parquet"
    return str(Path(base) / "preprocess" / "metadata" / "phenotype" / plate / row / col / "combined_metadata.parquet")


def _aligned_paths(base, plate, is_gcs):
    """(phenotype zarr, sbs zarr) for one aligned plate index — the pair brieflow
    writes as ``phenotype/aligned_<N>.zarr`` / ``sbs/aligned_<N>.zarr`` (#11)."""
    if is_gcs:
        b = str(base).rstrip("/")
        return f"{b}/phenotype/aligned_{plate}.zarr", f"{b}/sbs/aligned_{plate}.zarr"
    b = Path(base)
    return str(b / "phenotype" / f"aligned_{plate}.zarr"), str(b / "sbs" / f"aligned_{plate}.zarr")


# Merge table with cross-modality matched cells. Path pattern:
#   BASE/merge/parquets/{plate}/{row}/{col}/merge_final.parquet
# #11: ONE knob. `PLATE=<N>` picks phenotype/aligned_N + sbs/aligned_N + merge
# parquets/N together; explicit PHE_ZARR / SBS_ZARR / MERGE_PARQUET still win.
# Without PLATE the plate index is derived from the phenotype zarr name, so the
# three can't drift (a mismatched plate silently shows no gene overlay).
_PLATE_REQ = os.environ.get("PLATE")
if IS_GCS:
    # String joins, not pathlib: Path() collapses the "gs://" double slash. The
    # GCS plate has no plate/well group metadata (Zarr v3, image groups only at
    # the field level), so SBS/merge are best-effort siblings; the viewer already
    # tolerates either being absent. Zarr names default to run 260827; override
    # per run with SBS_ZARR / PHE_ZARR / MERGE_PARQUET.
    BASE = RAW_BASE.rstrip("/")
    _phe_default, _sbs_default = _aligned_paths(BASE, _PLATE_REQ or "4", True)
    SBS_ZARR = os.environ.get("SBS_ZARR", _sbs_default)
    PHE_ZARR = os.environ.get("PHE_ZARR", _phe_default)
    _PLATE = _PLATE_REQ or _plate_from_zarr(PHE_ZARR)
    MERGE_PARQUET = os.environ.get(
        "MERGE_PARQUET",
        f"{BASE}/merge/parquets/{_PLATE}/{_MW_ROW}/{_MW_COL}/merge_final.parquet",
    )
else:
    # Honor the same SBS_ZARR / PHE_ZARR / MERGE_PARQUET / PLATE overrides as the
    # GCS branch so a local mount can point at any plate (e.g. /mnt/brieflow plates
    # 4+5). Default stays aligned_1 for the original single-plate Cheaha layout.
    BASE = Path(RAW_BASE)
    _phe_default, _sbs_default = _aligned_paths(BASE, _PLATE_REQ or "1", False)
    SBS_ZARR = Path(os.environ.get("SBS_ZARR", _sbs_default))
    PHE_ZARR = Path(os.environ.get("PHE_ZARR", _phe_default))
    _PLATE = _PLATE_REQ or _plate_from_zarr(PHE_ZARR)
    MERGE_PARQUET = Path(os.environ.get(
        "MERGE_PARQUET",
        str(BASE / "merge" / "parquets" / _PLATE / _MW_ROW / _MW_COL / "merge_final.parquet"),
    ))


# Whole-well mode inputs (issue #3/#8): the positions-rendered well mosaic and the
# placement that maps merge-table cells onto it. Env wins, like everything above.
_WELL_IMG_DEFAULT, _PLACEMENT_DEFAULT = _well_paths(BASE, _PLATE, _MW_ROW, _MW_COL, IS_GCS)
WELL_IMAGE_ZARR = os.environ.get("WELL_IMAGE_ZARR", _WELL_IMG_DEFAULT)
PLACEMENT_PARQUET = os.environ.get("PLACEMENT_PARQUET", _PLACEMENT_DEFAULT)
# #53: phenotype channel names from the acquisition metadata when no explicit list is given.
PHE_METADATA_PARQUET = os.environ.get("PHE_METADATA_PARQUET", _metadata_path(BASE, _PLATE, _MW_ROW, _MW_COL, IS_GCS))


# ── plate / well switching (#92) ─────────────────────────────────────────────────
class _WellPaths:
    """#92: the six per-well paths from (base, plate, row, col) — the same strings the
    startup block derives from the env, so a switch in the dock lands on exactly what a
    relaunch with `PLATE=<plate> WELL=<row>/<col>` would open."""
    def __init__(self, base, plate, row, col, is_gcs):
        self.plate, self.row, self.col = str(plate), str(row), str(col)
        self.well = f"{self.row}/{self.col}"
        self.phe_zarr, self.sbs_zarr = _aligned_paths(base, self.plate, is_gcs)
        self.well_image_zarr, self.placement_parquet = _well_paths(base, self.plate, self.row, self.col, is_gcs)
        if is_gcs:
            self.merge_parquet = f"{str(base).rstrip('/')}/merge/parquets/{self.plate}/{self.row}/{self.col}/merge_final.parquet"
        else:
            self.merge_parquet = str(Path(base) / "merge" / "parquets" / self.plate / self.row / self.col / "merge_final.parquet")
        self.metadata_parquet = _metadata_path(base, self.plate, self.row, self.col, is_gcs)


def _bind_well(paths):
    """#92: point the module's per-well globals at `paths` and drop every per-well cache.
    The ~70 readers of these globals read them at call time (no default-argument
    captures), so a rebind is enough; the lru caches are keyed by path, cleared here
    so a switch back to a well never serves another well's table. ponytail: globals
    stay — moving every reader onto a context object is a later, mechanical PR."""
    global WELL, _MW_ROW, _MW_COL, _PLATE, PHE_ZARR, SBS_ZARR, MERGE_PARQUET
    global PLACEMENT_PARQUET, WELL_IMAGE_ZARR, PHE_METADATA_PARQUET
    WELL, _MW_ROW, _MW_COL, _PLATE = paths.well, paths.row, paths.col, paths.plate
    wrap = (lambda x: x) if IS_GCS else Path          # the startup block makes these three Paths locally
    PHE_ZARR, SBS_ZARR, MERGE_PARQUET = wrap(paths.phe_zarr), wrap(paths.sbs_zarr), wrap(paths.merge_parquet)
    PLACEMENT_PARQUET, WELL_IMAGE_ZARR, PHE_METADATA_PARQUET = paths.placement_parquet, paths.well_image_zarr, paths.metadata_parquet
    for fn in (_open_well_image, _full_placement_for, _well_table, _placement_for, _canvas_for, _well_points_full):
        with contextlib.suppress(Exception):
            fn.cache_clear()
    _WELL_COARSE.clear()


def _fs_for(url):
    """(fs, scheme-less path) for a gs:// or local URL — the pattern `_FieldWell` uses."""
    import fsspec
    so = {"token": "cloud"} if str(url).startswith("gs://") else {}
    return fsspec.core.url_to_fs(str(url), **so)


def _leaf(p) -> str:
    return str(p).rstrip("/").split("/")[-1]


def _discover_plates(base, fs=None) -> list[str]:
    """#92: plate indices with a `phenotype/aligned_<N>.zarr` under `base`, numeric order."""
    root = f"{str(base).rstrip('/')}/phenotype"
    if fs is None:
        fs, root = _fs_for(root)
    out = []
    for p in fs.ls(root):
        name = _leaf(p)
        if name.startswith("aligned_") and name.endswith(".zarr"):
            n = name[len("aligned_"):-len(".zarr")]
            if n.isdigit():
                out.append(n)
    return sorted(set(out), key=int)


def _discover_wells(phe_zarr, fs=None) -> list[str]:
    """#92: every `row/col` well in a brieflow aligned zarr (no plate metadata to read:
    list the rows, then each row's columns), rows alphabetical, columns numeric."""
    root = str(phe_zarr).rstrip("/")
    if fs is None:
        fs, root = _fs_for(root)
    wells = []
    for r in fs.ls(root):
        row = _leaf(r)
        if not (row.isalpha() and len(row) <= 2):
            continue
        for c in fs.ls(f"{root}/{row}"):
            col = _leaf(c)
            if col.isdigit():
                wells.append(f"{row}/{col}")
    return sorted(set(wells), key=lambda w: (w.split("/")[0], int(w.split("/")[1])))


def _well_choices(base, plate, wells, is_gcs, fs=None) -> list:
    """#92: (label, value) pairs for the Well box; a well without a merge table is
    listed too (2026-11-05) and marked, since it opens but has no matches.
    A well without a positions placement is marked as well: its SBS sites can only
    be shown unregistered, at native scale (run 260827 has the placement for plate
    4 A/1 only; the brieflow positions chain writes it per well)."""
    def exists(url):
        try:
            f, path = (fs, url) if fs is not None else _fs_for(url)
            return bool(f.exists(path))
        except Exception:
            return False
    out = []
    for w in wells:
        row, col = w.split("/")
        wp = _WellPaths(base, plate, row, col, is_gcs)
        missing = [m for m, url in (("no merge table", wp.merge_parquet), ("no SBS registration", wp.placement_parquet)) if not exists(url)]
        out.append((f"{w}  ({', '.join(missing)})" if missing else w, w))
    return out


def _placement_available() -> bool:
    """Whether this well's positions placement can be read (SBS→PHE registration)."""
    try:
        _full_placement_for(str(PLACEMENT_PARQUET))
        return True
    except Exception:
        return False
# #31: draw time is ~1.7 µs per point per frame on the GPU-less xpra box (pan and
# zoom alike, colour-independent; bench_well_points.py), so the cap is a linear
# trade. 150k = ~0.3 s per frame, judged "a little laggy but fine" in the browser
# on 2026-10-21; 593k (the full well) would be ~1 s per frame.
WELL_POINTS_MAX = int(os.environ.get("WELL_POINTS_MAX", "150000"))


def _parse_channel_labels(value) -> list[str]:
    """Comma-separated channel names from the environment; blanks dropped."""
    if not value:
        return []
    return [v.strip() for v in str(value).split(",") if v.strip()]


# Phenotype channel names for the picker. The stores on hand predate brieflow #42
# (no plate-root channels_metadata, omero labels are c0..c7), so the launcher
# passes the marker list from the brieflow config; markers are identical across
# plates of this screen.
PHE_CHANNEL_LABELS = _parse_channel_labels(os.environ.get("PHE_CHANNEL_LABELS"))


def _parse_masks_visible(value):
    """Mask names that come up visible under *Show masks* (#54, option A).

    Comma list of label names (``cells``, ``nuclei``, ``identified_cytoplasms``);
    unset/blank → ``{"cells"}``; ``all`` → None (no filter); ``none`` → empty set.
    Every mask is still built — hidden, not skipped — because the hover identity
    lookup (#4/#9) samples the ``PHE cells`` layer.
    """
    v = (value or "").strip().lower()
    if not v:
        return {"cells"}
    if v == "all":
        return None
    if v == "none":
        return set()
    return {s.strip() for s in v.split(",") if s.strip()}


MASKS_VISIBLE = _parse_masks_visible(os.environ.get("PHE_MASKS_VISIBLE"))


def _mask_visible(lbl_name) -> bool:
    """Whether a mask named `lbl_name` is shown by default (see MASKS_VISIBLE)."""
    return MASKS_VISIBLE is None or lbl_name in MASKS_VISIBLE


# ── open plates ───────────────────────────────────────────────────────────────
class _FieldWell:
    """Duck-typed 'well' for a brieflow zarr that has no plate/well group
    metadata — only field-level image groups at ``<zarr>/<row>/<col>/<field>``.
    ``ngio.open_ome_zarr_plate`` can't index it (raises NgioFileNotFoundError),
    so we enumerate fields by listing the well prefix and open each field as a
    standalone OME-Zarr container. Exposes only the slice of the plate-well API
    the viewer uses: ``.paths()`` and ``.get_image(field)``.

    Path-agnostic: ``fsspec.core.url_to_fs`` picks the backend from the URL, so
    gs:// (gcsfs) and local (LocalFileSystem) both work with no branching here —
    the metadata-less brieflow layout is identical on both. ``fs`` is injectable
    for testing (a fake gcsfs-like ``.ls``).
    """
    def __init__(self, zarr_url: str, row: str, col: str, fs=None):
        self._url = f"{str(zarr_url).rstrip('/')}/{row}/{col}"
        if fs is None:
            import fsspec
            # url_to_fs strips the scheme and returns the right fs for gs://
            # (gcsfs) or local; string-joined URL above keeps gs:// double slash.
            # token="cloud" only matters to gcsfs (the VM's read-only SA).
            so = {"token": "cloud"} if self._url.startswith("gs://") else {}
            self._fs, self._prefix = fsspec.core.url_to_fs(self._url, **so)
        else:
            # Injected fake fs (tests): mirror gcsfs.ls's scheme-less prefix.
            self._fs = fs
            self._prefix = (self._url[len("gs://"):]
                            if self._url.startswith("gs://") else self._url)

    def paths(self) -> list[str]:
        # Field folders are numeric; ignore any stray metadata objects.
        return [name for p in self._fs.ls(self._prefix)
                if (name := p.rstrip("/").split("/")[-1]).isdigit()]

    def get_image(self, field: str):
        return ngio.open_ome_zarr_container(f"{self._url}/{field}", mode="r")


def _open_well(zarr_path, well_id: str):
    """Open a well, tolerating brieflow stores with no plate/well metadata.

    The real distinction is has-plate-metadata vs not, not gs-vs-local: try the
    indexed ``open_ome_zarr_plate`` first; on NgioFileNotFoundError (its
    documented failure on a metadata-less store) fall back to the path-agnostic
    duck-well. Covers gs:// and local brieflow stores plus real plate stores.
    """
    row, col = well_id.split("/")
    try:
        plate = ngio.open_ome_zarr_plate(str(zarr_path), mode="r")
        return plate.get_well(row, col)
    except NgioFileNotFoundError:
        return _FieldWell(str(zarr_path), row, col)


def _field_paths(well) -> list[str]:
    """Sorted list of field paths in the well."""
    return sorted(well.paths(), key=lambda p: int(p))


# ── channel metadata (issue #7) ─────────────────────────────────────────────────
def _read_zarr_attrs(url) -> dict:
    """Raw ``<url>/zarr.json`` ``attributes`` dict via the same fsspec pattern as
    `_list_label_dirs` (url_to_fs, token="cloud" for gs://). Tolerant: any failure
    -> {}.
    # ponytail: raw zarr.json read, no ngio — channels_metadata is a custom
    # non-OME attr and the per-field omero block is read the same cheap way.
    """
    try:
        import fsspec
        u = f"{str(url).rstrip('/')}/zarr.json"
        so = {"token": "cloud"} if u.startswith("gs://") else {}
        fs, path = fsspec.core.url_to_fs(u, **so)
        with fs.open(path) as f:
            return json.load(f).get("attributes", {}) or {}
    except Exception as e:
        # A missing/unreadable zarr.json is the NORMAL fallback case (stores that
        # predate the plate-root channels_metadata), not an error worth a stderr
        # line every startup — debug so it's there when wanted, quiet otherwise.
        logging.debug("zarr.json attrs read failed for %s: %s", url, e)
        return {}


def _channels_metadata(zarr_root) -> list:
    """Plate-root ``channels_metadata`` (brieflow #10/#42) or [] when absent — all
    current stores predate it, so [] is the normal case, not an error."""
    cm = _read_zarr_attrs(zarr_root).get("channels_metadata", [])
    return cm if isinstance(cm, list) else []


# ── channel names from the acquisition metadata (#53) ────────────────────────────
# Decision 2026-11-02: derive the picker names from brieflow's phenotype
# `combined_metadata.parquet` — its ND2 filenames read
# `Well<W>_Channel<name>_<fluor>,<name>_<fluor>,…_Seq0000.nd2`, one per round —
# instead of a list typed into the launcher. Explicit PHE_CHANNEL_LABELS still wins.
_FLUOR_TOKENS = {"GFP", "YFP", "RFP", "CY3", "CY5", "CY7", "A594", "AF488", "AF555", "AF594", "AF647", "AF750", "IF", "GWS"}


def channel_tokens_from_filename(filename) -> list[str]:
    """The comma-separated channel tokens between ``Channel`` and ``_Seq``."""
    m = re.search(r"Channel(.+?)_Seq\d+", os.path.basename(str(filename)))
    return m.group(1).split(",") if m else []


def marker_from_channel_token(token) -> str:
    """``STMN2_CE_647`` → ``STMN2_CE``: trailing wavelength / fluorophore / stain
    tokens dropped, a two-letter lowercase species prefix (``msFUS``) dropped."""
    parts = str(token).split("_")
    while len(parts) > 1 and (parts[-1].isdigit() or parts[-1].upper() in _FLUOR_TOKENS):
        parts.pop()
    name = "_".join(parts)
    return name[2:] if re.match(r"^[a-z]{2}[A-Z]", name) else name


def markers_from_filenames(rows) -> list[str]:
    """`rows` = (round, filename) pairs, any repeats. One filename per round,
    rounds ascending, markers concatenated in acquisition order; a marker seen
    again gets ``_round<r>`` (DAPI in round 2 → ``DAPI_round2``)."""
    by_round = {}
    for rnd, fn in rows:
        key = -1 if rnd is None else int(rnd)
        by_round.setdefault(key, os.path.basename(str(fn)))
    out = []
    for rnd in sorted(by_round):
        for tok in channel_tokens_from_filename(by_round[rnd]):
            name = marker_from_channel_token(tok)
            if name in out and rnd >= 0:
                name = f"{name}_round{rnd}"
            out.append(name)
    return out


def channel_names_from_metadata(parquet_path) -> list[str]:
    """Marker names from brieflow's phenotype `combined_metadata.parquet`; [] when
    unreadable or without a `filename` column (the old fallbacks then apply)."""
    try:
        schema = ds.dataset(str(parquet_path)).schema
        cols = [c for c in ("filename", "round") if c in schema.names]
        if "filename" not in cols:
            return []
        t = ds.dataset(str(parquet_path)).to_table(columns=cols).to_pandas().drop_duplicates()
        rows = list(zip(t["round"] if "round" in t else [None] * len(t), t["filename"]))
        return markers_from_filenames(rows)
    except Exception as e:
        print(f"channel names: metadata unreadable ({e}); using the store's labels")
        return []


def _channel_labels(channels_metadata, n) -> list[str]:
    """index -> marker/full_label/name, gaps filled ``c{i}``, length ``n``. PURE.
    Mirrors brieflow's `_marker_labels_by_index` preference order exactly so the
    writer and this viewer agree."""
    labels = [f"c{i}" for i in range(n)]
    for ch in channels_metadata:
        i = ch.get("index")
        if not isinstance(i, int) or not (0 <= i < n):
            continue
        ann = ch.get("biological_annotation") or {}
        labels[i] = (ann.get("marker") or ann.get("full_label")
                     or ch.get("name") or f"c{i}")
    return labels


def _channel_display(zarr_root, field_url, n, metadata_parquet=None):
    """(labels, colors) for ``n`` channels. Order: an explicit PHE_CHANNEL_LABELS
    list; the acquisition metadata's ND2 channel names (#53); plate-root
    ``channels_metadata`` markers; the field's ``ome.omero.channels`` labels+colors
    (generic ``c0..cN`` on today's stores); else generic ``c{i}``. colors are hex
    (no '#') or None per channel. Never raises."""
    names = list(PHE_CHANNEL_LABELS) or (channel_names_from_metadata(metadata_parquet) if metadata_parquet else [])
    if names:
        labels = [names[i] if i < len(names) else f"c{i}" for i in range(n)]
        return labels, [None] * n
    cm = _channels_metadata(zarr_root)
    if cm:
        labels = _channel_labels(cm, n)
        colors = [None] * n
        for ch in cm:
            i = ch.get("index")
            if isinstance(i, int) and 0 <= i < n:
                colors[i] = ch.get("color")
        return labels, colors
    # Fallback: per-field omero channels (labels are generic c0..cN on current data).
    labels = [f"c{i}" for i in range(n)]
    colors = [None] * n
    ome = _read_zarr_attrs(field_url).get("ome", {}) or {}
    chans = (ome.get("omero", {}) or {}).get("channels", []) or []
    for i, ch in enumerate(chans[:n]):
        if ch.get("label"):
            labels[i] = ch["label"]
        colors[i] = ch.get("color")
    return labels, colors


# ── layer loading ─────────────────────────────────────────────────────────────
_PALETTE = ["blue", "green", "red", "magenta", "yellow", "cyan", "orange", "purple"]

# ── stacked sliders (#88) ─────────────────────────────────────────────────────
# napari has ONE dims model. It broadcasts a layer over *leading* dims the layer
# lacks, but not over length-1 dims. So in tile mode the SBS image is 4-D
# (cycle, base, y, x) and the PHE image 5-D (channel, 1, 1, y, x) whose two
# singleton axes are stretched by _BROADCAST_SCALE: any cycle/base slider value
# divided by the scale rounds to PHE index 0, so PHE stays visible everywhere
# while its own slider (axis 0) stays independent. 2-D layers (points, masks,
# channel overlays) broadcast everywhere by themselves. Verified in-image on
# napari 0.9 (2026-10-30). Whole-well mode keeps its (c, y, x) mosaic.
_BROADCAST_SCALE = 1000

# #130: the SBS stack is drawn translucent (#84), so at opacity 1 it hides the
# PHE image under it in the Both view; 0.6 shows both. The layer slider adjusts.
SBS_OPACITY = 0.6


def _parse_base_order(value) -> list[str]:
    """SBS base-channel order along the stack's `z` axis. Default = brieflow's
    `extract_bases(bases="GTAC")` with DAPI as channel 0 → DAPI, G, T, A, C;
    `SBS_BASE_ORDER` overrides (comma list)."""
    v = (value or "").strip()
    return [s.strip() for s in v.split(",") if s.strip()] if v else ["DAPI", "G", "T", "A", "C"]


SBS_BASE_ORDER = _parse_base_order(os.environ.get("SBS_BASE_ORDER"))

# #103: default colour per SBS base when it is picked as its own overlay layer
# (unknown base names fall back to the shared palette). ponytail: a dict, not a
# config knob — the layer-controls colormap (and Lock) override it anyway.
_SBS_BASE_COLORS = {"DAPI": "gray", "G": "green", "T": "red", "A": "magenta", "C": "cyan"}


def _picker_choices(ch_labels) -> list:
    """Channel-picker entries: the phenotype markers (value = channel index),
    then one `SBS_<base>` per SBS base (value = ("SBS", base index)) — #103."""
    return [(lab, i) for i, lab in enumerate(ch_labels)] + \
           [(f"SBS_{b}", ("SBS", k)) for k, b in enumerate(SBS_BASE_ORDER)]


def _pick_label(pick, ch_labels) -> str:
    """Display name of a picker value (int = PHE channel, ("SBS", k) = SBS base)."""
    if isinstance(pick, tuple):
        k = pick[1]
        return f"SBS_{SBS_BASE_ORDER[k]}" if k < len(SBS_BASE_ORDER) else f"SBS_{k}"
    return ch_labels[pick] if pick < len(ch_labels) else f"c{pick}"


def _tile_axis_labels() -> tuple:
    """Slider labels for tile mode: PHE channel on top, then SBS cycle, then
    SBS base with the base order spelled out."""
    return ("PHE ch", "SBS cycle", "SBS base " + "·".join(SBS_BASE_ORDER), "y", "x")


def _index_kind(tag_kind) -> str:
    """PHE fields are brieflow *tiles*, SBS fields are *sites* (#67)."""
    return "site" if str(tag_kind).upper().startswith("SBS") else "tile"


def _layer_name(tag, field, what=None, tag_kind=None) -> str:
    """One place for every per-field layer name, so the bracket says which
    index it is: ``PHE cells [tile 443]``, ``SBS matches [site 135]``,
    ``MAP2 [tile 443]`` (#67 — ``SBS nuclei [135]`` was read as "135 objects").
    `tag_kind` overrides the modality when `tag` is a marker name."""
    kind = _index_kind(tag_kind or tag)
    head = f"{tag} {what}" if what else str(tag)
    return f"{head} [{kind} {field}]"
# Max channels in the opt-in tile-mode overlay (#7, raised in #34). Measured in the
# image under Xvfb on plate 4 A1 field 443 (bench: 1/2/4/8 channels → add 4.3/2.9/5.0/9.4 s,
# pan draw 0.016/0.029/0.032/0.060 s, RSS 1.0/1.2/1.6/2.1 GB): 8 = every marker of this
# screen at ~1.2 s per layer and a 60 ms frame. Override with PHE_OVERLAY_CAP.
CAP = int(os.environ.get("PHE_OVERLAY_CAP", "8"))


# #207: opt-in. 0 (default) keeps #203's level-0 windows. 1 reads about a quarter of
# the bytes (VM, plate 4 A/1: contrast read ~0.17-0.25 s faster per PHE field, whole
# field load ~0.06-0.2 s faster; Show SBS ~2.3 s per field with ~2 matched SBS sites,
# about 1 s per site) but the smoothed level misses the few bright pixels that set the
# max: a median 5 % and at worst 31 % lower max on plate 4, and napari's slider range
# narrows with it. Clamped to the coarsest level a store has, so single-level stores
# never change.
CONTRAST_LEVEL = max(0, int(os.environ.get("CONTRAST_LEVEL", "0")))


def _window_level(levels):
    """#207: the pyramid level a contrast window is read from (finest first list)."""
    return levels[min(CONTRAST_LEVEL, len(levels) - 1)]


def _contrast_limits(data):
    """Contrast limits from the FIRST channel slice only.

    #202: callers pass the FINEST pyramid level. A coarser level is cheaper to read
    but Gaussian-smoothed, which averages away the few bright pixels that set the
    max (plate 4 phenotype ch0: level 0 [338, 15870], level 4 [524, 5597]); napari
    also pins the slider range to these limits. A strided view of level 0 saves no
    I/O (each 1024^2 chunk holds every channel) and still misses the max.

    With a lazy dask-backed image, napari would otherwise call ``.min()/.max()``
    across the whole (c,y,x) array to auto-scale — forcing a read of every
    channel and defeating the lazy slice read. Computing from channel 0 alone is
    one ~11 MB read. Works on dask (``.compute()``) or numpy input. Returns
    ``None`` (napari auto-contrast) when the slice is degenerate (min == max),
    since a zero-width window would render blank.

    Trade-off: one window is shared across all channels, so a channel whose
    intensity range differs from channel 0 may look flat until the user hits
    napari's auto-contrast. Reading per-channel limits would require reading
    every channel, which is exactly the cost we're avoiding.
    """
    first = data[0]
    if hasattr(first, "compute"):
        first = first.compute()
    lo, hi = float(first.min()), float(first.max())
    if hi <= lo:
        return None
    return [lo, hi]


def _contrast_windows(level, indices) -> dict:
    """#95: the contrast windows of several channels of a (c, y, x) level from ONE
    read. `_contrast_limits` per channel paid the full read latency once per picked
    channel (plate 4's store has no pyramid, so each was a 20 MB channel over GCS,
    ~0.5 s, eight in a row); one dask compute over the picked channels fetches their
    chunks concurrently (~1 s for eight). Same result per channel: ``[lo, hi]``, or
    ``None`` for a flat channel (napari auto-contrast). Transient memory is the
    picked channels of that level (164 MB for 8 full-res channels on plate 4)."""
    idx = list(dict.fromkeys(int(i) for i in indices))
    if not idx:
        return {}
    block = level[idx]
    if hasattr(block, "compute"):
        block = block.compute()
    out = {}
    for k, i in enumerate(idx):
        lo, hi = float(block[k].min()), float(block[k].max())
        out[i] = None if hi <= lo else [lo, hi]
    return out


def _pyramid_arrays(container, kind=None) -> list:
    """One lazy dask array per pyramid level, finest first, shaped for the
    stacked-slider layout (#88):

    - ``kind="PHE"``: field (t, c, z, y, x) → (c, 1, 1, y, x) — channel axis first,
      two singleton axes that `_add_store` stretches so PHE broadcasts over the
      SBS sliders.
    - ``kind="SBS"``: field (t, c, z, y, x) → (c, z, y, x) = (cycle, base, y, x).
    - default (whole-well mosaic and anything else): squeeze to (c, y, x) as before.

    #204: the levels are opened concurrently. Each open is ~150-180 ms of metadata
    reads over GCS, so a 5-level field spent ~0.8 s here one level after another
    (~0.3 s in parallel). Single-level stores cost the same as before.
    """
    paths = list(container.level_paths)
    with ThreadPoolExecutor(max_workers=max(1, len(paths))) as ex:      # map keeps finest-first order
        arrays = list(ex.map(lambda p: container.get_image(path=p).get_array(mode="dask"), paths))
    out = []
    for arr in arrays:
        if kind == "SBS" and arr.ndim == 5:
            arr = arr[0]                                  # (cycle, base, y, x)
        elif kind == "PHE" and arr.ndim == 5:
            arr = arr[0, :, 0, :, :][:, None, None, :, :]  # (c, 1, 1, y, x)
        elif arr.ndim == 5:
            arr = arr[0, :, 0, :, :]
        elif arr.ndim == 4:
            arr = arr[:, 0, :, :]
        elif arr.ndim == 2:
            arr = arr[None, :, :]
        out.append(arr)
    return out


def common_area(arr):
    """#200: (y0, y1, x0, x1) of the part of the tile where every channel has data,
    or None when that is the whole tile.

    Round alignment translates each later round onto round 1 and fills the
    uncovered strip with zeros; a translation leaves a full-width band, so the
    non-zero extent along the center row and column gives each channel's edges.
    Only those two lines are read (`arr` may be lazy, (c, y, x) or the PHE
    (c, 1, 1, y, x)). A channel with no data on a line is skipped rather than
    collapsing the box. # ponytail: center lines only — a rotation-only or
    non-rectangular blank area would need a full-tile scan.
    """
    a = arr[:, 0, 0] if arr.ndim == 5 else arr
    h, w = (int(n) for n in a.shape[-2:])
    row, col = a[:, h // 2, :], a[:, :, w // 2]
    if hasattr(row, "compute"):
        import dask
        row, col = dask.compute(row, col)      # one graph: the shared center chunk is read once
    box = []
    for lines, n in ((np.asarray(col), h), (np.asarray(row), w)):
        lo, hi = 0, n
        for v in lines:
            nz = np.flatnonzero(v)
            if nz.size:
                lo, hi = max(lo, int(nz[0])), min(hi, int(nz[-1]) + 1)
        box += [lo, hi]
    return None if box == [0, h, 0, w] else tuple(box)


# #98: coarsest pyramid level of the well mosaic, kept in memory by the prefetch
# (url -> numpy, ~170 MB for plate 4 A/1) so the first Whole-well toggle does not
# read it. `_show_whole_well` swaps it in for the lazy last level when shapes match.
_WELL_COARSE: dict = {}


def _well_prefetch(well_image_url, merge_parquet, placement_parquet):
    """#98: warm the whole-well inputs in the background after the first field —
    open the mosaic (cached), compute its coarsest level into `_WELL_COARSE`, and
    build the canvas points (lru-cached). Zarr/parquet reads only; no Qt. Measured
    on the VM this is ~6.5 s that used to sit inside the first toggle."""
    try:
        opened = _open_well_image(str(well_image_url))
        if opened is None:
            return
        container, canvas = opened
        levels = _pyramid_arrays(container)
        coarse = levels[-1]
        _WELL_COARSE[str(well_image_url)] = np.asarray(coarse.compute() if hasattr(coarse, "compute") else coarse)
        _well_points_full(str(merge_parquet), str(placement_parquet), _canvas_key(canvas))
        print("whole well: prefetched the coarsest level and the matched cells")
    except Exception as e:
        print(f"whole well: prefetch skipped ({e})")


@functools.lru_cache(maxsize=1)
def _open_well_image(url):
    """(container, positions_canvas attrs) for the well mosaic, or None when the
    store is absent/unreadable or lacks the canvas frame. Tolerant: a well without
    a rendered image just has no Whole-well mode. Cached: the prefetch (#98) and
    the toggle share one open (2 s over GCS)."""
    try:
        container = ngio.open_ome_zarr_container(str(url), mode="r")
    except Exception as e:
        print(f"whole well: no well image at {url} ({e})")
        return None
    canvas = _read_zarr_attrs(str(url)).get("positions_canvas")
    if not canvas:
        print(f"whole well: {url} has no positions_canvas attribute")
        return None
    return container, canvas


def sbs_to_phe_affine(placement, phe_tile, sbs_site, n=9):
    """3×3 affine taking SBS site pixels (i1, j1) to PHE tile pixels (i0, j0) (#32).

    Both modalities' placements map tile pixels to the shared µm frame
    (`placement.tile_pixel_to_um`, affine + small radial terms). The composition
    SBS px → µm → PHE px is fitted by least squares on an n×n grid over the PHE
    tile, so the overlay is exact where it matters (inside the tile). Measured on
    plate 4 A1 against merge cell pairs: median residual 4–7 PHE px (~2 µm), vs
    ~1,500 px unregistered. `placement` is the full two-modality dict."""
    import placement as _pl
    phe, sbs = placement["phenotype"], placement["sbs"]
    hs, ws = sbs["dimensions"]
    si, sj = np.meshgrid(np.linspace(0, hs - 1, n), np.linspace(0, ws - 1, n), indexing="ij")
    spx = np.column_stack([si.ravel(), sj.ravel()])
    sum_ = _pl.tile_pixel_to_um(sbs, int(sbs_site), spx)
    inv_sbs, *_ = np.linalg.lstsq(np.column_stack([sum_, np.ones(len(sum_))]), spx, rcond=None)
    h, w = phe["dimensions"]
    pi, pj = np.meshgrid(np.linspace(0, h - 1, n), np.linspace(0, w - 1, n), indexing="ij")
    ppx = np.column_stack([pi.ravel(), pj.ravel()])
    pum = _pl.tile_pixel_to_um(phe, int(phe_tile), ppx)
    spx_of_phe = np.column_stack([pum, np.ones(len(pum))]) @ inv_sbs          # µm → SBS px
    M, *_ = np.linalg.lstsq(np.column_stack([spx_of_phe, np.ones(len(spx_of_phe))]), ppx, rcond=None)
    aff = np.eye(3)
    aff[:2, :2] = M[:2].T
    aff[:2, 2] = M[2]
    return aff


def _affine_for_ndim(aff3, ndim):
    """Embed a 2-D (y, x) affine into the last two axes of an `ndim`-D layer
    (identity on leading axes such as channel/cycle). None stays None."""
    if aff3 is None:
        return None
    out = np.eye(ndim + 1)
    out[ndim - 2:ndim, ndim - 2:ndim] = aff3[:2, :2]
    out[ndim - 2:ndim, ndim] = aff3[:2, 2]
    return out


@functools.lru_cache(maxsize=1)
def _full_placement_for(placement_path):
    """Both modalities' placement for the well, read once."""
    import placement as _pl
    return _pl.load_placement(str(placement_path))


def sbs_registration(phe_field, sbs_site):
    """The SBS→PHE affine for this tile/site pair, or None (unregistered display,
    as before #32) when the placement is missing or either id is unknown."""
    try:
        aff = sbs_to_phe_affine(_full_placement_for(str(PLACEMENT_PARQUET)), int(phe_field), int(sbs_site))
        print(f"SBS site {sbs_site} registered onto PHE tile {phe_field}: "
              f"scale {np.hypot(aff[0, 0], aff[1, 0]):.4f}, shift ({aff[0, 2]:.0f}, {aff[1, 2]:.0f}) px")
        return aff
    except Exception as e:
        print(f"SBS site {sbs_site} shown unregistered on PHE tile {phe_field} ({e})")
        return None


def _overlap_mask(shape, aff_this, others, level_scale: float = 1.0):
    """Overlap of SBS sites (#84/#103): bool (y, x) over this site's pixels at one
    pyramid level, True where the pixel lands inside an already-drawn site's
    footprint. The translucent SBS stack does not need it (later sites simply
    cover earlier ones); the additive per-base overlays do. `aff_this`
    and each `others[i][0]` are the 3×3 site→PHE affines from `sbs_registration`;
    `others[i][1]` is that site's level-0 (y, x) shape; `level_scale` = level-0
    pixels per pixel at this level. None when this site is unregistered."""
    if aff_this is None or not others:
        return None
    h, w = int(shape[-2]), int(shape[-1])
    ii, jj = np.meshgrid(np.arange(h) * level_scale, np.arange(w) * level_scale, indexing="ij")
    pts = np.stack([ii.ravel(), jj.ravel(), np.ones(ii.size)])          # (3, N) level-0 site px
    phe = np.asarray(aff_this) @ pts
    mask = np.zeros(ii.size, dtype=bool)
    for aff_other, (oh, ow) in others:
        if aff_other is None:
            continue
        o = np.linalg.inv(np.asarray(aff_other)) @ phe
        mask |= (o[0] >= 0) & (o[0] < oh) & (o[1] >= 0) & (o[1] < ow)
    return mask.reshape(h, w)


def _site_shape(container) -> tuple:
    """Level-0 (y, x) of an SBS site, from the lazy array's metadata (no read)."""
    return tuple(int(n) for n in _pyramid_arrays(container, kind="SBS")[0].shape[-2:])


def _add_store(viewer, well, field: str, tag: str, visible: bool = True, affine=None):
    """Add one store's stack for `field` as a SINGLE image layer with a channel slider.

    Deliberately NOT `channel_axis=0`: on the GPU-less xpra box every napari
    layer synchronously builds a Qt controls widget (~15-20 s each), so splitting
    the 16-channel phenotype into 16 layers cost ~5 min/field. One layer with a
    channel slider makes load time ~constant in channel count. Trade-off:
    channels are viewed one at a time, not additively blended.

    The image is read **lazily** via ngio's dask mode: napari fetches only the
    displayed channel slice (~11 MB) instead of eagerly reading all 16 channels
    (~184 MB) up front. Explicit `contrast_limits` keep napari from computing a
    window over the whole array (which would force reading every channel). See
    the load-perf design note in Obsidian for the full justification.

    When the store carries a real pyramid (brieflow #43+), every level is passed
    as a lazy dask list with `multiscale=True` so napari owns zoom-driven level
    selection (issue #8). Pre-#43 stores are single-level: the `len > 1` guard
    falls back to exactly the old single-array behavior (no regression).
    """
    container = well.get_image(field)          # OmeZarrContainer for this field
    # One lazy dask array per pyramid level, finest→coarsest, shaped per kind (#88).
    kind = "SBS" if str(tag).upper().startswith("SBS") else "PHE"
    pyramids = _pyramid_arrays(container, kind=kind)
    multiscale = len(pyramids) > 1
    extra = {}
    if kind == "SBS":
        extra["opacity"] = SBS_OPACITY
    if kind == "PHE":
        # stretch the two singleton (cycle, base) axes so PHE shows at every
        # SBS slider position; its own channel axis keeps scale 1
        extra["scale"] = (1, _BROADCAST_SCALE, _BROADCAST_SCALE, 1, 1)
    viewer.add_image(
        pyramids if multiscale else pyramids[0],
        name=_layer_name(tag, field),
        colormap="gray",
        # #84: SBS sites are drawn translucent so where two sites
        # overlap the later one simply covers the earlier — no doubled strip.
        # PHE stays additive. Lower the SBS layer opacity to see PHE through it.
        blending="translucent" if kind == "SBS" else "additive",
        visible=visible,
        multiscale=multiscale,
        # #202: finest level (unless CONTRAST_LEVEL is set, #207), so the window (and
        # the slider range napari derives from it) is the level-0 min/max, as on
        # single-level stores. Coarse levels are smoothed and lose the few bright pixels
        # that set the max.
        contrast_limits=_contrast_limits(_window_level(pyramids)),   # #207: level 0 unless opted in
        affine=_affine_for_ndim(affine, pyramids[0].ndim),   # #32: SBS onto the PHE frame
        **extra,
    )
    return container


def _hex_to_colormap(hexstr, name):
    """napari black->#hex Colormap, or None if the hex is unparseable (falls back
    to the palette). # ponytail: single-color ramp so an additive channel renders
    in its metadata/omero color instead of a generic palette entry."""
    try:
        h = str(hexstr).lstrip("#")
        rgb = [int(h[i:i + 2], 16) / 255 for i in (0, 2, 4)]
        from napari.utils.colormaps import Colormap
        return Colormap([[0, 0, 0], rgb], name=name)
    except Exception:
        return None


try:   # the colormaps napari ships, frozen before any ramp of ours is registered (#116)
    from napari.utils.colormaps import AVAILABLE_COLORMAPS as _AC
    _BUILTIN_COLORMAPS = frozenset(_AC)
except Exception:
    _BUILTIN_COLORMAPS = frozenset()


def _colormap_to_json(cmap) -> dict:
    """A napari colormap as `{"name": …}` for one napari ships, else name +
    `"colors"` so it rebuilds in a fresh session — #116. Checked against the
    *shipped* set, not AVAILABLE_COLORMAPS: napari registers a custom ramp
    (the metadata/omero ones from `_hex_to_colormap`) under its name as soon
    as it is set on a layer, which made them look built-in in-process."""
    if isinstance(cmap, str) or cmap is None:
        return {"name": cmap or "gray"}
    name = getattr(cmap, "name", None) or "custom"
    colors = getattr(cmap, "colors", None)
    if name in _BUILTIN_COLORMAPS or colors is None:
        return {"name": name}
    return {"name": name, "colors": [[float(v) for v in c] for c in colors]}


def _colormap_from_json(d):
    """Inverse of `_colormap_to_json`: a name napari knows, else a Colormap rebuilt
    from the stored colors (#117)."""
    d = d or {}
    name, colors = d.get("name") or "gray", d.get("colors")
    if not colors:
        return name
    try:
        from napari.utils.colormaps import AVAILABLE_COLORMAPS, Colormap
        return name if name in AVAILABLE_COLORMAPS else Colormap(colors, name=name)
    except Exception:
        return name


# #116/#117: where named presets live. The launcher mounts a VM directory here so
# files survive a relaunch and can be copied off for sharing.
STYLE_PRESET_DIR = Path(os.environ.get("NAPARI_STYLE_PRESETS", "~/.napari-ops-presets")).expanduser()


def _preset_path(name: str) -> Path:
    """`<STYLE_PRESET_DIR>/<name>.json`, the name reduced to a safe file stem."""
    stem = re.sub(r"[^\w.-]+", "_", (name or "").strip()).strip("_") or "default"
    return STYLE_PRESET_DIR / f"{stem}.json"


def _preset_names(*_) -> list:
    """#144: the saved presets, by file stem, sorted — the `Saved` dropdown's choices.
    magicgui calls a `choices` callable with the widget as its argument; accept and ignore it."""
    try:
        return sorted(p.stem for p in STYLE_PRESET_DIR.glob("*.json"))
    except Exception:
        return []


def _preset_groups(data: dict) -> tuple:
    """#144: (PHE keys, SBS keys) of a preset — `SBS_<base>` is the SBS group, the
    marker names and `PHE ch <k>` the PHE group. Order as stored."""
    keys = list((data or {}).get("channels") or {})
    return [k for k in keys if not str(k).startswith("SBS_")], [k for k in keys if str(k).startswith("SBS_")]


def _preset_coverage(data: dict) -> str:
    """#144: one status line saying what a preset holds, e.g. `PHE: MAP2, TDP43 · SBS: none`."""
    phe, sbs = _preset_groups(data)
    return f"PHE: {', '.join(phe) or 'none'} · SBS: {', '.join(sbs) or 'none'}"



class ChannelStyleLock:
    """Per-marker colormap + contrast limits remembered while locked (issue #62). PURE.

    Keyed by marker *name*, not layer or channel index, so a style survives the
    per-field layer teardown and a reordered channel list. While ``on``:
    ``remember`` stores the style the user set and ``style_for`` hands it back to
    the overlay builder; the lock follows further adjustments because every
    adjustment calls ``remember`` again. Turning the lock off forgets everything,
    so new layers come up with the defaults; markers never styled keep their
    defaults even while locked. Session-only — persistence is a follow-on.
    """
    def __init__(self):
        self._on = False
        self.styles: dict = {}          # marker -> (colormap, contrast_limits)
        self.ranges: dict = {}          # marker -> contrast_limits_range (the slider span)
        self.gammas: dict = {}          # marker -> gamma (#116: only when the user set one)

    @property
    def on(self) -> bool:
        return self._on

    @on.setter
    def on(self, value: bool):
        self._on = bool(value)
        if not self._on:
            self.styles.clear()
            self.ranges.clear()
            self.gammas.clear()

    def remember(self, marker, colormap, contrast_limits, contrast_limits_range=None, gamma=None):
        """Store the style; the slider range travels with it because napari sets
        ``contrast_limits_range = contrast_limits`` when limits are passed to
        ``add_image``, which parks both handles at the ends and reads as a reset."""
        if self._on and marker:
            self.styles[marker] = (colormap, tuple(float(v) for v in contrast_limits))
            if contrast_limits_range is not None:
                self.ranges[marker] = tuple(float(v) for v in contrast_limits_range)
            if gamma is not None:
                self.gammas[marker] = float(gamma)

    def style_for(self, marker):
        """(colormap, contrast_limits) to apply, or (None, None) for the defaults."""
        return self.styles.get(marker, (None, None)) if self._on else (None, None)

    def range_for(self, marker):
        """Slider span to restore, or None."""
        return self.ranges.get(marker) if self._on else None

    def gamma_for(self, marker):
        """Gamma to restore, or None (#116)."""
        return self.gammas.get(marker) if self._on else None

    def attach(self, layer, marker):
        """Keep the stored style in step with the layer's controls (best-effort:
        a layer without these events just isn't tracked)."""
        def _capture(_evt=None, ly=layer, m=marker):
            if getattr(self, "_applying", False):   # our own apply() echoing back, not the user
                return
            self.remember(m, ly.colormap, ly.contrast_limits,
                          getattr(ly, "contrast_limits_range", None), getattr(ly, "gamma", None))
        try:
            layer.events.colormap.connect(_capture)
            layer.events.contrast_limits.connect(_capture)
        except Exception as e:
            print(f"style lock: cannot track {marker}: {e}")
        with contextlib.suppress(Exception):          # gamma is newer than the fakes (#116)
            layer.events.gamma.connect(_capture)

    # ── export / import as one JSON preset (#116, #117) ──────────────────────────
    def snapshot(self, live: dict) -> dict:
        """JSON-ready preset: the shown layers (`live`, marker -> layer) as they are
        right now, plus every marker the store remembers but is not shown. Works
        with the lock off (then it is just the shown layers)."""
        chans = {}
        for m, (cmap, limits) in self.styles.items():
            chans[m] = {"colormap": _colormap_to_json(cmap), "contrast_limits": list(limits),
                        "contrast_limits_range": list(r) if (r := self.ranges.get(m)) else None,
                        "gamma": self.gammas.get(m)}
        for m, ly in live.items():
            rng = getattr(ly, "contrast_limits_range", None)
            g = getattr(ly, "gamma", None)
            chans[m] = {"colormap": _colormap_to_json(ly.colormap),
                        "contrast_limits": [float(v) for v in ly.contrast_limits],
                        "contrast_limits_range": [float(v) for v in rng] if rng is not None else None,
                        "gamma": float(g) if g is not None else None}
        return {"version": 1, "channels": chans}

    def load(self, data: dict, known=None):
        """Turn the lock on and remember every channel of the preset whose marker
        is in `known` (None = all). Returns (applied, skipped) marker lists; an
        unknown `version` raises before anything is touched (#117: warn, skip,
        never hard-fail on a missing channel)."""
        if data.get("version") != 1:
            raise ValueError(f"unknown preset version {data.get('version')!r}")
        self.on = True
        applied, skipped = [], []
        for m, st in (data.get("channels") or {}).items():
            if known is not None and m not in known:
                skipped.append(m)
                continue
            self.remember(m, _colormap_from_json(st.get("colormap")), st["contrast_limits"],
                          st.get("contrast_limits_range"), st.get("gamma"))
            applied.append(m)
        return applied, skipped

    # ── base PHE layer, per channel index (#91) ──────────────────────────────────
    @staticmethod
    def base_key(channel) -> str:
        """Store key for the base `PHE [tile N]` layer's channel `channel`."""
        return f"PHE ch {int(channel)}"

    def apply(self, layer, key):
        """Put the stored style for `key` on `layer`; True when something was applied."""
        cmap, limits = self.style_for(key)
        if limits is None:
            return False
        self._applying = True
        try:
            rng = self.range_for(key)
            if rng is not None:
                layer.contrast_limits_range = rng
            if cmap is not None:
                layer.colormap = cmap
            layer.contrast_limits = limits
            g = self.gamma_for(key)
            if g is not None:
                layer.gamma = g
        finally:
            self._applying = False
        return True

    _apply = apply

    def apply_base(self, layer, channel):
        """A fresh field's PHE layer comes up in the stored style of the channel shown."""
        return self._apply(layer, self.base_key(channel))

    def attach_base(self, layer, viewer, axis: int = 0):
        """Track the base PHE layer per channel index: adjustments are remembered
        under the channel the slider shows, and moving the slider reapplies that
        channel's stored style. One slider hook at a time (a new field's layer
        replaces the previous one)."""
        self._applying = getattr(self, "_applying", False)

        def _channel():
            try:
                return int(viewer.dims.current_step[axis])
            except Exception:
                return 0

        def _capture(_evt=None, ly=layer):
            if getattr(self, "_applying", False):
                return
            self.remember(self.base_key(_channel()), ly.colormap, ly.contrast_limits,
                          getattr(ly, "contrast_limits_range", None), getattr(ly, "gamma", None))

        def _on_step(_evt=None, ly=layer):
            self._apply(ly, self.base_key(_channel()))

        try:
            layer.events.colormap.connect(_capture)
            layer.events.contrast_limits.connect(_capture)
            with contextlib.suppress(Exception):
                layer.events.gamma.connect(_capture)
            old = getattr(self, "_base_step_cb", None)
            if old is not None:
                with contextlib.suppress(Exception):
                    viewer.dims.events.current_step.disconnect(old)
            viewer.dims.events.current_step.connect(_on_step)
            self._base_step_cb = _on_step
        except Exception as e:
            print(f"style lock: cannot track the base PHE layer: {e}")


def _add_channel_overlay(viewer, well, field, indices, labels, colors, lock=None) -> list[str]:
    """Additive per-channel overlay for the picker-selected `indices` (capped at
    CAP). Mirrors `_add_store`'s lazy dask slice + `_contrast_limits`: each channel
    is its own single-channel layer named by marker/label and colored by its
    metadata/omero hex when present, else the palette. A locked style for the
    marker (`lock`, #62) wins over both and skips the default contrast read.
    Returns the layer names added so the caller can remove them on rebuild."""
    container = well.get_image(field)
    # #90: the same pyramid levels as the base `PHE [tile N]` layer, one channel
    # each, so both layers always draw the same level with the same transform
    # (a single full-res overlay sat a few px off the base at coarser levels).
    levels = _pyramid_arrays(container)            # (c, y, x) per level, finest first
    multiscale = len(levels) > 1
    picked = list(indices[:CAP])
    styles = {i: (lock.style_for(labels[i]) if lock else (None, None)) for i in picked}
    # #95: ONE read for every channel without a locked window, not one per channel.
    # #202: of the finest level (unless CONTRAST_LEVEL is set, #207), as _add_store
    # (coarse levels narrow the window).
    windows = _contrast_windows(_window_level(levels), [i for i in picked if not styles[i][1]])   # #207
    names = []
    for k, i in enumerate(picked):
        locked_cmap, locked_limits = styles[i]
        cmap = locked_cmap or (_hex_to_colormap(colors[i], labels[i]) if colors[i] else None)
        name = _layer_name(labels[i], field, tag_kind="PHE")
        layer = viewer.add_image(
            [lv[i] for lv in levels] if multiscale else levels[0][i],
            name=name,
            colormap=cmap or _PALETTE[k % len(_PALETTE)],
            blending="additive",
            multiscale=multiscale,
            contrast_limits=locked_limits or windows.get(i),
        )
        if lock is not None:
            rng = lock.range_for(labels[i])
            if rng is not None and locked_limits:
                # Restore the slider span, then the handles (range first: napari
                # clamps limits into the range).
                with contextlib.suppress(Exception):
                    layer.contrast_limits_range = rng
                    layer.contrast_limits = locked_limits
            if (g := lock.gamma_for(labels[i])) is not None:       # #116
                with contextlib.suppress(Exception):
                    layer.gamma = g
            lock.attach(layer, labels[i])
        names.append(name)
    return names


def _add_sbs_base_overlay(viewer, sbs_well, field, sites, bases, lock=None) -> list[str]:
    """#103: one coloured, additively blended layer per picked SBS base and per
    overlapping SBS site (#84), named `SBS_G [site 150]`. Data is the site's
    pyramid sliced to that base, `(cycle, 1, y, x)`, with the singleton base axis
    stretched by _BROADCAST_SCALE so the layer shows at every base-slider position
    while still following the cycle slider; registered onto the PHE tile like the
    SBS stack. Lock (#62) keyed by the `SBS_<base>` label, as for PHE markers."""
    names = []
    built = []                                   # (affine, level-0 shape) of sites already drawn
    for site in sites:
        try:
            levels = _pyramid_arrays(sbs_well.get_image(site), kind="SBS")   # (cycle, base, y, x) per level
        except Exception as e:
            print(f"SBS base overlay: cannot open site {site}: {e}")
            continue
        aff3 = sbs_registration(field, site)
        if built and aff3 is not None:
            # additive layers would double where sites overlap: zero this site's
            # pixels on ground an earlier site already covers (lazy mask per level)
            full = levels[0].shape[-1]
            levels = [lv * ~m if (m := _overlap_mask(lv.shape[-2:], aff3, built, level_scale=full / lv.shape[-1])) is not None and m.any() else lv
                      for lv in levels]
        if aff3 is not None:
            built.append((aff3, tuple(int(n) for n in levels[0].shape[-2:])))
        aff = _affine_for_ndim(aff3, 4)
        multiscale = len(levels) > 1
        styles = {k: lock.style_for(_pick_label(("SBS", k), [])) if lock else (None, None) for k in bases}
        # #206: ONE read of cycle 0 for every base without a locked window (as #95 for PHE):
        # a level-0 chunk holds every cycle and base, so a read per base re-read it each time.
        windows = _contrast_windows(_window_level(levels)[0], [k for k in bases if not styles[k][1]])
        for k in bases:
            label = _pick_label(("SBS", k), [])
            locked_cmap, locked_limits = styles[k]
            data = [lv[:, k:k + 1] for lv in levels]
            layer = viewer.add_image(
                data if multiscale else data[0],
                name=_layer_name(label, site, tag_kind="SBS"),
                colormap=locked_cmap or _SBS_BASE_COLORS.get(SBS_BASE_ORDER[k] if k < len(SBS_BASE_ORDER) else "", _PALETTE[k % len(_PALETTE)]),
                blending="additive",
                multiscale=multiscale,
                scale=(1, _BROADCAST_SCALE, 1, 1),
                affine=aff,
                contrast_limits=locked_limits or windows.get(k),   # #202 / #207, cycle 0
            )
            if lock is not None:
                rng = lock.range_for(label)
                if rng is not None and locked_limits:
                    with contextlib.suppress(Exception):
                        layer.contrast_limits_range = rng
                        layer.contrast_limits = locked_limits
                if (g := lock.gamma_for(label)) is not None:       # #116
                    with contextlib.suppress(Exception):
                        layer.gamma = g
                lock.attach(layer, label)
            names.append(layer.name)
    return names


# ── matched-cell overlay ────────────────────────────────────────────────────────
# Last slider-chosen point size; new fields inherit it — issue #14.
# ponytail: a module global instead of threading a size param through _go_load →
# _load_field → _load_modality → _add_points — same effect, far smaller diff.
_POINT_SIZE = 12

# Coordinates: _0 = PHENOTYPE (tile, i_0, j_0), _1 = SBS (site, i_1, j_1).
# Identity: brieflow's call_cells writes cell_barcode_0 / gene_symbol_0 as the
# cell's PRIMARY barcode call and cell_barcode_1 / gene_symbol_1 as the SECONDARY
# (top-N per cell), so the _1 identity columns are not "the SBS side" — they are
# None on 62 % of plate 4 A/1 rows (#145). Both modalities show the primary call.
# (field_col, i_col, j_col, barcode_col, gene_col). `mapped_single_gene` is a
# bool flag, NOT the gene name — color by gene_symbol_0 instead.
_MODALITY = {
    "SBS": ("site", "i_1", "j_1", "cell_barcode_0", "gene_symbol_0"),
    "PHE": ("tile", "i_0", "j_0", "cell_barcode_0", "gene_symbol_0"),
}


def _start_thread(fn, *args, name=None):
    """Daemon thread for I/O that must not block the UI (#97, #98). Workers only
    read stores and write plain attributes; Qt objects stay on the GUI thread."""
    import threading
    th = threading.Thread(target=fn, args=args, daemon=True, name=name)
    th.start()
    return th


def _gui_timer(callback, ms):
    """A repeating QTimer on the GUI thread calling `callback`, or None when
    there is no QApplication (tests, headless probes)."""
    try:
        from qtpy.QtCore import QTimer
        from qtpy.QtWidgets import QApplication
        if QApplication.instance() is None:
            return None
        t = QTimer()
        t.setInterval(int(ms))
        t.timeout.connect(callback)
        t.start()
        return t
    except Exception:
        return None


def _phe_match_counts(parquet_path) -> dict:
    """{tile: n PHE matches} — from the in-memory well table when it is warm
    (#96, no I/O), else a single scan of the merge parquet's tile column.
    Tolerant like the rest of the viewer: any read failure yields {}
    (all fields report 0) rather than raising."""
    try:
        col = _MODALITY["PHE"][0]  # "tile"
        warm = _warm_well_table(parquet_path)
        if warm is not None:
            counts = warm[col].value_counts()
        else:
            counts = ds.dataset(str(parquet_path)).to_table(columns=[col]) \
                       .to_pandas()[col].value_counts()
        return {int(k): int(v) for k, v in counts.items()}
    except Exception as e:
        print(f"PHE match-count scan failed for {parquet_path}: {e}")
        return {}


def matched_sbs_sites(parquet_path, field_id) -> list[int]:
    """Every SBS site whose cells matched phenotype tile `field_id`, most matched
    cells first (ties: lower site first); [] on no match / unreadable.

    PHE tiles and SBS sites are different grids (different magnification), so
    PHE tile N is not SBS site N (#20); the merge parquet says which site each
    PHE cell matched. A tile near a site boundary matches several sites (#84:
    tile 419 ↔ 150 + 151), and each needs its own registered SBS stack.
    """
    try:
        warm = _warm_well_table(parquet_path)               # #115: no I/O when the table is in memory
        if warm is not None and "site" in warm.columns:
            sites = warm.loc[warm["tile"] == int(field_id), "site"]
        else:
            sites = ds.dataset(str(parquet_path)).to_table(
                filter=(ds.field("tile") == int(field_id)), columns=["site"],
            ).to_pandas()["site"]
    except Exception as e:
        print(f"matched site: cannot resolve PHE tile {field_id!r}: {e}")
        return []
    counts = sites.value_counts()
    return [int(s) for s in sorted(counts.index, key=lambda x: (-counts[x], x))]


def matched_sbs_site(parquet_path, field_id):
    """The best-matched SBS site for phenotype tile `field_id`, or None."""
    sites = matched_sbs_sites(parquet_path, field_id)
    return sites[0] if sites else None


def _sbs_sites_for(field: str) -> list[str]:
    """SBS sites to show with phenotype `field`: every matched site, else the
    PHE index (the pre-#20 behaviour) so an unmatched tile still shows something."""
    sites = matched_sbs_sites(MERGE_PARQUET, field)
    if not sites:
        print(f"SBS: no matched site for PHE tile {field}; falling back to SBS index {field}")
        return [field]
    return [str(s) for s in sites]


def _sbs_sites_matched(field: str) -> list[str]:
    """#143: the SBS sites the merge table matched to PHE tile `field`, most
    matches first; [] for an unmatched tile. No PHE-index fallback here: PHE
    tiles and SBS sites are different grids (#20), so index N of one says
    nothing about the other (tile 26 → "site 26" was unrelated and unreadable)."""
    return [str(s) for s in matched_sbs_sites(MERGE_PARQUET, field)]


def load_field_matches(parquet_path, field_id, modality):
    """Matched cells for one field, one modality.

    Returns (coords, features): coords is an (N,2) float array of napari
    (row, col) == (i, j) points; features is a dict of per-point lists for
    napari hover/colouring (barcode, gene, distance). The gene column is keyed
    "gene" (modality-agnostic) so both panels colour by the same feature.

    Tolerant like the rest of the viewer: a missing/unreadable file, an absent
    field id, or a non-numeric field string all yield an empty result + warning
    rather than raising. Bad `modality` raises KeyError (programmer error).
    """
    field_col, i_col, j_col, bc_col, gene_col = _MODALITY[modality]
    empty = (np.empty((0, 2), dtype=float),
             {bc_col: [], "gene": [], "distance": []})

    try:
        fid = int(field_id)
    except (TypeError, ValueError):
        print(f"matches: non-numeric field {field_id!r} — skipping")
        return empty

    # #96: sequential browsing re-read the parquet per field. When the well
    # table is in memory (or small enough to read once) and has this modality's
    # columns (#205: SBS too, when the parquet has i_1 / j_1), filter it instead.
    # Otherwise pyarrow pushdown + column projection as before: never materialize
    # all 7.4M rows just to show one field.
    warm = _table_with(parquet_path, (field_col, i_col, j_col, bc_col, gene_col, "distance"), eager=True)
    if warm is not None:
        df = warm[warm[field_col] == fid]
    else:
        try:
            tbl = ds.dataset(str(parquet_path)).to_table(
                filter=(ds.field(field_col) == fid),
                columns=[i_col, j_col, bc_col, gene_col, "distance"],
            )
        except Exception as e:
            print(f"matches: cannot read {parquet_path}: {e}")
            return empty
        df = tbl.to_pandas()
    if df.empty:
        return empty

    coords = np.column_stack([df[i_col].to_numpy(), df[j_col].to_numpy()]).astype(float)
    # NaN/empty gene → "unmapped" so categorical coloring never crashes.
    gene = df[gene_col].fillna("").astype(str).replace("", "unmapped")
    features = {
        bc_col: df[bc_col].astype(str).tolist(),
        "gene": gene.tolist(),
        "distance": df["distance"].tolist(),
    }
    return coords, features


def load_phe_sbs_matches(parquet_path, field_id):
    """PHE→SBS identity lookup for one phenotype field.

    Projects only the columns needed for the hover map; never materializes
    unrelated columns. Returns (coords, identities):
      coords     — (N,2) float ndarray of (i_0, j_0) phenotype centroids.
      identities — list of N dicts {"barcode", "gene", "distance"}.

    Tolerant like load_field_matches: bad field id or unreadable file yields
    empty result + print, never raises.
    """
    empty = (np.empty((0, 2), dtype=float), [])
    field_col = _MODALITY["PHE"][0]  # "tile"

    try:
        fid = int(field_id)
    except (TypeError, ValueError):
        print(f"phe_sbs_matches: non-numeric field {field_id!r} — skipping")
        return empty

    cols = ["i_0", "j_0", "cell_barcode_0", "gene_symbol_0", "distance"]   # primary call (#145)
    warm = _table_with(parquet_path, [field_col, *cols])     # #205: the field's PHE points warmed it
    if warm is not None:
        df = warm[warm[field_col] == fid]
    else:
        try:
            df = ds.dataset(str(parquet_path)).to_table(filter=(ds.field(field_col) == fid), columns=cols).to_pandas()
        except Exception as e:
            print(f"phe_sbs_matches: cannot read {parquet_path}: {e}")
            return empty
    if df.empty:
        return empty

    coords = np.column_stack([df["i_0"].to_numpy(), df["j_0"].to_numpy()]).astype(float)
    gene = df["gene_symbol_0"].fillna("").astype(str).replace("", "unmapped")
    bc = df["cell_barcode_0"].fillna("").astype(str).replace("", "unmapped")
    identities = [
        {"barcode": bc.iloc[k], "gene": gene.iloc[k], "distance": float(df["distance"].iloc[k])}
        for k in range(len(df))
    ]
    return coords, identities


def build_label_identity_map(labels, coords, identities):
    """Map phenotype label ids → SBS identity dicts by sampling the labels array.

    PURE — no Qt/napari. Samples each PHE centroid in the labels mask; skips
    background (label == 0) and out-of-bounds centroids.

    # ponytail: two matched centroids inside the same label cell → last write wins;
    # that ambiguity should be upstream data, not a viewer concern.
    """
    mapping = {}
    if len(coords) == 0:
        return mapping
    h, w = labels.shape
    for k in range(len(coords)):
        r, c = int(round(coords[k][0])), int(round(coords[k][1]))
        if r < 0 or r >= h or c < 0 or c >= w:
            continue
        lbl = int(labels[r, c])
        if lbl == 0:
            continue
        mapping[lbl] = identities[k]
    return mapping


def cell_identity_status(identity_map, label_id):
    """Status-bar string for a hovered phenotype label cell. PURE."""
    if not label_id:
        return ""
    ident = identity_map.get(label_id)
    if ident is None:
        return f"cell {label_id}: no SBS match"
    return (f"cell {label_id}: gene={ident['gene']}  "
            f"barcode={ident['barcode']}  dist={ident['distance']:.2f}")


# Highest-res level in an OME-Zarr multiscale group (brieflow writes '0').
_LEVEL0 = "0"


def _squeeze2d(arr):
    """Drop leading singleton t/c/z axes until a 2D (y, x) array remains. A dask
    array stays lazy (#208: hidden masks); anything else is read into numpy."""
    arr = (arr if hasattr(arr, "compute") else np.asarray(arr)).squeeze()
    while arr.ndim > 2:
        arr = arr[0]
    return arr


def _labels_root(tag: str, field: str) -> str:
    """Path/URL of a field's ``labels/`` group, derived from the module's zarr
    roots rather than from the ngio container. Independent of ngio internals so
    it survives the 0.5.12 <-> 1.1.0 API gap: a field container always lives at
    ``<zarr>/<row>/<col>/<field>`` for both the filesystem plate and the
    metadata-less field-group layout. String join (not Path) so it works for
    gs:// too — Path would collapse the "//"; a local path string is valid as-is."""
    root = {"PHE": PHE_ZARR, "SBS": SBS_ZARR}[tag]
    row, col = WELL.split("/")
    return f"{str(root).rstrip('/')}/{row}/{col}/{field}/labels"


def _list_label_dirs(labels_root: str, fs=None) -> list:
    """Label names read from the STORE (sub-group dirs under ``labels/``), not
    from ``labels/zarr.json`` -- which brieflow's phenotype output omits. Listed
    via fsspec so gs:// (gcsfs) and local both work with no branching; ``fs`` is
    injectable for tests. Metadata objects (zarr.json, dotfiles) are filtered."""
    try:
        if fs is None:
            import fsspec
            so = {"token": "cloud"} if str(labels_root).startswith("gs://") else {}
            fs, labels_root = fsspec.core.url_to_fs(str(labels_root), **so)
        entries = [p.rstrip("/").split("/")[-1] for p in fs.ls(labels_root)]
    except Exception as e:
        print(f"labels dir list failed for {labels_root}: {e}")
        return []
    return sorted(n for n in entries
                  if not n.startswith(".") and n != "zarr.json")


def _read_label_direct(labels_root: str, name: str, lazy: bool = False):
    """Read one label array from ``labels/<name>`` directly via zarr, bypassing
    ngio's parent-group index (the missing ``labels/zarr.json``). Read-only,
    never writes. The label is a multiscale group; its highest-res array is at
    ``/0`` (fall back to a bare array). Works local + gs:// (zarr builds an
    fsspec/gcsfs store from the gs:// URL; token="cloud" matches _FieldWell).
    Decoupled from ngio; zarr.open_array auto-detects v2/v3. 2D ndarray or None;
    with `lazy` a 2D dask array over the same level (#208), read when napari needs it."""
    import zarr
    is_gcs = str(labels_root).startswith("gs://")
    # String join (not Path) so the same build serves gs:// and local.
    grp = f"{str(labels_root).rstrip('/')}/{name}"
    kw = {"storage_options": {"token": "cloud"}} if is_gcs else {}
    for target in (f"{grp}/{_LEVEL0}", grp):
        try:
            arr = zarr.open_array(target, mode="r", **kw)
            return _squeeze2d(da.from_zarr(arr) if lazy else arr[:])
        except Exception:
            continue
    print(f"raw zarr label read failed for {grp}")
    return None


# Outline masks (#55): one dock checkbox flips every Labels layer between a
# filled 50 % overlay and a 1-px contour at full opacity. ponytail: a module
# global like _POINT_SIZE rather than threading a flag through _toggle_* →
# _add_labels; napari's Labels.contour is not a constructor argument, so the
# style is applied right after each add_labels.
_MASK_OUTLINE = False


def _style_mask(layer):
    """Apply the current filled/outline style to one Labels layer."""
    # #161: the masks are read-only here, and the Labels drawing tools bring vispy
    # polygon / ellipse meshes onto the canvas that Mesa's software GL has
    # segfaulted on (the crash frames end on bare MeshVisual draws right after
    # the mask layers). No editing → no polygon or brush-circle overlay can draw.
    with contextlib.suppress(Exception):
        layer.editable = False
    for key in ("polygon", "brush_stroke"):
        with contextlib.suppress(Exception):
            layer._overlays[key].visible = False

    if _MASK_OUTLINE:
        layer.contour, layer.opacity = 1, 1.0
    else:
        layer.contour, layer.opacity = 0, 0.5


def _add_labels(viewer: napari.Viewer, container, field: str, tag: str, visible: bool = True,
                affine=None):
    """Overlay a store's segmentation labels. On big1 both stores hold
    cells+nuclei (phenotype also identified_cytoplasms). Each label layer builds
    a Qt controls widget, so this is only called when masks are actually wanted.

    brieflow's phenotype output writes the label ARRAYS but not the per-field
    ``labels/zarr.json`` group index (SBS does on some runs; the tdp-gws GCS
    store omits it for both). With that index missing, ngio's ``list_labels()``
    yields nothing (0.5.12 even raises, trying to WRITE the index in read-only
    mode), so no labels load -- issue #1. When that happens we read the label
    arrays directly off the store (no write). The indexed path is unchanged:
    names + arrays via ngio."""
    names = []
    try:
        names = list(container.list_labels())
    except Exception as e:
        print(f"{tag} list_labels failed for field {field}: {e}")

    # #208: the masks are opened and read concurrently (each label open is ~0.2 s of
    # metadata reads over GCS; they ran one after another), and only a mask that starts
    # visible is read now: a hidden one is a lazy dask array that napari reads the first
    # time it is shown. Level 0 either way, so hover and the identity map see the same
    # pixels. Layers are still added here, on the GUI thread, in order.
    if names:
        def read(lbl_name, shown):
            return _squeeze2d(container.get_label(name=lbl_name).get_array(**({} if shown else {"mode": "dask"})))
    else:
        # Fallback: no labels group index -- read the arrays straight off the store.
        labels_root = _labels_root(tag, field)
        names = _list_label_dirs(labels_root)

        def read(lbl_name, shown):
            return _read_label_direct(labels_root, lbl_name, lazy=not shown)
    shown = {n: visible and _mask_visible(n) for n in names}
    with ThreadPoolExecutor(max_workers=max(1, len(names))) as ex:
        futures = {n: ex.submit(read, n, shown[n]) for n in names}
    for lbl_name, fut in futures.items():
        try:
            lbl = fut.result()
            if lbl is not None:
                _style_mask(viewer.add_labels(lbl, name=_layer_name(tag, field, lbl_name),
                                              visible=shown[lbl_name],
                                              opacity=0.5, affine=_affine_for_ndim(affine, lbl.ndim)))
        except Exception as e:
            print(f"{tag} label '{lbl_name}' load failed for field {field}: {e}")


def _mirror_current_style(layer, track_global_size: bool = False):
    """Make the layer-controls size slider and symbol dropdown apply to ALL points.

    napari's `current_size` / `current_symbol` only restyle the *selected* points
    (none, normally) — so the GUI looked dead (#14 size, #22 symbol). Mirror both
    onto the whole layer; `track_global_size` also remembers the size for the
    next field's layer (the per-field overlay behaviour from #14)."""
    def _sync_size(_evt, ly=layer):
        ly.size = ly.current_size
        if track_global_size:
            global _POINT_SIZE
            _POINT_SIZE = ly.current_size

    def _sync_symbol(_evt, ly=layer):
        ly.symbol = ly.current_symbol

    layer.events.current_size.connect(_sync_size)
    layer.events.current_symbol.connect(_sync_symbol)


def _add_points(viewer: napari.Viewer, field: str, tag: str, visible: bool = True, affine=None):
    """Matched-cell gene overlay. For PHE this places the aligned SBS gene call
    (gene_symbol_0 @ i_0/j_0) on the phenotype image — the "SBS gene names on
    the pheno image" view."""
    try:
        coords, feats = load_field_matches(MERGE_PARQUET, field, tag)
        if len(coords):
            layer = viewer.add_points(
                coords,
                name=_layer_name(tag, field, "matches"),
                features=feats,
                face_color="gene",
                face_color_cycle=_PALETTE,
                size=_POINT_SIZE,
                visible=visible,
                affine=_affine_for_ndim(affine, 2),
            )
            _mirror_current_style(layer, track_global_size=True)   # #14 size, #22 symbol
    except Exception as e:
        print(f"{tag} matches load failed for field {field}: {e}")


def canvas_points(df, placement, canvas):
    """Map PHE matched cells (tile, i_0, j_0) onto the well canvas.

    Uses the vendored brieflow placement (placement.py) and the store's
    ``positions_canvas`` frame: canvas (row, col) = ((x, y) − origin) / um_per_px − 0.5.
    Returns (coords (N,2) row/col, features, n_dropped) — rows whose tile is not in
    the placement are dropped (counted), never raise.
    """
    import placement as _placement

    empty = (np.empty((0, 2), dtype=float),
             {"cell_barcode_0": [], "gene": [], "distance": [], "tile": [], "i_0": [], "j_0": []})
    if df is None or len(df) == 0:
        return (*empty, 0)
    origin = np.asarray(canvas["origin_um"], dtype=float)
    upp = float(canvas["um_per_px"])
    known = set(int(t) for t in placement["tiles"].index)
    parts, kept = [], []
    for tile, grp in df.groupby("tile"):
        if int(tile) not in known:
            continue
        xy = _placement.tile_pixel_to_um(
            placement, int(tile), grp[["i_0", "j_0"]].to_numpy(dtype=float))
        parts.append(((xy - origin) / upp - 0.5)[:, ::-1])
        kept.append(grp.index.to_numpy())
    if not parts:
        return (*empty, len(df))
    coords = np.concatenate(parts)
    sub = df.loc[np.concatenate(kept)]
    gene = sub["gene_symbol_0"].fillna("").astype(str).replace("", "unmapped")
    features = {
        "cell_barcode_0": sub["cell_barcode_0"].astype(str).tolist(),
        "gene": gene.tolist(),
        "distance": sub["distance"].tolist(),
        # tile + tile-pixel centroid: what click-to-jump needs to open the cell's tile
        "tile": sub["tile"].astype(int).tolist(),
        "i_0": sub["i_0"].astype(float).tolist(),
        "j_0": sub["j_0"].astype(float).tolist(),
    }
    return coords, features, len(df) - len(sub)


def tile_centres(placement, canvas):
    """#82: canvas (row, col) of every PHE tile's pixel centre, plus the tile ids
    as text — one label per tile on the well mosaic, through the same placement
    and canvas frame as `canvas_points`."""
    import placement as _placement

    origin = np.asarray(canvas["origin_um"], dtype=float)
    upp = float(canvas["um_per_px"])
    h, w = placement["dimensions"]
    tiles = [int(t) for t in placement["tiles"].index]
    if not tiles:
        return np.empty((0, 2)), []
    xy = np.array([_placement.tile_pixel_to_um(placement, t, [[(h - 1) / 2, (w - 1) / 2]])[0] for t in tiles])
    return ((xy - origin) / upp - 0.5)[:, ::-1], [str(t) for t in tiles]


# The whole-well inputs are read once and kept: the Whole-well toggle and the gene
# query (#6) share them, so a query after the toggle costs no I/O. maxsize=1 =
# one well per process (the viewer is one well per launch). Failures raise, so a
# bad read is never cached; callers keep their tolerant try/except.
_WELL_COLS = ["tile", "site", "i_0", "j_0", "cell_barcode_0", "gene_symbol_0", "distance"]   # `site`: #115
# #205: the SBS-side coordinates, read too when the parquet has them, so the SBS matched
# points come from memory (+9 MB on the 593k-row well) instead of a pushdown per site.
_WELL_OPTIONAL_COLS = ["i_1", "j_1"]

# #96: below this many rows the first PHE field reads the whole well table once
# (0.85 s for 593k rows on the VM, vs 0.6-0.7 s per per-field pushdown) and every
# later field filters it in memory (2 ms). Above it, per-field pushdown only.
WELL_TABLE_EAGER_ROWS = 2_000_000

# #100: loose per-field ceiling for the fixture-based load test (fake viewer, no
# Qt, no xpra) — catches O(n) regressions such as re-reading the parquet N times
# or an eager image read, not rendering latency.
FIELD_LOAD_CEILING_S = 5.0


@functools.lru_cache(maxsize=1)
def _well_table(parquet_path):
    """The 6-column merge table for the whole well (pandas), read once."""
    d = ds.dataset(str(parquet_path))
    cols = _WELL_COLS + [c for c in _WELL_OPTIONAL_COLS if c in d.schema.names]
    df = d.to_table(columns=cols).to_pandas()
    _well_table.loaded_for = str(parquet_path)   # #96: lets field mode reuse it without a read
    return df


def _well_table_is_small(parquet_path) -> bool:
    """Row count from the parquet footer (no data read) against WELL_TABLE_EAGER_ROWS."""
    try:
        return _parquet_rows(str(parquet_path)) <= WELL_TABLE_EAGER_ROWS
    except Exception:
        return False


@functools.lru_cache(maxsize=8)
def _parquet_rows(parquet_path) -> int:
    """#205: the footer read is ~0.6 s over GCS; it ran on every field of a well
    above the eager cap. Raises (not cached) on a failed read."""
    return ds.dataset(parquet_path).count_rows()


def _table_with(parquet_path, cols, eager=False):
    """#205: the in-memory well table when it has every column in `cols`, else None.
    `eager` reads it first when it is not warm and below WELL_TABLE_EAGER_ROWS (#96);
    a failed read falls through (None) so the caller pushes down."""
    warm = _warm_well_table(parquet_path)
    if warm is None and eager and _well_table_is_small(parquet_path):
        with contextlib.suppress(Exception):
            warm = _well_table(str(parquet_path))
    return warm if warm is not None and set(cols) <= set(warm.columns) else None


def _warm_well_table(parquet_path):
    """The cached well table if it is already in memory *for this parquet*, else
    None — never triggers the read (#96). maxsize=1, so the one cached entry is
    the last successful load, which `loaded_for` names."""
    if _well_table.cache_info().currsize and getattr(_well_table, "loaded_for", None) == str(parquet_path):
        return _well_table(str(parquet_path))
    return None


@functools.lru_cache(maxsize=1)
def _placement_for(placement_path):
    """brieflow's phenotype placement for the well, read once."""
    import placement as _placement  # vendored reader; shipped by Dockerfile.gcp

    return _placement.load_placement(str(placement_path))["phenotype"]


def _well_channel_plane(canvas, phe_index):
    """#94: plane of phenotype channel `phe_index` inside the well mosaic, from the
    canvas attrs brieflow's `render_well` writes (`channel_indices`, e.g. [4, 0] =
    DAPI, MAP2), or None when the mosaic does not carry that channel."""
    try:
        return list(canvas.get("channel_indices", [])).index(int(phe_index))
    except (ValueError, TypeError, AttributeError):
        return None


@functools.lru_cache(maxsize=1)
def _canvas_for(well_image_url):
    """`positions_canvas` attrs of the well mosaic, read once; raises when absent."""
    canvas = _read_zarr_attrs(str(well_image_url)).get("positions_canvas")
    if not canvas:
        raise ValueError(f"{well_image_url} has no positions_canvas attribute")
    return canvas


def _canvas_key(canvas):
    """Hashable identity of a positions canvas (lru_cache key)."""
    return (tuple(float(v) for v in canvas["origin_um"]), float(canvas["um_per_px"]))


def _gene_rgba(genes):
    """(N,4) float32 colours for per-cell gene labels: the palette cycled in order
    of first appearance (what napari's face_color_cycle does), computed once so
    the matches layer can use *direct* colours — a categorical remap of 150k
    points costs ~5 s per swap, direct RGBA ~0.05 s (#36)."""
    import pandas as pd
    from napari.utils.colormaps.standardize_color import transform_color
    codes = pd.factorize(pd.Series(np.asarray(genes, dtype=object)))[0]
    pal = transform_color(_PALETTE).astype(np.float32)
    return pal[codes % len(pal)]


@functools.lru_cache(maxsize=1)
def _well_points_full(parquet_path, placement_path, canvas_key):
    """Every matched cell of the well on the canvas, once per process:
    (coords (N,2), features {name: ndarray}, rgba (N,4)). Cells on tiles missing
    from the placement are dropped (printed). Raises on unreadable inputs."""
    df = _well_table(str(parquet_path))
    placement = _placement_for(str(placement_path))
    canvas = {"origin_um": list(canvas_key[0]), "um_per_px": canvas_key[1]}
    coords, feats, dropped = canvas_points(df, placement, canvas)
    if dropped:
        print(f"whole well: {dropped} cells on tiles missing from the placement were skipped")
    feats = {k: np.asarray(v) for k, v in feats.items()}
    return coords, feats, _gene_rgba(feats["gene"]) if len(coords) else np.empty((0, 4), np.float32)


def sample_indices(n, limit, seed=0):
    """Deterministic sample of `limit` indices out of `n` (all of them if n <= limit)."""
    if n <= limit:
        return np.arange(n)
    return np.sort(np.random.default_rng(seed).choice(n, int(limit), replace=False))


def load_well_points(parquet_path, placement_path, canvas, limit=None, seed=0):
    """A deterministic sample (<= `limit`, default WELL_POINTS_MAX) of the well's
    matched cells on the canvas: (coords, features, total). The full set is
    cached (`_well_points_full`); drawing all ~600k as one Points layer costs
    ~1 s per frame on the xpra box (#31). Tolerant: unreadable inputs → empty."""
    limit = WELL_POINTS_MAX if limit is None else int(limit)
    empty = (np.empty((0, 2), dtype=float),
             {"cell_barcode_0": [], "gene": [], "distance": [], "tile": [], "i_0": [], "j_0": []}, 0)
    try:
        coords, feats, _ = _well_points_full(str(parquet_path), str(placement_path), _canvas_key(canvas))
    except Exception as e:
        print(f"whole well: cannot load points ({e})")
        return empty
    idx = sample_indices(len(coords), limit, seed)
    total = len(_well_table(str(parquet_path)))   # cached; counts unplaceable cells too
    return coords[idx], {k: v[idx] for k, v in feats.items()}, total


def _camera(viewer):
    """The viewer's camera on any napari we run on (#58).

    napari 0.9 moved it to ``viewer.scene.camera`` and turned ``viewer.camera``
    into a deprecated alias whose warning napari shows as an in-window banner on
    every access; napari 0.6 (local env) and the suite's fake viewers only have
    ``viewer.camera``. One accessor, no banner on either.
    """
    scene = getattr(viewer, "scene", None)
    return scene.camera if scene is not None else viewer.camera


def viewport_rows(coords, center, zoom, canvas_hw, pad=0.0):
    """Boolean mask of canvas `coords` inside the camera viewport (optionally padded
    by `pad` viewports on each side). `center` is (…, y, x) in canvas px, `zoom` is
    screen px per canvas px, `canvas_hw` the canvas size in screen px."""
    h, w = canvas_hw
    cy, cx = float(center[-2]), float(center[-1])
    hh, hw = (h / (2.0 * zoom)) * (1 + 2 * pad), (w / (2.0 * zoom)) * (1 + 2 * pad)
    return ((coords[:, 0] >= cy - hh) & (coords[:, 0] <= cy + hh) &
            (coords[:, 1] >= cx - hw) & (coords[:, 1] <= cx + hw))


class _ViewportPoints:
    """#36: keep the matches layer under `budget` vertices per frame while making
    every cell reachable. Zoomed out → the deterministic sample. Zoomed in far
    enough that the (padded) viewport holds <= budget cells → ALL of them, swapped
    into the same layer (data + direct colours + features, ~0.1–0.4 s). Camera
    moves are debounced; a pan that stays inside the padded rectangle costs
    nothing. `live` is the features dict the hover/click closures read — it is
    updated in place. ponytail: one layer + data swaps, not a second layer (each
    napari layer is another Qt controls widget on the xpra box)."""
    PAD = 0.5          # half a viewport of slack on each side before a re-swap
    DEBOUNCE_MS = 200

    def __init__(self, viewer, layer, live, coords, feats, rgba, sample_idx, budget,
                 on_status=print, canvas_size=None, timer=None, total=None):
        self.viewer, self.layer, self.live = viewer, layer, live
        self.total = len(coords) if total is None else int(total)
        self.coords, self.feats, self.rgba = coords, feats, rgba
        self.sample_idx, self.budget, self.on_status = sample_idx, int(budget), on_status
        self._canvas_size, self._timer = canvas_size, timer
        self.mode, self._rect = "sample", None
        self._connected = []
        try:
            cam = _camera(viewer)
            for ev in (cam.events.zoom, cam.events.center):
                ev.connect(self._schedule)
                self._connected.append(ev)
        except Exception as e:
            print(f"viewport points: camera events unavailable ({e}); sample only")

    # ── plumbing ────────────────────────────────────────────────────────────────
    def _schedule(self, *_):
        if self._timer is None:
            try:
                from qtpy.QtCore import QTimer
                self._timer = QTimer()
                self._timer.setSingleShot(True)
                self._timer.setInterval(self.DEBOUNCE_MS)
                self._timer.timeout.connect(self.refresh)
            except Exception as e:
                print(f"viewport points: no timer ({e})")
                return
        self._timer.start()

    def canvas_hw(self):
        if self._canvas_size is not None:
            return self._canvas_size
        try:
            h, w = self.viewer.window._qt_viewer.canvas.size   # (h, w) screen px
            return (float(h), float(w))
        except Exception:
            return (1000.0, 1000.0)

    def disconnect(self):
        for ev in self._connected:
            with contextlib.suppress(Exception):
                ev.disconnect(self._schedule)
        self._connected = []

    # ── the swap ────────────────────────────────────────────────────────────────
    def refresh(self):
        if self.layer not in self.viewer.layers:     # Whole well was left; stop listening
            self.disconnect()
            return
        cam = _camera(self.viewer)
        center, zoom = cam.center, float(cam.zoom)
        hw = self.canvas_hw()
        view = viewport_rows(self.coords, center, zoom, hw)             # what is on screen
        if self.mode == "viewport" and self._rect is not None:
            r0, r1, c0, c1 = self._rect
            h, w = hw
            if (center[-2] - h / (2 * zoom) >= r0 and center[-2] + h / (2 * zoom) <= r1 and
                    center[-1] - w / (2 * zoom) >= c0 and center[-1] + w / (2 * zoom) <= c1):
                return                                                   # still inside the padded rect
        padded = viewport_rows(self.coords, center, zoom, hw, pad=self.PAD)
        if int(padded.sum()) <= self.budget:
            idx = np.flatnonzero(padded)
            h, w = hw
            hh, hwid = (h / (2 * zoom)) * (1 + 2 * self.PAD), (w / (2 * zoom)) * (1 + 2 * self.PAD)
            self._rect = (center[-2] - hh, center[-2] + hh, center[-1] - hwid, center[-1] + hwid)
            self._apply(idx, "viewport", int(view.sum()))
        elif self.mode != "sample":
            self._rect = None
            self._apply(self.sample_idx, "sample", int(view.sum()))

    def _apply(self, idx, mode, n_in_view):
        feats = {k: v[idx] for k, v in self.feats.items()}
        layer = self.layer
        # Atomic from vispy's point of view: napari re-slices the new data lazily
        # (async under the Qt loop), while a face_color/features assignment makes
        # the vispy layer redraw at once with the OLD in-view index list → "index N
        # is out of bounds for axis 0 with size N" (seen on Next hit,
        # 2026-10-21). Block every emitter the vispy layer listens to while the
        # three fields change, then one refresh re-slices and redraws consistently.
        blockers = [layer.events.blocker_all()]
        for sub in ("_face", "_border"):
            with contextlib.suppress(Exception):
                blockers.append(getattr(layer, sub).events.blocker_all())
        with contextlib.ExitStack() as stack:
            for b in blockers:
                stack.enter_context(b)
            with contextlib.suppress(Exception):
                layer.selected_data = set()
            layer.data = self.coords[idx]
            layer.face_color = self.rgba[idx]
            layer.features = feats
        layer.refresh()
        self.live.clear()
        self.live.update(feats)
        self.mode = mode
        total = self.total
        if mode == "viewport":   # ponytail: no on-screen count — it goes stale between swaps
            self.on_status(f"Whole well: every cell in view ({len(idx):,} loaded around it) "
                           f"of {total:,} matched")
        else:
            self.on_status(f"Whole well: {len(idx):,} of {total:,} matched cells shown "
                           f"(sample; zoom in for every cell)")


def gene_suggestions(genes, text, limit=8):
    """Gene symbols starting with `text` (case-insensitive), sorted, at most
    `limit`; empty/blank text -> []. Prefix-only on purpose (#74): the list is
    the suggestion dropdown under the Gene box, filled as the user types."""
    q = (text or "").strip().lower()
    if not q:
        return []
    out = sorted(g for g in genes if str(g).lower().startswith(q))
    return out[:limit]


def gene_matches(df, gene):
    """Rows of the well table whose PHE gene call (`gene_symbol_0`) is `gene`,
    case-insensitive, whitespace-trimmed. Empty/None gene → empty frame."""
    g = (gene or "").strip().upper()
    if not g:
        return df.iloc[0:0]
    # fillna before the cast: astype(str) would turn nulls into "None" and make
    # "none" match every unmapped cell (189k on plate 4 A1).
    return df[df["gene_symbol_0"].fillna("").astype(str).str.upper() == g]


# A press→release with less canvas movement than this is a click, not a pan.
_CLICK_SLOP_PX = 4


def _well_click_callback(feats, on_cell):
    """napari mouse_drag callback (generator): a plain left click on a point calls
    ``on_cell(tile, i_0, j_0)`` for that cell; a drag (pan) does nothing."""
    def _click(ly, event):
        if getattr(event, "button", 1) != 1:
            return
        start = np.asarray(getattr(event, "pos", (0.0, 0.0)), dtype=float)
        yield
        while event.type == "mouse_move":
            yield
        try:
            moved = np.hypot(*(np.asarray(event.pos, dtype=float) - start)) > _CLICK_SLOP_PX
            if moved:
                return
            idx = ly.get_value(event.position, view_direction=event.view_direction,
                               dims_displayed=event.dims_displayed, world=True)
            if idx is None:
                return
            i = int(idx)
            on_cell(int(feats["tile"][i]), float(feats["i_0"][i]), float(feats["j_0"][i]))
        except Exception as e:
            print(f"click-to-jump skipped: {e}")
    return _click


def _attach_well_points_behaviour(viewer, layer, feats, on_cell=None):
    """Size/symbol-control sync + hover status shared by every well-scale Points
    layer; with `on_cell`, a click on a point jumps to that cell's tile."""
    _mirror_current_style(layer)

    def _hover(ly, event):
        try:
            value = ly.get_value(event.position, view_direction=event.view_direction,
                                 dims_displayed=event.dims_displayed, world=True)
            viewer.status = _well_hover_status(feats, value)
        except Exception:
            pass
    layer.mouse_move_callbacks.append(_hover)
    if on_cell is not None:
        layer.mouse_drag_callbacks.append(_well_click_callback(feats, on_cell))


_GENE_LAYER_PREFIX = "gene "
# "Next hit" camera zoom (canvas px per screen px⁻¹): 0.5 ≈ 2,000 canvas px ≈ 650 µm
# across a 1k-px view at 0.325 µm/px — a few cells around the ring. Tune here.
_HIT_ZOOM = 0.5
# Hits must stay visible at full-well zoom (104k px canvas on a ~1k px screen),
# where data-sized points are sub-pixel: the lower canvas limit keeps every ring
# >= 8 screen px, and it shrinks to a cell-sized cross once zoomed in.
_GENE_CANVAS_SIZE_LIMITS = (8, 10000)
# #156: the gene-query cross starts at a fixed size in both modes, not a multiple of the
# matches point size (which follows the slider, #14); the layer-controls slider still resizes it.
_GENE_POINT_SIZE = 20
# Click-to-jump camera zoom in tile mode (screen px per data px): ~700 px of a
# ~3k-px tile across a 1k-px view — the cell and its neighbours. Tune here.
_CELL_ZOOM = 1.5


def gene_hits(table, gene, placement=None, canvas=None):
    """Deterministic hit list for a gene query (#33): one row per matched cell,
    sorted by (tile, i_0, j_0) so stepping never bounces between tiles. Columns
    tile, i_0, j_0 (tile pixels) and row, col (well canvas; NaN when no placement
    or canvas is available — tile mode still works without a well image).
    Returns (hits DataFrame, sorted merge rows) — the rows feed the well marker layer."""
    import pandas as pd
    sub = gene_matches(table, gene).sort_values(["tile", "i_0", "j_0"]).reset_index(drop=True)
    hits = pd.DataFrame({"tile": sub["tile"].astype(int), "i_0": sub["i_0"].astype(float),
                         "j_0": sub["j_0"].astype(float)})
    hits["row"] = np.nan
    hits["col"] = np.nan
    if placement is not None and canvas is not None and len(sub):
        coords, feats, dropped = canvas_points(sub, placement, canvas)
        if dropped:   # cells on tiles missing from the placement: no canvas position
            key = pd.DataFrame({"tile": feats["tile"], "i_0": feats["i_0"], "j_0": feats["j_0"],
                                "row": coords[:, 0], "col": coords[:, 1]})
            hits = hits.drop(columns=["row", "col"]).merge(key, on=["tile", "i_0", "j_0"], how="left")
        else:         # canvas_points keeps the sorted order → columns line up
            hits["row"], hits["col"] = coords[:, 0], coords[:, 1]
    return hits, sub


def hit_target(hits, idx, in_well_mode, current_field):
    """Where "Next hit" should put the camera for hit `idx` (#33). Returns
    ("well", row, col) in Whole-well mode, ("same", i, j) when the hit is in the
    loaded tile, ("jump", tile, i, j) when another tile must be loaded first, or
    None when the hit has no canvas position in Whole-well mode."""
    h = hits.iloc[int(idx)]
    if in_well_mode:
        if np.isnan(h["row"]):
            return None
        return ("well", float(h["row"]), float(h["col"]))
    tile = str(int(h["tile"]))
    if tile == str(current_field):
        return ("same", float(h["i_0"]), float(h["j_0"]))
    return ("jump", tile, float(h["i_0"]), float(h["j_0"]))


def _add_tile_gene_layer(viewer, gene, hits, field):
    """Tile mode (#33): mark the hits of `gene` that sit in `field` at their tile
    pixels; replaces any previous gene layer. Returns the number ringed."""
    _remove_gene_layers(viewer)
    try:
        sub = hits[hits["tile"] == int(field)]
    except (TypeError, ValueError):
        return 0
    if not len(sub):
        return 0
    with _quiet_selection(viewer):
        layer = viewer.add_points(
            sub[["i_0", "j_0"]].to_numpy(dtype=float),
            name=_layer_name(f"{_GENE_LAYER_PREFIX}{str(gene).strip().upper()}", field, tag_kind="PHE"),
            symbol="cross",   # 2026-10-21: cross, not ring; the dropdown can still change it
            face_color="yellow",
            border_color="yellow",
            size=_GENE_POINT_SIZE,   # #156 (was 2x the matches size, #85); the slider adjusts
        )
        _mirror_current_style(layer)   # #60: size slider / symbol apply to the cross, as in well mode
    return int(len(sub))


def _remove_gene_layers(viewer):
    for ly in list(viewer.layers):
        if str(getattr(ly, "name", "")).startswith(_GENE_LAYER_PREFIX):
            viewer.layers.remove(ly)


def _add_gene_layer(viewer, gene, df, placement, canvas, on_cell=None):
    """Replace the gene layer with one cross per cell of `gene` on the well canvas.
    Returns (coords (N,2), sorted tile list). Empty `df` → no layer, empty result."""
    _remove_gene_layers(viewer)
    coords, feats, dropped = canvas_points(df, placement, canvas)
    if dropped:
        print(f"gene query: {dropped} cells on tiles missing from the placement were skipped")
    if not len(coords):
        return coords, []
    with _quiet_selection(viewer):
        layer = viewer.add_points(
            coords,
            name=f"{_GENE_LAYER_PREFIX}{str(gene).strip().upper()}",
            features=feats,
            symbol="cross",   # 2026-10-21: cross, not ring; the dropdown can still change it
            face_color="yellow",
            border_color="yellow",
            size=_GENE_POINT_SIZE,   # #156 (was 3x the matches size, #85); the slider adjusts
            canvas_size_limits=_GENE_CANVAS_SIZE_LIMITS,
        )
        _attach_well_points_behaviour(viewer, layer, feats, on_cell)
    tiles = sorted(int(t) for t in df["tile"].unique())
    return coords, tiles


def _well_hover_status(features, index) -> str:
    """Status-bar text for the matched cell under the cursor in Whole-well mode."""
    try:
        i = int(index)
    except (TypeError, ValueError):
        return ""
    genes = features.get("gene", [])
    if i < 0 or i >= len(genes):
        return ""
    return (f"gene={genes[i]}  barcode={features['cell_barcode_0'][i]}"
            f"  d={float(features['distance'][i]):.2f}px")


def _show_whole_well(viewer, well_image_url, merge_parquet, placement_parquet, on_cell=None,
                     on_status=None):
    """Replace the current layers with the whole-well view: ONE multiscale image
    layer of the positions-rendered mosaic plus ONE points layer of matched cells
    (a sample when zoomed out, every cell in view once zoomed in — #36) with gene
    colouring, hover status and click-to-jump. Returns (layer names, status text).
    If there is no well image, changes nothing."""
    opened = _open_well_image(well_image_url)
    if opened is None:
        return [], "Whole well: no well image for this well"
    container, canvas = opened
    pyramids = _pyramid_arrays(container)
    coarse = _WELL_COARSE.get(str(well_image_url))          # #98: prefetched, in memory
    if coarse is not None and len(pyramids) > 1 and tuple(coarse.shape) == tuple(pyramids[-1].shape):
        pyramids[-1] = coarse
    viewer.layers.clear()
    names = []
    with _quiet_selection(viewer):
        viewer.add_image(
            pyramids if len(pyramids) > 1 else pyramids[0],
            name="PHE well",
            colormap="gray",
            blending="additive",
            multiscale=len(pyramids) > 1,
            contrast_limits=_contrast_limits(pyramids[-1]),
        )
        names.append("PHE well")
        try:
            coords_all, feats_all, rgba_all = _well_points_full(
                str(merge_parquet), str(placement_parquet), _canvas_key(canvas))
        except Exception as e:
            print(f"whole well: cannot load points ({e})")
            coords_all, feats_all, rgba_all = np.empty((0, 2)), {}, np.empty((0, 4), np.float32)
        total = len(coords_all)
        with contextlib.suppress(Exception):
            total = len(_well_table(str(merge_parquet)))   # table rows, as the status always counted
        idx = sample_indices(len(coords_all), WELL_POINTS_MAX)
        if len(coords_all):
            live = {k: v[idx] for k, v in feats_all.items()}   # hover/click read this; swaps update it
            layer = viewer.add_points(
                coords_all[idx],
                name="PHE well matches",
                features=live,
                face_color=rgba_all[idx],       # direct colours: cheap to swap (#36)
                size=_POINT_SIZE * 3,   # ~one cell at 0.325 µm/px; slider adjusts
                visible=True,
            )
            names.append("PHE well matches")
            _attach_well_points_behaviour(viewer, layer, live, on_cell)
            vp = _ViewportPoints(viewer, layer, live, coords_all, feats_all, rgba_all, idx,
                                 WELL_POINTS_MAX, on_status=on_status or print, total=total)
            with contextlib.suppress(Exception):
                layer.metadata["viewport"] = vp   # keeps it alive; handy for debugging
        # #82: tile numbers at the tile centres, so a region of the mosaic maps to
        # a Go-to-field id. Text only (transparent 1-px points); removed with the
        # other well layers. A missing placement just means no labels.
        try:
            centres, labels = tile_centres(_placement_for(str(placement_parquet)), canvas)
            if labels:
                viewer.add_points(
                    centres,
                    name="PHE tile labels",
                    features={"tile": labels},
                    text={"string": "{tile}", "size": 12, "color": "yellow", "anchor": "center"},
                    size=1,
                    face_color="transparent",
                    border_width=0,
                )
                names.append("PHE tile labels")
        except Exception as e:
            print(f"whole well: no tile labels ({e})")
    viewer.reset_view()
    shape = tuple(int(v) for v in pyramids[0].shape[-2:])
    status = (f"Whole well: {len(pyramids)} levels {shape}, "
              f"{len(idx):,} of {total:,} matched cells shown"
              + (" (sample; zoom in for every cell)" if len(coords_all) > len(idx) else ""))
    print(status)
    return names, status


def _add_sbs_points(viewer, field, sites, affines, visible: bool = True):
    """#115: ONE `SBS matches [tile N]` points layer for every overlapping site,
    each site's points pre-registered through its affine (so the layer needs
    none), with a `site` feature. One Qt controls widget instead of one per site."""
    coords_all, feats_all = [], {}
    for site, aff in zip(sites, affines):
        try:
            coords, feats = load_field_matches(MERGE_PARQUET, site, "SBS")
        except Exception as e:
            print(f"SBS matches load failed for site {site}: {e}")
            continue
        if not len(coords):
            continue
        if aff is not None:
            pts = np.c_[coords, np.ones(len(coords))] @ np.asarray(aff, dtype=float).T
            coords = pts[:, :2]
        coords_all.append(coords)
        for k, v in feats.items():
            feats_all.setdefault(k, []).extend(list(v))
        feats_all.setdefault("site", []).extend([str(site)] * len(coords))
    if not coords_all:
        return
    layer = viewer.add_points(
        np.concatenate(coords_all),
        name=_layer_name("SBS", field, "matches", tag_kind="PHE"),
        features=feats_all,
        face_color="gene",
        face_color_cycle=_PALETTE,
        size=_POINT_SIZE,
        visible=visible,
        affine=None,
    )
    with contextlib.suppress(Exception):          # tolerant like _add_points: a layer without the style events is still shown
        _mirror_current_style(layer, track_global_size=True)


def _gui_single_shot(fn):
    """Run `fn` after the current event returns (QTimer.singleShot(0)) so the
    layers already added get painted first; inline when there is no QApplication."""
    try:
        from qtpy.QtCore import QTimer
        from qtpy.QtWidgets import QApplication
        if QApplication.instance() is not None:
            QTimer.singleShot(0, fn)
            return
    except Exception:
        pass
    fn()


def _build_sbs(viewer, sbs_well, field, sites, with_labels, containers, defer=None):
    """#84/#115: the SBS stacks for `sites` (most-matched first). The first site's
    image (+ visible masks) and ONE points layer for all sites are built now;
    the other sites' images (+ hidden masks) go through `defer` when given, so
    the tile paints before the secondary sites are built."""
    affines = [sbs_registration(field, s) for s in sites]

    def one(site, aff, labels_visible):
        c = _load_modality(viewer, sbs_well, site, "SBS", visible=True, with_labels=with_labels,
                           affine=aff, with_points=False, labels_visible=labels_visible)
        if c is not None and containers is not None:
            containers["SBS"] = c

    with _quiet_selection(viewer):
        one(sites[0], affines[0], True)
        _add_sbs_points(viewer, field, sites, affines)
    rest = list(zip(sites[1:], affines[1:]))
    if not rest:
        return

    def build_rest():
        with _quiet_selection(viewer):
            for site, aff in rest:
                one(site, aff, False)
    if defer is None:
        build_rest()
    else:
        defer(build_rest)


def _load_modality(viewer: napari.Viewer, well, field: str, tag: str,
                   visible: bool = True, with_labels: bool = False, affine=None,
                   with_points: bool = True, labels_visible: bool = True):
    """Add one modality's image (+ optionally labels) + matched-cell points.

    Each napari layer synchronously builds a Qt controls widget as it's inserted;
    under the GPU-less xpra backend that's the dominant per-layer cost, so we
    build as few layers as possible by default — labels only when `with_labels`
    (the "Show masks" toggle), and hidden SBS not at all (the "Show SBS" toggle).
    Returns the store's container so a later toggle can add its labels lazily.
    """
    t0 = perf_counter()
    try:
        container = _add_store(viewer, well, field, tag, visible=visible, affine=affine)
    except Exception as e:
        print(f"{tag} load failed for field {field}: {e}")
        container = None

    if container is not None and with_labels:
        _add_labels(viewer, container, field, tag, visible=visible and labels_visible, affine=affine)
    if with_points:
        _add_points(viewer, field, tag, visible=visible, affine=affine)

    print(f"  {tag} field {field} built in {perf_counter() - t0:.1f}s")
    return container


@contextlib.contextmanager
def _quiet_selection(viewer: napari.Viewer):
    """Suppress the per-insert selection cascade while bulk-adding layers.

    Each layer insertion auto-selects the new layer, which fires a selection-
    change cascade (restyle viewer buttons, rebuild+show the layer-controls
    widget). Under the software/xpra backend that Qt work dominates load and is
    O(n) per insert. Blocking selection events during the add collapses it; one
    `active` event afterwards brings the controls panel up to date (#51).
    Defensive: if the napari events API differs, fall back to no blocking.
    """
    try:
        sel = viewer.layers.selection
        blocker = sel.events.blocker_all()
    except Exception:
        yield
        return
    before = sel.active
    before_set = set(sel)
    with blocker:
        yield
    # #51: inserts still set `sel.active` (silently) while blocked. napari's
    # layer-controls panel only switches on a selection *event*, and re-assigning
    # the same layer is a no-op (the setter returns early when unchanged) — so the
    # panel stayed on a stale/removed layer's controls and the contrast slider
    # looked dead. Fire the events once for the layer we ended up on. Which event
    # the panel listens to depends on the napari version: 0.6 (local env) wires it
    # to `active`, 0.9 (the VM image) to `changed` → `_populate()`. Emit both.
    # #66: `changed` must carry the REAL diff. napari's Qt layer list keeps its
    # own QItemSelectionModel in step from `added` / `removed`; empty sets left
    # the list highlighting the layer selected before the block, so the user's
    # first click on that row changed nothing in Qt and the panel stayed put.
    if sel.active is not before:
        after_set = set(sel)
        with contextlib.suppress(Exception):
            sel.events.active(value=sel.active)
        with contextlib.suppress(Exception):
            sel.events.changed(added=after_set - before_set, removed=before_set - after_set)


def _is_sbs_mask(name) -> bool:
    """`SBS cells [site 135]` yes; the stack, the `SBS_<base>` overlays and the matches no."""
    n = str(name)
    return n.startswith("SBS ") and not n.startswith("SBS [") and not n.startswith("SBS matches")


def _load_field(viewer: napari.Viewer, sbs_well, phe_well, field: str,
                show_sbs: bool = False, show_masks: bool = False,
                containers: dict | None = None, defer=None, show_sbs_masks: bool = False):
    """Clear layers and load the phenotype view for `field`.

    Default view is the phenotype image + aligned SBS gene names overlaid on it.
    Heavier layers are opt-in: segmentation masks only when `show_masks`, and the
    SBS cycle stack only when `show_sbs` (its masks only when `show_sbs_masks`,
    #166) — each is a per-layer Qt-widget cost the default view skips (see the
    load-perf design note in Obsidian). `containers`,
    if given, is populated {tag: container} so the mask toggle can add labels
    later without rereading the store.
    """
    viewer.layers.clear()
    if containers is not None:
        containers.clear()
    with _quiet_selection(viewer):
        c = _load_modality(viewer, phe_well, field, "PHE",
                           visible=True, with_labels=show_masks)
        if containers is not None and c is not None:
            containers["PHE"] = c
        if show_sbs:
            _build_sbs(viewer, sbs_well, field, _sbs_sites_for(field), show_sbs_masks, containers, defer=defer)
    with contextlib.suppress(Exception):
        viewer.dims.axis_labels = _tile_axis_labels()     # #88: name the stacked sliders
    viewer.reset_view()
    print(f"Loaded field {field}")


# ── Qt font warming ─────────────────────────────────────────────────────────
# py-spy showed the ~75 s floor is dominated by superqt's labeled-slider
# `_get_size` doing font bounding-rect queries as the (single) image layer's
# controls widget is built. The first such query on the GPU-less xpra box pays a
# cold fontconfig scan. Measuring a few representative strings once — right after
# the QApplication exists but before the heavy layer build — warms that cache so
# the real controls build hits a warm path. Kept in-process (not a container
# `fc-cache`) so it's testable and needs no sif rebuild.
_WARM_STRINGS = ("0", "9", "255", "65535", "-", "Channel 15", "PHE [tile 0]")


def _warm_font_metrics(measure) -> int:
    """Call ``measure(s)`` for each warm string; return the count measured.

    Pure and injectable: ``measure`` is any width/bounding callable (in prod
    ``QFontMetrics.boundingRect``). Best-effort — a per-string failure is
    swallowed so warming, an optimization, never breaks startup.
    """
    n = 0
    for s in _WARM_STRINGS:
        try:
            measure(s)
            n += 1
        except Exception:
            pass
    return n


def _warm_qt(app=None) -> bool:
    """Warm Qt font metrics against the running QApplication.

    Returns False (no-op) when Qt or a QApplication is unavailable — so headless
    CI/tests stay green and a bare script run doesn't crash. Any Qt-side failure
    is swallowed for the same reason.
    """
    try:
        from qtpy.QtGui import QFont, QFontMetrics
        from qtpy.QtWidgets import QApplication

        if (app or QApplication.instance()) is None:
            return False
        _warm_font_metrics(QFontMetrics(QFont()).boundingRect)
        return True
    except Exception:
        return False


# NB: napari's label colormap is numba-JIT-compiled the first time a Labels
# layer is built; under the read-only container squashfs numba couldn't write its
# cache and recompiled (a ~tens-of-seconds main-thread stall — the "freeze" on
# first "Show masks") every run. Fixed at the env level with a writable
# NUMBA_CACHE_DIR in run-napari-dev.sh (compile once, persisted). We do NOT warm
# it from a background thread: constructing a napari layer off the main thread
# races napari/vispy/Qt (not thread-safe) and stalled the initial load. With the
# cache warm the first toggle is ~1.4 s — an opt-in cost, no freeze.


# ── widget ────────────────────────────────────────────────────────────────────
# Field Navigator dock width in px (#45). ~260 fits the longest control row at
# the default font; the status label wraps. Tune here.
_DOCK_WIDTH = 260        # initial dock width (#45); the splitter can drag it either way since #141
_DOCK_MIN_WIDTH = 180    # #141: narrowest the dock can be dragged to
_CHANNEL_LIST_ROWS = 5   # visible rows of the channel picker before it scrolls (4 -> 5, 2026-11-06)
_GENE_LIST_ROWS = 6      # visible rows of the gene suggestion list (#74)


def _compact(nav, *rows):
    """Tighten the dock: small margins/spacing, wrapping status, a short channel
    list, a minimum width (#141: no cap — the dock splitter resizes it). Qt-level tweaks only; any failure leaves the default
    magicgui layout (enhancement, never a startup blocker)."""
    try:
        for c in (nav, *rows):
            lay = c.native.layout()
            lay.setContentsMargins(4, 2, 4, 2)
            lay.setSpacing(2)
        nav._status.native.setWordWrap(True)
        for w, rows in ((nav._channels, _CHANNEL_LIST_ROWS), (nav._gene_list, _GENE_LIST_ROWS)):
            lst = w.native
            row_h = lst.sizeHintForRow(0) if lst.count() else 18
            lst.setMaximumHeight(max(row_h, 18) * rows + 6)
        nav.native.setMinimumWidth(_DOCK_MIN_WIDTH)   # #141: a floor, not a cap — the dock splitter does the rest
    except Exception as e:
        print(f"compact dock skipped: {e}")


def _first(value):
    """A Select's value is a list (even with allow_multiple=False in magicgui 0.10);
    a ComboBox's or a test fake's is a scalar. One reader for both: the picked item or None."""
    if isinstance(value, (list, tuple)):
        return str(value[0]) if value else None
    return None if value is None else str(value)


def _set_pick(box, value):
    """Select `value` in a Select (list value) or a ComboBox / fake (scalar value)."""
    if value is None:
        return
    for candidate in ([value] if isinstance(getattr(box, "value", None), (list, tuple)) else value, value, [value]):
        try:
            box.value = candidate
            return
        except Exception:
            continue


def _single_select(box, rows):
    """#92: make a magicgui Select behave as a single-choice inline list `rows` tall.
    magicgui 0.10 ignores allow_multiple=False for the Qt selection mode."""
    with contextlib.suppress(Exception):
        from qtpy.QtWidgets import QAbstractItemView
        box.native.setSelectionMode(QAbstractItemView.SingleSelection)
        box.native.setMaximumHeight(rows * 22 + 6)


class FieldNavigator(Container):
    def __init__(self, viewer: napari.Viewer, sbs_well, phe_well, fields: list[str],
                 labels: list[str] | None = None, colors: list | None = None):
        self._viewer = viewer
        self._sbs = sbs_well
        self._phe = phe_well
        self._fields = fields
        self._idx = 0
        self._containers: dict = {}   # tag -> container for the loaded field
        self._map: dict = {}          # label_id -> SBS identity dict (built on mask show)
        self._phe_counts: dict | None = None  # {tile: n PHE matches}, scanned once, lazily
        # NB: NOT self._labels/_colors — magicgui Container.__init__ owns self._labels
        # (a bool controlling label visibility) and clobbers it in super().__init__
        # below, which turned the picker overlay into `labels=True` -> TypeError.
        self._ch_labels = labels or []        # marker/omero channel labels
        self._ch_colors = colors or []        # per-channel hex (no '#') or None
        self._overlay_indices: list = []      # picker values (int PHE channel | ("SBS", k)), kept across fields
        self._overlay_names: list[str] = []   # names of the current overlay layers
        self._style_lock = ChannelStyleLock() # #62: per-marker style while Lock is on

        self._status = Label(value=f"Field: {fields[0]}  (1/{len(fields)})")
        # ponytail: a LineEdit "go to field" instead of a ComboBox listing all
        # ~2520 fields — populating that many Qt items stalled startup for tens
        # of seconds. prev/next + type-a-field covers the same navigation.
        self._jump = LineEdit(label="Field", value=fields[0])
        self._prev = PushButton(text="◀ Prev")
        self._next = PushButton(text="Next ▶")
        self._load = PushButton(text="Load")
        # Default: minimal view (pheno image + gene overlay). Masks and the SBS
        # cycle stack are heavy per-layer builds, so they're off by default and
        # built lazily on first toggle.
        # Show PHE (#69): hide/show the phenotype image layers of the current field
        # (the single-slider `PHE [field]` layer and any channel-overlay layers)
        # without hunting through napari's layer list. Resets to checked on load.
        self._show_phe = CheckBox(text="Show PHE", value=True,
                                  tooltip="Show or hide the phenotype image layers of this field")
        # Show PHE matches (#89): hide/show the field's gene-coloured matched-cell
        # points without deleting the layer. Resets to checked on load.
        self._show_matches = CheckBox(text="Show PHE matches", value=False,   # #136: off by default
                                      tooltip="Show or hide the matched-cell points of this field")
        self._show_sbs = CheckBox(text="Show SBS", value=False)   # #163: named like Show PHE (was "Show SBS")
        # #150: the SBS mirror of Show PHE matches — drives the `SBS matches [tile N]`
        # points alone; sits directly under Show SBS; respects the View radio.
        self._show_sbs_matches = CheckBox(text="Show SBS matches", value=False,   # off by default, like #136
                                          tooltip="Show or hide the matched-cell points of the SBS sites of this field")
        self._sbs_matches_events_off = False
        self._phe_matches_events_off = False    # #140: the PHE matches eye hook is quiet during restores
        self._sbs_masks_events_off = False      # #166: same for the SBS masks eye hooks
        # View (#88): one control for the common cases; drives the two toggles above.
        self._view = RadioButtons(choices=["PHE", "SBS", "Both"], value="PHE", orientation="horizontal",
                                  label="View", tooltip="Show the phenotype image, the SBS cycle stack, or both")
        self._view_events_off = False
        # #92: plate / well switching without a relaunch. The boxes start with the
        # launch selection; the lists are filled from the zarrs in the background
        # after the first field (one or two listings), and the Well list again when
        # the plate changes. Go to well is an explicit button so a slip in a long
        # list does not cost a reload.
        # Inline lists, not dropdowns (2026-11-06): in the xpra browser client a combo
        # popup stops opening once the canvas has taken focus after a load; the
        # Channels list (a QListWidget) has never had that problem.
        self._plate = Select(label="Plate", choices=[(_PLATE, _PLATE)], allow_multiple=False,
                             tooltip="Plates with a phenotype aligned zarr under BRIEFLOW_OUTPUT")
        self._well = Select(label="Well", choices=[(WELL, WELL)], allow_multiple=False,
                            tooltip="Wells in the plate's zarr; '(no merge table)' / '(no SBS registration)' mark what is missing")
        _single_select(self._plate, rows=3)      # three visible rows each, the rest scroll (2026-11-06)
        _single_select(self._well, rows=3)
        _set_pick(self._plate, _PLATE)          # the constructor's value= rejects a list in magicgui 0.10.2; set after
        _set_pick(self._well, WELL)
        self._goto_well = PushButton(text="Go to well", tooltip="Open the selected plate and well (field 0)")
        self._pending_wells = None
        # #86: the box only drives the phenotype masks; the SBS masks have their own
        # box since #166 (built with the SBS stack when it is ticked, else on first tick).
        self._show_masks = CheckBox(text="Show PHE masks", value=False)   # #152: named like the other PHE boxes
        self._show_sbs_masks = CheckBox(text="Show SBS masks", value=False)   # #166
        # Outline masks (#55): contours instead of filled regions so the marker
        # signal inside each cell stays visible. Applies to masks built later too.
        self._outline = CheckBox(text="Outline masks", value=False, visible=False,   # #152: shown only while masks are on screen
                                 tooltip="Draw segmentation masks as 1-px outlines instead of filled regions")
        self._show_common = CheckBox(text="Show PHE common area", value=False,   # #200: opt-in, one more layer widget
                                     tooltip="Outline the part of the tile where every phenotype channel has data; "
                                             "outside it, rounds shifted by alignment are zero-filled")
        # Channel picker (issue #7): opt-in, off by default, additive overlay of up
        # to CAP channels labelled by marker (or c{i}). ponytail: a Select (value =
        # channel index) over a custom checkbox grid — labels stay unique-safe.
        self._channels = Select(
            label="Channels",
            choices=_picker_choices(self._ch_labels),          # PHE markers + SBS bases (#103)
            tooltip="Pick markers to overlay (ctrl/cmd-click for several); turns the overlay on",
        )
        self._show_channels = CheckBox(text="Show channel overlay", value=False)
        # #118: one box for every SBS_<base> overlay layer (#103); appears only while
        # such layers exist and follows their eye icons (all shown = ticked).
        self._show_sbs_ch = CheckBox(text="Show SBS channels", value=True, visible=False,
                                     tooltip="Show or hide all SBS base layers at once")
        self._sbs_ch_events_off = False
        # #138: the PHE twin — one box for every picked PHE channel overlay layer; appears
        # only while such layers exist and follows their eye icons. Show PHE itself now
        # drives the base `PHE [tile N]` layer only.
        self._show_phe_ch = CheckBox(text="Show PHE channels", value=True, visible=False,
                                     tooltip="Show or hide all picked PHE channel layers at once")
        self._phe_ch_events_off = False
        # Lock channel style (#62): remember each marker's colormap + contrast
        # limits while ticked and reapply them on every rebuild of that marker's
        # overlay layer. One box for all channels; untick = defaults again.
        self._lock = CheckBox(text="Lock channel style", value=False,
                              tooltip="Remember each marker's colormap and contrast limits across fields")
        # Style presets (#116 export, #117 import): the Lock store as one named JSON
        # file under STYLE_PRESET_DIR. ponytail: a name box + two buttons, not a
        # file dialog — the viewer runs in a container behind xpra, so a dialog
        # would browse the container's disk; a dropdown of saved names if asked.
        self._preset = LineEdit(label="Preset", tooltip="Name of the style preset to export or import")
        # #144: the saved presets as a dropdown (refreshed after Export) and what the picked
        # one covers in the status line. Import applies the whole preset (the Load scope
        # radio was dropped on request, 2026-11-05).
        self._preset_pick = ComboBox(label="Saved", choices=_preset_names, nullable=True, value=None,
                                     tooltip="Saved presets in the presets folder; picking one fills the name box")
        self._export = PushButton(text="Export style", tooltip="Save the current channel colormaps, contrast and gamma under this preset name")
        self._import = PushButton(text="Import style", tooltip="Apply the saved preset; turns Lock channel style on")
        # Whole-well mode (issues #3/#8): swap the per-field view for the
        # positions-rendered well mosaic + sampled matched cells. One canvas, one
        # mode — per-field widgets are disabled while it is on.
        self._show_well = CheckBox(text="Whole well", value=False)
        # #82: tile numbers over the mosaic; the box only appears while Whole well is on
        self._show_tiles = CheckBox(text="Show PHE tile numbers", value=False, visible=False,   # #137: off by default
                                    tooltip="Show or hide the PHE tile numbers on the well mosaic")
        self._well_names: list[str] = []
        # Gene query (issue #6): type a symbol → every matched cell of that gene
        # ringed on the well mosaic + a count; Previous / Next step the camera
        # through them (#59). Works from either mode (Find switches Whole well on). ponytail: a
        # LineEdit (+ a lazy Qt completer over the genes present), not a 19,697-item
        # ComboBox — see the field-combo note above.
        self._gene = LineEdit(label="Gene")
        # #74: suggestions as a list *in the dock* (a Select right under the box),
        # not a Qt completer popup — that popup is a separate top-level window that
        # the browser-side xpra client did not show. Filled as the user types
        # (prefix match over the genes present in the well), hidden when empty.
        self._gene_list = Select(choices=[], label="", visible=False,
                                 tooltip="Genes matching what you typed — click one")
        self._genes = None                 # sorted gene symbols of the well, read on first keystroke
        self._gene_events_off = False      # guard so picking a row does not re-filter
        self._find = PushButton(text="Find gene")
        self._prev_hit = PushButton(text="◀ Previous", enabled=False)
        self._next_hit = PushButton(text="Next ▶", enabled=False)
        self._gene_hits = None        # gene_hits() frame, sorted; None = no query (#33)
        self._gene_rows = None        # the matching merge rows (well ring layer input)
        self._gene_name = ""
        self._hit = -1

        self._prev.clicked.connect(self._go_prev)
        self._next.clicked.connect(self._go_next)
        self._load.clicked.connect(self._go_load)
        self._show_phe.changed.connect(self._toggle_phe)
        self._show_matches.changed.connect(self._toggle_matches)
        self._show_sbs.changed.connect(self._toggle_sbs)
        self._show_sbs_matches.changed.connect(self._toggle_sbs_matches)
        self._view.changed.connect(self._set_view)
        self._show_masks.changed.connect(self._toggle_masks)
        self._show_sbs_masks.changed.connect(self._toggle_sbs_masks)
        self._plate.changed.connect(self._on_plate_change)       # #92
        self._goto_well.clicked.connect(self._go_to_well)        # #92
        self._outline.changed.connect(self._toggle_outline)
        self._show_common.changed.connect(self._toggle_common_area)
        self._channels.changed.connect(self._on_channel_select)
        self._show_channels.changed.connect(lambda _=None: self._rebuild_overlay())
        self._show_sbs_ch.changed.connect(self._toggle_sbs_channels)
        self._show_phe_ch.changed.connect(self._toggle_phe_channels)
        self._lock.changed.connect(self._toggle_lock)
        self._export.clicked.connect(self._export_style)
        self._import.clicked.connect(self._import_style)
        self._preset_pick.changed.connect(self._pick_preset)
        self._show_well.changed.connect(self._toggle_well)
        self._show_tiles.changed.connect(self._toggle_tiles)
        self._gene.changed.connect(self._on_gene_text)
        self._gene_list.changed.connect(self._pick_gene)
        self._find.clicked.connect(self._find_gene)
        self._prev_hit.clicked.connect(self._go_prev_hit)
        self._next_hit.clicked.connect(self._go_next_hit)

        # #45: a narrow dock. Buttons share rows, labels are short, the channel
        # list scrolls after a few rows, the status wraps, and the dock has a
        # maximum width (set in __main__) so the canvas keeps the rest.
        nav_row = Container(widgets=[self._prev, self._next, self._load],
                            layout="horizontal", labels=False)
        gene_row = Container(widgets=[self._find, self._prev_hit, self._next_hit],
                             layout="horizontal", labels=False)
        preset_row = Container(widgets=[self._export, self._import], layout="horizontal", labels=False)
        super().__init__(
            widgets=[self._status, self._plate, self._well, self._goto_well, self._jump, nav_row, self._view, self._show_phe, self._show_matches, self._show_sbs, self._show_sbs_matches, self._show_masks, self._show_sbs_masks, self._outline, self._show_common,
                     self._channels, self._show_channels, self._show_sbs_ch, self._show_phe_ch, self._lock, self._preset, self._preset_pick, preset_row, self._show_well, self._show_tiles,
                     self._gene, self._gene_list, gene_row],   # self._gene, self._find, self._prev_hit, self._next_hit in the dock
            label="Field Navigator",
        )
        _compact(self, nav_row, gene_row, preset_row)
        self._start_match_count_scan()   # #97: off the UI thread; status says "…" until it lands
        # NB: the first field is loaded AFTER the event loop starts (see
        # __main__), not here — loading before napari.run() blocks the window
        # from ever painting.

    # ── plate / well switching (#92) ─────────────────────────────────────────────
    def reset_choices(self, *_):
        """napari calls this on every layer-list event (magicgui containers in a dock):
        each categorical child re-reads its choices, and a `Select` drops its selection
        when refilled — the Well pick snapped back to A/1 on the next layer event
        (2026-11-06). Plate / Well own their lists (filled by `_wells_landed`), so
        they are left alone; every other child resets as before."""
        # The View radio too: its choices are static, and the refill re-emits its value, so
        # every layer insert ran _set_view("PHE") — ticking Show PHE and unticking Show SBS
        # (present in production since #88, masked while Load forced Show PHE on; 2026-11-06).
        skip = (getattr(self, "_plate", None), getattr(self, "_well", None), getattr(self, "_view", None))
        for w in self:
            if w in skip or not hasattr(w, "reset_choices"):
                continue
            with contextlib.suppress(Exception):
                w.reset_choices()

    def _kick_discovery(self):
        """List the plates and this plate's wells once, off the UI thread, after the
        first field is on screen; the boxes fill when the listing lands."""
        if getattr(self, "_discovered", False):
            return
        self._discovered = True
        self._list_wells_async(_PLATE, plates=True)

    def _on_plate_change(self, value):
        """A new plate in the box: list its wells (background) and refill the Well box.
        Compared against the last *requested* plate, not the last landed one: moving
        the box 4 → 11 → 4 while 11 is still listing must list 4 again (2026-11-06:
        the box showed only A/1 after exactly that round trip)."""
        value = _first(value)                      # a Select emits [] when its choices are refilled
        if self._view_events_off or value is None or value == getattr(self, "_wells_requested", None):
            return
        self._status.value = f"Listing wells of plate {value} …"
        self._list_wells_async(value)

    def _listed_plate(self):
        return getattr(self, "_wells_plate", None)

    def _list_wells_async(self, plate, plates=False):
        self._wells_requested = str(plate)
        def work():
            try:
                phe_zarr = _aligned_paths(BASE, plate, IS_GCS)[0]
                wells = _discover_wells(phe_zarr)
                choices = _well_choices(BASE, plate, wells, IS_GCS)
                found = _discover_plates(BASE) if plates else None
                self._pending_wells = (plate, choices, found)
            except Exception as e:
                self._pending_wells = (plate, None, None)
                print(f"well listing for plate {plate} failed: {e}")
        _start_thread(work, name=f"wells-{plate}")
        self._wells_timer = _gui_timer(self._wells_landed, 300)

    def _wells_landed(self):
        """GUI-thread poll: apply a finished listing to the boxes, once."""
        got = self._pending_wells
        if got is None:
            return
        self._pending_wells = None
        timer = getattr(self, "_wells_timer", None)
        if timer is not None:
            with contextlib.suppress(Exception):
                timer.stop()
        plate, choices, plates = got
        shown = _first(self._plate.value) or _PLATE
        self._view_events_off = True          # refilling the boxes must not re-trigger a listing
        try:
            if plates:
                with contextlib.suppress(Exception):
                    self._plate.choices = [(p, p) for p in plates] or [(plate, plate)]
                    _set_pick(self._plate, shown if shown in plates else plate)   # a Select drops its selection on refill
            if plate != shown:
                # A late result for a plate the user has already left: drop it, and make
                # sure the plate on screen gets its own listing (2026-11-06).
                if self._listed_plate() != shown and getattr(self, "_wells_requested", None) != shown:
                    self._list_wells_async(shown)
                return
            if choices is not None:
                self._wells_plate = plate
                picked = _first(self._well.value)          # the user's click wins over the launch well
                with contextlib.suppress(Exception):
                    self._well.choices = choices
                    values = [v for _, v in choices]
                    keep = picked if picked in values else (WELL if (plate == _PLATE and WELL in values) else (values[0] if values else None))
                    _set_pick(self._well, keep)
                self._status.value = f"Plate {plate}: {len(choices)} wells"
            else:
                self._status.value = f"Could not list the wells of plate {plate} (see log)"
        finally:
            self._view_events_off = False

    def _go_to_well(self, *_):
        """Open the selected plate and well in place of the current one (#92): reopen
        the stores, rebind the per-well paths and caches, reset the per-well state
        (whole-well mode, gene query, counts, prefetch), refresh the channel names,
        load field 0. The Lock channel style store is kept (2026-11-05) so a
        tuned look follows the user within and across plates."""
        plate, well = _first(self._plate.value) or "", _first(self._well.value) or ""
        if "/" not in well:
            self._status.value = "Pick a well first"
            return
        row, col = well.split("/")
        self._status.value = f"Opening plate {plate} well {well} …"
        paths = _WellPaths(BASE, plate, row, col, IS_GCS)
        try:
            phe = _open_well(paths.phe_zarr, well)
            fields = _field_paths(phe)
        except Exception as e:
            self._status.value = f"Cannot open plate {plate} well {well}: {e}"
            return
        if not fields:
            self._status.value = f"Cannot open plate {plate} well {well}: no fields"
            return
        try:
            sbs = _open_well(paths.sbs_zarr, well)
        except Exception as e:
            print(f"SBS store unavailable for plate {plate} well {well} ({e}); SBS toggle disabled")
            sbs = None
        _bind_well(paths)
        # per-well state, in the order the old well built it up
        if self._show_well.value:                       # leave Whole-well mode without a reload
            self._set_well_checkbox_quietly(False)
            for w in self._per_field:
                w.enabled = True
            self._show_tiles.visible = False
            self._well_names = []
        self._clear_hits()
        with contextlib.suppress(Exception):
            self._gene.value = ""
        self._genes = None
        self._phe_counts = None
        self._prefetched = False
        self._sbs, self._phe, self._fields, self._idx = sbs, phe, fields, 0
        self._containers.clear()
        self._map = {}
        self._refresh_channels(phe, fields[0], paths)
        with contextlib.suppress(Exception):
            self._jump.value = fields[0]
        self._go_load()                                  # clears layers; the #165 snapshot carries the layout over
        self._start_match_count_scan()
        self._status.value = f"Loaded plate {plate} well {well}, field {fields[0]} ({len(fields)} fields)"

    def _refresh_channels(self, phe, field0, paths):
        """Channel names and colors for the new plate / well, and the picker choices.
        A pick is kept when the marker names are unchanged, dropped (and said) when not."""
        try:
            n = phe.get_image(field0).get_image().get_array(mode="dask").shape[1]
        except Exception:
            n = len(self._ch_labels)
        field0_url = f"{str(paths.phe_zarr).rstrip('/')}/{paths.row}/{paths.col}/{field0}"
        try:
            labels, colors = _channel_display(paths.phe_zarr, field0_url, n, metadata_parquet=paths.metadata_parquet)
        except Exception as e:
            print(f"channel display for plate {paths.plate} well {paths.well} failed ({e}); keeping the old names")
            return
        if list(labels) != list(self._ch_labels):
            self._ch_labels, self._ch_colors = list(labels), list(colors)
            with contextlib.suppress(Exception):
                self._channels.choices = _picker_choices(self._ch_labels)
            if self._overlay_indices:
                self._overlay_indices = []
                self._status.value = f"Channel names changed on plate {paths.plate}: the channel pick was cleared"
        else:
            self._ch_colors = list(colors)

    def _kick_well_prefetch(self):
        """#98: start the whole-well prefetch once the first field has loaded."""
        if getattr(self, "_prefetched", False):
            return
        self._prefetched = True
        _start_thread(_well_prefetch, WELL_IMAGE_ZARR, MERGE_PARQUET, PLACEMENT_PARQUET, name="well-prefetch")

    def _start_match_count_scan(self):
        """#97: the per-tile match counts come from a scan of the merge parquet;
        run it in a daemon thread so the first prev/next/load does not block.
        The worker writes one attribute; a GUI-thread timer polls for it and
        refreshes the status once it has landed (no cross-thread Qt calls)."""
        def work():
            self._phe_counts = _phe_match_counts(MERGE_PARQUET)
        th = _start_thread(work, name="phe-match-counts")
        self._count_timer = _gui_timer(self._counts_landed, 300)
        return th

    def _counts_landed(self):
        if self._phe_counts is None:
            return
        timer = getattr(self, "_count_timer", None)
        if timer is not None:
            with contextlib.suppress(Exception):
                timer.stop()
        self._update_status()

    def _phe_match_count(self, field):
        """PHE matches for a field from the background scan (#97): None while the
        scan is still running, else the count (0 for a tile without matches).
        Most fields have zero matches (only ~768 tiles do), so showing this lets
        prev/next skip past empty fields without a load."""
        if self._phe_counts is None:
            return None
        try:
            return self._phe_counts.get(int(field), 0)
        except (TypeError, ValueError):
            return 0

    def _set_status(self, text):
        self._status.value = str(text)

    def _update_status(self):
        f = self._fields[self._idx]
        n = self._phe_match_count(f)
        self._status.value = (f"Field: {f}  ({self._idx + 1}/{len(self._fields)})"
                              f"  —  {'…' if n is None else n} PHE matches")
        self._jump.value = f

    def _go_prev(self):
        self._idx = (self._idx - 1) % len(self._fields)
        self._update_status()

    def _go_next(self):
        self._idx = (self._idx + 1) % len(self._fields)
        self._update_status()

    def _set_view(self, value):
        """View radio (#88): PHE / SBS / Both → the two existing toggles."""
        if self._view_events_off:
            return
        want_phe = value in ("PHE", "Both")
        want_sbs = value in ("SBS", "Both")
        if bool(self._show_phe.value) != want_phe:
            self._show_phe.value = want_phe
        if bool(self._show_sbs.value) != want_sbs:
            self._show_sbs.value = want_sbs
        self._apply_view()                       # #147: the rest of each side, not just the two images

    # ── View scope (#147) ─────────────────────────────────────────────────────────
    def _phe_channel_names(self):
        """#138: the picked PHE channel overlay layers (`SBS_<base>` overlays are not PHE)."""
        return {n for n in self._overlay_names if not str(n).startswith("SBS_")}

    def _side_of(self, name):
        """'SBS' for every SBS layer of the field (stack, `SBS_<base>`, matches, masks),
        'PHE' for every PHE one (base, channel overlays, matches, masks), else None."""
        n = str(name)
        if n.startswith("SBS"):
            return "SBS"
        if n.startswith("PHE ") or n in self._phe_channel_names():
            return "PHE"
        return None

    def _apply_view(self):
        """#147: View = PHE hides every SBS layer and View = SBS every PHE layer, images,
        channels, matches and masks alike; the side coming back gets exactly the layers
        View hid (a mask built hidden stays hidden). Called after the radio and after
        any build, so new layers honor the current View. Boxes follow without firing."""
        viewer = getattr(self, "_viewer", None)
        view = getattr(getattr(self, "_view", None), "value", "Both")
        if viewer is None or view not in ("PHE", "SBS", "Both"):
            return
        shown = {"PHE": view in ("PHE", "Both"), "SBS": view in ("SBS", "Both")}
        hidden = getattr(self, "_view_hidden", set())
        self._sbs_matches_events_off = True        # #150: restoring a layer must not flip its box
        self._phe_matches_events_off = True        # #140: same for the PHE matches eye hook
        self._sbs_masks_events_off = True          # #166
        try:
            for ly in viewer.layers:
                name = getattr(ly, "name", "")
                side = self._side_of(name)
                if side is None:
                    continue
                if not shown[side] and ly.visible:
                    ly.visible = False
                    hidden.add(name)
                elif shown[side] and name in hidden:
                    ly.visible = True
                    hidden.discard(name)
        finally:
            self._sbs_matches_events_off = False
            self._phe_matches_events_off = False
            self._sbs_masks_events_off = False
        self._view_hidden = hidden
        if shown["SBS"]:
            self._sync_sbs_matches()                 # #150: the box decides for SBS matches
            self._sync_sbs_masks()                   # #166: and for the SBS masks
        if shown["PHE"]:
            self._sync_phe_matches()                 # #136/#140: the box decides for PHE matches, eye hooked
        self._sync_sbs_channels_box()
        self._sync_phe_channels_box()
        self._sync_outline_box()                 # #152

    def _sync_view_radio(self):
        """Keep the radio honest when a toggle is clicked directly."""
        phe, sbs = bool(self._show_phe.value), bool(self._show_sbs.value)
        state = "Both" if (phe and sbs) else ("SBS" if sbs else "PHE")
        self._view_events_off = True
        try:
            with contextlib.suppress(Exception):
                if self._view.value != state:
                    self._view.value = state
        finally:
            self._view_events_off = False

    def _phe_image_names(self):
        """The layer the Show PHE box drives: the well mosaic in Whole-well mode
        (#121), else the field's base `PHE [tile N]` layer. The picked PHE channel
        overlays have their own box since #138 (`Show PHE channels`)."""
        if getattr(self._show_well, "value", False):
            return {"PHE well"}
        return {_layer_name("PHE", self._fields[self._idx])}

    def _toggle_phe(self, value):
        """Show PHE (#69): flip visibility of the PHE image layers only."""
        names = self._phe_image_names()
        for ly in self._viewer.layers:
            if getattr(ly, "name", "") in names:
                ly.visible = bool(value)
        with contextlib.suppress(Exception):
            self._sync_view_radio()

    def _toggle_matches(self, value):
        """Show PHE matches (#89): flip visibility of the PHE matches layer only —
        the well points in Whole-well mode (#121), else this field's layer."""
        name = "PHE well matches" if getattr(getattr(self, "_show_well", None), "value", False) \
            else _layer_name("PHE", self._fields[self._idx], "matches")
        for ly in self._viewer.layers:
            if getattr(ly, "name", "") == name:
                ly.visible = bool(value)

    # ── Show PHE matches ↔ layer sync (#140) ─────────────────────────────────────
    def _phe_matches_layer(self):
        name = "PHE well matches" if getattr(getattr(self, "_show_well", None), "value", False) \
            else _layer_name("PHE", self._fields[self._idx], "matches")
        return next((ly for ly in self._viewer.layers if getattr(ly, "name", "") == name), None)

    def _sync_phe_matches(self, *_):
        """Apply the Show PHE matches box to the layer (after a load, a well entry or
        a View change back to the PHE side) and hook the eye icon once so the box
        follows it. Under View = SBS the layer stays as View left it."""
        box = getattr(self, "_show_matches", None)
        ly = self._phe_matches_layer()
        if box is None or ly is None or getattr(getattr(self, "_view", None), "value", "Both") == "SBS":
            return
        ly.visible = bool(box.value)
        if not getattr(ly, "_phe_matches_hooked", False):
            with contextlib.suppress(Exception):
                ly.events.visible.connect(self._sync_phe_matches_box)
                ly._phe_matches_hooked = True

    def _sync_phe_matches_box(self, *_):
        """Eye icon → box, without firing the handler (#140)."""
        ly = self._phe_matches_layer()
        if ly is not None and not getattr(self, "_phe_matches_events_off", False):
            self._set_box_quietly(self._show_matches, self._toggle_matches, bool(ly.visible))

    # ── Show SBS matches (#150) ──────────────────────────────────────────────────
    def _sbs_matches_layer(self):
        name = _layer_name("SBS", self._fields[self._idx], "matches", tag_kind="PHE")
        return next((ly for ly in self._viewer.layers if getattr(ly, "name", "") == name), None)

    def _toggle_sbs_matches(self, value):
        """Show SBS matches (#150): flip the field's `SBS matches [tile N]` layer alone.
        Under View = PHE the layer stays hidden; the box is remembered and applied
        when the SBS side comes back (`_apply_view`)."""
        if getattr(getattr(self, "_view", None), "value", "Both") == "PHE":
            return
        ly = self._sbs_matches_layer()
        if ly is not None:
            ly.visible = bool(value)

    def _sync_sbs_matches(self, *_):
        """Apply the box to the layer (after a lazy build or a View change back to
        the SBS side) and hook the eye icon once so the box follows it."""
        box = getattr(self, "_show_sbs_matches", None)
        ly = self._sbs_matches_layer()
        if box is None or ly is None or getattr(getattr(self, "_view", None), "value", "Both") == "PHE":
            return
        ly.visible = bool(box.value)
        if not getattr(ly, "_sbs_matches_hooked", False):
            with contextlib.suppress(Exception):
                ly.events.visible.connect(self._sync_sbs_matches_box)
                ly._sbs_matches_hooked = True

    def _sync_sbs_matches_box(self, *_):
        """Eye icon → box, without firing the handler."""
        ly = self._sbs_matches_layer()
        if ly is not None and not self._sbs_matches_events_off:
            self._set_box_quietly(self._show_sbs_matches, self._toggle_sbs_matches, bool(ly.visible))

    @staticmethod
    def _set_box_quietly(box, handler, value):
        """Set a checkbox without firing its handler (a load rebuilds the layers
        visible, so the box just has to agree)."""
        with contextlib.suppress(Exception):
            box.changed.disconnect(handler)
        box.value = value
        with contextlib.suppress(Exception):
            box.changed.connect(handler)

    def _set_phe_checkbox_quietly(self, value):
        self._set_box_quietly(self._show_phe, self._toggle_phe, value)

    def _set_matches_checkbox_quietly(self, value):
        self._set_box_quietly(self._show_matches, self._toggle_matches, value)

    def _toggle_sbs(self, value):
        """Reveal SBS cycles: build them on first show, then just flip visibility.

        SBS layers aren't created at load time (each layer is expensive to build
        under the software/xpra backend), so the first time it's switched on we
        build them for the current field (with masks iff the masks toggle is on);
        afterwards it's a cheap visibility flip.
        """
        # #65: key on the SBS *image* layer. Leftover SBS layers (masks or points
        # after the user deleted the image in the layer list) used to satisfy a
        # "starts with 'SBS '" check, so re-ticking never rebuilt the image.
        has_image = any(ly.name.startswith("SBS [") for ly in self._viewer.layers)
        if value and not has_image:
            for ly in [ly for ly in list(self._viewer.layers) if ly.name.startswith("SBS ")]:
                self._viewer.layers.remove(ly)      # rebuild the full stack, no duplicates
            field = self._fields[self._idx]
            _build_sbs(self._viewer, self._sbs, field, _sbs_sites_for(field), self._show_sbs_masks.value,
                       self._containers, defer=self._deferred)   # #115: secondary sites after the first paint
            if not _placement_available():
                # 2026-11-06: a well without positions_placement.parquet shows its SBS sites at
                # native scale (the log said so, the dock did not); brieflow's positions chain
                # writes the placement per well, so this is a data gap, not a viewer setting.
                with contextlib.suppress(Exception):      # fixtures without a status line
                    self._status.value = (f"SBS sites shown unregistered (native scale): no positions placement "
                                          f"for plate {_PLATE} well {WELL}")
        else:
            self._sbs_matches_events_off = self._sbs_masks_events_off = True
            try:
                for ly in self._viewer.layers:
                    if ly.name.startswith("SBS "):
                        ly.visible = value
            finally:
                self._sbs_matches_events_off = self._sbs_masks_events_off = False
        with contextlib.suppress(Exception):
            self._sync_view_radio()              # View follows the box (PHE -> Both) ...
        if value:
            self._sync_sbs_matches()             # #150: ... and only then the matches box applies
            self._sync_sbs_masks()               # #166: same for the SBS masks box
        self._sync_outline_box()                 # #152: SBS masks may have appeared or gone

    def _toggle_masks(self, value):
        """Reveal the phenotype segmentation masks: build them on first show,
        then flip visibility (#86 scoped the box to PHE).

        Labels are as costly to build as images under the software backend, so
        they're skipped at load; the first switch-on builds the phenotype masks,
        afterwards it's a cheap visibility flip of the PHE default-visible set
        (#54). SBS masks have their own box (#166); masks the user showed by
        hand are left alone.
        """
        label_layers = [ly for ly in self._viewer.layers if type(ly).__name__ == "Labels"]
        if value and not label_layers:
            with _quiet_selection(self._viewer):
                for tag, container in self._containers.items():
                    if tag != "SBS":
                        _add_labels(self._viewer, container, self._fields[self._idx], tag, visible=True)
            self._attach_cell_identity()
            with contextlib.suppress(Exception):
                self._apply_view()                # #147: built while View = SBS -> hidden
        else:
            for ly in label_layers:
                if not ly.name.startswith("PHE "):
                    continue
                lbl_name = ly.name.split(" ")[1] if " " in ly.name else ly.name
                if _mask_visible(lbl_name):
                    ly.visible = bool(value)
        self._sync_outline_box()                 # #152

    def _sync_outline_box(self, *_):
        """#152: offer Outline masks only while masks are on screen — the PHE masks box
        ticked, or SBS masks built by Show SBS (they are not driven by the PHE
        box, so they must stay outlineable). The box keeps its value while hidden."""
        sbs_masks = any(_is_sbs_mask(getattr(ly, "name", "")) for ly in self._viewer.layers)
        with contextlib.suppress(Exception):
            self._outline.visible = bool(getattr(self._show_masks, "value", False)) or sbs_masks

    # ── Show SBS masks (#166) ─────────────────────────────────────────────────────
    def _sbs_mask_layers(self):
        return [ly for ly in self._viewer.layers if _is_sbs_mask(getattr(ly, "name", ""))]

    @staticmethod
    def _mask_label(name):
        n = str(name)
        return n.split(" ")[1] if " " in n else n

    def _toggle_sbs_masks(self, value):
        """Show SBS masks (#166): the SBS mirror of Show PHE masks. The first tick with
        the SBS stack on screen builds the masks of every shown site (the stack
        builds them itself when the box is already on); afterwards it flips the
        default-visible set (#54). With no stack on screen the box is just remembered."""
        masks = self._sbs_mask_layers()
        if value and not masks:
            field = self._fields[self._idx]
            names = {getattr(ly, "name", "") for ly in self._viewer.layers}
            sites = [s for s in _sbs_sites_for(field) if _layer_name("SBS", s) in names]
            if not sites:
                return
            with _quiet_selection(self._viewer):
                for site in sites:
                    try:
                        _add_labels(self._viewer, self._sbs.get_image(site), site, "SBS",
                                    visible=True, affine=sbs_registration(field, site))
                    except Exception as e:
                        print(f"SBS masks for site {site} failed: {e}")
            with contextlib.suppress(Exception):
                self._apply_view()                # View = PHE -> hidden; hooks the eye icons
        else:
            self._sbs_masks_events_off = True
            try:
                for ly in masks:
                    if _mask_visible(self._mask_label(ly.name)):
                        ly.visible = bool(value)
            finally:
                self._sbs_masks_events_off = False
        self._sync_outline_box()

    def _sync_sbs_masks(self, *_):
        """Apply the box to the SBS masks (after a build or a View change back to the
        SBS side) and hook each eye icon once so the box follows it. Under View = PHE
        the masks stay as View left them."""
        box = getattr(self, "_show_sbs_masks", None)
        if box is None or getattr(getattr(self, "_view", None), "value", "Both") == "PHE":
            return
        self._sbs_masks_events_off = True
        try:
            for ly in self._sbs_mask_layers():
                if _mask_visible(self._mask_label(ly.name)):
                    ly.visible = bool(box.value)
                if not getattr(ly, "_sbs_masks_hooked", False):
                    with contextlib.suppress(Exception):
                        ly.events.visible.connect(self._sync_sbs_masks_box)
                        ly._sbs_masks_hooked = True
        finally:
            self._sbs_masks_events_off = False

    def _sync_sbs_masks_box(self, *_):
        """Eye icon -> box, without firing the handler: on while any SBS mask shows."""
        masks = self._sbs_mask_layers()
        if masks and not getattr(self, "_sbs_masks_events_off", False):
            self._set_box_quietly(self._show_sbs_masks, self._toggle_sbs_masks, any(ly.visible for ly in masks))

    # ── Keep visibility across Load (#165) ───────────────────────────────────────
    @staticmethod
    def _layer_head(name):
        """`PHE cells [tile 443]` -> `PHE cells`: a layer's identity across fields."""
        n = str(name)
        return n[: n.rfind(" [")] if n.endswith("]") and " [" in n else n

    def _visibility_snapshot(self):
        """{layer head: visible} for the field on screen. A layer View hid counts as
        visible (it comes back when View does); two layers with one head (the SBS
        sites) count as visible if either is."""
        hidden = getattr(self, "_view_hidden", set())
        keep = {}
        for ly in self._viewer.layers:
            name = getattr(ly, "name", "")
            head = self._layer_head(name)
            keep[head] = keep.get(head, False) or bool(ly.visible) or name in hidden
        return keep

    def _restore_visibility(self, only=None):
        """Give the new field's layers (or those passing `only`) the visibility their
        namesakes had before Load; a layer with no namesake stays as built. The eye
        hooks run, so the boxes end up agreeing with the layers."""
        keep = getattr(self, "_vis_keep", None) or {}
        for ly in self._viewer.layers:
            if only is not None and not only(ly):
                continue
            head = self._layer_head(getattr(ly, "name", ""))
            if head in keep and bool(ly.visible) != keep[head]:
                ly.visible = keep[head]

    def _deferred(self, fn, restore=False):
        """#115: run a secondary-site build after the first paint, then let the View,
        the boxes (and on Load the remembered visibility, #165) reach the late layers."""
        def run():
            seen = {id(ly) for ly in self._viewer.layers}
            fn()
            if restore:
                self._restore_visibility(only=lambda ly: id(ly) not in seen)
            with contextlib.suppress(Exception):
                self._apply_view()
        _gui_single_shot(run)

    def _toggle_outline(self, value):
        """Outline masks (#55): restyle every Labels layer now; _add_labels picks
        the setting up for masks built later."""
        global _MASK_OUTLINE
        _MASK_OUTLINE = bool(value)
        for ly in self._viewer.layers:
            if type(ly).__name__ == "Labels":
                _style_mask(ly)

    @property
    def _per_field(self):
        # #94: the Channels picker stays enabled in Whole-well mode (it drives the mosaic slider there);
        # #121: so do Show PHE and Show PHE matches (they drive the well layers there);
        # #168: Show SBS matches has no well layer, so it goes grey with Show SBS
        return (self._jump, self._prev, self._next, self._load, self._view, self._show_sbs,
                self._show_sbs_matches, self._show_masks, self._show_sbs_masks, self._outline,
                self._show_common, self._show_channels, self._lock)

    def _set_well_checkbox_quietly(self, value):
        """Flip the Whole well box without firing _toggle_well."""
        with contextlib.suppress(Exception):
            self._show_well.changed.disconnect(self._toggle_well)
        self._show_well.value = value
        with contextlib.suppress(Exception):
            self._show_well.changed.connect(self._toggle_well)

    def _toggle_well(self, value):
        """Whole-well view on/off. On: one multiscale mosaic layer + sampled matched
        cells, per-field widgets disabled. Off: widgets back, a field reloaded. A
        gene query survives the switch in both directions (#33): the rings are
        redrawn in the new mode's coordinates and the current hit stays in view."""
        per_field = self._per_field
        if value:
            names, status = _show_whole_well(self._viewer, WELL_IMAGE_ZARR,
                                             MERGE_PARQUET, PLACEMENT_PARQUET,
                                             on_cell=self.jump_to_cell,
                                             on_status=self._set_status)
            self._status.value = status
            if not names:
                self._set_well_checkbox_quietly(False)   # no store: stay in field mode
                return
            self._well_names = names
            for w in per_field:
                w.enabled = False
            self._show_tiles.visible = True           # #82: offer the tile-number box in well mode
            self._toggle_tiles(self._show_tiles.value)
            self._set_phe_checkbox_quietly(True)      # #121: the well layers come up visible
            self._apply_view()                        # #136: the matches box decides for `PHE well matches`
            self._draw_gene_rings()
            if self._hit >= 0:
                self._show_hit()
        else:
            self._leave_well_mode()
            if self._hit >= 0:
                self._show_hit()

    def _toggle_common_area(self, value):
        """#200: Show PHE common area — off removes the box, on (re)draws it."""
        for ly in [ly for ly in self._viewer.layers if str(getattr(ly, "name", "")).startswith("PHE common area")]:
            self._viewer.layers.remove(ly)
        if value:
            self._draw_common_area()

    def _draw_common_area(self):
        """#200: one rectangle around `common_area` of the PHE field on screen; the
        status line gives its size. No PHE field (Whole-well mode) → nothing."""
        container = (getattr(self, "_containers", None) or {}).get("PHE")
        if container is None:
            return
        field = self._fields[self._idx]
        box = common_area(_pyramid_arrays(container, kind="PHE")[0])
        if box is None:
            self._status.value = f"{self._status.value} · common area: whole tile"
            return
        y0, y1, x0, x1 = box
        self._viewer.add_shapes(
            [np.array([[y0, x0], [y1, x1]])],
            name=_layer_name("PHE", field, "common area"),
            shape_type="rectangle",
            edge_color="yellow",
            face_color="transparent",
            edge_width=4,
        )
        self._status.value = f"{self._status.value} · common area {y1 - y0} × {x1 - x0} px"

    def _toggle_tiles(self, value):
        """Show tile numbers (#82): flip visibility of the `PHE tile labels` layer."""
        for ly in self._viewer.layers:
            if getattr(ly, "name", "") == "PHE tile labels":
                ly.visible = bool(value)

    def _leave_well_mode(self, field=None):
        """Back to tile mode: widgets on, then load `field` — default the current
        hit's tile when a gene query is active, else the field in the Go-to box."""
        for w in self._per_field:
            w.enabled = True
        self._show_tiles.visible = False          # #82: well-mode-only control
        self._well_names = []
        if field is None and self._hit >= 0 and self._gene_hits is not None:
            field = str(int(self._gene_hits.iloc[self._hit]["tile"]))
        if field is not None and field in self._fields:
            self._jump.value = field
        self._go_load()   # clears layers; redraws the tile rings for the loaded field

    def jump_to_cell(self, tile, i, j):
        """Click-to-jump: leave Whole-well mode for the cell's tile and centre on
        the cell at tile pixels (i, j). Also the hook #29/#33/#36 build on."""
        tile = str(int(tile))
        if tile not in self._fields:
            self._status.value = f"tile {tile} is not in this well's field list"
            return
        if self._show_well.value:
            self._set_well_checkbox_quietly(False)
            self._leave_well_mode(tile)
        else:
            self._jump.value = tile
            self._go_load()
        cam = _camera(self._viewer)
        cam.center = (0, float(i), float(j))   # (c, y, x) field image
        cam.zoom = _CELL_ZOOM
        self._status.value = f"Field: {tile}  ({self._idx + 1}/{len(self._fields)})  cell at ({i:.0f}, {j:.0f})"

    # ── gene query (#6, both modes #33) ───────────────────────────────────────
    def _clear_hits(self):
        self._gene_hits = self._gene_rows = None
        self._gene_name = ""
        self._hit = -1
        self._next_hit.enabled = False
        self._prev_hit.enabled = False

    def _gene_names(self):
        """Sorted gene symbols present in the well, read once from the merge
        table on the first keystroke (same cached 6-column frame the query uses)."""
        if self._genes is None:
            try:
                table = _well_table(MERGE_PARQUET)
                self._genes = sorted(str(g) for g in table["gene_symbol_0"].dropna().unique())
            except Exception as e:
                print(f"gene suggestions unavailable: {e}")
                self._genes = []
        return self._genes

    def _on_gene_text(self, text):
        """Gene box edited: show the prefix matches in the list under it (#74)."""
        if self._gene_events_off:
            return
        matches = gene_suggestions(self._gene_names(), str(text or ""))
        self._gene_list.choices = matches
        self._gene_list.visible = bool(matches)

    def _pick_gene(self, value):
        """A suggestion row was clicked: put it in the box and hide the list."""
        picks = list(value) if isinstance(value, (list, tuple)) else ([value] if value else [])
        if not picks:
            return
        self._gene_events_off = True
        try:
            self._gene.value = str(picks[0])
        finally:
            self._gene_events_off = False
        self._gene_list.visible = False

    def _find_gene(self):
        """Query a gene in whichever mode is on: Whole-well rings every matched
        cell on the mosaic; tile mode rings the cells in the loaded tile and Next
        hit walks the well tile by tile. The query survives mode switches."""
        gene = str(self._gene.value).strip()
        try:
            if not gene:
                _remove_gene_layers(self._viewer)
                self._clear_hits()
                self._status.value = "Gene query cleared"
                return
            table = _well_table(MERGE_PARQUET)
            self._gene_list.visible = False      # the query is running; tidy the dock
            try:   # canvas positions need the well image + placement; optional in tile mode
                placement, canvas = _placement_for(PLACEMENT_PARQUET), _canvas_for(WELL_IMAGE_ZARR)
            except Exception as e:
                print(f"gene query: no well canvas ({e}); tile-mode hits only")
                placement = canvas = None
            hits, rows = gene_hits(table, gene, placement, canvas)
            self._gene_hits, self._gene_rows = hits, rows
            self._gene_name, self._hit = gene.upper(), -1
            self._next_hit.enabled = len(hits) > 0
            self._prev_hit.enabled = len(hits) > 0
            self._draw_gene_rings()
            n_tiles = int(hits["tile"].nunique()) if len(hits) else 0
            here = ""
            if not self._show_well.value and len(hits):
                n_here = int((hits["tile"] == int(self._fields[self._idx])).sum())
                here = f"; {n_here} in this tile — Next walks the rest"
            self._status.value = (f"{len(rows):,} cells for {self._gene_name} in well {WELL}"
                                  f" across {n_tiles} tiles{here}")
            print(self._status.value)
        except Exception as e:
            self._status.value = f"gene query failed: {e}"
            print(self._status.value)

    def _draw_gene_rings(self):
        """Redraw the active query's rings for the current mode (no-op without one)."""
        if self._gene_hits is None:
            return
        try:
            if self._show_well.value:
                _add_gene_layer(self._viewer, self._gene_name, self._gene_rows,
                                _placement_for(PLACEMENT_PARQUET), _canvas_for(WELL_IMAGE_ZARR),
                                on_cell=self.jump_to_cell)
            else:
                _add_tile_gene_layer(self._viewer, self._gene_name, self._gene_hits,
                                     self._fields[self._idx])
        except Exception as e:
            print(f"gene rings not drawn: {e}")

    def _step_hit(self, delta):
        """Move the current hit by ``delta`` with wrap-around, then show it (#59)."""
        n = 0 if self._gene_hits is None else len(self._gene_hits)
        if not n:
            return
        if self._hit < 0:   # nothing shown yet: Next starts at the first hit, Previous at the last
            self._hit = 0 if delta > 0 else n - 1
        else:
            self._hit = (self._hit + delta) % n
        self._show_hit()

    def _go_next_hit(self):
        """Step to the next hit of the current query, in either mode."""
        self._step_hit(+1)

    def _go_prev_hit(self):
        """Step to the previous hit; from the start it wraps to the last (#59)."""
        self._step_hit(-1)

    def _show_hit(self):
        """Bring the current hit into view: camera on the mosaic in Whole-well
        mode; in tile mode load its tile if needed, then centre on the cell."""
        hits = self._gene_hits
        if hits is None or not (0 <= self._hit < len(hits)):
            return
        n = len(hits)
        target = hit_target(hits, self._hit, self._show_well.value, self._fields[self._idx])
        tile = int(hits.iloc[self._hit]["tile"])
        if target is None:
            self._status.value = (f"hit {self._hit + 1}/{n}  ({self._gene_name})  tile {tile}"
                                  f"  — no canvas position (tile missing from the placement)")
            return
        cam = _camera(self._viewer)
        if target[0] == "well":
            cam.center = (0, target[1], target[2])   # CYX mosaic
            cam.zoom = _HIT_ZOOM
            where = f"canvas ({target[1]:.0f}, {target[2]:.0f})"
        elif target[0] == "same":
            cam.center = (0, target[1], target[2])
            cam.zoom = _CELL_ZOOM
            where = f"cell ({target[1]:.0f}, {target[2]:.0f})"
        else:
            self.jump_to_cell(target[1], target[2], target[3])
            where = f"cell ({target[2]:.0f}, {target[3]:.0f})"
        self._status.value = (f"hit {self._hit + 1}/{n}  ({self._gene_name})  tile {tile}  {where}"
                              f"  — {n:,} in well {WELL}")

    def _on_channel_select(self, value):
        """Picker selection changed: cap to CAP (with a visible warning) and rebuild.
        In Whole-well mode (#94) a pick moves the mosaic's channel slider instead."""
        idx = list(value or [])
        if self._show_well.value:
            if idx and not isinstance(idx[-1], tuple):   # SBS base picks have no well-mode meaning
                self._pick_well_channel(idx[-1])
            return
        if len(idx) > CAP:
            idx = idx[:CAP]
            self._status.value = f"Channel overlay capped at {CAP}"
            print(f"channel overlay capped at {CAP}; extra selections ignored")
        self._overlay_indices = idx
        if idx and not self._show_channels.value:
            # #46: picking a channel means "show it" — turn the overlay on; its
            # handler rebuilds, so no second rebuild here (each layer ~1 s on xpra).
            self._show_channels.value = True
            return
        self._rebuild_overlay()

    def _pick_well_channel(self, i):
        """#94 (viewer half): show phenotype channel `i` in the `PHE well` mosaic by
        moving the viewer's channel slider to its plane; no layer is built. A
        channel the mosaic lacks (brieflow renders a subset) is reported instead."""
        name = _pick_label(i, self._ch_labels)
        try:
            canvas = _canvas_for(WELL_IMAGE_ZARR)
        except Exception as e:
            self._status.value = f"Whole well: no canvas attrs ({e})"
            return
        plane = _well_channel_plane(canvas, i)
        if plane is None:
            have = ", ".join(str(c) for c in (canvas.get("channels") or []))
            self._status.value = f"{name} is not in the well mosaic ({have})"
            return
        self._viewer.dims.set_current_step(0, plane)   # well view dims are (c, y, x)
        self._status.value = f"Whole well: {name}"

    def _toggle_lock(self, value):
        """Lock channel style (#62). On: capture the current overlay layers' styles
        so "tick once it looks right" needs no further adjustment, then track
        changes. Off: forget everything; layers already built keep their look,
        new ones come up with the defaults."""
        self._style_lock.on = value
        if not value:
            return
        for ly in list(self._viewer.layers):
            name = getattr(ly, "name", "")
            if name in self._overlay_names:
                marker = name.rsplit(" [", 1)[0]
                with contextlib.suppress(Exception):
                    self._style_lock.remember(marker, ly.colormap, ly.contrast_limits,
                                              getattr(ly, "contrast_limits_range", None),
                                              getattr(ly, "gamma", None))          # #151: gamma too
        base = self._phe_base_layer()          # #91: the shown channel of the base PHE layer too
        if base is not None:
            with contextlib.suppress(Exception):
                self._style_lock.remember(self._style_lock.base_key(self._viewer.dims.current_step[0]),
                                          base.colormap, base.contrast_limits,
                                          getattr(base, "contrast_limits_range", None),
                                          getattr(base, "gamma", None))            # #151

    # ── style presets (#116 export, #117 import) ─────────────────────────────────
    def _styled_layers(self) -> dict:
        """marker -> shown layer for everything the lock can style: the picker
        overlays by marker name and the base PHE layer under its channel key."""
        live = {}
        for ly in list(self._viewer.layers):
            name = getattr(ly, "name", "")
            if name in self._overlay_names:
                live[name.rsplit(" [", 1)[0]] = ly
        base = self._phe_base_layer()
        if base is not None:
            with contextlib.suppress(Exception):
                live[self._style_lock.base_key(self._viewer.dims.current_step[0])] = base
        return live

    def _known_style_keys(self) -> set:
        """Markers this dataset can show: the PHE labels, their `PHE ch k` keys, the SBS bases."""
        return set(self._ch_labels) | {ChannelStyleLock.base_key(k) for k in range(len(self._ch_labels))} \
            | {f"SBS_{b}" for b in SBS_BASE_ORDER}

    def _export_style(self, _=None):
        """#116: write the shown layers' style (+ what the lock remembers) to
        `<STYLE_PRESET_DIR>/<Preset>.json`."""
        path = _preset_path(self._preset.value)
        try:
            data = self._style_lock.snapshot(self._styled_layers())
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(json.dumps(data, indent=2))
        except Exception as e:
            self._status.value = f"Export failed: {e}"
            return
        self._status.value = f"Exported {len(data['channels'])} channel styles → {path.name} ({_preset_coverage(data)})"
        self._refresh_presets(select=path.stem)

    def _import_style(self, _=None):
        """#117: load the named preset into the lock (ticking Lock first, so its
        capture of the current look cannot overwrite the file), apply it to the
        layers shown now, and name the channels the file has but this data lacks."""
        path = _preset_path(self._preset.value)
        if not path.exists():
            have = sorted(p.stem for p in path.parent.glob("*.json")) if path.parent.exists() else []
            self._status.value = f"No preset {path.name}; saved: {', '.join(have) or 'none'}"
            return
        try:
            data = json.loads(path.read_text())
            self._lock.value = True
            applied, skipped = self._style_lock.load(data, known=self._known_style_keys())
        except Exception as e:
            self._status.value = f"Import failed: {e}"
            return
        live = self._styled_layers()
        shown = sum(1 for m, ly in live.items() if self._style_lock.apply(ly, m))
        msg = f"Imported {len(applied)} channel styles from {path.stem} ({shown} shown now)"
        if skipped:
            msg += f"; not in this data: {', '.join(skipped)}"
        self._status.value = msg

    def _refresh_presets(self, select=None):
        """#144: re-read the presets folder into the Saved dropdown; keep or set the selection quietly."""
        with contextlib.suppress(Exception):
            self._preset_pick.changed.disconnect(self._pick_preset)
        with contextlib.suppress(Exception):
            self._preset_pick.reset_choices()
            if select in self._preset_pick.choices:
                self._preset_pick.value = select
        with contextlib.suppress(Exception):
            self._preset_pick.changed.connect(self._pick_preset)

    def _pick_preset(self, name):
        """#144: a pick in Saved fills the name box and says what the preset covers."""
        if not name:
            return
        self._preset.value = str(name)
        try:
            data = json.loads(_preset_path(str(name)).read_text())
            self._status.value = f"{name}: {_preset_coverage(data)}"
        except Exception as e:
            self._status.value = f"{name}: cannot read ({e})"

    def _phe_base_layer(self):
        """The current field's `PHE [tile N]` layer, or None (whole-well mode, not loaded)."""
        name = _layer_name("PHE", self._fields[self._idx])
        return next((ly for ly in self._viewer.layers if getattr(ly, "name", "") == name), None)

    def _lock_base_layer(self):
        """#91: after a field load, hook the new base PHE layer into the lock and
        bring up the stored style of the channel the slider shows."""
        base = self._phe_base_layer()
        if base is None:
            return
        self._style_lock.attach_base(base, self._viewer)
        with contextlib.suppress(Exception):
            self._style_lock.apply_base(base, self._viewer.dims.current_step[0])

    def _rebuild_overlay(self):
        """Remove any prior overlay layers, then (re)build for the current field
        when the toggle is on and channels are selected. Name-matched removal keeps
        the default single-slider view leak-free when toggled off."""
        for ly in list(self._viewer.layers):
            if getattr(ly, "name", "") in self._overlay_names:
                self._viewer.layers.remove(ly)
        self._overlay_names = []
        if not self._show_channels.value or not self._overlay_indices:
            self._sync_sbs_channels_box()        # #118: no SBS base layers -> box hidden
            self._sync_phe_channels_box()        # #138: same for the PHE channels box
            return
        field = self._fields[self._idx]
        phe_idx = [i for i in self._overlay_indices if not isinstance(i, tuple)]
        bases = [i[1] for i in self._overlay_indices if isinstance(i, tuple)]
        names = []
        sites = _sbs_sites_matched(field) if bases else []     # #143: matched sites only
        with _quiet_selection(self._viewer):
            if phe_idx:
                names += _add_channel_overlay(self._viewer, self._phe, field,
                                              phe_idx, self._ch_labels, self._ch_colors,
                                              lock=self._style_lock)
            if bases:   # #103: SBS bases, one layer per base per overlapping site (#84)
                names += _add_sbs_base_overlay(self._viewer, self._sbs, field, sites,
                                               bases, lock=self._style_lock)
        self._overlay_names = names
        for ly in self._sbs_channel_layers():   # #118: eye-icon changes re-sync the group box
            with contextlib.suppress(Exception):
                ly.events.visible.connect(self._sync_sbs_channels_box)
        for ly in self._phe_channel_layers():   # #138: same for the PHE channels box
            with contextlib.suppress(Exception):
                ly.events.visible.connect(self._sync_phe_channels_box)
        self._apply_view()                      # #147: new layers honor the View; syncs both boxes
        picked = ", ".join(_pick_label(i, self._ch_labels) for i in self._overlay_indices)
        # #143: an SBS pick that built nothing says why, instead of reporting the pick as shown
        problem = ""
        if bases and not any(str(n).startswith("SBS_") for n in names):
            problem = (f"No SBS layers: tile {field} has no matched SBS site" if not sites
                       else f"No SBS layers: site {', '.join(sites)} could not be opened (see log)")
        self._status.value = problem or f"Overlay: {picked} [tile {field}]"

    def _sbs_channel_layers(self):
        return [ly for ly in self._viewer.layers if str(getattr(ly, "name", "")).startswith("SBS_")]

    def _toggle_sbs_channels(self, value):
        """Show SBS channels (#118): flip every SBS_<base> overlay layer at once."""
        self._sbs_ch_events_off = True
        try:
            for ly in self._sbs_channel_layers():
                ly.visible = bool(value)
        finally:
            self._sbs_ch_events_off = False

    def _phe_channel_layers(self):
        names = self._phe_channel_names()
        return [ly for ly in self._viewer.layers if getattr(ly, "name", "") in names]

    def _toggle_phe_channels(self, value):
        """Show PHE channels (#138): flip every picked PHE channel overlay layer at once."""
        self._phe_ch_events_off = True
        try:
            for ly in self._phe_channel_layers():
                ly.visible = bool(value)
        finally:
            self._phe_ch_events_off = False

    def _sync_phe_channels_box(self, *_):
        """Box visible iff PHE channel overlay layers exist; ticked iff all of them are shown."""
        layers = self._phe_channel_layers()
        self._show_phe_ch.visible = bool(layers)
        if layers and not self._phe_ch_events_off:
            self._set_box_quietly(self._show_phe_ch, self._toggle_phe_channels, all(ly.visible for ly in layers))

    def _sync_sbs_channels_box(self, *_):
        """Box visible iff SBS_<base> layers exist; ticked iff all of them are shown."""
        layers = self._sbs_channel_layers()
        self._show_sbs_ch.visible = bool(layers)
        if layers and not self._sbs_ch_events_off:
            self._set_box_quietly(self._show_sbs_ch, self._toggle_sbs_channels, all(ly.visible for ly in layers))

    def _attach_cell_identity(self):
        """Attach a hover callback to the PHE cells labels layer that shows SBS identity.

        Enhancement only — wrapped in try/except so a failure here never breaks
        the mask toggle that called it.
        """
        try:
            layer = next(
                (ly for ly in self._viewer.layers if ly.name.startswith("PHE cells [")),
                None,
            )
            if layer is None:
                return

            coords, identities = load_phe_sbs_matches(MERGE_PARQUET, self._fields[self._idx])
            self._map = build_label_identity_map(np.asarray(layer.data), coords, identities)

            def cb(layer, event):
                try:
                    value = layer.get_value(
                        event.position,
                        view_direction=event.view_direction,
                        dims_displayed=event.dims_displayed,
                        world=True,
                    )
                    self._viewer.status = cell_identity_status(
                        self._map, int(value) if value else 0
                    )
                except Exception:
                    pass

            layer.mouse_move_callbacks.append(cb)
        except Exception as e:
            print(f"cell identity hover attach failed: {e}")

    def _go_load(self):
        val = str(self._jump.value).strip()
        if val in self._fields:
            self._idx = self._fields.index(val)
        self._update_status()
        self._vis_keep = self._visibility_snapshot()   # #165: what was on screen, before the clear
        _load_field(self._viewer, self._sbs, self._phe, self._fields[self._idx],
                    show_sbs=self._show_sbs.value, show_masks=self._show_masks.value,
                    show_sbs_masks=self._show_sbs_masks.value, containers=self._containers,
                    defer=lambda fn: self._deferred(fn, restore=True))   # #115 / #165
        # _load_field cleared+rebuilt layers, dropping the old hover callback; re-wire it.
        if self._show_masks.value:
            self._attach_cell_identity()
        # Layers were cleared too, so re-apply the remembered channel overlay.
        self._overlay_names = []
        self._rebuild_overlay()
        if getattr(getattr(self, "_show_common", None), "value", False):
            self._draw_common_area()           # #200: the box follows the field
        self._lock_base_layer()                # #91: per-channel style on the base PHE layer
        self._restore_visibility()             # #165: the new field's layers as the old ones were
        self._set_phe_checkbox_quietly(self._vis_keep.get("PHE", True))   # #69/#165: the box agrees with the base layer
        self._apply_view()                     # #136/#150: the matches boxes decide; View hides the other side
        self._draw_gene_rings()   # #33: an active gene query follows the field
        self._kick_well_prefetch()   # #98: once, after the first field is on screen
        self._kick_discovery()       # #92: once, the plate / well lists


# ── main ──────────────────────────────────────────────────────────────────────
def _freeze_heap():
    """#214: napari 0.9 runs a full gc.collect() on every scene-graph cleanup after a
    layer removal (VispyCanvas._clean_and_update_scenegraph, an upstream Windows GL
    workaround), so every field load's layers.clear() paid one: 230-370 ms with
    ~420k tracked objects, ~390k of them created by the imports, the viewer and the
    dock before any field loads. Freezing that startup heap leaves napari's
    collections the objects created since (~30k, ~12 ms). Called once, before the
    first field, so no field's layers are ever frozen (they stay collectable)."""
    gc.collect()
    gc.freeze()


def app_version():
    """Release or checkout the viewer runs from: the image's build argument or the
    HPC launcher's `git describe`, via NAPARI_OPS_VERSION; "dev" when run by hand."""
    return os.environ.get("NAPARI_OPS_VERSION") or "dev"


if __name__ == "__main__":
    print(f"napari-ops-visualizer {app_version()}")
    if not RAW_BASE:
        raise SystemExit("BRIEFLOW_OUTPUT is not set: point it at a brieflow_output "
                         "directory or gs:// path (see datasets/example.env)")
    print("Opening plates...")
    phe_well = _open_well(PHE_ZARR, WELL)
    # SBS is optional: a GCS run may lack a matching sbs zarr, and the SBS cycle
    # stack is an opt-in toggle anyway. Don't let a missing SBS store block
    # startup — fields are driven by phenotype either way.
    try:
        sbs_well = _open_well(SBS_ZARR, WELL)
    except Exception as e:
        print(f"SBS store unavailable ({e}); SBS toggle disabled")
        sbs_well = None

    fields = _field_paths(phe_well)
    print(f"Found {len(fields)} phenotype fields (showing first): {fields[:5]}")
    print(f"Plate {_PLATE}: PHE={PHE_ZARR}  SBS={SBS_ZARR}  merge={MERGE_PARQUET}")
    # #11: a wrong plate used to fail silently (no gene overlay). Say so up front.
    try:
        ds.dataset(str(MERGE_PARQUET)).schema
    except Exception as e:
        print(f"WARNING: merge table unreadable at {MERGE_PARQUET} ({e}); "
              f"gene overlays and Whole-well matches will be EMPTY — check PLATE")

    # Channel labels once at startup (plate-level metadata is field-invariant): the
    # channel count comes from the first field's c-dim; labels prefer plate-root
    # channels_metadata markers, else the field's omero labels, else c{i}.
    field0_url = f"{str(PHE_ZARR).rstrip('/')}/{_MW_ROW}/{_MW_COL}/{fields[0]}"
    try:
        n_channels = phe_well.get_image(fields[0]).get_image().get_array(mode="dask").shape[1]
    except Exception as e:
        print(f"channel count probe failed ({e}); using channels_metadata length")
        n_channels = len(_channels_metadata(PHE_ZARR))
    ch_labels, ch_colors = _channel_display(PHE_ZARR, field0_url, n_channels, metadata_parquet=PHE_METADATA_PARQUET)
    print(f"Channels: {ch_labels}")

    viewer = napari.Viewer(title=f"brieflow sync viewer {app_version()}")
    if os.environ.get("NAPARI_DRAW_TRACE"):
        # Diagnosis for the swrast segfaults in glDrawArrays: name the visual and its
        # layer on every leaf draw, so the last line before "Fatal Python error" says
        # which layer was on the GPU when it died. Chatty; diagnosis builds only.
        try:
            import vispy.visuals.visual as _vv
            _orig_draw = _vv.Visual.draw
            _qtv = viewer.window._qt_viewer

            def _owner(node):
                """Layer name, or `overlay:<Type>` for a canvas / layer overlay, or the
                parent-chain class names when neither matches (so '?' never hides a clue)."""
                try:
                    canvas = _qtv.canvas
                    owners = {}
                    for layer, vis in canvas.layer_to_visual.items():
                        root = getattr(vis, "node", None)
                        if root is not None:
                            owners[id(root)] = layer.name
                            for sub in getattr(root, "_subvisuals", []) or []:
                                owners[id(sub)] = layer.name
                        for ov, ovis in (getattr(vis, "overlays", None) or {}).items():
                            on = getattr(ovis, "node", None)
                            if on is not None:
                                owners[id(on)] = f"overlay:{type(ov).__name__} of {layer.name}"
                    for ov, ovis in (getattr(canvas, "_overlay_to_visual", None) or {}).items():
                        on = getattr(ovis, "node", None)
                        if on is not None:
                            owners[id(on)] = f"overlay:{type(ov).__name__}"
                    n = node
                    chain = []
                    for _ in range(12):
                        if n is None:
                            break
                        if id(n) in owners:
                            return owners[id(n)]
                        chain.append(type(n).__name__)
                        n = getattr(n, "parent", None)
                    return "? chain=" + ">".join(chain)
                except Exception as e:
                    return f"? ({e})"

            def _traced(self, *a, **k):
                try:
                    print(f"draw {type(self).__name__:<22} <- {_owner(self)}", flush=True)
                except Exception:
                    pass
                return _orig_draw(self, *a, **k)
            _vv.Visual.draw = _traced
            print("draw trace ON", flush=True)
        except Exception as e:
            print(f"draw trace off: {e}", flush=True)
    # Warm the fontconfig cache now (QApplication exists) so the deferred first
    # layer's superqt slider controls build hits a warm font path, not a cold scan.
    _warm_qt()
    nav = FieldNavigator(viewer, sbs_well, phe_well, fields,
                         labels=ch_labels, colors=ch_colors)
    dock = viewer.window.add_dock_widget(nav, area="right", name="Field Navigator")
    with contextlib.suppress(Exception):
        # #141: resizable like the layer controls — a floor and an initial size, no cap
        # (the old setMaximumWidth on both the widget and the dock blocked the splitter).
        from qtpy.QtCore import Qt
        dock.setMinimumWidth(_DOCK_MIN_WIDTH)
        viewer.window._qt_window.resizeDocks([dock], [_DOCK_WIDTH], Qt.Horizontal)   # #45: the canvas keeps the rest

    # Load the first field once the event loop is running so the (empty) window
    # paints immediately instead of hanging on a pre-run() load.
    from qtpy.QtCore import QTimer
    QTimer.singleShot(200, nav._go_load)

    _freeze_heap()      # #214: imports + viewer + dock, before the first field
    napari.run()
