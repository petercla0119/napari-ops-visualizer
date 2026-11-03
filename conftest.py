"""Shared pytest setup (issue #112).

`sync_viewer` derives PHE_ZARR / SBS_ZARR / MERGE_PARQUET / WELL_IMAGE_ZARR from
BRIEFLOW_OUTPUT when it is imported. In a full-suite run the first test module
to import it is alphabetical (test_camera), not the fixture-aware ones, so the
real-zarr tests opened the launcher's default path and failed. conftest is
imported before any test module, so the fixture path wins whenever the local
testdata/ directory (gitignored) is present. Keep this file free of viewer
imports.
"""
import os
from pathlib import Path

_TESTDATA = Path(__file__).parent / "testdata"
if (_TESTDATA / "phenotype").exists():
    os.environ.setdefault("BRIEFLOW_OUTPUT", str(_TESTDATA))
