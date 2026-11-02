"""Phenotype channel names from brieflow's acquisition metadata (issue #53).

The picker names came from a list typed into the launcher. brieflow's
`preprocess/metadata/phenotype/<plate>/<row>/<col>/combined_metadata.parquet`
carries, per round, the ND2 filename whose `Channel…` segment lists the
acquisition channels in order (`MAP2_750,STMN2_CE_647,…`). The viewer now
derives the marker names from it: fluorophore / wavelength suffixes and a
species prefix stripped, rounds concatenated in order, a repeated marker
suffixed `_round<r>`. An explicit PHE_CHANNEL_LABELS still wins. Pure helpers
plus a tmp parquet, no Qt.

Run:
    python -m pytest -q test_channel_names_metadata.py
"""
import pandas as pd

import sync_viewer as sv

R1 = "WellA1_ChannelMAP2_750,STMN2_CE_647,STMN2_FL_545,TDP43_GFP,DAPI_IF_GWS_Seq0000.nd2"
R2 = "WellA1_ChannelTOMM20_647,msFUS_555,DAPI_IF_GWS_Seq0000.nd2"
EXPECTED = ["MAP2", "STMN2_CE", "STMN2_FL", "TDP43", "DAPI", "TOMM20", "FUS", "DAPI_round2"]   # = the launcher list


def test_channel_tokens_from_the_nd2_filename():
    assert sv.channel_tokens_from_filename(R1) == ["MAP2_750", "STMN2_CE_647", "STMN2_FL_545", "TDP43_GFP", "DAPI_IF_GWS"]
    assert sv.channel_tokens_from_filename(R2) == ["TOMM20_647", "msFUS_555", "DAPI_IF_GWS"]
    assert sv.channel_tokens_from_filename("/mnt/work/raw/IF/plate_4/" + R1) == sv.channel_tokens_from_filename(R1)
    assert sv.channel_tokens_from_filename("no_channels_here.nd2") == []


def test_marker_from_channel_token_strips_fluor_and_species():
    assert sv.marker_from_channel_token("MAP2_750") == "MAP2"
    assert sv.marker_from_channel_token("STMN2_CE_647") == "STMN2_CE"           # only the trailing wavelength goes
    assert sv.marker_from_channel_token("TDP43_GFP") == "TDP43"
    assert sv.marker_from_channel_token("DAPI_IF_GWS") == "DAPI"
    assert sv.marker_from_channel_token("msFUS_555") == "FUS"                   # mouse-antibody prefix
    assert sv.marker_from_channel_token("DAPI") == "DAPI"


def test_markers_from_filenames_concatenates_rounds_and_dedupes():
    assert sv.markers_from_filenames([(1, R1), (2, R2), (1, R1)]) == EXPECTED
    assert sv.markers_from_filenames([(2, R2), (1, R1)]) == EXPECTED            # rounds sorted, not input order
    assert sv.markers_from_filenames([(None, R1)]) == EXPECTED[:5]              # no round column -> one round
    assert sv.markers_from_filenames([]) == []


def test_channel_names_from_metadata_parquet(tmp_path):
    df = pd.DataFrame({"round": [1, 1, 2, 2], "tile": [0, 1, 0, 1],
                       "filename": ["/raw/" + R1, "/raw/" + R1, "/raw/" + R2, "/raw/" + R2], "channels": [5, 5, 3, 3]})
    p = tmp_path / "combined_metadata.parquet"; df.to_parquet(p)
    assert sv.channel_names_from_metadata(p) == EXPECTED
    assert sv.channel_names_from_metadata(tmp_path / "missing.parquet") == []  # tolerant


def test_channel_display_prefers_env_then_metadata_then_store(tmp_path, monkeypatch):
    df = pd.DataFrame({"round": [1, 2], "tile": [0, 0], "filename": [R1, R2]})
    p = tmp_path / "combined_metadata.parquet"; df.to_parquet(p)
    monkeypatch.setattr(sv, "PHE_CHANNEL_LABELS", [])
    labels, colors = sv._channel_display(tmp_path / "none.zarr", tmp_path / "none" / "0", 8, metadata_parquet=p)
    assert labels == EXPECTED and colors == [None] * 8
    labels, _ = sv._channel_display(tmp_path / "none.zarr", tmp_path / "none" / "0", 9, metadata_parquet=p)
    assert labels == EXPECTED + ["c8"]                                           # padded like the env list
    monkeypatch.setattr(sv, "PHE_CHANNEL_LABELS", ["A", "B"])
    labels, _ = sv._channel_display(tmp_path / "none.zarr", tmp_path / "none" / "0", 3, metadata_parquet=p)
    assert labels == ["A", "B", "c2"]                                           # explicit env still wins
    monkeypatch.setattr(sv, "PHE_CHANNEL_LABELS", [])
    labels, _ = sv._channel_display(tmp_path / "none.zarr", tmp_path / "none" / "0", 2, metadata_parquet=tmp_path / "missing.parquet")
    assert labels == ["c0", "c1"]                                               # unreadable metadata -> the old fallbacks


def test_metadata_path_follows_the_other_derived_paths():
    assert sv._metadata_path("gs://b/run/brieflow_output", "4", "A", "1", True) == "gs://b/run/brieflow_output/preprocess/metadata/phenotype/4/A/1/combined_metadata.parquet"
    assert sv._metadata_path("/mnt/brieflow", "4", "A", "1", False).endswith("/preprocess/metadata/phenotype/4/A/1/combined_metadata.parquet")
    assert str(sv.PHE_METADATA_PARQUET).endswith("combined_metadata.parquet")


def test_launcher_no_longer_hardcodes_the_marker_list():
    launcher = open("run-napari-gcp.sh").read()
    assert "MAP2,STMN2_CE" not in launcher and "PHE_CHANNEL_LABELS" in launcher   # pass-through only
