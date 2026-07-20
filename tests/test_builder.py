"""Unit tests for the segmentation logic (run with: python -m pytest)."""

import math

import pytest

from gtw2pre import InputError
from gtw2pre.builder import build_segments
from gtw2pre.geology import Geology, Layer, Material
from gtw2pre.well import (Casing, Section, Well, expand_build,
                          minimum_curvature_dz_ds)


def make_geology():
    rocks = {
        "shale": Material("shale", 2.1, 900.0, 2500.0),
        "sand": Material("sand", 3.0, 830.0, 2650.0),
    }
    layers = [
        Layer("upper", "shale", 0.0, 1000.0, 0.03),
        Layer("lower", "sand", 1000.0, 4000.0, 0.02),
    ]
    return Geology(11.0, layers, rocks)


def make_casing():
    return Casing("std", 0.05, 0.015, 0.01585, 0.00805, 0.01, 0.01, 0.0,
                  "wall", "casing", "rock", "rock")


def make_well(sections):
    materials = {
        "wall": Material("wall", 0.1, 300.0, 250.0),
        "casing": Material("casing", 43.0, 466.0, 8000.0),
    }
    return Well(sections, {"std": make_casing()}, materials)


def test_vertical_split_at_boundary():
    well = make_well([Section("v", "vertical", 1500.0, -1.0, "std", None)])
    segments = build_segments(make_geology(), well, 50.0)

    assert len(segments) == 2
    assert [s.rock for s in segments] == ["shale", "sand"]
    assert segments[0].length == pytest.approx(1000.0)
    assert segments[1].length == pytest.approx(500.0)
    assert segments[0].temp_diff == pytest.approx(30.0)   # 0.03 * 1000
    assert segments[1].temp_diff == pytest.approx(10.0)   # 0.02 * 500
    assert segments[0].nz_cells == 20
    assert segments[1].nz_cells == 10


def test_slanted_crosses_boundary():
    dz_ds = -math.cos(math.radians(60.0))  # -0.5
    well = make_well([
        Section("v", "vertical", 900.0, -1.0, "std", None),
        Section("s", "slanted", 1000.0, dz_ds, "std", None),
    ])
    segments = build_segments(make_geology(), well, 50.0)

    # vertical: 900 m in shale; slanted: 200 m to boundary, 800 m in sand
    assert [s.rock for s in segments] == ["shale", "shale", "sand"]
    assert segments[1].length == pytest.approx(200.0)
    assert segments[2].length == pytest.approx(800.0)
    assert segments[2].z_bottom == pytest.approx(1400.0)
    assert segments[2].temp_diff == pytest.approx(0.02 * 400.0)


def test_horizontal_stays_in_one_layer():
    well = make_well([
        Section("v", "vertical", 1000.0, -1.0, "std", None),
        Section("h", "horizontal", 2000.0, 0.0, "std", None),
    ])
    segments = build_segments(make_geology(), well, 50.0)

    # at exactly 1000 m the horizontal section sits in the layer below
    assert segments[-1].rock == "sand"
    assert segments[-1].temp_diff == pytest.approx(0.0)
    assert segments[-1].length == pytest.approx(2000.0)


def test_rock_sentinel_resolution():
    well = make_well([Section("v", "vertical", 1500.0, -1.0, "std", None)])
    segments = build_segments(make_geology(), well, 50.0)
    assert segments[0].props_layer2 == "shale"
    assert segments[1].props_layer2 == "sand"


def test_well_deeper_than_geology_fails():
    well = make_well([Section("v", "vertical", 4500.0, -1.0, "std", None)])
    with pytest.raises(InputError):
        build_segments(make_geology(), well, 50.0)


def test_build_section_matches_circular_arc():
    # 0 -> 90 deg at 3 deg/30 m: radius R = 30 / radians(3), and the exact
    # quarter circle gains TVD = R and horizontal displacement = R.
    radius = 30.0 / math.radians(3.0)
    pieces = expand_build("kick", 0.0, 90.0, 3.0, 30.0, "std", None)

    arc_length = sum(p.length for p in pieces)
    tvd = sum(-p.dz_ds * p.length for p in pieces)
    horizontal = sum(math.sqrt(1.0 - p.dz_ds ** 2) * p.length for p in pieces)

    assert arc_length == pytest.approx(90.0 / 3.0 * 30.0)  # 900 m
    assert tvd == pytest.approx(radius, rel=1e-9)  # exact by construction
    assert horizontal == pytest.approx(radius, rel=1e-3)


def test_build_pieces_do_not_merge():
    well = make_well(
        [Section("v", "vertical", 200.0, -1.0, "std", None)]
        + expand_build("kick", 0.0, 90.0, 3.0, 30.0, "std", None))
    segments = build_segments(make_geology(), well, 50.0)
    build_segs = [s for s in segments if s.section == "kick"]
    assert len(build_segs) == 30  # 900 m arc / 30 m steps, all distinct dz_ds


def test_minimum_curvature_straight_slant():
    dz_ds = minimum_curvature_dz_ds(0.0, 60.0, 10.0, 500.0, 60.0, 10.0)
    assert dz_ds == pytest.approx(-0.5)


def test_minimum_curvature_horizontal_turn_stays_horizontal():
    dz_ds = minimum_curvature_dz_ds(0.0, 90.0, 0.0, 300.0, 90.0, 60.0)
    assert dz_ds == pytest.approx(0.0, abs=1e-12)


def test_survey_tvd_mode(tmp_path):
    import json

    well_data = {
        "survey": [
            {"md": 0, "tvd": 0.0},
            {"md": 800, "tvd": 800.0},
            {"md": 1800, "tvd": 1300.0},   # dz_ds = -0.5
            {"md": 2800, "tvd": 1300.0},   # horizontal
        ],
        "casing": "std",
        "casings": {"std": {
            "dr_tube": 0.05, "dr_wall": 0.015, "dr_annulus": 0.01585,
            "dr_layer1": 0.00805, "dr_layer2": 0.01, "dr_layer3": 0.01,
            "props_wall": "wall", "props_layer1": "casing",
        }},
        "materials": {
            "wall": {"heat_cond": 0.1, "heat_cap": 300, "density": 250},
            "casing": {"heat_cond": 43, "heat_cap": 466, "density": 8000},
        },
    }
    path = tmp_path / "well.json"
    path.write_text(json.dumps(well_data), encoding="utf-8")
    well = Well.from_file(path)

    assert [s.dz_ds for s in well.trajectory] == pytest.approx([-1.0, -0.5, 0.0])
    assert [s.length for s in well.trajectory] == pytest.approx(
        [800.0, 1000.0, 1000.0])


def test_survey_mixed_formats_fails(tmp_path):
    import json

    well_data = {
        "survey": [
            {"md": 0, "tvd": 0.0},
            {"md": 800, "inc": 0.0},
        ],
        "casing": "std",
        "casings": {"std": {
            "dr_tube": 0.05, "dr_wall": 0.015, "dr_annulus": 0.01585,
            "dr_layer1": 0.00805, "dr_layer2": 0.01, "dr_layer3": 0.01,
            "props_wall": "wall", "props_layer1": "casing",
        }},
        "materials": {
            "wall": {"heat_cond": 0.1, "heat_cap": 300, "density": 250},
            "casing": {"heat_cond": 43, "heat_cap": 466, "density": 8000},
        },
    }
    path = tmp_path / "well.json"
    path.write_text(json.dumps(well_data), encoding="utf-8")
    with pytest.raises(InputError, match="mix formats"):
        Well.from_file(path)


def test_survey_hold_intervals_merge():
    # two consecutive vertical survey intervals in the same layer collapse
    # into a single GTW2 segment
    well = make_well([
        Section("survey-1", "survey", 400.0, -1.0, "std", None),
        Section("survey-2", "survey", 400.0, -1.0, "std", None),
    ])
    segments = build_segments(make_geology(), well, 50.0)
    assert len(segments) == 1
    assert segments[0].length == pytest.approx(800.0)
    assert segments[0].nz_cells == 16
