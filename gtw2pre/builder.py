"""Combine the geological column and the well trajectory into GTW2 segments.

The preprocessor walks along the well from the surface, tracking measured
depth and true vertical depth.  Whenever the well crosses a geological layer
boundary, the current well section is split, so every GTW2 segment sits in
exactly one geological layer.  For each segment it computes:

  * ``dz_ds``     - from the section geometry,
  * ``temp_diff`` - geothermal gradient of the layer times the vertical
                    interval covered by the segment (negative when the
                    segment points upwards),
  * ``nz_cells``  - segment length divided by the target cell length,
  * ``props_*``   - casing materials, with the "rock" sentinel resolved to
                    the rock of the geological layer.
"""

import math
from bisect import bisect_right
from dataclasses import dataclass

from . import InputError

_EPS = 1e-9


@dataclass
class Segment:
    section: str      # name of the well section this piece belongs to
    layer: str        # name of the geological layer
    rock: str         # rock material name
    md_top: float     # measured depth at segment start [m]
    md_bottom: float  # measured depth at segment end [m]
    z_top: float      # vertical depth at segment start [m]
    z_bottom: float   # vertical depth at segment end [m]
    length: float
    nz_cells: int
    temp_diff: float
    dz_ds: float
    casing: object    # well.Casing
    props_wall: str
    props_layer1: str
    props_layer2: str
    props_layer3: str


def build_segments(geology, well, default_cell_length):
    """Return the list of GTW2 segments for the given geology and well."""
    boundaries = geology.boundaries()
    segments = []
    md = 0.0
    z = 0.0

    for section in well.trajectory:
        remaining = section.length
        cell_length = section.cell_length or default_cell_length

        while remaining > _EPS * section.length:
            piece = remaining
            if abs(section.dz_ds) > _EPS:
                distance = _distance_to_boundary(z, section.dz_ds, boundaries)
                piece = min(remaining, distance)

            z_end = z - section.dz_ds * piece  # depth positive downwards
            if section.dz_ds > 0 and z_end < -_EPS:
                raise InputError(
                    f"section '{section.name}' rises above the surface "
                    f"(depth {z_end:.1f} m)"
                )

            if abs(section.dz_ds) > _EPS:
                layer = geology.layer_at((z + z_end) / 2.0)
            else:
                layer = geology.layer_at(z)
            if z_end > geology.max_depth + _EPS:
                raise InputError(
                    f"section '{section.name}' reaches depth {z_end:.1f} m but "
                    f"the geological column ends at {geology.max_depth:.1f} m; "
                    f"extend geology.json"
                )

            casing = well.casings[section.casing]
            segments.append(Segment(
                section=section.name,
                layer=layer.name,
                rock=layer.rock,
                md_top=md,
                md_bottom=md + piece,
                z_top=z,
                z_bottom=z_end,
                length=piece,
                nz_cells=max(1, math.ceil(piece / cell_length - _EPS)),
                temp_diff=layer.gradient * (z_end - z),
                dz_ds=section.dz_ds,
                casing=casing,
                props_wall=casing.props_wall,
                props_layer1=_resolve(casing.props_layer1, layer, well),
                props_layer2=_resolve(casing.props_layer2, layer, well),
                props_layer3=_resolve(casing.props_layer3, layer, well),
            ))
            md += piece
            z = z_end
            remaining -= piece

    segments = _merge_identical(segments)
    _check_materials(segments, geology, well)
    return segments


def _merge_identical(segments):
    """Merge adjacent segments that only differ by where a survey station or
    a section boundary happened to fall (same steepness, casing and layer).

    Pieces of a curved build keep their own dz_ds, so they never merge and
    the curvature stays resolved.
    """
    merged = [segments[0]]
    for segment in segments[1:]:
        last = merged[-1]
        same = (abs(segment.dz_ds - last.dz_ds) < 1e-12
                and segment.casing is last.casing
                and segment.layer == last.layer
                and segment.props_layer1 == last.props_layer1
                and segment.props_layer2 == last.props_layer2
                and segment.props_layer3 == last.props_layer3)
        if same:
            last.md_bottom = segment.md_bottom
            last.z_bottom = segment.z_bottom
            last.length += segment.length
            last.nz_cells += segment.nz_cells
            last.temp_diff += segment.temp_diff
        else:
            merged.append(segment)
    return merged


def _distance_to_boundary(z, dz_ds, boundaries):
    """Along-well distance from depth ``z`` to the next layer boundary."""
    if dz_ds < 0:  # going down: next boundary strictly below z
        index = bisect_right(boundaries, z + _EPS)
        if index >= len(boundaries):
            return math.inf
        return (boundaries[index] - z) / -dz_ds
    # going up: next boundary strictly above z
    index = bisect_right(boundaries, z - _EPS) - 1
    if index < 0:
        return math.inf
    return (z - boundaries[index]) / dz_ds


def _resolve(props_name, layer, well):
    """Resolve the "rock" sentinel to the rock of the geological layer."""
    if props_name == "rock" and "rock" not in well.materials:
        return layer.rock
    return props_name


def _check_materials(segments, geology, well):
    known = merged_materials(geology, well)
    for segment in segments:
        for props in (segment.props_wall, segment.props_layer1,
                      segment.props_layer2, segment.props_layer3,
                      segment.rock):
            if props not in known:
                raise InputError(
                    f"segment in section '{segment.section}' refers to "
                    f"material '{props}', which is defined neither in the "
                    f"well materials nor in the geology rocks"
                )


def merged_materials(geology, well):
    """Well materials and geology rocks merged into one properties table."""
    merged = {}
    for name, material in {**well.materials, **geology.rocks}.items():
        merged[name] = material
    if len(well.materials) + len(geology.rocks) != len(merged):
        shared = set(well.materials) & set(geology.rocks)
        raise InputError(
            f"material name(s) defined in both well.json and geology.json: "
            f"{', '.join(sorted(shared))}; rename one of them"
        )
    return merged
