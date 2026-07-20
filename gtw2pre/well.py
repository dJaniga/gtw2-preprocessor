"""Reader for the well configuration file (well.json).

The file defines:
  * the well geometry, given in one of two ways:
      - ``trajectory`` - an ordered list of well sections from the surface
        down.  Each section is vertical, horizontal, slanted, or a curved
        ``build`` section (given by a build rate and a final inclination,
        discretized into short straight pieces);
      - ``survey`` - a directional survey as stations (md, inc, azi) or
        (md, tvd).  Stations with inclination/azimuth are converted with the
        minimum-curvature method.  Casings are assigned with a
        ``casing_program`` by measured depth (or a single ``casing``).
  * ``casings`` - the radial build-up of the completion (inner tube,
    insulating wall, annulus and the three layers outside the annulus)
    together with the material names of the wall and the layers.
  * ``materials`` - the non-rock materials (insulation, steel, cement, ...)
    referenced by the casings.

GTW2 is axisymmetric: only length and steepness (dz_ds) of each piece enter
the model.  Azimuth is still used where it belongs - in the minimum-curvature
conversion of a 3-D survey to the TVD profile.

A ``props_layerX`` value equal to "rock" is a sentinel: the preprocessor
replaces it with the rock of the geological layer the segment sits in
(unless a material literally named "rock" is defined).
"""

import math
from dataclasses import dataclass

from . import InputError
from .geology import Material
from .util import get, load_json

SECTION_TYPES = ("vertical", "horizontal", "slanted", "build")

# Build sections are discretized so one piece never spans more than this
# measured length (overridable per section with "max_step").
DEFAULT_BUILD_STEP = 30.0


@dataclass
class Casing:
    name: str
    dr_tube: float      # inner tube radius [m]
    dr_wall: float      # insulation thickness between tube and annulus [m]
    dr_annulus: float   # annulus thickness [m]
    dr_layer1: float    # first layer outside the annulus (e.g. casing) [m]
    dr_layer2: float    # second layer (e.g. cement) [m]
    dr_layer3: float    # third layer (normally rock) [m]
    roughness: float    # surface roughness of tube and annulus [m]
    props_wall: str
    props_layer1: str
    props_layer2: str
    props_layer3: str

    @classmethod
    def from_dict(cls, name, data, where):
        casing = cls(
            name=name,
            dr_tube=get(data, "dr_tube", float, where=where),
            dr_wall=get(data, "dr_wall", float, where=where),
            dr_annulus=get(data, "dr_annulus", float, where=where),
            dr_layer1=get(data, "dr_layer1", float, where=where),
            dr_layer2=get(data, "dr_layer2", float, where=where),
            dr_layer3=get(data, "dr_layer3", float, where=where),
            roughness=get(data, "roughness", float, default=0.0, where=where),
            props_wall=get(data, "props_wall", str, where=where),
            props_layer1=get(data, "props_layer1", str, where=where),
            props_layer2=get(data, "props_layer2", str, default="rock", where=where),
            props_layer3=get(data, "props_layer3", str, default="rock", where=where),
        )
        for field in ("dr_tube", "dr_wall", "dr_annulus",
                      "dr_layer1", "dr_layer2", "dr_layer3"):
            if getattr(casing, field) <= 0:
                raise InputError(f"{where}: '{field}' must be positive")
        if casing.roughness < 0:
            raise InputError(f"{where}: 'roughness' must be >= 0")
        return casing


@dataclass
class Section:
    name: str
    kind: str          # vertical | horizontal | slanted | build | survey
    length: float      # measured length along the well [m]
    dz_ds: float       # GTW2 steepness (-1 vertical down, 0 horizontal)
    casing: str        # casing name, must exist in Well.casings
    cell_length: float = None  # optional per-section mesh size override [m]


def inclination_of(dz_ds):
    """Inclination in degrees from vertical for a given steepness."""
    return math.degrees(math.acos(-max(-1.0, min(1.0, dz_ds))))


def expand_build(name, start_inclination, final_inclination, build_rate,
                 max_step, casing, cell_length, where=""):
    """Discretize a circular build/drop section into short straight pieces.

    ``build_rate`` is in degrees per 30 m (dogleg severity convention).
    Each piece gets the exact average steepness of its own part of the arc,
    dz_ds = -(sin i2 - sin i1) / (i2 - i1), so the accumulated TVD equals
    the TVD of the circular arc regardless of the step size.
    """
    if build_rate <= 0:
        raise InputError(f"{where}: 'build_rate' must be positive (deg/30 m)")
    if not 0.0 <= final_inclination <= 180.0:
        raise InputError(
            f"{where}: 'final_inclination' must be between 0 and 180 degrees")
    delta = final_inclination - start_inclination
    if abs(delta) < 1e-9:
        raise InputError(
            f"{where}: the well is already at inclination "
            f"{start_inclination:.2f} deg; nothing to build")
    if max_step <= 0:
        raise InputError(f"{where}: 'max_step' must be positive")

    arc_length = abs(delta) / build_rate * 30.0
    pieces = max(1, math.ceil(arc_length / max_step))
    sections = []
    for k in range(pieces):
        inc_1 = math.radians(start_inclination + k * delta / pieces)
        inc_2 = math.radians(start_inclination + (k + 1) * delta / pieces)
        dz_ds = -(math.sin(inc_2) - math.sin(inc_1)) / (inc_2 - inc_1)
        if abs(dz_ds) < 1e-12:
            dz_ds = 0.0
        sections.append(Section(name, "build", arc_length / pieces, dz_ds,
                                casing, cell_length))
    return sections


def minimum_curvature_dz_ds(md1, inc1, azi1, md2, inc2, azi2):
    """Steepness of a survey interval by the minimum-curvature method.

    Angles in degrees; inclination from vertical, azimuth from north.
    Returns dz_ds = -(delta TVD / delta MD), negative pointing down.
    """
    i1, i2 = math.radians(inc1), math.radians(inc2)
    a1, a2 = math.radians(azi1), math.radians(azi2)
    cos_dogleg = (math.cos(i2 - i1)
                  - math.sin(i1) * math.sin(i2) * (1.0 - math.cos(a2 - a1)))
    dogleg = math.acos(max(-1.0, min(1.0, cos_dogleg)))
    if dogleg < 1e-9:
        ratio_factor = 1.0
    else:
        ratio_factor = (2.0 / dogleg) * math.tan(dogleg / 2.0)
    dtvd = ((md2 - md1) / 2.0) * (math.cos(i1) + math.cos(i2)) * ratio_factor
    dz_ds = -dtvd / (md2 - md1)
    return max(-1.0, min(1.0, dz_ds))


class Well:
    def __init__(self, trajectory, casings, materials):
        self.trajectory = trajectory
        self.casings = casings
        self.materials = materials

    @classmethod
    def from_file(cls, path):
        data = load_json(path)
        where = str(path)

        materials_raw = get(data, "materials", dict, where=where)
        materials = {}
        for name, props in materials_raw.items():
            if not isinstance(props, dict):
                raise InputError(f"{where}: material '{name}' must be an object")
            materials[name] = Material.from_dict(
                name, props, f"{where}: material '{name}'")

        casings_raw = get(data, "casings", dict, where=where)
        casings = {}
        for name, props in casings_raw.items():
            if not isinstance(props, dict):
                raise InputError(f"{where}: casing '{name}' must be an object")
            casings[name] = Casing.from_dict(
                name, props, f"{where}: casing '{name}'")
        if not casings:
            raise InputError(f"{where}: 'casings' must define at least one casing")

        if ("trajectory" in data) == ("survey" in data):
            raise InputError(
                f"{where}: give exactly one of 'trajectory' (section list) or "
                f"'survey' (station list)")
        if "trajectory" in data:
            trajectory = cls._sections_from_trajectory(data, casings, where)
        else:
            trajectory = cls._sections_from_survey(data, casings, where)

        if not trajectory:
            raise InputError(f"{where}: the well has no sections")
        if trajectory[0].dz_ds >= 0:
            raise InputError(
                f"{where}: the first section must go downwards from the surface")

        return cls(trajectory, casings, materials)

    # ------------------------------------------------------------------
    # trajectory mode
    # ------------------------------------------------------------------

    @classmethod
    def _sections_from_trajectory(cls, data, casings, where):
        trajectory_raw = get(data, "trajectory", list, where=where)
        if not trajectory_raw:
            raise InputError(f"{where}: 'trajectory' must define at least one section")

        sections = []
        inclination = 0.0  # a build starting from surface builds from vertical
        for i, raw in enumerate(trajectory_raw):
            swhere = f"{where}: trajectory[{i}]"
            if not isinstance(raw, dict):
                raise InputError(f"{swhere}: each section must be an object")
            kind = get(raw, "type", str, where=swhere)
            if kind not in SECTION_TYPES:
                raise InputError(
                    f"{swhere}: 'type' must be one of {', '.join(SECTION_TYPES)}, "
                    f"got '{kind}'")
            name = get(raw, "name", str, default=f"section-{i + 1}", where=swhere)
            casing = get(raw, "casing", str, where=swhere)
            cell_length = get(raw, "cell_length", float, default=None, where=swhere)
            if cell_length is not None and cell_length <= 0:
                raise InputError(f"{swhere}: 'cell_length' must be positive")
            if casing not in casings:
                raise InputError(
                    f"{swhere} ('{name}'): casing '{casing}' is not defined in "
                    f"'casings' (available: {', '.join(casings)})")

            if kind == "build":
                final_inclination = get(raw, "final_inclination", float,
                                        where=swhere)
                pieces = expand_build(
                    name=name,
                    start_inclination=inclination,
                    final_inclination=final_inclination,
                    build_rate=get(raw, "build_rate", float, where=swhere),
                    max_step=get(raw, "max_step", float,
                                 default=DEFAULT_BUILD_STEP, where=swhere),
                    casing=casing,
                    cell_length=cell_length,
                    where=swhere,
                )
                sections.extend(pieces)
                inclination = final_inclination
                continue

            section = Section(
                name=name,
                kind=kind,
                length=get(raw, "length", float, where=swhere),
                dz_ds=cls._dz_ds(raw, kind, swhere),
                casing=casing,
                cell_length=cell_length,
            )
            if section.length <= 0:
                raise InputError(f"{swhere}: 'length' must be positive")
            sections.append(section)
            inclination = inclination_of(section.dz_ds)
        return sections

    @staticmethod
    def _dz_ds(raw, kind, where):
        """Steepness from an explicit dz_ds, an inclination, or the type.

        Inclination follows the drilling convention: degrees from vertical,
        0 = straight down, 90 = horizontal, 180 = straight up.  GTW2 uses
        dz_ds = vertical interval / length, negative pointing downwards,
        hence dz_ds = -cos(inclination).
        """
        if "dz_ds" in raw:
            dz_ds = get(raw, "dz_ds", float, where=where)
        elif "inclination" in raw:
            inclination = get(raw, "inclination", float, where=where)
            if not 0.0 <= inclination <= 180.0:
                raise InputError(
                    f"{where}: 'inclination' must be between 0 and 180 degrees")
            dz_ds = -math.cos(math.radians(inclination))
            if abs(dz_ds) < 1e-12:
                dz_ds = 0.0
        elif kind == "vertical":
            dz_ds = -1.0
        elif kind == "horizontal":
            dz_ds = 0.0
        else:
            raise InputError(
                f"{where}: a slanted section needs 'inclination' (degrees from "
                f"vertical) or an explicit 'dz_ds'")
        if not -1.0 <= dz_ds <= 1.0:
            raise InputError(f"{where}: 'dz_ds' must be between -1 and 1")
        if kind == "vertical" and abs(dz_ds) != 1.0:
            raise InputError(f"{where}: a vertical section must have dz_ds = -1")
        if kind == "horizontal" and dz_ds != 0.0:
            raise InputError(f"{where}: a horizontal section must have dz_ds = 0")
        return dz_ds

    # ------------------------------------------------------------------
    # survey mode
    # ------------------------------------------------------------------

    @classmethod
    def _sections_from_survey(cls, data, casings, where):
        stations_raw = get(data, "survey", list, where=where)
        if len(stations_raw) < 2:
            raise InputError(f"{where}: 'survey' needs at least two stations")

        swhere = f"{where}: survey"
        for i, raw in enumerate(stations_raw):
            if not isinstance(raw, dict):
                raise InputError(f"{swhere}[{i}]: each station must be an object")
        # A survey is given either as md/tvd pairs or as md/inc/azi stations.
        # If every station carries a tvd, the tvd values win (no need to
        # strip inc/azi columns from exported data).
        if all("tvd" in raw for raw in stations_raw):
            has_inc = False
        elif all("inc" in raw for raw in stations_raw):
            has_inc = True
        else:
            raise InputError(
                f"{swhere}: stations mix formats; give every station either "
                f"a 'tvd' (md/tvd survey) or an 'inc' (md/inc/azi survey)")
        stations = []
        for i, raw in enumerate(stations_raw):
            stwhere = f"{swhere}[{i}]"
            md = get(raw, "md", float, where=stwhere)
            if has_inc:
                inc = get(raw, "inc", float, where=stwhere)
                if not 0.0 <= inc <= 180.0:
                    raise InputError(
                        f"{stwhere}: 'inc' must be between 0 and 180 degrees")
                azi = get(raw, "azi", float, default=0.0, where=stwhere)
                stations.append((md, inc, azi))
            else:
                stations.append((md, get(raw, "tvd", float, where=stwhere)))
        if abs(stations[0][0]) > 1e-9:
            raise InputError(f"{swhere}: the first station must be at md = 0")
        if not has_inc and abs(stations[0][1]) > 1e-9:
            raise InputError(f"{swhere}: the first station must be at tvd = 0")
        for (md1, *_), (md2, *_) in zip(stations, stations[1:]):
            if md2 <= md1 + 1e-9:
                raise InputError(
                    f"{swhere}: station md values must be strictly increasing "
                    f"({md1} -> {md2})")

        total_md = stations[-1][0]
        program = cls._casing_program(data, casings, total_md, where)

        sections = []
        for i, (st1, st2) in enumerate(zip(stations, stations[1:])):
            md1, md2 = st1[0], st2[0]
            if has_inc:
                dz_ds = minimum_curvature_dz_ds(md1, st1[1], st1[2],
                                                md2, st2[1], st2[2])
            else:
                dz_ds = -(st2[1] - st1[1]) / (md2 - md1)
                if not -1.0 <= dz_ds <= 1.0:
                    raise InputError(
                        f"{swhere}: interval {md1}-{md2} m has |delta tvd| "
                        f"larger than delta md")
            if abs(dz_ds) < 1e-12:
                dz_ds = 0.0
            # split the interval where the casing program changes
            start = md1
            while start < md2 - 1e-9:
                to_md, casing_name, cell_length = next(
                    entry for entry in program if entry[0] > start + 1e-9)
                end = min(md2, to_md)
                sections.append(Section(
                    name=f"survey-{i + 1}",
                    kind="survey",
                    length=end - start,
                    dz_ds=dz_ds,
                    casing=casing_name,
                    cell_length=cell_length,
                ))
                start = end
        return sections

    @staticmethod
    def _casing_program(data, casings, total_md, where):
        """Casing per md range: list of (to_md, casing_name, cell_length)."""
        if "casing_program" in data:
            entries_raw = get(data, "casing_program", list, where=where)
            if not entries_raw:
                raise InputError(f"{where}: 'casing_program' must not be empty")
            program = []
            previous = 0.0
            for i, raw in enumerate(entries_raw):
                pwhere = f"{where}: casing_program[{i}]"
                if not isinstance(raw, dict):
                    raise InputError(f"{pwhere}: each entry must be an object")
                last = i == len(entries_raw) - 1
                to_md = get(raw, "to_md", float,
                            default=math.inf if last else None, where=pwhere)
                if to_md is None:
                    raise InputError(
                        f"{pwhere}: 'to_md' is required (it may only be "
                        f"omitted in the last entry)")
                name = get(raw, "casing", str, where=pwhere)
                cell_length = get(raw, "cell_length", float, default=None,
                                  where=pwhere)
                if cell_length is not None and cell_length <= 0:
                    raise InputError(f"{pwhere}: 'cell_length' must be positive")
                if name not in casings:
                    raise InputError(
                        f"{pwhere}: casing '{name}' is not defined in "
                        f"'casings' (available: {', '.join(casings)})")
                if to_md <= previous + 1e-9:
                    raise InputError(
                        f"{pwhere}: 'to_md' values must be strictly increasing")
                program.append((to_md, name, cell_length))
                previous = to_md
            if program[-1][0] < total_md - 1e-9:
                raise InputError(
                    f"{where}: 'casing_program' ends at {program[-1][0]} m but "
                    f"the survey reaches {total_md} m; extend the last entry "
                    f"or omit its 'to_md'")
            return program

        name = get(data, "casing", str,
                   default=None, where=where)
        if name is None:
            raise InputError(
                f"{where}: survey mode needs a 'casing_program' (per md "
                f"range) or a single 'casing' for the whole well")
        if name not in casings:
            raise InputError(
                f"{where}: casing '{name}' is not defined in 'casings' "
                f"(available: {', '.join(casings)})")
        return [(math.inf, name, None)]
