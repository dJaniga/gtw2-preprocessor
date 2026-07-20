"""Write the GTW2 input file (.inp) from the parsed model."""

from .builder import merged_materials
from .simulation import QUOTED_PARAMETERS
from .util import fmt

INDENT = "    "

SEGMENT_ROWS = (
    ("nz_cells", lambda s: s.nz_cells),
    ("length", lambda s: s.length),
    ("temp_diff", lambda s: s.temp_diff),
    ("dr_tube", lambda s: s.casing.dr_tube),
    ("dr_wall", lambda s: s.casing.dr_wall),
    ("dr_annulus", lambda s: s.casing.dr_annulus),
    ("dr_layer1", lambda s: s.casing.dr_layer1),
    ("dr_layer2", lambda s: s.casing.dr_layer2),
    ("dr_layer3", lambda s: s.casing.dr_layer3),
    ("dz_ds", lambda s: s.dz_ds),
    ("roughness", lambda s: s.casing.roughness),
    ("props_wall", lambda s: s.props_wall),
    ("props_layer1", lambda s: s.props_layer1),
    ("props_layer2", lambda s: s.props_layer2),
    ("props_layer3", lambda s: s.props_layer3),
    ("props_rock", lambda s: s.rock),
)

PROPERTY_ROWS = (
    ("heat_cond", "#( W/m-K )#"),
    ("heat_cap", "#( J/kg-K )#"),
    ("density", "#( kg/m3 )#"),
    ("darcy_flux", "#( m/s )#"),
)

INJECTION_KEYWORDS = {
    "rate": ("rate", "#(kg/s)#"),
    "fixed_rate": ("fixed_rate", "#(kg/s)#"),
    "fixed_heat": ("fixed_heat", "#(W)#"),
    "fixed_temp_out": ("fixed_temp_out", "#(C)#"),
}


def write_input(geology, well, simulation, segments, generated_by=""):
    """Return the full text of the GTW2 input file."""
    lines = []
    if generated_by:
        lines += [f"#[ {generated_by} ]#", ""]

    lines += _parameters_block(geology, simulation)
    lines.append("")
    lines += _time_stepping_block(simulation)
    lines.append("")
    lines += _output_times_block(simulation)
    lines.append("")
    lines += _injection_block(simulation)
    lines.append("")
    lines += _properties_block(geology, well)
    lines.append("")
    lines += _segments_comment(segments)
    lines += _segments_block(segments)
    lines.append("")
    return "\n".join(lines)


def _parameters_block(geology, simulation):
    parameters = dict(simulation.parameters)
    parameters.setdefault("temp_surf", geology.surface_temperature)
    lines = ["begin_parameters"]
    for key, value in parameters.items():
        if isinstance(value, str) and (key in QUOTED_PARAMETERS
                                       or "/" in value or "\\" in value):
            text = f'"{value}"'
        else:
            text = fmt(value)
        lines.append(f"{INDENT}{key}={text}")
    lines.append("end_parameters")
    return lines


def _time_stepping_block(simulation):
    lines = ["begin_time_stepping",
             f"{INDENT}set_time_unit {simulation.time_unit}"]
    for key, value in simulation.time_stepping.items():
        lines.append(f"{INDENT}{key:<12}{fmt(value):>10}")
    lines.append("end_time_stepping")
    return lines


def _output_times_block(simulation):
    times = " ".join(fmt(t) for t in simulation.output_times)
    return ["begin_output_times",
            f"{INDENT}set_time_unit {simulation.output_unit}",
            f"{INDENT}{times}",
            "end_output_times"]


def _injection_block(simulation):
    lines = ["begin_injection_history",
             f"{INDENT}set_time_unit {simulation.injection_unit}"]
    pad = INDENT + " " * 4
    for entry in simulation.injection:
        keyword, unit = INJECTION_KEYWORDS[entry.mode]
        lines.append(
            f"{INDENT}time {fmt(entry.time):>6} "
            f"{keyword} {fmt(entry.value)}  {unit}"
        )
        lines.append(f"{pad}temp_in {fmt(entry.temp_in)}  #(C)#")
        lines.append(f"{pad}pres_in {fmt(entry.pres_in)}  #(Pa)#")
    lines.append("end_injection_history")
    return lines


def _properties_block(geology, well):
    materials = merged_materials(geology, well)
    names = list(materials)
    width = max(len(name) for name in names) + 2
    width = max(width, 10)

    lines = ["begin_properties"]
    header = f"{INDENT}{'name':<12}" + "".join(f"{n:<{width}}" for n in names)
    lines.append(header.rstrip())
    for attr, unit in PROPERTY_ROWS:
        values = "".join(
            f"{fmt(getattr(materials[n], attr)):<{width}}" for n in names)
        lines.append(f"{INDENT}{attr:<12}{values}{unit}")
    lines.append("end_properties")
    return lines


def _segments_comment(segments):
    lines = ["#["]
    lines.append(f"  {len(segments)} segment(s) generated from the well "
                 f"trajectory and the geological column:")
    header = (f"  {'no':>3} {'section':<18} {'layer':<18} {'rock':<12}"
              f" {'MD [m]':>17} {'TVD [m]':>17} {'temp_diff':>10}")
    lines.append(header)
    for i, segment in enumerate(segments, start=1):
        lines.append(
            f"  {i:>3} {segment.section:<18} {segment.layer:<18} "
            f"{segment.rock:<12} "
            f"{segment.md_top:>7.1f}-{segment.md_bottom:<9.1f} "
            f"{segment.z_top:>7.1f}-{segment.z_bottom:<9.1f} "
            f"{segment.temp_diff:>10.2f}"
        )
    lines.append("]#")
    return lines


def _segments_block(segments):
    label_width = max(len(name) for name, _ in SEGMENT_ROWS) + 4
    columns = []
    for name, getter in SEGMENT_ROWS:
        columns.append([fmt(getter(segment)) for segment in segments])
    value_width = max(len(v) for column in columns for v in column) + 4

    lines = [f"begin_segments {len(segments)}"]
    for (name, _), values in zip(SEGMENT_ROWS, columns):
        row = "".join(f"{v:>{value_width}}" for v in values)
        lines.append(f"{INDENT}{name:<{label_width}}{row}")
    lines.append("end_segments")
    return lines
