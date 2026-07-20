"""Reader for the simulation settings file (simulation.json).

Everything that is neither geology nor well design lives here: the GTW2
parameter block, mesh settings, time stepping, output times and the
injection history.
"""

from dataclasses import dataclass, field

from . import InputError
from .util import get, load_json

TIME_UNITS = ("sec", "min", "hours", "days", "years")

# Modes accepted in an injection-history entry (exactly one per entry).
INJECTION_MODES = ("rate", "fixed_rate", "fixed_heat", "fixed_temp_out")

DEFAULT_PARAMETERS = {
    "verbose": 0,
    "case_name": "case-res",
    "fluid": "CONST",
    "r_max": 100,
    "nr_nodes": 50,
    "nz_extra": 10,
    "length_extra": 10,
}

# Parameters whose string values must be written inside double quotes.
QUOTED_PARAMETERS = {
    "case_name", "dir_name_tables", "dir_fluid_data", "init_temp_file_a2",
}


@dataclass
class InjectionEntry:
    time: float
    mode: str      # one of INJECTION_MODES
    value: float   # rate [kg/s], fixed_heat [W] or fixed_temp_out [C]
    temp_in: float  # [C]
    pres_in: float  # [Pa]


@dataclass
class Simulation:
    parameters: dict
    cell_length: float
    time_unit: str
    time_stepping: dict
    output_unit: str
    output_times: list
    injection_unit: str
    injection: list = field(default_factory=list)

    @classmethod
    def from_file(cls, path):
        data = load_json(path)
        where = str(path)

        parameters = dict(DEFAULT_PARAMETERS)
        user_params = get(data, "parameters", dict, default={}, where=where)
        for key, value in user_params.items():
            if not isinstance(value, (str, int, float, bool)):
                raise InputError(
                    f"{where}: parameter '{key}' must be a number or a string"
                )
            parameters[key] = value

        mesh = get(data, "mesh", dict, default={}, where=where)
        cell_length = get(mesh, "cell_length", float, default=50.0,
                          where=f"{where}: mesh")
        if cell_length <= 0:
            raise InputError(f"{where}: mesh 'cell_length' must be positive")

        ts_raw = get(data, "time_stepping", dict, default={}, where=where)
        ts_where = f"{where}: time_stepping"
        time_unit = cls._unit(ts_raw, ts_where)
        time_stepping = {
            "t_begin": get(ts_raw, "t_begin", float, default=0, where=ts_where),
            "t_end": get(ts_raw, "t_end", float, default=3650, where=ts_where),
            "dt_min": get(ts_raw, "dt_min", float, default=1, where=ts_where),
            "dt_first": get(ts_raw, "dt_first", float, default=1, where=ts_where),
            "dt_max": get(ts_raw, "dt_max", float, default=100, where=ts_where),
            "dt_factor": get(ts_raw, "dt_factor", float, default=1.2, where=ts_where),
        }
        if time_stepping["dt_first"] < time_stepping["dt_min"]:
            raise InputError(
                f"{ts_where}: dt_first ({time_stepping['dt_first']}) cannot be "
                f"less than dt_min ({time_stepping['dt_min']})"
            )
        if time_stepping["t_end"] <= time_stepping["t_begin"]:
            raise InputError(f"{ts_where}: t_end must be greater than t_begin")

        out_raw = get(data, "output_times", dict, default={}, where=where)
        out_where = f"{where}: output_times"
        output_unit = cls._unit(out_raw, out_where)
        output_times = get(out_raw, "times", list,
                           default=[time_stepping["t_end"]], where=out_where)
        for value in output_times:
            if isinstance(value, bool) or not isinstance(value, (int, float)):
                raise InputError(f"{out_where}: 'times' must contain numbers only")

        inj_raw = get(data, "injection_history", dict, where=where)
        inj_where = f"{where}: injection_history"
        injection_unit = cls._unit(inj_raw, inj_where)
        entries_raw = get(inj_raw, "entries", list, where=inj_where)
        if not entries_raw:
            raise InputError(f"{inj_where}: 'entries' must contain at least one entry")
        injection = []
        for i, raw in enumerate(entries_raw):
            ewhere = f"{inj_where}: entries[{i}]"
            if not isinstance(raw, dict):
                raise InputError(f"{ewhere}: each entry must be an object")
            modes = [mode for mode in INJECTION_MODES if mode in raw]
            if len(modes) != 1:
                raise InputError(
                    f"{ewhere}: give exactly one of {', '.join(INJECTION_MODES)}"
                )
            mode = modes[0]
            injection.append(InjectionEntry(
                time=get(raw, "time", float, where=ewhere),
                mode=mode,
                value=get(raw, mode, float, where=ewhere),
                temp_in=get(raw, "temp_in", float, where=ewhere),
                pres_in=get(raw, "pres_in", float, where=ewhere),
            ))
        injection.sort(key=lambda entry: entry.time)
        if abs(injection[0].time - time_stepping["t_begin"]) > 1e-9:
            raise InputError(
                f"{inj_where}: the first entry must be at t_begin "
                f"({time_stepping['t_begin']} {time_unit}), got {injection[0].time}"
            )

        return cls(parameters, cell_length, time_unit, time_stepping,
                   output_unit, output_times, injection_unit, injection)

    @staticmethod
    def _unit(block, where):
        unit = get(block, "unit", str, default="days", where=where)
        if unit not in TIME_UNITS:
            raise InputError(
                f"{where}: 'unit' must be one of {', '.join(TIME_UNITS)}, "
                f"got '{unit}'"
            )
        return unit
