"""Small helpers shared by the JSON readers."""

import json
from pathlib import Path

from . import InputError

_MISSING = object()


def load_json(path):
    path = Path(path)
    if not path.is_file():
        raise InputError(f"file not found: {path}")
    try:
        with path.open("r", encoding="utf-8") as fh:
            data = json.load(fh)
    except json.JSONDecodeError as exc:
        raise InputError(f"{path}: invalid JSON ({exc})") from exc
    if not isinstance(data, dict):
        raise InputError(f"{path}: top level must be a JSON object")
    return data


def get(mapping, key, kind=None, default=_MISSING, where=""):
    """Fetch ``key`` from ``mapping`` with a type check and a clear error."""
    if key not in mapping:
        if default is _MISSING:
            raise InputError(f"{where}: missing required key '{key}'")
        return default
    value = mapping[key]
    if kind is not None:
        if kind is float:
            if isinstance(value, bool) or not isinstance(value, (int, float)):
                raise InputError(f"{where}: '{key}' must be a number, got {value!r}")
            value = float(value)
        elif not isinstance(value, kind):
            raise InputError(
                f"{where}: '{key}' must be of type {kind.__name__}, got {value!r}"
            )
    return value


def fmt(value):
    """Format a number for the GTW2 input file."""
    if isinstance(value, str):
        return value
    if isinstance(value, bool):
        return "1" if value else "0"
    if isinstance(value, int):
        return str(value)
    text = f"{value:.6g}"
    return text
