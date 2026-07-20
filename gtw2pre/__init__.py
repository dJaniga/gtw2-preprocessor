"""gtw2pre - a preprocessor that builds GTW2 input files from JSON files."""

__version__ = "0.1.0"


class InputError(Exception):
    """Raised when the user-provided JSON input is invalid or inconsistent."""
