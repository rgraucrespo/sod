"""Reading a nested settings file into flat option names.

Each sod_mace_* tool takes its options either on the command line or from a
YAML file beside INSOD, named after the tool it configures:

    mace_run_settings.yaml          sod_mace_run.sh
    mace_confselect_settings.yaml   sod_mace_confselect.sh
    mace_trainlocal_settings.yaml   sod_mace_trainlocal.sh

The file is grouped by topic and the command line is flat, so each tool supplies
a ``SCHEMA`` mapping one onto the other.  That schema is also what validates the
file: a section or key that is not in it is an error, not a line that is quietly
ignored -- a typo in a settings file must never leave a run silently using a
default.

Anything given on the command line wins over the file, and the file wins over
the built-in defaults.
"""

from __future__ import annotations

from pathlib import Path


def find_file(root: Path, explicit: str | None, filename: str):
    """An explicit path if given, else the one beside INSOD, else nothing."""
    if explicit:
        path = Path(explicit)
        if not path.is_file():
            raise FileNotFoundError(f"settings file not found: {path}")
        return path
    candidate = Path(root) / filename
    return candidate if candidate.is_file() else None


def load(path: Path, schema: dict, choices: dict, parser) -> dict:
    """Validate one settings file against a schema and flatten it.

    ``schema`` maps ``section -> key -> (flat name, type)``.  Errors go through
    ``parser.error``, so they come out looking like any other bad option rather
    than a traceback.
    """
    try:
        import yaml
    except ImportError:
        parser.error(
            f"{path} found but PyYAML is not installed in this interpreter.\n"
            "       Install it with: pip install pyyaml"
        )
    try:
        data = yaml.safe_load(Path(path).read_text())
    except yaml.YAMLError as exc:
        parser.error(f"could not parse {path}:\n{exc}")
    if data is None:
        return {}
    if not isinstance(data, dict):
        parser.error(f"{path} must contain a mapping of sections to options")

    unknown = sorted(set(data) - set(schema))
    if unknown:
        parser.error(
            f"unknown section(s) in {path}: {', '.join(unknown)}. "
            f"Valid sections: {', '.join(sorted(schema))}"
        )

    settings: dict = {}
    for section, block in data.items():
        if block is None:
            continue
        if not isinstance(block, dict):
            parser.error(f"{path}: section '{section}' must be a mapping")
        unknown = sorted(set(block) - set(schema[section]))
        if unknown:
            parser.error(
                f"unknown option(s) in {path} section '{section}': "
                f"{', '.join(unknown)}. "
                f"Valid keys: {', '.join(sorted(schema[section]))}"
            )
        for key, value in block.items():
            flat, expected = schema[section][key]
            if value is None:
                continue
            where = f"{path}: {section}.{key}"
            # YAML 1.1 reads bare on/off/yes/no as booleans, so a string option
            # written that way arrives as a Python bool. Map it back.
            if expected is str and isinstance(value, bool) and flat in choices:
                spelled = "on" if value else "off"
                if spelled in choices[flat]:
                    value = spelled
            if expected is bool and not isinstance(value, bool):
                parser.error(f"{where} must be true or false, got {value!r}")
            if expected is int and (isinstance(value, bool) or not isinstance(value, int)):
                parser.error(f"{where} must be a whole number, got {value!r}")
            if expected is float:
                if isinstance(value, bool) or not isinstance(value, (int, float)):
                    parser.error(f"{where} must be a number, got {value!r}")
                value = float(value)
            if expected is str and not isinstance(value, str):
                parser.error(f"{where} must be text, got {value!r}")
            if expected is list and not isinstance(value, list):
                parser.error(f"{where} must be a list, got {value!r}")
            if flat in choices and value not in choices[flat]:
                parser.error(
                    f"{where} must be one of {', '.join(choices[flat])}, got {value!r}"
                )
            settings[flat] = value
    return settings


def render(schema: dict, settings: dict, header: str) -> str:
    """Write the effective settings back out in the file's own nested shape."""
    lines = [f"# {line}" for line in header.splitlines()] + [""]
    for section, keys in schema.items():
        lines.append(f"{section}:")
        for key, (flat, _) in keys.items():
            value = settings.get(flat)
            if value is None:
                rendered = "null"
            elif isinstance(value, bool):
                rendered = "true" if value else "false"
            elif isinstance(value, list):
                rendered = "[" + ", ".join(repr(item) for item in value) + "]"
            elif isinstance(value, str):
                rendered = repr(value)
            else:
                rendered = str(value)
            lines.append(f"  {key}: {rendered}")
        lines.append("")
    return "\n".join(lines)
