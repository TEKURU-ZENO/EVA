"""Equation traceability for the respiratory reference.

The cardiovascular tables are built by walking SBML MathML. Nothing here can
be: the reference is CellML composed from eleven files, and what EVA actually
integrates is the Python libcellml generates from it. So the table is built
from that generated code, with the index arrays resolved back to the names
the modules use.

That makes the table a faithful record of what runs rather than of what was
read, which matters more here than in the SBML case: the composition is
EVA's own, so a table derived from the module files alone would not show the
effect of a connection or a boundary condition.
"""

from __future__ import annotations

import csv
import io
import re
from pathlib import Path
from typing import Any

from backend.simulation.standards.cellml_reference import DEFECTIVE_MODULES
from backend.simulation.standards.respiratory_reference import (
    _reference_module,
    generate_reference_code,
)

__all__ = [
    "EQUATION_TABLE",
    "MODULE_TABLE",
    "PARAMETER_TABLE",
    "equation_rows",
    "module_rows",
    "named_equations",
    "parameter_rows",
    "render_csv",
]

REPO_ROOT = Path(__file__).resolve().parents[2]
EQUATION_TABLE = (
    REPO_ROOT / "research" / "literature" / "respiratory_equation_traceability.csv"
)
PARAMETER_TABLE = (
    REPO_ROOT / "research" / "literature" / "respiratory_parameter_traceability.csv"
)

#: The generated code's array names, and the INFO array each resolves against.
#: An assignment into one of libcellml's generated arrays.
_ASSIGNMENT = re.compile(
    r"^(states|rates|constants|computed_constants|algebraic_variables)\[\d+\] = "
)

_ARRAYS = {
    "states": "STATE_INFO",
    "rates": "STATE_INFO",
    "constants": "CONSTANT_INFO",
    "computed_constants": "COMPUTED_CONSTANT_INFO",
    "algebraic_variables": "ALGEBRAIC_VARIABLE_INFO",
}


def _names(composition: str) -> dict[str, list[dict[str, Any]]]:
    generated = _reference_module(composition)
    return {array: getattr(generated, info) for array, info in _ARRAYS.items()}


def _qualify(array: str, index: int, info: dict[str, Any]) -> str:
    """`component.name`, with a rate written as a derivative."""
    name = f"{info['component']}.{info['name']}"
    return f"d({name})/dt" if array == "rates" else name


def named_equations(composition: str = "rig") -> tuple[tuple[str, str], ...]:
    """Every assignment in the generated code, as (target, expression).

    Index references are replaced by the names the modules give them, so the
    result reads as the reference's own equations rather than as array
    arithmetic.
    """
    code = generate_reference_code(composition)
    tables = _names(composition)

    def substitute(match: re.Match[str]) -> str:
        array, index = match.group(1), int(match.group(2))
        table = tables[array]
        if index >= len(table):
            return match.group(0)
        return _qualify(array, index, table[index])

    pattern = re.compile(r"\b(" + "|".join(_ARRAYS) + r")\[(\d+)\]")

    equations: list[tuple[str, str]] = []
    for line in code.splitlines():
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            continue
        if not re.match(_ASSIGNMENT, stripped):
            continue
        target, expression = stripped.split(" = ", 1)
        equations.append(
            (pattern.sub(substitute, target), pattern.sub(substitute, expression))
        )

    return tuple(equations)


def equation_rows(composition: str = "rig") -> tuple[tuple[str, ...], ...]:
    """Rows for the equation table: owner, target, kind, expression."""
    rows: list[tuple[str, ...]] = [("component", "target", "kind", "expression")]

    for target, expression in named_equations(composition):
        if target.startswith("d("):
            component, _, _rest = target[2:].partition(".")
            kind = "rate rule"
        else:
            component, _, _rest = target.partition(".")
            kind = "assignment"
        rows.append((component, target, kind, expression))

    return tuple(rows)


def parameter_rows(composition: str = "rig") -> tuple[tuple[str, ...], ...]:
    """Rows for the parameter table, carrying the library's own sourced flag."""
    from backend.simulation.standards.cellml_composition import loop_modules
    from backend.simulation.standards.cellml_reference import module_parameters

    rows: list[tuple[str, ...]] = [
        (
            "module",
            "version",
            "parameter",
            "value",
            "units",
            "sourced",
            "data_reference",
        )
    ]

    for category, module, version in loop_modules():
        parameters = module_parameters(category, module, version)
        specs: dict[str, Any] = {}
        for key, value in parameters.items():
            if key == "schema_version":
                continue
            if key == "global":
                specs.update(value)
            else:
                specs[key] = value

        for name, spec in sorted(specs.items()):
            rows.append(
                (
                    module,
                    version,
                    name,
                    str(spec.get("value")),
                    str(spec.get("units")),
                    str(spec.get("sourced")),
                    str(spec.get("data_reference")),
                )
            )

    return tuple(rows)


def render_csv(rows: tuple[tuple[str, ...], ...]) -> str:
    """CSV text with Unix newlines, so the tables are byte-stable."""
    buffer = io.StringIO(newline="")
    writer = csv.writer(buffer, lineterminator="\n")
    writer.writerows(rows)
    return buffer.getvalue()


MODULE_TABLE = (
    REPO_ROOT / "research" / "literature" / "respiratory_module_provenance.csv"
)

#: Modules EVA cannot run, from the loader's own record of the defect.
_DEFECTIVE_KEYS = tuple(DEFECTIVE_MODULES)


def module_rows() -> tuple[tuple[str, ...], ...]:
    """One row per pinned module: what it is and how far it is sourced.

    Read from the manifest rather than restated, so a module whose
    provenance changes shows up as drift rather than as a stale claim. The
    `reviewed` column is false for all eleven: the library marks every one
    of its modules that way, and that fact belongs in a table a reader can
    sort, not only in a paragraph.
    """
    import json

    manifest = json.loads(
        (
            REPO_ROOT / "models" / "published" / "respiratory" / "manifest.json"
        ).read_text(encoding="utf-8")
    )
    provenance: dict[str, Any] = manifest["provenance_per_module"]

    defective = {
        f"{module}/{version}" for _category, module, version in _DEFECTIVE_KEYS
    }

    rows: list[tuple[str, ...]] = [
        (
            "module_and_version",
            "role",
            "sourced_parameters",
            "placeholder_parameters",
            "reviewed_by_library",
            "runs_in_eva",
            "cites",
            "note",
        )
    ]
    for name, entry in sorted(provenance.items()):
        rows.append(
            (
                name,
                str(entry.get("role", "")),
                str(entry.get("sourced_parameters", "")),
                str(entry.get("placeholder_parameters", "")),
                "false",
                "false" if name in defective else "true",
                " ".join(entry.get("cites", ())),
                str(entry.get("note", "")),
            )
        )
    return tuple(rows)
