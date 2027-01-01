"""Pin the authors' own model of the cardiovascular and renal systems.

The BioModels deposit `MODEL2202160001` that WP-04 reproduces is an SBML
export of a model built in BioUML, and the export is not complete: twenty-eight
of the model's equations are absent from it, so twenty-eight variables are
declared and never ruled. Every one of them is reproduced by EVA as the
constant the export gives, and
`research/literature/cardiovascular_frozen_variables.csv` is the ledger of
them. Twenty-two of the twenty-eight are the renal and endocrine regulatory
layer -- tubular sodium reabsorption, aldosterone, renin secretion, the
antidiuretic hormone -- which is to say they are WP-06.

The equations exist in the authors' own repository, named in the paper's data
availability statement, and that repository is what this script pins:

    https://gitlab.sirius-web.org/virtual-patient/blood-pressure-regulation

**Why a commit and not a download.** A commit hash is the bytes. The
repository carries no licence file, so its contents are not EVA's to
redistribute, and nothing fetched here is written into the repository. What is
written is `biouml_equations.json`: the formulas themselves, each with the
SHA-256 of the file it was read from. Formulas are the published science --
they appear in Supplementary Appendix Table A2 of the paper, which is
CC-BY -- and they are what EVA transcribes and cites. The checksums are what
lets `tests/standards/test_biouml_reference.py` prove the transcription still
matches its source.

**`log` is base ten.** The notation writes natural logarithms as `ln`, as in
`ln(2)/h_renin`, and everything else as `log`. Reading `log` as natural put
`psi_al` 8.7e-02 away from the constant the export froze it at and `ksi_at`
1.0e+00 away; reading it as base ten puts seven of the eight checked
equations on their frozen constants to zero relative difference. That test is
in `tests/organs/test_renal_regulation.py` and it is the reason this file
records the convention rather than leaving it to be rediscovered.

Usage:

    python -m uv run python scripts/fetch_blood_pressure_model.py --verify
    python -m uv run python scripts/fetch_blood_pressure_model.py --write
"""

from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET
from pathlib import Path

#: The commit this reference is pinned at. The repository's default branch is
#: `master`; this is its tip as fetched, and a hash rather than a branch
#: because a branch moves and a reference may not.
PINNED_COMMIT = "8bc280307a715d4ca767c676c66430cdfa30672a"

REPOSITORY = (
    "https://gitlab.sirius-web.org/virtual-patient/blood-pressure-regulation.git"
)

#: Where the module diagrams sit inside the repository.
DIAGRAM_DIRECTORY = "Diagrams/Modular model/file_collection.files"

#: The two whole-model diagrams, excluded because they compose the modules
#: rather than carrying equations of their own.
COMPOSITE_DIAGRAMS = frozenset({"CVS model", "CVS model flat"})

MANIFEST = Path("models/published/cardiovascular/biouml_equations.json")

CITATION = (
    "Kutumova E, Kiselev I, Sharipov R, Lifshits G, Kolpakov F. Thoroughly "
    "Calibrated Modular Agent-Based Model of the Human Cardiovascular and "
    "Renal Systems for Blood Pressure Regulation in Health and Disease. "
    "Front Physiol. 2021;12:746300. doi:10.3389/fphys.2021.746300"
)


def clone(destination: Path) -> Path:
    """Fetch the repository at the pinned commit into `destination`."""
    subprocess.run(
        ["git", "clone", "--quiet", REPOSITORY, str(destination)],
        check=True,
    )
    subprocess.run(
        ["git", "-C", str(destination), "checkout", "--quiet", PINNED_COMMIT],
        check=True,
    )
    return destination / DIAGRAM_DIRECTORY


def read_diagrams(directory: Path) -> tuple[dict[str, str], list[dict[str, str]]]:
    """The checksum of every diagram, and every equation they declare.

    The equation's `variable` is the quantity it defines and `formula` is the
    right-hand side in the model's own notation, copied rather than
    translated: a formula EVA has rewritten can no longer be compared with the
    one it came from.
    """
    checksums: dict[str, str] = {}
    equations: list[dict[str, str]] = []
    for path in sorted(directory.iterdir()):
        if not path.is_file():
            continue
        checksums[path.name] = hashlib.sha256(path.read_bytes()).hexdigest()
        if path.name in COMPOSITE_DIAGRAMS:
            continue
        root = ET.parse(path).getroot()
        for element in root.iter():
            if not element.tag.endswith("equation"):
                continue
            variable = element.attrib.get("variable")
            formula = element.attrib.get("formula")
            if variable is None or formula is None:
                continue
            equations.append(
                {
                    "module": path.name.replace(" ", "_"),
                    "variable": variable,
                    # BioUML marks an assignment `scalar` and leaves a rate
                    # rule's type unset, so an absent type means a derivative.
                    "kind": element.attrib.get("type", "rate"),
                    "formula": formula,
                    "source_file": path.name,
                }
            )
    equations.sort(key=lambda row: (row["module"], row["variable"]))
    return checksums, equations


def build() -> dict[str, object]:
    """Fetch and summarise the reference, without keeping its files."""
    with tempfile.TemporaryDirectory() as scratch:
        directory = clone(Path(scratch) / "repo")
        checksums, equations = read_diagrams(directory)
    return {
        "source": REPOSITORY,
        "commit": PINNED_COMMIT,
        "citation": CITATION,
        "licence": (
            "No licence file is present in the repository, so its files are "
            "not redistributed here. The formulas recorded below are the "
            "published model equations (Supplementary Appendix Table A2 of "
            "the cited paper, CC-BY) and are attributed to it."
        ),
        "why_this_source": (
            "BioModels MODEL2202160001 is an SBML export of this model and "
            "omits twenty-eight of its equations, leaving twenty-eight "
            "variables declared and never ruled. This repository has them."
        ),
        "notation": {
            "log": "base ten",
            "ln": "natural",
            "^": "exponentiation",
            "piecewise": (
                "piecewise(condition => value; ...; default)"
                " -- the condition comes first"
            ),
        },
        "diagram_checksums": checksums,
        "equation_count": len(equations),
        "equations": equations,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="rewrite the manifest")
    parser.add_argument(
        "--verify", action="store_true", help="fail if the manifest has drifted"
    )
    arguments = parser.parse_args(argv)
    if not (arguments.write or arguments.verify):
        parser.error("choose --write or --verify")

    fetched = build()
    rendered = json.dumps(fetched, indent=2, sort_keys=False) + "\n"

    if arguments.write:
        MANIFEST.parent.mkdir(parents=True, exist_ok=True)
        MANIFEST.write_text(rendered, encoding="utf-8")
        print(f"wrote {MANIFEST} ({fetched['equation_count']} equations)")
        return 0

    if not MANIFEST.exists():
        print(f"{MANIFEST} does not exist; run with --write", file=sys.stderr)
        return 1
    if MANIFEST.read_text(encoding="utf-8") != rendered:
        print(f"{MANIFEST} has drifted from {PINNED_COMMIT}", file=sys.stderr)
        return 1
    print(f"{MANIFEST} matches {PINNED_COMMIT}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
