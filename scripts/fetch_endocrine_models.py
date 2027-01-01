"""Pin the endocrine axis references, and record what each one is.

WP-07 asks for hypothalamic, pituitary, adrenal, thyroid, growth-hormone,
catecholamine, fluid-regulatory and calcium-regulatory endocrinology, built
as secretion, transport, feedback, receptor and clearance mechanisms rather
than as hormone-concentration predictors. This script pins the published
models that supply those mechanisms, one per axis, each downloaded from
BioModels and checksummed.

What is pinned, and what is not:

* **HPA axis** -- Gupta 2007. Four states: corticotropin-releasing hormone,
  adrenocorticotropic hormone, cortisol, and the glucocorticoid receptor
  that makes the feedback a receptor mechanism rather than a gain. Not
  curated by BioModels.
* **Growth hormone** -- Farhy 2007. Five states: growth hormone, two
  somatostatin pools (periventricular and arcuate), growth-hormone-releasing
  hormone, and the releasing-hormone receptor. What the deposit reproduces is
  a secretagogue bolus response, not the spontaneous pulsatility the paper is
  about -- see its caveats. Not curated by BioModels.
* **Calcium** -- Peterson 2010. Thirty-one species across seven
  compartments: parathyroid hormone and its gland, calcitriol, calcium and
  phosphate in plasma, gut, bone and kidney, and the osteoblast-osteoclast
  remodelling it drives. Curated by BioModels, and the only one of the three
  that is.

Thyroid hormones and catecholamines are **not** pinned here. BioModels holds
no thyroid axis model at all -- `TSH`, `thyroxine`, `levothyroxine` and
`thyroid axis` all return nothing -- and its one catecholamine entry is
neuronal dopamine synthesis, not adrenal medullary secretion. Both are
declared absent in `backend/registry/entries.py` rather than invented.

Licence: BioModels' Terms of Use dedicate the whole distributed dataset,
encoded models included, to the public domain under CC0, and its FAQ says the
models may be freely distributed in their current form. That is why the files
themselves are committed here, as the cardiovascular reference already is.

Usage:
    python scripts/fetch_endocrine_models.py --write
    python scripts/fetch_endocrine_models.py --verify
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
import urllib.request
from dataclasses import dataclass, field
from pathlib import Path

ROOT = Path("models/published/endocrine")
MANIFEST = ROOT / "manifest.json"

#: BioModels serves a model's main file from this path. Recorded here rather
#: than built inline so that a change at their end is one edit, not three.
DOWNLOAD = "https://www.ebi.ac.uk/biomodels/model/download/{id}?filename={id}_url.xml"


@dataclass(frozen=True)
class Axis:
    """One pinned endocrine reference."""

    key: str
    model_id: str
    title: str
    citation: str
    pubmed: str
    curation_status: str
    covers: tuple[str, ...]
    states: tuple[str, ...]
    caveats: tuple[str, ...] = field(default=())

    @property
    def path(self) -> Path:
        return ROOT / self.key / f"{self.model_id}.xml"


AXES: tuple[Axis, ...] = (
    Axis(
        key="hpa",
        model_id="MODEL1006230036",
        title="Gupta2007_HypothalamicPituitaryAdrenal_ModelB",
        citation=(
            "Gupta S, Aslakson E, Gurbaxani BM, Vernon SD. Inclusion of the "
            "glucocorticoid receptor in a hypothalamic pituitary adrenal axis "
            "model reveals bistability. Theor Biol Med Model. 2007;4:8. "
            "doi:10.1186/1742-4682-4-8"
        ),
        pubmed="17300722",
        curation_status="NON_CURATED",
        covers=(
            "hypothalamic regulation",
            "pituitary regulation",
            "adrenal cortex",
            "cortisol",
            "glucocorticoid receptor",
        ),
        states=("c", "a", "r", "o"),
        caveats=(
            "Every quantity is normalised and the deposit declares no units "
            "for any of the four states, so nothing here is in pg/mL. Only "
            "ratios and shapes may be compared against data.",
            "Its time is in hours. The stress forcing is five one-hour "
            "pulses a day, at hours 0-1, 4-5, 8-9, 12-13 and 16-17.",
            "Not curated by BioModels, so the encoding has not been checked "
            "against the paper by anyone but its depositor.",
            "Model B of two. The paper's point is that including the "
            "receptor makes the axis bistable, so a single trajectory is not "
            "the whole claim and reproducing one does not establish the "
            "bistability.",
        ),
    ),
    Axis(
        key="growth_hormone",
        model_id="MODEL0912096133",
        title="Farhy2007_hGHregulation",
        citation=(
            "Farhy LS, Bowers CY, Veldhuis JD. Model-projected mechanistic "
            "bases for sex differences in growth hormone regulation in "
            "humans. Am J Physiol Regul Integr Comp Physiol. "
            "2007;292(4):R1577-93. doi:10.1152/ajpregu.00584.2006"
        ),
        pubmed="17185408",
        curation_status="NON_CURATED",
        covers=(
            "hypothalamic regulation",
            "pituitary regulation",
            "growth hormone",
            "somatostatin",
            "growth-hormone-releasing hormone",
        ),
        states=("GH", "SRIF_PeV", "SRIF_ArC", "GHRH", "ghr_GHRH"),
        caveats=(
            "Not curated by BioModels.",
            "The encoding starts every state at zero, so its first samples "
            "are a start-up transient and not a physiological state.",
            "It does not oscillate. Measured here: after the bolus every "
            "state is constant to 1e-09 for the rest of the run -- growth "
            "hormone at 5.511801 ng/mL, releasing hormone at 0.045854 pg/mL, "
            "periventricular somatostatin at 226.1369 pg/mL. The paper's "
            "subject "
            "is spontaneous pulsatile secretion; this deposit reaches a "
            "fixed point instead, and no claim of pulsatility may cite it.",
            "What it does reproduce is one secretagogue experiment: a bolus "
            "of 10000 pg/(mL*h) beginning at the second hour and lasting "
            "0.2 h, which drives growth hormone to a peak near 80.4 ng/mL at "
            "t=2.245 h before it returns to 5.511801 ng/mL. That "
            "dose-response is the benchmark.",
            "The peak is sharp enough that the output grid, not the "
            "integrator, decides whether it is seen: sampling every 0.5 h "
            "reports 40.04 ng/mL, every 0.1 h reports 72.13, and only at "
            "0.05 h or finer does it converge near 80.4. Anything measuring "
            "this response must state its grid.",
            "The paper is about sex differences; what is pinned is one "
            "parameterisation, and nothing here distinguishes the sexes.",
        ),
    ),
    Axis(
        key="calcium",
        model_id="BIOMD0000000613",
        title="Peterson2010 - Integrated calcium homeostasis and bone remodelling",
        citation=(
            "Peterson MC, Riggs MM. A physiologically based mathematical "
            "model of integrated calcium homeostasis and bone remodeling. "
            "Bone. 2010;46(1):49-63. doi:10.1016/j.bone.2009.08.053"
        ),
        pubmed="19732857",
        curation_status="CURATED",
        covers=(
            "parathyroid gland and parathyroid hormone",
            "calcitriol",
            "plasma calcium and phosphate",
            "gut absorption",
            "renal handling of calcium and phosphate",
            "bone remodelling by osteoblasts and osteoclasts",
        ),
        states=("PTH", "B", "P", "ECCPhos", "T", "OB", "OC", "HAp"),
        caveats=(
            "Curated, which means the encoding reproduces the paper's own "
            "figure -- not that the paper is right.",
            "Its time is in hours, so a day is t_end=24 and the 1440 that "
            "reads like a day of minutes is sixty days.",
            "The deposit is not a bare baseline: it carries a teriparatide "
            "dosing protocol as an SBML event. 20 micrograms subcutaneously, "
            "first dose at hour 12, every 24 hours, three doses, converted "
            "to pmol by the 4117.8 g/mol of PTH(1-34), with a central volume "
            "of 133 L, clearance 94.3 L/h and absorption 16.4 /h. Measured "
            "here, parathyroid hormone holds 53.90 to 53.88 pg/mL until the "
            "first dose, then peaks at 427.14, 426.67 and 426.22 pg/mL at "
            "t=12.35, 36.35 and 60.35 h -- about 21 minutes after each dose "
            "-- and nothing fires afterwards. Osteoclasts rise over the "
            "three days and osteoblasts do not, which is the anabolic window "
            "intermittent PTH is given for.",
            "So a run of this reference is a drug experiment, and calling it "
            "a homeostatic baseline is wrong: sampling coarsely enough to "
            "miss the 21-minute peak makes it look like one. At 97 samples "
            "over 1440 h the grid steps 15 h and reports a flat 53.9.",
        ),
    ),
)


def fetch(model_id: str) -> bytes:
    """The model's main SBML file, as bytes."""
    url = DOWNLOAD.format(id=model_id)
    with urllib.request.urlopen(url, timeout=180) as response:
        return bytes(response.read())


def digest(payload: bytes) -> str:
    return hashlib.sha256(payload).hexdigest()


def read_units(path: Path) -> dict[str, object]:
    """The time unit and per-quantity units the SBML itself declares.

    Read from the file rather than typed here. Every one of these deposits
    states its time in hours, which is not obvious from the numbers: a run to
    `t_end=60` is sixty hours, and a bolus at `onset=2` is at the second hour.
    Getting that wrong turns a twelve-minute infusion into a twelve-minute
    reading of a sixty-day simulation, so it is recorded per axis.
    """
    import libsbml

    model = libsbml.readSBML(str(path)).getModel()
    definitions = {
        model.getUnitDefinition(i).getId(): libsbml.UnitDefinition.printUnits(
            model.getUnitDefinition(i)
        )
        for i in range(model.getNumUnitDefinitions())
    }
    quantities = {
        model.getParameter(i).getId(): model.getParameter(i).getUnits()
        for i in range(model.getNumParameters())
        if model.getParameter(i).isSetUnits()
    }
    time_unit = "hour" if "3600" in definitions.get("time", "") else "unstated"
    return {
        "time": time_unit,
        "time_definition": definitions.get("time", "none declared"),
        "quantities": quantities,
    }


def build(payloads: dict[str, bytes]) -> dict[str, object]:
    """The manifest, from what was downloaded."""
    return {
        "source": "https://www.ebi.ac.uk/biomodels/",
        "licence": (
            "CC0. BioModels' Terms of Use "
            "(https://www.ebi.ac.uk/biomodels/termsofuse) dedicate the "
            "distributed dataset, encoded models included, to the public "
            "domain, and its FAQ permits redistribution in current form. The "
            "files are therefore committed here rather than refetched, and "
            "citing them is practice rather than obligation."
        ),
        "why_these": (
            "One published model per endocrine axis that supplies a "
            "mechanism -- secretion, a receptor, transport, clearance -- "
            "rather than a concentration. The axes with no such model are "
            "declared absent in the registry instead of being filled in."
        ),
        "not_pinned": {
            "thyroid": (
                "One BioModels entry looks like the axis and cannot be "
                "trusted to be it. MODEL1006230060 is catalogued as "
                "'A dynamical model of the pulsatile secretion of the "
                "hypothalamo-pituitary-thyroid axis', Li G, Liu B, Liu Y, "
                "Biosystems 1995;35:83-92, PMID 7772725. The deposited "
                "file's own notes instead describe 'the pulsatile secretion "
                "of the hypothalamo-pituitary-adrenal axis' by Yi-wei Liu, "
                "Zhi-Hong Hu, Jian-Hua Peng and Bing-Zheng Liu, Mathematical "
                "and Computer Modelling 1999;29(4):103-110, and carry a DOI, "
                "10.1016/S0006-3495(61)86902-6, that belongs to neither. Its "
                "five states are named x1 to x5 with no annotation, so the "
                "file cannot settle which axis it encodes either. Pinning it "
                "would mean claiming a thyroid axis on the strength of a "
                "file that says it is an adrenal one. Searching BioModels "
                "for TSH, thyroxine, levothyroxine and thyroid axis returns "
                "nothing else. The open implementations that exist, Thyrosim "
                "and SimThyr, publish no redistributable encoding: the "
                "Thyrosim repositories carry no licence file and the SBML "
                "its papers cite is no longer served -- biocyb1.cs.ucla.edu "
                "and thyrosim.ucla.edu do not resolve."
            ),
            "catecholamines": (
                "BioModels' only catecholamine entry is neuronal dopamine "
                "synthesis and reuptake, which is not adrenal medullary "
                "secretion."
            ),
        },
        "axes": {
            axis.key: {
                "model_id": axis.model_id,
                "title": axis.title,
                "citation": axis.citation,
                "pubmed": axis.pubmed,
                "curation_status": axis.curation_status,
                "covers": list(axis.covers),
                "states": list(axis.states),
                "caveats": list(axis.caveats),
                "file": str(axis.path).replace("\\", "/"),
                "sha256": digest(payloads[axis.key]),
                "units": read_units(axis.path),
            }
            for axis in AXES
        },
    }


def write() -> int:
    payloads = {}
    for axis in AXES:
        payload = fetch(axis.model_id)
        axis.path.parent.mkdir(parents=True, exist_ok=True)
        axis.path.write_bytes(payload)
        payloads[axis.key] = payload
        print(f"wrote {axis.path} ({len(payload)} bytes)")
    MANIFEST.write_text(
        json.dumps(build(payloads), indent=2) + "\n", encoding="utf-8", newline="\n"
    )
    print(f"wrote {MANIFEST} ({len(AXES)} axes)")
    return 0


def verify() -> int:
    """Check every pinned file against the manifest, without the network."""
    manifest = json.loads(MANIFEST.read_text(encoding="utf-8"))
    failures = 0
    for axis in AXES:
        recorded = manifest["axes"][axis.key]["sha256"]
        actual = digest(axis.path.read_bytes())
        if actual == recorded:
            print(f"{axis.key}: matches {recorded[:12]}")
        else:
            failures += 1
            print(
                f"{axis.key}: DRIFTED -- manifest {recorded[:12]}, file {actual[:12]}"
            )
    return 1 if failures else 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--write", action="store_true", help="download and pin")
    group.add_argument("--verify", action="store_true", help="check the checksums")
    args = parser.parse_args(argv)
    return write() if args.write else verify()


if __name__ == "__main__":
    sys.exit(main())
