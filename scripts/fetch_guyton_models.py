"""Pin the Guyton 1972 systemic-control submodels.

WP-08 asks for the control mechanisms that coordinate several organs:
autonomic regulation, the baroreflex, fluid homeostasis, thermoregulation,
glucose homeostasis, electrolyte homeostasis and acid-base control. Four of
those seven EVA already had. This pins the reference for the rest of what is
reachable.

Guyton, Coleman and Granger 1972 is the canonical systems analysis of
circulatory regulation, and BioModels holds it as seventeen submodels rather
than one file. All seventeen are pinned here, by their own decomposition:
they share one citation and one paper, every one of them parses and loads,
and between them they carry 33 rate rules, 173 assignment rules and 406
parameters.

**The seventeen contradict each other about their own clock.** Read from
the files rather than assumed from the paper's convention:

- eleven name a unit `time` on their parameters and never define it, so the
  reference is dangling;
- `volume_receptors` defines `time` as `second x 1`, i.e. seconds;
- `pulmonary_oxygen` defines `time` as `second x 60`, i.e. minutes, and is
  the only one of the seventeen carrying real units at all (21 definitions,
  a whole per-minute family, mmHg, mEq);
- `autonomics`, `heart_rate_stroke_volume`, `capillary_dynamics` and
  `electrolytes` define no units and declare every parameter
  `dimensionless` -- including the sodium mass, the potassium mass and the
  body-water volumes.

So one unit of time means seconds in one file and minutes in another, and in
eleven it means nothing the file says. EVA therefore runs each submodel on
the reference's own time axis and reproduces it there: the dynamics are
faithful, and no absolute rate from this set is citable in physical units
until the clock is settled against the paper. The four dimensionless
submodels bound their own quantities the same way -- shapes and ratios may
meet data, absolute values may not.

**Not curated.** Every identifier here begins with `MODEL`, BioModels'
marker for an entry it has not certified against its paper. The manifest
records the status the API reports for each, so a later curation shows up as
a drift rather than as a silent upgrade.

Usage:
    python scripts/fetch_guyton_models.py --write
    python scripts/fetch_guyton_models.py --verify
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
import urllib.error
import urllib.request
from dataclasses import dataclass
from pathlib import Path

ROOT = Path("models/published/control")
MANIFEST = ROOT / "manifest.json"

DOWNLOAD = "https://www.ebi.ac.uk/biomodels/model/download/{id}?filename={id}_url.xml"
METADATA = "https://www.ebi.ac.uk/biomodels/{id}?format=json"

CITATION = (
    "Guyton AC, Coleman TG, Granger HJ. Circulation: overall regulation. "
    "Annu Rev Physiol 1972;34:13-46."
)
PUBMED = 4334846


@dataclass(frozen=True)
class Submodel:
    """One of the seventeen, with what it covers and what it does not."""

    key: str
    model_id: str
    title: str
    covers: str
    states: tuple[str, ...]

    @property
    def path(self) -> Path:
        return ROOT / f"{self.model_id}.xml"


#: The seventeen, grouped by the WP-08 area each serves. States are the
#: reference's own rate-rule variables, in the order the file declares them.
SUBMODELS: tuple[Submodel, ...] = (
    # -- autonomic regulation and the baroreflex ------------------------
    Submodel(
        "autonomics",
        "MODEL0911270005",
        "Autonomic regulation",
        "The autonomic drive itself: baroreceptor adaptation, the "
        "chemoreceptor and central ischaemic responses, and the separate "
        "effects of autonomic outflow on the heart, the resistance vessels "
        "and the capacitance vessels.",
        ("AU6", "AU1"),
    ),
    Submodel(
        "volume_receptors",
        "MODEL0909931851",
        "Atrial volume receptors",
        "The low-pressure side of the baroreflex: atrial stretch receptors "
        "adapting to right atrial pressure, and their feedback on to "
        "antidiuretic hormone and on to the autonomic drive.",
        ("AHY",),
    ),
    Submodel(
        "heart_rate_stroke_volume",
        "MODEL0911270006",
        "Heart rate and stroke volume",
        "How autonomic drive and atrial pressure set heart rate and stroke "
        "volume. Algebraic throughout: this submodel has no state of its "
        "own.",
        (),
    ),
    # -- fluid homeostasis ----------------------------------------------
    Submodel(
        "capillary_dynamics",
        "MODEL0912160000",
        "Capillary dynamics and interstitial fluid",
        "Starling exchange across the capillary wall, the interstitial gel "
        "and free fluid, protein distribution between plasma and "
        "interstitium, and lymph return. The largest of the seventeen.",
        ("PC", "VP", "PRP", "VTS2", "TSP"),
    ),
    Submodel(
        "antidiuretic_hormone",
        "MODEL0911309080",
        "Antidiuretic hormone",
        "Secretion driven by osmolality and by atrial receptors, clearance, "
        "and the effect on renal water reabsorption.",
        ("ADHC",),
    ),
    Submodel(
        "thirst_salt_appetite",
        "MODEL0910846879",
        "Thirst, drinking and salt appetite",
        "Intake as a regulated variable rather than a constant: drinking "
        "driven by cellular dehydration and by angiotensin, and salt "
        "appetite.",
        ("TVD",),
    ),
    Submodel(
        "atrial_natriuretic_peptide",
        "MODEL0911272039",
        "Atrial natriuretic peptide",
        "Secretion from atrial stretch, clearance, and the natriuretic and "
        "vasodilator effects. A hormone EVA had no mechanism for.",
        ("ANPC",),
    ),
    Submodel(
        "pulmonary_fluid",
        "MODEL0911091440",
        "Pulmonary fluid dynamics",
        "Fluid exchange in the lung: pulmonary capillary pressure, "
        "interstitial fluid volume and the protein that holds it, and the "
        "threshold at which alveolar flooding begins.",
        ("VPF1", "PPR1"),
    ),
    # -- electrolyte homeostasis ----------------------------------------
    Submodel(
        "electrolytes",
        "MODEL0912160001",
        "Electrolytes and body water",
        "Extracellular sodium, total body potassium, and the division of "
        "body water between the intracellular and extracellular "
        "compartments, with the osmotic coupling between them. This is the "
        "potassium regulation the renal reference left as a constant.",
        ("NAE", "KTOT", "VIC", "VTW"),
    ),
    # -- the hormones the renal axis needs ------------------------------
    Submodel(
        "angiotensin",
        "MODEL0911342562",
        "Angiotensin",
        "Renin-driven angiotensin formation, clearance, and the separate "
        "vascular and renal effects.",
        ("ANX1", "ANC"),
    ),
    Submodel(
        "aldosterone",
        "MODEL0911376350",
        "Aldosterone",
        "Secretion from angiotensin and plasma potassium, clearance, and "
        "the effect on distal sodium and potassium handling.",
        ("AMC",),
    ),
    # -- local blood-flow control ---------------------------------------
    Submodel(
        "muscle_blood_flow",
        "MODEL0911202318",
        "Muscle blood flow autoregulation",
        "Short-term and long-term metabolic autoregulation of skeletal "
        "muscle vascular conductance.",
        ("AMM1T", "AMM2"),
    ),
    Submodel(
        "non_muscle_blood_flow",
        "MODEL0911169699",
        "Non-muscle blood flow autoregulation",
        "The same autoregulation for the rest of the systemic circulation, "
        "across three time scales.",
        ("AR1T", "AR2T", "AR3T"),
    ),
    # -- slow structural adaptation -------------------------------------
    Submodel(
        "heart_hypertrophy",
        "MODEL0911231713",
        "Cardiac hypertrophy and deterioration",
        "Ventricular pumping capacity adapting to its own workload, and "
        "deteriorating under hypoxia.",
        ("HPL", "HPR", "HMD1"),
    ),
    Submodel(
        "stress_relaxation",
        "MODEL0910896131",
        "Vascular stress relaxation",
        "The slow give of the venous wall under sustained pressure, over "
        "two time scales. No assignment rules: two rate rules and nothing "
        "else.",
        ("VV7", "VV6"),
    ),
    Submodel(
        "red_cells",
        "MODEL0910928451",
        "Red cells and blood viscosity",
        "Red cell mass from erythropoietic drive and destruction, "
        "haematocrit, and the viscosity that follows from it.",
        ("VRC",),
    ),
    Submodel(
        "pulmonary_oxygen",
        "MODEL0911047946",
        "Pulmonary oxygen uptake",
        "Alveolar ventilation, oxygen uptake and arterial oxygen "
        "saturation, with the oxygen deficit that drives the autonomic "
        "ischaemic response.",
        ("OVA", "O2VAD1"),
    ),
)


def fetch(url: str) -> bytes:
    """One file or one metadata document from BioModels."""
    with urllib.request.urlopen(url, timeout=120) as response:
        return bytes(response.read())


def digest(payload: bytes) -> str:
    return hashlib.sha256(payload).hexdigest()


def read_units(path: Path) -> dict[str, object]:
    """What the file itself says about units, rather than what we assume.

    Returns what the file defines, what it only references, and what `time`
    resolves to where it is defined at all. The seventeen disagree, so this
    records each one rather than a summary: eleven leave `time` dangling,
    one makes it seconds, one makes it minutes, four say nothing.
    """
    import libsbml

    model = libsbml.readSBML(str(path)).getModel()
    base = {
        libsbml.UnitKind_toString(kind) for kind in range(libsbml.UNIT_KIND_INVALID)
    }
    definitions: dict[str, str] = {}
    clock = "not defined in this file"
    for index in range(model.getNumUnitDefinitions()):
        unit_definition = model.getUnitDefinition(index)
        parts = []
        for inner in range(unit_definition.getNumUnits()):
            unit = unit_definition.getUnit(inner)
            kind = libsbml.UnitKind_toString(unit.getKind())
            parts.append(f"{kind}^{unit.getExponent()}*{unit.getMultiplier()}")
            if unit_definition.getId() == "time" and kind == "second":
                multiplier = unit.getMultiplier()
                clock = (
                    "minute"
                    if multiplier == 60.0
                    else "second"
                    if multiplier == 1.0
                    else f"second x {multiplier}"
                )
        definitions[unit_definition.getId()] = " | ".join(parts)

    used = {
        model.getParameter(index).getUnits()
        for index in range(model.getNumParameters())
        if model.getParameter(index).getUnits()
    }
    dangling = sorted(name for name in used if name not in set(definitions) | base)
    return {
        "time": clock,
        "defined": sorted(definitions),
        "parameter_unit_ids": sorted(used),
        "dangling_unit_ids": dangling,
        "all_dimensionless": used == {"dimensionless"},
    }


def curation_of(model_id: str) -> str:
    """The curation status BioModels reports, recorded rather than inferred."""
    document = json.loads(fetch(METADATA.format(id=model_id)).decode("utf-8"))
    return str(document.get("curationStatus", "UNKNOWN"))


def build(payloads: dict[str, bytes], curation: dict[str, str]) -> dict[str, object]:
    """The manifest, with every claim traceable to the file or the API."""
    return {
        "source": "BioModels, https://www.ebi.ac.uk/biomodels/",
        "licence": (
            "BioModels' Terms of Use dedicate the distributed dataset to the "
            "public domain under CC0, so redistribution in current form is "
            "permitted and these files are committed here."
        ),
        "citation": CITATION,
        "pubmed": PUBMED,
        "why_these": (
            "WP-08 asks for the control mechanisms that coordinate several "
            "organs. Guyton, Coleman and Granger 1972 is the canonical "
            "systems analysis of exactly that, and BioModels holds it as "
            "seventeen submodels, all of which parse and load. They are "
            "pinned whole rather than cherry-picked: the decomposition is "
            "the reference's own, and a control loop cut out of it would be "
            "a loop whose inputs no longer have a source."
        ),
        "clock": (
            "The seventeen disagree about what one unit of time means: "
            "volume_receptors defines time as seconds, pulmonary_oxygen as "
            "minutes, eleven reference a time unit they never define, and "
            "four define no units at all. Each submodel is reproduced on the "
            "reference's own time axis. No absolute rate from this set is "
            "citable in physical units until the clock is settled against "
            "the paper."
        ),
        "not_pinned": {
            "thermoregulation": (
                "No human thermoregulation model was found to pin. BioModels "
                "searches for thermoregulation, body temperature, heat "
                "production, fever and hypothermia return only an "
                "interleukin-21 PK/PD study in monkeys and two cellular "
                "thermal-dose models; the Physiome Model Repository returns "
                "the same monkey study. The Physiome module library carries a "
                "thermal_volume component under CC0, but its own citation "
                "file marks it unpublished with no reference to replace it. "
                "HumMod has thermoregulation, but its licence reserves "
                "modification and redistribution to the licensee, and "
                "partitioning a model is modification. Physiomodel (BSD-3) "
                "and the Pulse Physiology Engine (Apache-2.0) are both "
                "openly licensed and both carry thermoregulation, but one is "
                "acausal Modelica and the other a C++ engine, and EVA can "
                "load neither without a solver layer it has not built."
            ),
            "acid_base": (
                "No whole-body acid-base control model was found to pin. The "
                "BioModels and Physiome matches for acid-base, bicarbonate "
                "and pH regulation are epithelial transport models of the rat "
                "distal tubule and outer medullary collecting duct "
                "(Weinstein, Chang and Fujita) and a pancreatic duct "
                "secretion model -- tubule-level and not human whole-body "
                "regulation. Guyton 1972 itself has no acid-base submodel."
            ),
        },
        "submodels": {
            submodel.key: {
                "model_id": submodel.model_id,
                "title": submodel.title,
                "citation": CITATION,
                "pubmed": PUBMED,
                "curation_status": curation[submodel.key],
                "covers": submodel.covers,
                "states": list(submodel.states),
                "file": str(submodel.path).replace("\\", "/"),
                "sha256": digest(payloads[submodel.key]),
                "units": read_units(submodel.path),
            }
            for submodel in SUBMODELS
        },
    }


def write() -> int:
    """Download all seventeen, write them, and record what they are."""
    ROOT.mkdir(parents=True, exist_ok=True)
    payloads: dict[str, bytes] = {}
    curation: dict[str, str] = {}
    for submodel in SUBMODELS:
        payload = fetch(DOWNLOAD.format(id=submodel.model_id))
        if len(payload) < 1000 or b"<sbml" not in payload:
            print(
                f"{submodel.key}: refused, {len(payload)} bytes and no <sbml "
                "element -- BioModels served an error page, not a model",
                file=sys.stderr,
            )
            return 1
        submodel.path.write_bytes(payload)
        payloads[submodel.key] = payload
        curation[submodel.key] = curation_of(submodel.model_id)
        print(f"wrote {submodel.path} ({len(payload)} bytes, {curation[submodel.key]})")

    MANIFEST.write_text(
        json.dumps(build(payloads, curation), indent=2) + "\n", encoding="utf-8"
    )
    print(f"wrote {MANIFEST} ({len(SUBMODELS)} submodels)")
    return 0


def verify() -> int:
    """Every pinned file still hashes to what the manifest recorded."""
    manifest = json.loads(MANIFEST.read_text(encoding="utf-8"))
    failures = 0
    for submodel in SUBMODELS:
        recorded = manifest["submodels"][submodel.key]["sha256"]
        actual = digest(submodel.path.read_bytes())
        if recorded == actual:
            print(f"{submodel.key}: matches {actual[:12]}")
        else:
            print(f"{submodel.key}: DRIFTED {recorded[:12]} -> {actual[:12]}")
            failures += 1
    return 1 if failures else 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--write", action="store_true", help="download and pin")
    group.add_argument("--verify", action="store_true", help="check the hashes")
    arguments = parser.parse_args(argv)
    return write() if arguments.write else verify()


if __name__ == "__main__":
    sys.exit(main())
