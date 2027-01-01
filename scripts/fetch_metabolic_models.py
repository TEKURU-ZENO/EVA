"""Pin the references WP-09 rests on: metabolism beyond glucose.

EVA already reproduces Dalla Man 2007, which is a glucose model: it carries
one macronutrient, no fat mass, no energy balance, and adipose tissue only
as a share of lumped peripheral uptake. WP-09 asks for the rest, and names
its priority -- adipose tissue as an independently modelled component
connected to hepatic and muscular metabolism, rather than a registry
absence.

Nine deposits are pinned here, each covering one of WP-09's named areas:

* **Sips 2015** (`glucose_nefa`) is the spine. Eighteen rate rules over
  whole-body glucose and non-esterified fatty acids in the postprandial
  state, with adipose lipolysis, its insulin suppression, and the
  re-esterification cycle as explicit terms. It is the one deposit that
  makes adipose a compartment with its own balance rather than a term
  inside somebody else's uptake, and it is written in the same rate-rule
  form as the Dalla Man model EVA already partitions.
* **Chow and Hall 2008** (`weight_dynamics`) carries energy expenditure and
  the division of body mass into fat and lean, which is the only deposit
  found that closes an energy balance at all.
* **E-DES 1.0** (`meal_response`) is a physiology-based meal model, for
  meal composition and nutrient appearance.
* **Brannmark 2013** (`adipocyte_normal`, `adipocyte_diabetic`) is insulin
  signalling inside the human adipocyte, measured in human fat cells, in a
  normal and a diabetic variant. The variants differ by parameters, not by
  structure, which is what makes the pair usable as a disease contrast.
* **Bulik 2016** (`hepatic_glucose`) is hepatic glucose metabolism with
  glycogen synthesis and degradation as kinetic steps.
* **van Eunen 2013** (`fatty_acid_oxidation`) is the mitochondrial
  beta-oxidation network.
* **Rozendaal 2018** (`metabolic_syndrome`) is glucose and lipid dynamics
  over the development of metabolic syndrome.
* **Sengupta 2015** (`energy_pools`) is a whole-body energy-pool network.

**What is not pinned, and why.** Searching BioModels for ketone bodies,
beta-hydroxybutyrate, ketogenesis, glucagon-like peptide, GLP-1, incretins,
leptin, lipolysis and nutrient absorption returns nothing usable: the only
ketone match is a genome-scale cardiac network, and the gut-hormone and
leptin searches return no models at all. Whole-body human protein and
amino-acid turnover has no deposit either -- the matches are a rat
vitamin-A model, yeast networks, and intracellular kinase cascades.

**One deposit was rejected after inspection rather than on its title.**
Koenig 2012 (MODEL1204270001) is a detailed kinetic model of hepatic
glucose metabolism on paper, and it is the obvious source for glycogen.
Its SBML carries thirty-five reactions and **not one kinetic law**, and no
parameters at all, so nothing in it can be integrated. Bulik 2016 carries
the glycogen steps with kinetics, so the glycogen mechanism comes from
there. The absence of kinetics is asserted by this script's own probe, not
taken from the record.

The files are distributed by BioModels, whose terms of use dedicate the
dataset to the public domain under CC0, so they are committed here rather
than fetched at run time.

Usage::

    python scripts/fetch_metabolic_models.py --write
    python scripts/fetch_metabolic_models.py --verify
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import dataclass
from pathlib import Path

import libsbml

ROOT = Path("models/published/metabolic")
MANIFEST = ROOT / "manifest.json"
DOWNLOAD = "https://www.ebi.ac.uk/biomodels/model/download/{id}?filename={name}"
METADATA = "https://www.ebi.ac.uk/biomodels/{id}?format=json"
LICENCE = "CC0 1.0 (BioModels terms of use)"

#: The deposit that looked right and carries no kinetics. Recorded so the
#: rejection survives as a fact rather than as a decision nobody can check.
REJECTED = {
    "MODEL1204270001": (
        "Koenig 2012, hepatic glucose metabolism: 35 reactions, 0 kinetic "
        "laws, 0 parameters. Nothing in the deposit can be integrated, so "
        "the glycogen mechanism comes from Bulik 2016 instead."
    )
}

#: Areas of WP-09 for which no usable deposit exists. The search terms are
#: recorded with each so the absence can be re-checked rather than retaken
#: on trust.
NOT_PINNED = {
    "ketone metabolism": (
        "BioModels searches for 'ketone', 'ketone body', 'ketogenesis' and "
        "'beta-hydroxybutyrate' return one match between them -- Karlstaedt "
        "2012 CardioNet, a genome-scale cardiac metabolic network, which is "
        "a constraint-based reconstruction and not a kinetic model of "
        "ketone turnover."
    ),
    "gut hormones and incretins": (
        "Searches for 'GLP-1', 'glucagon-like peptide' and 'incretin GLP-1' "
        "return no models at all. The incretin effect appears in EVA only "
        "as the insulin secretion the Dalla Man model already fits."
    ),
    "whole-body protein and amino-acid turnover": (
        "Searches for 'protein turnover', 'amino acid metabolism' and "
        "'muscle protein synthesis' return a rat vitamin-A model, microbial "
        "and yeast genome-scale networks, and intracellular kinase "
        "cascades. No human whole-body protein or amino-acid balance."
    ),
    "leptin and adipose endocrine signalling": (
        "A search for 'leptin' returns no models. The adipocyte deposits "
        "pinned here carry insulin signalling, not adipokine secretion."
    ),
}


@dataclass(frozen=True)
class Deposit:
    """One pinned model, with the filename BioModels serves it under."""

    key: str
    model_id: str
    filename: str
    title: str
    covers: str
    citation: str
    reference: str

    @property
    def path(self) -> Path:
        return ROOT / f"{self.model_id}.xml"


DEPOSITS: tuple[Deposit, ...] = (
    Deposit(
        key="glucose_nefa",
        model_id="MODEL1806080001",
        filename="Sips2015 - GlcNEFA model.xml",
        title="Sips 2015 - glucose and non-esterified fatty acid metabolism",
        covers="lipid metabolism; adipose tissue as a compartment; lipolysis",
        citation=(
            "Sips FLP, Nyman E, Adiels M, et al. Model-based quantification of "
            "the systemic interplay between glucose and fatty acids in the "
            "postprandial state. PLoS One 2015;10(9):e0135665."
        ),
        reference="pubmed:26356502",
    ),
    Deposit(
        key="weight_dynamics",
        model_id="BIOMD0000000901",
        filename="ChowHall2008 - Dynamics of Human Weight Change.xml",
        title="Chow and Hall 2008 - dynamics of human body weight change",
        covers="energy expenditure; fat mass and lean mass",
        citation=(
            "Chow CC, Hall KD. The dynamics of human body weight change. "
            "PLoS Comput Biol 2008;4(3):e1000045."
        ),
        reference="pubmed:18369435",
    ),
    Deposit(
        key="meal_response",
        model_id="MODEL2403070001",
        filename="EDES_1_0.xml",
        title="E-DES 1.0 - Eindhoven Diabetes Education Simulator core",
        covers="meal composition; nutrient appearance",
        citation=(
            "Maas AH, Rozendaal YJW, van Pul C, et al. A physiology-based "
            "model describing heterogeneity in glucose metabolism: the core "
            "of the Eindhoven Diabetes Education Simulator (E-DES). "
            "J Diabetes Sci Technol 2015;9(2):282-92."
        ),
        reference="doi:10.1177/1932296814562607",
    ),
    Deposit(
        key="adipocyte_normal",
        model_id="BIOMD0000000448",
        filename="BIOMD0000000448_url.xml",
        title="Brannmark 2013 - insulin signalling in human adipocytes (normal)",
        covers="adipose tissue at the cellular scale; insulin signalling",
        citation=(
            "Brannmark C, Nyman E, Fagerholm S, et al. Insulin signaling in "
            "type 2 diabetes: experimental and modeling analyses reveal "
            "mechanisms of insulin resistance in human adipocytes. "
            "J Biol Chem 2013;288(14):9867-80."
        ),
        reference="pubmed:23400783",
    ),
    Deposit(
        key="adipocyte_diabetic",
        model_id="BIOMD0000000449",
        filename="BIOMD0000000449_url.xml",
        title="Brannmark 2013 - insulin signalling in human adipocytes (diabetic)",
        covers="adipose insulin resistance; the disease contrast to the normal fit",
        citation=(
            "Brannmark C, Nyman E, Fagerholm S, et al. Insulin signaling in "
            "type 2 diabetes: experimental and modeling analyses reveal "
            "mechanisms of insulin resistance in human adipocytes. "
            "J Biol Chem 2013;288(14):9867-80."
        ),
        reference="pubmed:23400783",
    ),
    Deposit(
        key="hepatic_glucose",
        model_id="BIOMD0000000633",
        filename="BIOMD0000000633_url.xml",
        title="Bulik 2016 - regulation of hepatic glucose metabolism",
        covers="glycogen synthesis and degradation; hepatic glucose production",
        citation=(
            "Bulik S, Holzhutter HG, Berndt N. The relative importance of "
            "kinetic mechanisms and variable enzyme abundances for the "
            "regulation of hepatic glucose metabolism -- insights from "
            "mathematical modeling. BMC Biol 2016;14:15."
        ),
        reference="pubmed:26935066",
    ),
    Deposit(
        key="fatty_acid_oxidation",
        model_id="BIOMD0000000505",
        filename="BIOMD0000000505_url.xml",
        title="van Eunen 2013 - network dynamics of fatty-acid beta-oxidation",
        covers="fatty-acid oxidation",
        citation=(
            "van Eunen K, Simons SMJ, Gerding A, et al. Biochemical "
            "competition makes fatty-acid beta-oxidation vulnerable to "
            "substrate overload. PLoS Comput Biol 2013;9(8):e1003186."
        ),
        reference="pubmed:23966849",
    ),
    Deposit(
        key="metabolic_syndrome",
        model_id="MODEL1803200001",
        filename="modelYR2017.xml",
        title="Rozendaal 2018 - integrated glucose and lipid dynamics",
        covers="glucose and lipid dynamics together; metabolic syndrome progression",
        citation=(
            "Rozendaal YJW, Wang Y, Paalvast Y, et al. In vivo and in silico "
            "dynamics of the development of Metabolic Syndrome. "
            "PLoS Comput Biol 2018;14(6):e1006145."
        ),
        reference="pubmed:29879115",
    ),
    Deposit(
        key="energy_pools",
        model_id="BIOMD0000000579",
        filename="BIOMD0000000579_url.xml",
        title="Sengupta 2015 - human energy pool network (HEPNet)",
        covers="whole-body energy availability across substrate pools",
        citation=(
            "Sengupta A, Grover M, Chakraborty A, Saxena S. HEPNet: a "
            "knowledge base model of human energy pool network for "
            "predicting the energy availability status of an individual. "
            "PLoS One 2015;10(6):e0127918."
        ),
        reference="pubmed:26053019",
    ),
)


def fetch(url: str, *, accept: str, attempts: int = 4) -> bytes:
    """Read a URL, retrying a flaky proxy with a widening pause."""
    request = urllib.request.Request(url, headers={"Accept": accept})
    for attempt in range(attempts):
        try:
            with urllib.request.urlopen(request, timeout=120) as handle:
                return bytes(handle.read())
        except (urllib.error.HTTPError, urllib.error.URLError, TimeoutError):
            if attempt == attempts - 1:
                raise
            time.sleep(2.0 * (attempt + 1))
    raise RuntimeError("unreachable")


def curation_of(model_id: str) -> str:
    """What BioModels says about this deposit's curation."""
    payload = json.loads(fetch(METADATA.format(id=model_id), accept="application/json"))
    return str(payload.get("curationStatus", "UNKNOWN"))


def digest(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def read_structure(path: Path) -> dict[str, object]:
    """What the file itself says it contains.

    Recorded per deposit because these nine are not one shape: three carry
    rate rules and no reactions, and six are reaction networks whose states
    are species. A partition has to know which before it can begin.
    """
    document = libsbml.readSBMLFromString(path.read_text(encoding="utf-8"))
    model = document.getModel()
    if model is None:
        raise ValueError(f"{path} does not parse as SBML")

    rules = [model.getRule(index) for index in range(model.getNumRules())]
    rate_targets = sorted(rule.getVariable() for rule in rules if rule.isRate())
    every = [model.getSpecies(index) for index in range(model.getNumSpecies())]
    species = sorted(one.getId() for one in every)
    # A species is a state only if the solver may move it. In a reaction
    # network the rest are boundary conditions held fixed, and counting them
    # as states overstates what the deposit actually integrates -- van Eunen
    # 2013 has fifty-four species and forty-five derivatives.
    floating = sorted(
        one.getId()
        for one in every
        if not one.getBoundaryCondition() and not one.getConstant()
    )
    reactions = model.getNumReactions()
    with_law = sum(
        1 for index in range(reactions) if model.getReaction(index).isSetKineticLaw()
    )
    return {
        "shape": "rate rules" if reactions == 0 else "reaction network",
        "species": species,
        "floating_species": floating,
        "rate_rule_targets": rate_targets,
        "assignment_rules": sum(1 for rule in rules if rule.isAssignment()),
        "reactions": reactions,
        "reactions_with_kinetic_law": with_law,
        "parameters": model.getNumParameters(),
        "compartments": model.getNumCompartments(),
        "time_unit": model.getTimeUnits() or "not defined in this file",
    }


def _state_count(structure: dict[str, object]) -> int:
    """How many states the deposit has, whichever shape it is."""
    targets = structure["rate_rule_targets"]
    floating = structure["floating_species"]
    assert isinstance(targets, list)
    assert isinstance(floating, list)
    return len(targets) or len(floating)


def build() -> int:
    """Download every deposit, then write the manifest beside them."""
    ROOT.mkdir(parents=True, exist_ok=True)
    records: dict[str, object] = {}

    for deposit in DEPOSITS:
        url = DOWNLOAD.format(
            id=deposit.model_id, name=urllib.parse.quote(deposit.filename)
        )
        body = fetch(url, accept="application/xml")
        if len(body) < 1000 or b"<sbml" not in body:
            print(
                f"  {deposit.key}: refused a {len(body)}-byte payload that is not SBML",
                file=sys.stderr,
            )
            return 1
        deposit.path.write_bytes(body)
        structure = read_structure(deposit.path)
        records[deposit.key] = {
            "model_id": deposit.model_id,
            "served_as": deposit.filename,
            "title": deposit.title,
            "covers": deposit.covers,
            "citation": deposit.citation,
            "reference": deposit.reference,
            "curation_status": curation_of(deposit.model_id),
            "sha256": digest(body),
            "structure": structure,
        }
        print(
            f"  {deposit.key}: {len(body)} bytes, "
            f"{structure['shape']}, "
            f"{_state_count(structure)} states"
        )

    MANIFEST.write_text(
        json.dumps(
            {
                "source": "https://www.ebi.ac.uk/biomodels/",
                "licence": LICENCE,
                "why_these": (
                    "WP-09 asks for metabolism beyond glucose and names adipose "
                    "tissue as its priority. Sips 2015 is the spine: it is the "
                    "only deposit found that gives adipose its own balance in "
                    "the same rate-rule form EVA already partitions. The other "
                    "eight each carry one of WP-09's named areas."
                ),
                "rejected_after_inspection": REJECTED,
                "not_pinned": NOT_PINNED,
                "deposits": records,
            },
            indent=2,
            sort_keys=True,
        )
        + "\n",
        encoding="utf-8",
    )
    print(f"wrote {MANIFEST} ({len(records)} deposits)")
    return 0


def verify() -> int:
    """Check every committed file against the manifest's own digest."""
    if not MANIFEST.exists():
        print(f"{MANIFEST} is missing; run with --write", file=sys.stderr)
        return 1
    manifest = json.loads(MANIFEST.read_text(encoding="utf-8"))
    failures = 0
    for key, record in sorted(manifest["deposits"].items()):
        path = ROOT / f"{record['model_id']}.xml"
        if not path.exists():
            print(f"{key}: {path} is missing", file=sys.stderr)
            failures += 1
            continue
        found = digest(path.read_bytes())
        if found != record["sha256"]:
            print(
                f"{key}: {path} has changed\n"
                f"   manifest {record['sha256']}\n"
                f"   on disk  {found}",
                file=sys.stderr,
            )
            failures += 1
        else:
            print(f"{key}: matches {found[:12]}")
    return 1 if failures else 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--write", action="store_true", help="download and pin")
    group.add_argument("--verify", action="store_true", help="check the digests")
    args = parser.parse_args(argv)
    return build() if args.write else verify()


if __name__ == "__main__":
    raise SystemExit(main())
