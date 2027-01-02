"""The curated collection: molecules EVA already models, and where they live.

Twenty-nine molecules. Each is the molecular correlate of something a
partition does mechanistically -- the hormone it secretes, the transporter a
flux passes through, the enzyme a rate rule is named after -- so that the
data is answerable to the simulation rather than merely next to it.

Each entry carries the organ EVA assigns the molecule to and, separately,
the GTEx tissue that organ corresponds to. They are separate fields on
purpose: EVA's "cardiovascular" is one organ and GTEx samples the atrium
and the ventricle apart, EVA's "pancreas" secretes from islets that are
one or two percent of the organ GTEx homogenises, and EVA's parathyroid has
no GTEx tissue at all. Deriving the tissue from the organ would hide all
three.

`expected_tissue` is a prediction, and a falsifiable one: if EVA assigns a
molecule to an organ, the organ's tissue should be where the transcript is
most abundant. Twenty-three of twenty-nine hold. The six that do not are
not reassignments -- each is a documented limit of bulk tissue
transcriptomics, classified in `backend.data.quality_control`.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache

__all__ = [
    "COLLECTION",
    "Molecule",
    "by_symbol",
    "organs",
    "symbols",
    "without_gtex_tissue",
]


@dataclass(frozen=True)
class Molecule:
    """One curated molecule.

    `expected_tissue` is None where GTEx does not sample the organ, which is
    a coverage gap and not a missing value.
    """

    symbol: str
    eva_organ: str
    role: str
    expected_tissue: str | None


COLLECTION: tuple[Molecule, ...] = (
    # -- pancreas: what EVA's endocrine pancreas secretes -----------------
    Molecule(
        "INS",
        "pancreas",
        "insulin; the secretion every glucose partition turns on",
        "Pancreas",
    ),
    Molecule(
        "GCG",
        "pancreas",
        "glucagon; the counter-regulatory arm EVA declares absent",
        "Pancreas",
    ),
    Molecule(
        "SST",
        "pancreas",
        "somatostatin; the third islet hormone, unmodelled",
        "Pancreas",
    ),
    # -- adipose: WP-09's organ -------------------------------------------
    Molecule(
        "LEP",
        "adipose",
        "leptin; the adipokine WP-09 declares absent",
        "Adipose_Subcutaneous",
    ),
    Molecule(
        "ADIPOQ",
        "adipose",
        "adiponectin; a second unmodelled adipokine",
        "Adipose_Subcutaneous",
    ),
    Molecule(
        "LIPE",
        "adipose",
        "hormone-sensitive lipase; the insulin-dependent clearance arm",
        "Adipose_Subcutaneous",
    ),
    Molecule(
        "PNPLA2",
        "adipose",
        "adipose triglyceride lipase; basal lipolysis",
        "Adipose_Subcutaneous",
    ),
    # -- periphery ---------------------------------------------------------
    Molecule(
        "SLC2A4",
        "periphery",
        "GLUT4; the insulin-dependent uptake V_mmax stands for",
        "Muscle_Skeletal",
    ),
    # -- liver: what EGP and glycogen are made of --------------------------
    Molecule("SLC2A2", "liver", "GLUT2; hepatic glucose sensing", "Liver"),
    Molecule(
        "GCK", "liver", "glucokinase; the hepatic and beta-cell glucose sensor", "Liver"
    ),
    Molecule("G6PC1", "liver", "glucose-6-phosphatase; the last step of EGP", "Liver"),
    Molecule("PCK1", "liver", "PEPCK; gluconeogenesis", "Liver"),
    Molecule(
        "PYGL", "liver", "liver glycogen phosphorylase; glycogen breakdown", "Liver"
    ),
    Molecule("GYS2", "liver", "liver glycogen synthase; glycogen synthesis", "Liver"),
    Molecule("AGT", "liver", "angiotensinogen; the renin cascade's substrate", "Liver"),
    Molecule(
        "CPS1",
        "liver",
        "carbamoyl phosphate synthetase; the urea cycle, unmodelled",
        "Liver",
    ),
    # -- kidney -------------------------------------------------------------
    Molecule(
        "REN",
        "kidney",
        "renin; the cascade EVA's renal partition runs on",
        "Kidney_Cortex",
    ),
    Molecule(
        "SLC5A2",
        "kidney",
        "SGLT2; the reabsorption EVA's kidney computes",
        "Kidney_Cortex",
    ),
    Molecule(
        "EPO",
        "kidney",
        "erythropoietin; the haematologic axis EVA declares absent",
        "Kidney_Cortex",
    ),
    # -- respiratory ---------------------------------------------------------
    Molecule(
        "ACE",
        "respiratory",
        "angiotensin-converting enzyme; pulmonary conversion",
        "Lung",
    ),
    Molecule(
        "SFTPC",
        "respiratory",
        "surfactant protein C; the compliance EVA's mechanics assume",
        "Lung",
    ),
    # -- cardiovascular -------------------------------------------------------
    Molecule(
        "NPPA",
        "cardiovascular",
        "atrial natriuretic peptide; unmodelled volume feedback",
        "Heart_Atrial_Appendage",
    ),
    Molecule(
        "MYH7",
        "cardiovascular",
        "beta myosin heavy chain; the contractility elastance stands for",
        "Heart_Left_Ventricle",
    ),
    # -- the endocrine axes ----------------------------------------------------
    Molecule(
        "CYP11B2",
        "adrenal",
        "aldosterone synthase; the mineralocorticoid EVA's renal axis reads",
        "Adrenal_Gland",
    ),
    Molecule(
        "POMC",
        "pituitary",
        "proopiomelanocortin; ACTH, the HPA axis's middle step",
        "Pituitary",
    ),
    Molecule("GH1", "pituitary", "growth hormone; WP-05's third axis", "Pituitary"),
    Molecule(
        "PTH", "parathyroid", "parathyroid hormone; the calcium axis's controller", None
    ),
    Molecule(
        "AVP",
        "hypothalamus",
        "vasopressin; the water balance EVA's body fluids assume",
        "Brain_Hypothalamus",
    ),
    # -- gastrointestinal -------------------------------------------------------
    Molecule(
        "SLC5A1",
        "gut",
        "SGLT1; the intestinal absorption k_abs stands for",
        "Small_Intestine_Terminal_Ileum",
    ),
)


@lru_cache(maxsize=1)
def _index() -> dict[str, Molecule]:
    return {molecule.symbol: molecule for molecule in COLLECTION}


def symbols() -> tuple[str, ...]:
    """Every curated symbol, in the collection's order."""
    return tuple(molecule.symbol for molecule in COLLECTION)


def by_symbol(symbol: str) -> Molecule:
    """One molecule, refused by name if it is not curated."""
    index = _index()
    if symbol not in index:
        raise KeyError(f"{symbol!r} is not in the curated collection")
    return index[symbol]


def organs() -> tuple[str, ...]:
    """Every EVA organ the collection touches."""
    return tuple(sorted({molecule.eva_organ for molecule in COLLECTION}))


def without_gtex_tissue() -> tuple[str, ...]:
    """Molecules whose organ GTEx does not sample.

    A coverage gap, not a missing value: no amount of re-fetching produces a
    parathyroid, and a pipeline that treated this as missingness would
    report a gap in the data where the gap is in the atlas.
    """
    return tuple(
        molecule.symbol for molecule in COLLECTION if molecule.expected_tissue is None
    )
