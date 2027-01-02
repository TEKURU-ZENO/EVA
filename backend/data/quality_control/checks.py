"""What is missing, what is suspect, and why each suspect thing is suspect.

Three kinds of check, and the third is the one worth reading.

1. **Missingness.** Which curated molecules have a record in each modality,
   and which tissues are sampled. Counting, nothing more.
2. **Tissue specificity.** Where each transcript is most abundant and by
   what margin over the next tissue. A margin near one means the "top"
   tissue is not meaningfully a top.
3. **Organ agreement.** Whether the tissue EVA's organ assignment predicts
   is in fact the most abundant. This is a falsifiable prediction about
   EVA's partition, checked against data EVA had no part in producing.

**Twenty-three of twenty-nine agree. The six that do not are not
reassignments.** Each is a documented limit of bulk tissue transcriptomics,
and they fall into four classes, which `CAVEATS` names:

* **Rare-cell dilution.** The cells that express the transcript are a small
  fraction of the homogenised organ. Islets are one to two percent of the
  pancreas, and the peritubular fibroblasts that make erythropoietin are
  rarer still in the cortex. `SST`, `GCK` and `EPO`.
* **Isoform invisibility.** The organ expresses a different isoform of the
  same gene from an internal promoter, and a gene-level median cannot tell
  two isoforms apart. `ACE`, whose testis transcript is a distinct germinal
  form.
* **Name against expression.** The gene is named for the organ where its
  role was first described and is expressed more broadly. `PYGL` is liver
  glycogen phosphorylase and is highest in whole blood.
* **Atlas coverage.** The organ is not sampled at all. GTEx has no
  parathyroid, so `PTH` has nowhere to be highest and its apparent top
  tissue is noise at 0.18 TPM.

None of these is a reason to move the molecule to another organ in EVA. All
four are reasons not to use a bulk median as the arbiter of where a molecule
acts, which is why this module reports them rather than resolving them.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache

from backend.data import store
from backend.data.registry.collection import COLLECTION, by_symbol, symbols

__all__ = [
    "CAVEATS",
    "Specificity",
    "coverage_gaps",
    "disagreements",
    "missingness",
    "organ_agreement",
    "tissue_specificity",
]

#: The six molecules whose most abundant tissue is not the one EVA's organ
#: assignment predicts, each with the reason. Keyed by symbol; the value is
#: the class of limitation and a sentence about this particular case.
CAVEATS: dict[str, tuple[str, str]] = {
    "SST": (
        "rare-cell dilution",
        "somatostatin comes from islet delta cells, one to two percent of the "
        "pancreas GTEx homogenises, and from the hypothalamus, which is "
        "sampled whole",
    ),
    "GCK": (
        "rare-cell dilution",
        "glucokinase acts in hepatocytes and beta cells; the beta-cell "
        "fraction is diluted in whole pancreas and the pituitary signal is "
        "genuine, so a gene-level median ranks the pituitary first",
    ),
    "EPO": (
        "rare-cell dilution",
        "adult erythropoietin comes from peritubular fibroblasts, a rare cell "
        "type in the cortex, while the liver retains the fetal source; at 9 "
        "TPM the whole comparison is near the noise floor",
    ),
    "ACE": (
        "isoform invisibility",
        "the testis expresses a distinct germinal isoform from an internal "
        "promoter, and a gene-level median cannot separate it from the "
        "somatic pulmonary form",
    ),
    "PYGL": (
        "name against expression",
        "liver glycogen phosphorylase is named for where its role was "
        "described, not where it is most abundant; whole blood is "
        "leukocyte-rich and ranks first",
    ),
    "PTH": (
        "atlas coverage",
        "GTEx samples no parathyroid, so there is no tissue for this "
        "transcript to be highest in and its apparent maximum is noise",
    ),
}


@dataclass(frozen=True)
class Specificity:
    """Where a transcript is most abundant, and by how much."""

    symbol: str
    top: str
    median: float
    runner_up: str
    runner_up_median: float

    @property
    def fold(self) -> float:
        """The top median over the next one. Infinite if the next is zero."""
        if self.runner_up_median == 0.0:
            return float("inf")
        return self.median / self.runner_up_median


def missingness() -> dict[str, int]:
    """How much of the curated collection each modality actually carries."""
    curated = symbols()
    proteins = 0
    expressed = 0
    for symbol in curated:
        try:
            store.protein(symbol)
            proteins += 1
        except KeyError:
            pass
        try:
            store.expression(symbol)
            expressed += 1
        except KeyError:
            pass
    return {
        "curated": len(curated),
        "proteomics": proteins,
        "tissues": len(store.tissues()),
        "transcriptomics": expressed,
    }


def tissue_specificity(symbol: str) -> Specificity:
    """The two most abundant tissues for one molecule."""
    ranked = sorted(
        store.expression(symbol),
        key=lambda record: (-float(record["median"]), str(record["tissue"])),
    )
    return Specificity(
        symbol=symbol,
        top=str(ranked[0]["tissue"]),
        median=float(ranked[0]["median"]),
        runner_up=str(ranked[1]["tissue"]),
        runner_up_median=float(ranked[1]["median"]),
    )


@lru_cache(maxsize=1)
def organ_agreement() -> dict[str, bool]:
    """Whether each molecule's top tissue is the one EVA's organ predicts.

    A molecule whose organ GTEx does not sample is False: the prediction
    cannot be confirmed, and calling that agreement would be generous to
    ourselves.
    """
    verdict: dict[str, bool] = {}
    for molecule in COLLECTION:
        expected = molecule.expected_tissue
        if expected is None:
            verdict[molecule.symbol] = False
            continue
        verdict[molecule.symbol] = store.top_tissue(molecule.symbol)[0] == expected
    return verdict


def disagreements() -> tuple[str, ...]:
    """The molecules whose top tissue is not the predicted one."""
    return tuple(
        symbol for symbol, agreed in sorted(organ_agreement().items()) if not agreed
    )


def coverage_gaps() -> dict[str, str]:
    """Curated organs the transcriptomic atlas does not sample.

    Distinct from missingness: re-fetching cannot fix it, because the gap is
    in the atlas and not in the download.
    """
    gaps: dict[str, str] = {}
    for molecule in COLLECTION:
        if molecule.expected_tissue is None:
            gaps[molecule.eva_organ] = (
                f"no sampled tissue corresponds to it; {molecule.symbol} "
                "therefore has no tissue in which it can be most abundant"
            )
    return gaps


def suspect(symbol: str) -> tuple[str, str] | None:
    """The documented reason a molecule disagrees, if there is one."""
    by_symbol(symbol)
    return CAVEATS.get(symbol)
