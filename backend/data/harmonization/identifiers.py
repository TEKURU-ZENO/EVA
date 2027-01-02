"""Joining the two modalities, and the reason the obvious join fails.

Both sources name a gene with an Ensembl accession and a version suffix:
`ENSG00000174697.5` in one and `ENSG00000174697.6` in the other. The
accession is the gene; the suffix is the release the annotation came from.

**Joining on the full identifier matches nine of twenty-nine. Joining on the
accession matches all twenty-nine.** That is measured by `agreement`, not
asserted here, and it is the whole reason this subpackage exists. The
failure is silent in both directions: UniProt simply has no row to join, and
GTEx's expression endpoint answers an unknown version with zero rows and an
HTTP 200 rather than an error, so a pipeline that got this wrong would
report most of its genes as unexpressed rather than as unmatched.

So the rule, applied by `join_on_gene` and enforced by the tests: **join on
the unversioned accession; keep each source's versioned identifier as
provenance.** Dropping the suffix entirely would be the opposite mistake --
it is what tells you which annotation release a number was computed against.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache

from backend.data import store
from backend.data.registry.collection import symbols

__all__ = [
    "Crosswalk",
    "agreement",
    "crosswalk",
    "join_on_gene",
    "unversioned",
]


def unversioned(accession: str) -> str:
    """An Ensembl accession without its release suffix."""
    return accession.split(".", 1)[0]


@dataclass(frozen=True)
class Crosswalk:
    """One molecule's identifiers in both modalities."""

    symbol: str
    uniprot_accession: str
    gene: str
    uniprot_versioned: tuple[str, ...]
    gtex_versioned: str

    @property
    def versions_agree(self) -> bool:
        """Whether the two sources carry the same annotation release."""
        return self.gtex_versioned in self.uniprot_versioned


@lru_cache(maxsize=1)
def crosswalk() -> tuple[Crosswalk, ...]:
    """Every curated molecule, in both modalities, joined on the accession."""
    built: list[Crosswalk] = []
    for symbol in symbols():
        entry = store.protein(symbol)
        uniprot_versioned = tuple(entry["ensembl_genes"])
        gtex_versioned = str(store.expression(symbol)[0]["gencode_id"])
        genes = {unversioned(one) for one in uniprot_versioned}
        gene = unversioned(gtex_versioned)
        if gene not in genes:
            raise ValueError(
                f"{symbol}: GTEx calls it {gene} and UniProt calls it "
                f"{sorted(genes)}. These are different genes, not different "
                "releases of one, so no suffix rule reconciles them."
            )
        built.append(
            Crosswalk(
                symbol=symbol,
                uniprot_accession=str(entry["accession"]),
                gene=gene,
                uniprot_versioned=uniprot_versioned,
                gtex_versioned=gtex_versioned,
            )
        )
    return tuple(built)


def join_on_gene(symbol: str) -> Crosswalk:
    """One molecule's crosswalk."""
    for entry in crosswalk():
        if entry.symbol == symbol:
            return entry
    raise KeyError(f"{symbol!r} is not in the crosswalk")


def agreement() -> dict[str, int]:
    """How far the two sources agree, with and without the release suffix.

    The measurement behind this subpackage's reason to exist. `versioned` is
    what a pipeline gets if it joins on the identifier as given;
    `unversioned` is what it gets if it joins on the accession.
    """
    entries = crosswalk()
    return {
        "molecules": len(entries),
        "unversioned": sum(
            1
            for entry in entries
            if entry.gene in {unversioned(one) for one in entry.uniprot_versioned}
        ),
        "versioned": sum(1 for entry in entries if entry.versions_agree),
    }
