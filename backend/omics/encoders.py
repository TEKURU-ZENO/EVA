"""The six modality encoders WP-13 asks for, and which of them exist.

WP-13 names six: genomic, transcriptomic, proteomic, metabolomic,
epigenomic, single-cell. **One of them has data in this repository.** The
other five are declared here rather than written as classes that encode
nothing, because an encoder with no data to encode is a name, and a table
of six names would report coverage this project does not have.

Each absence records what is actually missing. That distinction matters:
the proteomic modality is not missing because no proteomic file was
fetched -- WP-11 fetched twenty-nine reviewed UniProt entries -- but
because what UniProt carries for them is sequence, length and mass, and an
abundance encoder needs abundance. Saying "no proteomics" would be wrong;
saying "no protein abundance" is the fact.
"""

from __future__ import annotations

from dataclasses import dataclass

__all__ = ["ENCODERS", "Encoder", "built", "missing"]


@dataclass(frozen=True)
class Encoder:
    """One of WP-13's modalities, and what stands behind it here."""

    modality: str
    purpose: str
    implemented: bool
    #: For an absent one, what is missing. For a built one, what it is.
    standing: str


ENCODERS: tuple[Encoder, ...] = (
    Encoder(
        modality="genomic",
        purpose="variant and genomic feature representation",
        implemented=False,
        standing=(
            "No variant data. GTEx's individual genotypes are controlled "
            "access under dbGaP phs000424 and are not redistributable; the "
            "open-access tier this project uses carries tissue medians "
            "only, which have no per-individual genotype behind them. A "
            "variant encoder would need data this repository cannot hold."
        ),
    ),
    Encoder(
        modality="transcriptomic",
        purpose="expression representation",
        implemented=True,
        standing=(
            "Built: the gene and tissue latent factors of "
            "backend.omics.factorization, fitted on a 230-gene by "
            "54-tissue matrix of GTEx v10 medians. Benchmarked against "
            "four simple baselines on held-out entries."
        ),
    ),
    Encoder(
        modality="proteomic",
        purpose="protein abundance and interaction representation",
        implemented=False,
        standing=(
            "No protein abundance. WP-11 holds twenty-nine reviewed "
            "UniProt entries, but what UniProt carries for them is "
            "sequence, length and mass -- not how much of each protein a "
            "tissue contains. The interaction half of this modality does "
            "exist, as WP-12's Reactome graph, and is fused into the "
            "transcriptomic model as a pathway co-membership prior."
        ),
    ),
    Encoder(
        modality="metabolomic",
        purpose="metabolic state representation",
        implemented=False,
        standing=(
            "No measured metabolite concentrations. EVA simulates "
            "metabolite dynamics -- glucose, insulin, free fatty acids -- "
            "from published ODE models, but a simulated trajectory is the "
            "model's own output and training an encoder on it would learn "
            "the model, not the biology."
        ),
    ),
    Encoder(
        modality="epigenomic",
        purpose="regulatory-state representation",
        implemented=False,
        standing=(
            "No methylation, accessibility or histone-mark data. Nothing "
            "in the data layer carries a regulatory state; the nearest "
            "thing held is pathway membership, which is annotation rather "
            "than measurement."
        ),
    ),
    Encoder(
        modality="single_cell",
        purpose="cell-specific molecular states",
        implemented=False,
        standing=(
            "No single-cell data. The expression held is bulk tissue "
            "median TPM, in which a rare cell type's signal is diluted by "
            "every other cell in the sample -- the limit WP-11 measured "
            "directly, where somatostatin and erythropoietin fail to mark "
            "the organs that secrete them."
        ),
    ),
)


def built() -> tuple[Encoder, ...]:
    """The modalities with data and a model behind them."""
    return tuple(one for one in ENCODERS if one.implemented)


def missing() -> tuple[Encoder, ...]:
    """The modalities declared absent, each with what is missing."""
    return tuple(one for one in ENCODERS if not one.implemented)
