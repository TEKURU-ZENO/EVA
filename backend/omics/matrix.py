"""The expression matrix, the pathway graph, and the tissue families.

Everything here reads committed files whose digests are checked first, as
the rest of the data layer does, so a benchmark result is reproducible from
the repository alone.

Expression is returned as **log2(TPM + 1)**. Raw TPM spans five orders of
magnitude -- 0 to 29858 in this matrix -- and a squared error on that scale
is a measure of how well a model predicts the few largest values and
nothing else. The log scale is what makes an RMSE over all genes mean
something, and it is the scale expression is conventionally modelled on.
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from functools import lru_cache

import numpy as np
from numpy.typing import NDArray

from backend.data.provenance.manifest import source, verify

__all__ = [
    "ExpressionMatrix",
    "load_matrix",
    "pathway_graph",
    "tissue_families",
]


@dataclass(frozen=True)
class ExpressionMatrix:
    """Genes by tissues, on the log scale, with what it came from."""

    genes: tuple[str, ...]
    tissues: tuple[str, ...]
    log_expression: NDArray[np.float64]
    dataset: str
    unit: str

    @property
    def shape(self) -> tuple[int, int]:
        return (len(self.genes), len(self.tissues))


@lru_cache(maxsize=1)
def load_matrix() -> ExpressionMatrix:
    """The committed gene-by-tissue matrix, digest checked."""
    verify("gtex_pathway_gene_matrix")
    stored = json.loads(
        source("gtex_pathway_gene_matrix").file.read_text(encoding="utf-8")
    )
    raw = np.array(
        [
            [np.nan if one is None else float(one) for one in row]
            for row in stored["median_tpm"]
        ],
        dtype=float,
    )
    if np.isnan(raw).any():
        raise ValueError(
            f"{int(np.isnan(raw).sum())} entries are missing from the "
            "committed matrix; the benchmark masks entries itself and "
            "assumes a complete matrix underneath"
        )
    return ExpressionMatrix(
        genes=tuple(stored["genes"]),
        tissues=tuple(stored["tissues"]),
        log_expression=np.log2(raw + 1.0),
        dataset=str(stored["dataset"]),
        unit=str(stored["unit"]),
    )


@lru_cache(maxsize=1)
def pathway_graph() -> NDArray[np.float64]:
    """Genes adjacent when they share at least one Reactome pathway.

    The second modality. Symmetric, no self-edges, unweighted: sharing two
    pathways rather than one is not evidence of twice the relationship, and
    weighting it that way would be a modelling choice dressed as data.
    """
    verify("reactome_pathway_genes")
    membership = json.loads(
        source("reactome_pathway_genes").file.read_text(encoding="utf-8")
    )
    genes = load_matrix().genes
    index = {gene: at for at, gene in enumerate(genes)}
    by_pathway: dict[str, list[int]] = {}
    for gene, pathways in membership.items():
        if gene not in index:
            continue
        for pathway in pathways:
            by_pathway.setdefault(pathway, []).append(index[gene])
    adjacency = np.zeros((len(genes), len(genes)), dtype=float)
    for members in by_pathway.values():
        for one in members:
            for other in members:
                if one != other:
                    adjacency[one, other] = 1.0
    return adjacency


def tissue_families() -> tuple[str, ...]:
    """Each tissue's family, taken from the first part of its GTEx name.

    `Brain_Cortex` and `Brain_Hypothalamus` are both `Brain`. GTEx's own
    naming carries the grouping, so this invents nothing: thirteen brain
    regions, three arteries, three oesophageal sites, and so on.
    """
    return tuple(tissue.split("_")[0] for tissue in load_matrix().tissues)
