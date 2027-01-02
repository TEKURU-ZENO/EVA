"""The graph's vocabulary: what a node can be and how nodes may relate.

Kept apart from the graph itself so that the ontology can be read, exported
and checked without building anything.
"""

from __future__ import annotations

from enum import Enum

__all__ = [
    "ADDITIONAL_LEVELS",
    "LEVEL_ORDER",
    "POPULATED_LEVELS",
    "UNPOPULATED_LEVELS",
    "BiologicalLevel",
    "Confidence",
    "RelationshipType",
    "level_distance",
]


class BiologicalLevel(str, Enum):
    """A node's level. The first nine are WP-12's hierarchy, in order."""

    GENE = "gene"
    PROTEIN = "protein"
    COMPLEX = "protein_complex"
    REACTION = "biochemical_reaction"
    PATHWAY = "pathway"
    CELL_TYPE = "cell_type"
    TISSUE = "tissue"
    ORGAN = "organ"
    FUNCTION = "physiological_function"
    # WP-12's additional entities.
    VARIANT = "genetic_variant"
    METABOLITE = "metabolite"
    DISEASE = "disease"
    DRUG = "drug"
    RECEPTOR = "receptor"
    PROCESS = "biological_process"
    EVIDENCE = "experimental_evidence"


#: WP-12's hierarchy, bottom to top. Used to say whether a path crosses
#: levels and how many it crosses, which is what the acceptance criterion
#: means by "across multiple biological levels".
LEVEL_ORDER: tuple[BiologicalLevel, ...] = (
    BiologicalLevel.GENE,
    BiologicalLevel.PROTEIN,
    BiologicalLevel.COMPLEX,
    BiologicalLevel.REACTION,
    BiologicalLevel.PATHWAY,
    BiologicalLevel.CELL_TYPE,
    BiologicalLevel.TISSUE,
    BiologicalLevel.ORGAN,
    BiologicalLevel.FUNCTION,
)

#: The entities WP-12 lists beside the hierarchy.
ADDITIONAL_LEVELS: tuple[BiologicalLevel, ...] = (
    BiologicalLevel.VARIANT,
    BiologicalLevel.METABOLITE,
    BiologicalLevel.DISEASE,
    BiologicalLevel.DRUG,
    BiologicalLevel.RECEPTOR,
    BiologicalLevel.PROCESS,
    BiologicalLevel.EVIDENCE,
)

#: Levels the graph declares and does not populate, with the reason.
#:
#: Cell type is the structural one: it is the level between pathway and
#: tissue, and filling it needs single-cell data. WP-11 declared that
#: modality absent and predicted this consequence -- three of its six
#: organ-assignment disagreements were rare-cell dilution, which is the
#: same gap seen from below. Bulk tissue medians cannot be disaggregated
#: into cell types after the fact.
UNPOPULATED_LEVELS: dict[BiologicalLevel, str] = {
    BiologicalLevel.CELL_TYPE: (
        "needs single-cell data (CELLxGENE), which WP-11 declared absent; a "
        "bulk tissue median cannot be disaggregated into cell types after "
        "the fact, and the rare-cell dilution behind three of WP-11's six "
        "organ-assignment disagreements is this same gap seen from below"
    ),
    BiologicalLevel.VARIANT: (
        "needs genomics (gnomAD, Ensembl variation), which WP-11 declared absent"
    ),
    BiologicalLevel.DRUG: (
        "EVA has a pharmacology package, but nothing in it is keyed to a "
        "drug identifier a graph could resolve against ChEMBL or DrugBank"
    ),
    BiologicalLevel.METABOLITE: (
        "reachable, but not reached: the small molecules in a reaction are "
        "its participants, and expanding participants for every reaction "
        "would multiply the fetch by an order of magnitude. The route is "
        "Reactome's participant endpoints onto ChEBI identifiers"
    ),
    BiologicalLevel.DISEASE: (
        "Reactome marks an event disease-related with a boolean, which names "
        "no disease; the flag is carried on the reaction and pathway nodes "
        "instead, where it is honest, and no disease node is invented from it"
    ),
    BiologicalLevel.RECEPTOR: (
        "the curated collection is ligands, transporters and enzymes; the "
        "receptors they act on are not in it, so a receptor node would have "
        "nothing in this graph to attach to"
    ),
}

#: The levels this graph does populate. Ten of sixteen, and eight of the
#: nine in WP-12's hierarchy.
POPULATED_LEVELS: tuple[BiologicalLevel, ...] = tuple(
    level for level in BiologicalLevel if level not in UNPOPULATED_LEVELS
)


class RelationshipType(str, Enum):
    """How two nodes may relate. Direction is source to target."""

    ENCODES = "encodes"
    PART_OF = "part_of"
    PARTICIPATES_IN = "participates_in"
    EXPRESSED_IN = "expressed_in"
    PERFORMS = "performs"
    REGULATES = "regulates"
    INHIBITS = "inhibits"
    ACTIVATES = "activates"
    ANNOTATED_WITH = "annotated_with"
    SUPPORTED_BY = "supported_by"
    IMPLICATED_IN = "implicated_in"


class Confidence(str, Enum):
    """How much to trust one edge, and on what grounds.

    Not a number. A curated Reactome assertion and a measured GTEx median
    are both trustworthy and are not commensurable, so collapsing them onto
    one scale would invent a precision neither has. The acceptance
    criterion asks for the confidence of each relationship; this is it,
    stated as the kind of warrant the edge rests on.
    """

    #: A human curator asserted it, and Reactome records the literature.
    CURATED = "curated"
    #: Electronically inferred from another species by orthology.
    INFERRED = "inferred"
    #: Measured, with a number behind it (a GTEx median).
    MEASURED = "measured"
    #: EVA's own structure: what a module declares it computes.
    DECLARED = "declared"
    #: Asserted by this project's own curation, with a reason recorded.
    ASSERTED = "asserted"


def level_distance(one: BiologicalLevel, other: BiologicalLevel) -> int:
    """How many of WP-12's levels separate two nodes.

    Refuses a level outside the hierarchy: the additional entities hang off
    it rather than sitting in it, so a distance would be meaningless.
    """
    if one not in LEVEL_ORDER or other not in LEVEL_ORDER:
        raise ValueError(
            f"{one.value} and {other.value}: distance is defined only within "
            "WP-12's hierarchy, and at least one of these hangs off it"
        )
    return abs(LEVEL_ORDER.index(one) - LEVEL_ORDER.index(other))
