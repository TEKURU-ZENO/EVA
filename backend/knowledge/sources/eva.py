"""EVA itself as the top of the graph: organs and what they compute.

Organ and physiological function are not fetched from anywhere. They are
the partitions EVA simulates and the signals and pools those partitions
publish, which makes this the level where the knowledge graph becomes
answerable to the simulation rather than merely adjacent to it -- the thing
WP-11 could not do, because a bulk median is not a rate constant, but an
edge is not a rate constant either. An edge says "this organ computes this
quantity, and here is the module that does it and the evidence tier it
declares". That is a documented relationship, not a calibration.

Each of EVA's organ modules is one node at the organ level: the contract
they implement is literally `OrganSimulator`, so the graph takes EVA at its
word. Every signal and every pool a module publishes is one node at the
function level.

`CANONICAL_MODULE` is this project's own curation and is marked as such.
It maps the organ labels WP-11's curated collection uses onto the module
that stands for that organ, so a tissue can be joined to something EVA
computes. Where an organ is modelled by several modules -- the kidney by
five, the circulation by a dozen -- the canonical one is named here and the
rest reach the graph through their own functions.
"""

from __future__ import annotations

from functools import lru_cache

from backend.knowledge.graph import Edge, Node
from backend.knowledge.ontology import BiologicalLevel, Confidence, RelationshipType
from backend.organs.body.whole_body import whole_body_modules

__all__ = [
    "CANONICAL_MODULE",
    "SOURCE",
    "function_key",
    "organ_key",
    "organ_nodes",
    "performs_edges",
    "regulates_edges",
]

SOURCE = "EVA organ contract v2 (backend.organs)"

#: WP-11's organ labels, mapped onto the module that stands for that organ.
#: This project's own curation, recorded as `Confidence.ASSERTED`.
CANONICAL_MODULE: dict[str, str] = {
    "adipose": "adipose_tissue",
    "adrenal": "adrenal_cortex",
    "cardiovascular": "left_ventricle",
    "gut": "gut",
    "hypothalamus": "hypothalamus",
    "kidney": "kidney",
    "liver": "liver",
    "pancreas": "pancreas",
    "parathyroid": "parathyroid_gland",
    "periphery": "periphery",
    "pituitary": "anterior_pituitary",
    "respiratory": "pulmonary_gas_exchange",
}


def organ_key(module: str) -> str:
    """The graph key for one EVA module."""
    return f"organ:{module}"


def function_key(name: str) -> str:
    """The graph key for one published quantity."""
    return f"function:{name}"


@lru_cache(maxsize=1)
def _modules() -> dict[str, object]:
    built = whole_body_modules()
    missing = sorted(
        organ for organ, module in CANONICAL_MODULE.items() if module not in built
    )
    if missing:
        raise ValueError(
            f"CANONICAL_MODULE names modules EVA does not build: {missing}. "
            "The mapping is curation and must track the partition."
        )
    return dict(built)


@lru_cache(maxsize=1)
def organ_nodes() -> tuple[Node, ...]:
    """One node per EVA organ module."""
    return tuple(
        Node(
            key=organ_key(name),
            level=BiologicalLevel.ORGAN,
            label=name,
            source=SOURCE,
            identifiers={"eva_module": name},
        )
        for name in sorted(_modules())
    )


@lru_cache(maxsize=1)
def _function_names() -> dict[str, tuple[str, ...]]:
    """Every published quantity, and which modules publish it."""
    publishers: dict[str, list[str]] = {}
    for name, module in sorted(_modules().items()):
        for signal in module.provided_signals():  # type: ignore[attr-defined]
            publishers.setdefault(str(signal), []).append(name)
        for pool in module.contributed_pools():  # type: ignore[attr-defined]
            publishers.setdefault(str(pool), []).append(name)
    return {name: tuple(who) for name, who in sorted(publishers.items())}


@lru_cache(maxsize=1)
def function_nodes() -> tuple[Node, ...]:
    """One node per quantity some EVA module computes."""
    return tuple(
        Node(
            key=function_key(name),
            level=BiologicalLevel.FUNCTION,
            label=name,
            source=SOURCE,
            identifiers={"eva_quantity": name},
        )
        for name in _function_names()
    )


@lru_cache(maxsize=1)
def performs_edges() -> tuple[Edge, ...]:
    """Organ performs function, with the module and its tier as provenance.

    The confidence is `DECLARED`: EVA declares that this module computes
    this quantity, and the module's own evidence tier says how well founded
    the computation is. That tier travels in the provenance, so a caller
    reading a path can see that a function came from a REPRODUCED module
    rather than an UNVALIDATED one.
    """
    built = _modules()
    edges: list[Edge] = []
    for name, publishers in _function_names().items():
        for module in publishers:
            tier = built[module].evidence().name  # type: ignore[attr-defined]
            edges.append(
                Edge(
                    source=organ_key(module),
                    target=function_key(name),
                    relationship=RelationshipType.PERFORMS,
                    confidence=Confidence.DECLARED,
                    provenance=f"{SOURCE}: {module} publishes {name} (tier {tier})",
                )
            )
    return tuple(edges)


@lru_cache(maxsize=1)
def regulates_edges() -> tuple[Edge, ...]:
    """Organ regulates organ, wherever EVA's own coupling says it does.

    WP-12 asks for regulatory relationship types. EVA already has a
    regulatory structure and it is exact rather than inferred: when one
    module publishes a signal and another requires it, the first influences
    the second, and the coupling engine refuses to assemble at all if a
    required signal has no producer or has two. So these edges are not a
    reading of the literature -- they are the dependency graph the
    simulation is actually wired on, which is why the confidence is
    `DECLARED` and the provenance names the signal carrying the influence.

    Self-edges are dropped: a module that consumes a signal it publishes is
    describing its own internal state, not regulating anything.
    """
    built = _modules()
    producers: dict[str, list[str]] = {}
    for name, module in sorted(built.items()):
        for signal in module.provided_signals():  # type: ignore[attr-defined]
            producers.setdefault(str(signal), []).append(name)
    edges: list[Edge] = []
    for name, module in sorted(built.items()):
        for signal in sorted(str(one) for one in module.required_signals()):  # type: ignore[attr-defined]
            for upstream in producers.get(signal, []):
                if upstream == name:
                    continue
                edges.append(
                    Edge(
                        source=organ_key(upstream),
                        target=organ_key(name),
                        relationship=RelationshipType.REGULATES,
                        confidence=Confidence.DECLARED,
                        provenance=(
                            f"{SOURCE}: {upstream} publishes {signal}, which "
                            f"{name} requires"
                        ),
                    )
                )
    return tuple(edges)
