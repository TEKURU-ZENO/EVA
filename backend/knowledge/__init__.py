"""The biological knowledge graph (WP-12).

A graph whose edges each carry where they came from and how much to trust
them, spanning the levels WP-12 names: gene, protein, complex, reaction,
pathway, cell type, tissue, organ, physiological function.

Eight of those nine are populated. **Cell type is not, and that is the
level WP-11 predicted would be missing**: resolving which cell in a tissue
expresses a transcript needs single-cell data, which WP-11 declared absent,
and no amount of pathway or bulk-tissue data substitutes for it. The gap is
declared in `backend.knowledge.ontology.UNPOPULATED_LEVELS` and the
traversal reports it rather than stepping over it.

The top of the graph is EVA itself. Organ and physiological function are
not fetched from anywhere -- they are the partitions EVA simulates and the
signals and pools they publish, carrying the evidence tier each module
already declares. That is what makes this graph answerable to the
simulation: a path from a gene ends at something EVA actually computes.
"""
