# The biological knowledge graph

WP-12 asked for a graph spanning nine biological levels, from gene to
physiological function, with evidence-aware edges, entity resolution,
regulatory relationship types, provenance and versioned snapshots.

Its acceptance criterion: **a query can follow documented molecular
relationships across multiple biological levels and return the source and
confidence of each relationship.**

## What was built

```
backend/knowledge/
├── ontology.py       the levels, the relationship types, the warrants
├── graph.py          nodes, evidence-aware edges, resolution, traversal
├── build.py          assembly from committed files and EVA's partition
├── export.py         portable JSON, Cypher, versioned snapshots
└── sources/
    ├── reactome.py   complexes, reactions, pathways, GO, the literature
    └── eva.py        EVA's own organs, functions and coupling
```

**1421 nodes, 2768 edges**, over ten of WP-12's sixteen entity levels and
eight of the nine in its hierarchy.

| level | nodes | | level | nodes |
|---|---|---|---|---|
| experimental evidence | 449 | | organ | 67 |
| biochemical reaction | 306 | | tissue | 54 |
| protein complex | 178 | | biological process | 43 |
| physiological function | 175 | | gene | 29 |
| pathway | 91 | | protein | 29 |

## The top of the graph is EVA itself

Organ and physiological function are not fetched from anywhere. They are
the 67 partitions EVA simulates and the 175 signals and pools those
partitions publish, each carrying the evidence tier its module declares.

This is the join WP-11 could not make. A bulk median is not a rate
constant, so WP-11 left the data beside the simulation rather than under
it. **An edge is not a rate constant either** — it is a documented
relationship — so the graph can make the connection that a parameter table
could not.

## Every edge carries its warrant, and the warrants are not interchangeable

| confidence | edges | what it rests on |
|---|---|---|
| measured | 1303 | a GTEx median, with the value in the edge |
| curated | 1111 | a Reactome curator, against the literature |
| declared | 254 | EVA's module contract |
| inferred | 88 | Reactome's electronic projection from another species |
| **asserted** | **12** | **this project** |

Those twelve are the whole of what this project claims for itself: the step
from a GTEx tissue to the EVA organ it stands for. Everything below that
step comes from a database; everything above it from EVA's own
declarations. The join between data and simulation is the claim most worth
being able to find and argue with, so it is marked rather than blended in.

A collapsed numeric score was deliberately not used. A curated Reactome
assertion and a measured GTEx median are both trustworthy and are not
commensurable; putting them on one scale would invent a precision neither
has.

## The acceptance criterion, run

```
insulin the transcript -> the organ EVA simulates
  levels: gene -> tissue -> organ
  [measured ] expressed_in  tissue:Pancreas
              GTEx v10 median gene expression: 2898.83 TPM in Pancreas
  [asserted ] part_of       organ:pancreas
              EVA curation: the GTEx tissue Pancreas stands for the organ
              pancreas, modelled canonically by pancreas

insulin -> a PubMed citation
  levels: gene -> protein -> pathway -> experimental_evidence
  [curated  ] encodes          protein:P01308
  [curated  ] participates_in  pathway:R-HSA-210745
  [curated  ] supported_by     evidence:pubmed:12591178
```

The second is the deepest provenance the graph offers: not "Reactome says
so" but a PubMed identifier for the pathway the protein takes part in.

## Regulation comes from EVA's own coupling, exactly

WP-12 asks for regulatory relationship types. EVA already has a regulatory
structure, and it is exact rather than read off the literature: **70 edges**,
one for each case where a module publishes a signal another module
requires. The coupling engine refuses to assemble at all when a required
signal has no producer or has two, so this is the dependency graph the
simulation is actually wired on. `systemic_arteries` drives ten of them;
the respiratory chain supplies most of the rest.

## The finding: two databases, opposite conventions for "nothing found"

Between them, WP-11's and WP-12's sources cover both ways a lookup can go
wrong, and **neither convention is guessable from the other**.

| source | "nothing found" | consequence for a naive client |
|---|---|---|
| GTEx | HTTP 200, empty body | silent — corrupts the data |
| Reactome | HTTP 404, every mapping endpoint | loud — breaks the run |

GTEx's silence is how joining on an Ensembl version suffix loses two thirds
of a collection without raising anything (WP-11). Reactome's 404 broke this
package's first two fetch attempts. `MYH7` is the real case: beta myosin
heavy chain is in no curated Reactome pathway, reaction or complex, and all
three endpoints answer 404.

Both are handled now, and the retry policy was corrected alongside: a 4xx
other than 429 is the server's considered answer, and is no longer retried
four times with widening backoff.

## Versioned snapshots

A snapshot records the graph's own digest together with the digest of all
six files it was built from, so two snapshots agree only if the graph *and
every input* agrees. The committed export is checked against a fresh build
by the suite — that is what catches a code change that moves the graph
silently.

```
python scripts/export_knowledge_graph.py --verify   # rebuild and compare
python scripts/fetch_knowledge_graph.py --verify    # re-digest the sources
```

## What this does not do

- **No Neo4j instance.** WP-12 names Neo4j as one practical implementation
  while asking for an exportable representation for interoperability. The
  exportable representation is what was built; the Cypher is generated and
  digested, **never executed**, and nothing connects to a database, so a
  successful export is not evidence the graph loads. Reactome itself runs
  on Neo4j, which argues the shape suits the data and not that this project
  has tested it.
- **No cell type level** — the one gap in the nine-level hierarchy, and
  WP-11 predicted it. It needs single-cell data, which WP-11 declared
  absent. This is the same gap as the rare-cell dilution behind three of
  WP-11's six organ-assignment disagreements, seen from the other side:
  islet delta cells are invisible in a homogenate whether you approach them
  from the transcript or from the tissue.
- **Five additional entity levels absent**, each for its own reason:
  metabolites are reaction participants and expanding them multiplies the
  fetch tenfold; **disease is refused on principle**, because Reactome marks
  an event disease-related with a boolean that names no disease, so the flag
  rides on the reaction and pathway nodes and no disease node is invented
  from it; receptors have nothing in this collection to attach to; variants
  and drugs need modalities WP-11 declared absent.
- **The graph does not drive the simulation.** A path now *reaches* EVA,
  but an edge is a documented relationship, not a parameter, and nothing in
  the graph sets a rate, an initial condition or a gain. That it could is
  the temptation this package is placed to resist: "GCK is expressed in
  liver" does not give a glucokinase Vmax. What the graph gives the
  simulation is an audit trail — for any quantity EVA computes, the
  molecular claims that bear on it, each with a source and a warrant.
