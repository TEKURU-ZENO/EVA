# EVA repository audit and master completion roadmap

**Received:** 25 December 2026. **Source:** external audit of `TEKURU-ZENO/EVA`,
supplied to the project and reproduced here as the roadmap of record.

This document is the plan EVA is being built against. It is kept in the
repository because it was previously held only in conversation, where it was
lost twice; a roadmap that exists nowhere on disk cannot be checked against
what has been built.

It is reproduced substantially as received. Image credits and navigation links
from the original have been dropped; the figures quoted in its snapshot are the
auditor's, taken from a supplied implementation report rather than measured in a
checkout, and are left as written so that later measurements can be compared
against them rather than silently replacing them.

---

## Status against this roadmap, as of 1 January 2027

Recorded here because the roadmap and its progress drift apart when they live in
different places. The authority for *evidence* remains
`backend/registry/entries.py` and the coverage registry; this table records only
which work packages have been worked, not what their results establish.

| WP | Title | Status |
|----|-------|--------|
| WP-01 | Reference model provenance closure | Complete except the original-paper cross-check, which needs an authorized copy of Dalla Man 2007 |
| WP-02 | Continuous integration and engineering quality | Complete |
| WP-03 | Organ contract V2 and coupling generalization | Complete, all twelve extensions |
| WP-04 | Cardiovascular physiology | Complete — `MODEL2202160001` pinned and partitioned into 23 modules |
| WP-05 | Respiratory physiology | Complete — six modules against CellML pinned by commit |
| WP-06 | Complete renal physiology | Complete — the 28 equations the SBML deposit omits, restored from the authors' repository and swapped into the system; acid-base, tubular secretion and potassium handling declared absent |
| WP-07 | Endocrine regulation expansion | Complete — three axes pinned and partitioned into 19 organs (hypothalamic-pituitary-adrenal, growth hormone, calcium/phosphate/bone); all 42 organs assemble in one engine; thyroid hormones and catecholamines declared absent, with the reason each is unpinnable; see [docs/endocrine-partition.md](endocrine-partition.md) |
| WP-08 | Systemic control and homeostasis | Complete — Guyton 1972's control layer pinned whole (17 submodels, 209 rules) and partitioned into the 9 organs its own cross-link graph forces; electrolyte homeostasis now has a mechanism; one structural defect in the deposit found and repaired from the reference itself; thermoregulation, acid-base, the absent circulatory plant, the unsettled clock and the missing trajectory all declared, each with its reason; see [docs/control-partition.md](control-partition.md) |
| WP-09 | Expanded metabolism and gastrointestinal physiology | Complete — adipose tissue is an organ of its own, reproducing Sips 2015's six lipid equations bit-for-bit and coupled to the liver and the periphery by the two arms the reference itself carries; nine metabolism deposits pinned and verified, six of them CURATED; ketones, gut hormones, protein and amino-acid turnover, leptin, and the limits of a mixed parameterisation all declared, each with its reason; see [docs/metabolic-partition.md](metabolic-partition.md) |
| WP-10 | Integrated whole-body physiology | Partly complete — all nine systems assemble in one engine (67 modules; exactly two ownership collisions, no signal without a producer) and the cardiorespiratory loop is closed in both directions for the first time, replacing a saturation pinned at 0.98 with a measurement; a 58-module trajectory system integrates and reproduces its partitions. **The eight metabolic organs share no signal or pool with the other fifty**, and the two halves keep different time bases (seconds against minutes), so the union is one system in the engineering sense and two in the physiological one; that, the control layer's divergence and the beat-resolved horizon limit are each declared; see [docs/whole-body-integration.md](whole-body-integration.md) |
| WP-11 | Biological data infrastructure | Complete — six subpackages and a curated 29-molecule collection over two modalities (UniProtKB reviewed entries and GTEx v10 medians, 1566 records, 232 KB), harmonized, QC'd and queryable with digest-checked provenance on every read. **Joining the modalities on the Ensembl version suffix matches 9 of 29 and on the accession 29 of 29**, a failure both sources report silently; and 23 of 29 of EVA's own organ assignments are confirmed against the atlas, the six exceptions each classified as a named limit of bulk transcriptomics. Nothing in EVA reads the collection yet, and that plus the five absent modalities and the impossibility of batch-effect analysis on medians are declared; see [docs/biological-data.md](biological-data.md) |
| WP-12 | Biological knowledge graph | Complete — 1421 nodes and 2768 edges over ten entity levels and eight of the nine in WP-12's hierarchy, every edge carrying its source and its warrant. A query runs from a gene to a quantity EVA computes, and from a gene to a PubMed citation. **Only 12 of 2768 edges are this project's own assertion** — the step from a GTEx tissue to the EVA organ it stands for — against 1303 measured, 1111 curated, 254 declared by EVA's contract and 88 electronically inferred. Regulation comes from EVA's own coupling graph, exactly: 70 edges where one module publishes what another requires. **Reactome answers 'nothing found' with a 404 on every mapping endpoint where GTEx answers it with an empty 200** — opposite conventions for one condition, both now handled. No Neo4j instance, no cell type level, and the graph still does not drive the simulation; all declared. See [docs/knowledge-graph.md](knowledge-graph.md) |
| WP-13 | Multi-omics AI: a 230-gene by 54-tissue GTEx matrix derived from WP-12's pathways, a low-rank gene-by-tissue interaction model that beats the additive baseline by 0.1995 RMSE on held-out entries on all five seeds (p = 0.0004) and preserves tissue family at 48.5% against 10.4% chance, and a pathway-graph fusion that does not convincingly beat it (3/5 seeds, p = 0.67). One of six modalities has data; five are declared absent. | Complete |
| WP-14 … WP-24 | — | Not started |

Gaps inside the finished packages, each declared in the registry rather than
hidden: acid-base balance, venous gas mixing, the carotid body, a coupled
cardiovascular-plus-respiratory run in one engine, and the `GE_capillary_merge`
defect in the pinned CellML library.

The glucose reference experiment still reproduces `BIOMD0000000379` to
1.729e-09 (glucose) and 1.003e-08 (insulin), which is the constraint this
roadmap attaches to every package after WP-03.

---

## 1. Repository snapshot

Repository: `TEKURU-ZENO/EVA`

I inspected the live GitHub repository, its default branch, recursive source
tree, README, latest commit and Actions run listing.

The first important finding: your implementation strategy is fundamentally
different from the original broad-feature approach, and it is the right
direction for this project.

You have not attempted to build twenty superficial modules. You have built one
scientifically testable vertical slice and used it to validate EVA's central
architectural proposition: independent organ simulators can be coupled through
explicit shared physiological pools without changing the mathematical result.

That is the foundation we should preserve.

| Repository property | Verified value |
|---|---|
| Default branch | `main` |
| Latest commit | `4b878e27` |
| Latest commit date | 25 Dec 2026 |
| Repository visibility | Public |
| Python | 3.11 |
| Package manager | uv |
| README status | Research software under construction |
| GitHub Actions | No runs returned |

Reported at the time: 4,314 source lines, 3,366 test lines, 171 tests, 1
integrated metabolic vertical slice. These are figures from the supplied
implementation report; the auditor did not independently execute pytest or
recompute the line counts in a local checkout.

The latest commit is titled: *add EVA multi-organ glucose slice, reproducing
BIOMD0000000379 to 1.7e-09*.

The README explicitly acknowledges that EVA is currently at its first vertical
slice, not a completed digital human. It also clearly distinguishes research
software from a clinical tool or individualized patient digital twin. This
positioning should remain.

## 2. What is actually implemented?

### A. Organ modules

| Component | Repository location |
|---|---|
| Gastrointestinal | `backend/organs/gastrointestinal/gut.py` |
| Hepatic | `backend/organs/hepatic/liver.py` |
| Endocrine | `backend/organs/endocrine/pancreas.py` |
| Renal | `backend/organs/renal/kidney.py` |
| Periphery | `backend/organs/periphery/periphery.py` |
| Circulatory distribution | `backend/organs/circulatory/distribution.py` |

The model represents gut absorption, liver metabolism, pancreatic insulin
secretion, renal glucose spillover and peripheral uptake. The circulatory
distribution component provides the shared transport infrastructure.

One important distinction: these are functional components in a
glucose–insulin model, not complete physiological representations of the
digestive, hepatic, endocrine, renal or cardiovascular systems.

### B. The simulation engine

| Component | Repository location |
|---|---|
| Organ contracts | `backend/simulation/core/contracts.py` |
| Coupling engine | `backend/simulation/coupling/engine.py` |
| Blood pools | `backend/simulation/coupling/blood.py` |
| Solver integration | `backend/simulation/solvers/integrator.py` |
| Parameter management | `backend/simulation/parameters/sets.py` |
| SBML standards | `backend/simulation/standards/` |

The current design already addresses declared organ dependencies, explicit
input and output pools, read-only module inputs, dependency ordering, cyclic
dependency rejection, numerical integration and shared physiological state.

The organ contract is the architectural asset. New organ simulators should
extend it rather than creating an independent simulation framework.

### C. Digital human state

`backend/digital_human/state/` contains `schema.py` and `units.py`. This is an
important foundation for adding further physiological variables without losing
consistency.

### D. Disease and pharmacology

| Component | Location |
|---|---|
| Type 2 diabetes scenario | `backend/disease/metabolic/t2d.py` |
| Intervention interface | `backend/pharmacology/intervention.py` |
| Emax PD | `backend/pharmacology/pd/emax.py` |
| One-compartment PK | `backend/pharmacology/pk/one_compartment.py` |

A useful beginning, but not a general disease-modeling or pharmacology
platform. In particular, the metformin scenario must remain explicitly
unvalidated, as your evidence policy requires.

### E. Scientific integrity and coverage

| Component | Location |
|---|---|
| Coverage registry | `backend/registry/coverage.py` |
| Evidence registry | `backend/registry/entries.py` |
| Simulation configuration | `backend/experiments/config.py` |
| Experiment runner | `backend/experiments/runner.py` |
| Experiment records | `backend/experiments/record.py` |
| Scenario comparison | `backend/experiments/compare.py` |
| Sensitivity analysis | `backend/experiments/sensitivity.py` |

This is particularly strong architecture. You have started building the
scientific governance that will prevent EVA from making unsupported claims as
it expands.

### F. Testing infrastructure

Dedicated tests exist for organ behavior, state and units, numerical
integration, SBML reference comparison, mass balance, partitioned versus
monolithic equivalence, disease scenarios, pharmacology, parameter sensitivity,
experiment recording and coverage registration. A pinned reference trajectory
lives at `tests/fixtures/reference_trajectory.npz`.

The important point is that the testing strategy is organized around scientific
correctness, not merely whether Python functions execute.

## 3. Findings from the deeper source audit

### Finding 1 — The architecture is genuinely enforced

The contract in `backend/simulation/core/contracts.py` is not just
documentation. It enforces declared input pools, read-only input mappings,
declared output fluxes, declared output signals, rejection of missing
dependencies and rejection of undeclared contributions. The `CouplingEngine`
derives module evaluation order from signal dependencies and rejects cycles.

This is a meaningful architectural invariant. Preserve it. Next requirement:
strengthen it for simultaneous and delayed interactions as additional organ
systems introduce more complex feedback.

### Finding 2 — The system has two different coupling mechanisms

**Pools:** integrated shared quantities, such as plasma glucose and portal
insulin. **Signals:** derived quantities calculated during a right-hand-side
evaluation, such as pancreatic secretion and the derivative of plasma glucose.

That distinction is essential. As EVA grows, we will also need explicit support
for instantaneous algebraic dependencies, delayed physiological signals,
transport fluxes, volume-dependent concentrations, conserved quantities and
discrete physiological events.

Do not collapse these into one generic dictionary of values.

### Finding 3 — The SBML provenance is honest, but not complete

`models/published/manifest.json` documents the BioModels identifier, the exact
model file, its SHA-256, retrieval information, parameter and variable units,
organ attribution of assignment rules, differences between the curated SBML and
the paper, and the fact that the paper cross-check was not performed.

This is excellent scientific provenance practice. However, the design and
implementation plan originally require cross-checking against the paper, and
the manifest records that this has not happened. Therefore the evidence claim
should remain precisely: *the glucose model has been reproduced against the
pinned SBML implementation, not independently verified against every original
published equation.*

The discrepancy handling for renal excretion, beta-cell provision and hepatic
glucose production should be retained in an independently reviewable scientific
discrepancy ledger.

### Finding 4 — The coverage registry is more important than it appears

`backend/registry/entries.py` and `coverage.py` provide a foundation for
feature-level scientific governance. I would elevate this to a first-class
system-wide capability. Every module should eventually expose: implementation
status, evidence tier, mathematical formulation, parameter provenance, dataset
provenance, calibration status, validation status, known limitations, supported
inputs and unsupported outputs.

The crucial point is that implementation status and evidence status must be
separate. An implemented model can be unvalidated. A model can reproduce
published equations without having independently validated predictive
performance in a real population.

### Finding 5 — The architecture is already designed for extensibility

A future kidney model should not require the liver or pancreas to know its
internal implementation; the coupling engine should handle the interface and
shared quantities. This is what makes the next vertical slice an architectural
test rather than just another physiology project.

### Finding 6 — Important infrastructure is intentionally absent

The README and design document deliberately exclude the frontend, omics
infrastructure, knowledge graph, Docker, CI/CD, authentication, distributed
simulation and personalized twins. That is not an implementation failure; it
reflects the scope of the first experiment. Introduce these capabilities when
their dependencies and scientific use cases justify them.

One repository-level issue: the GitHub Actions API returned zero workflow runs
and the inspected tree showed no established `.github/workflows` pipeline. The
existing local test suite is valuable, but the next development stage should
make its results reproducible automatically on every proposed change.

## 4. Status against EVA's five biological scales

| Scale | Status |
|---|---|
| Molecular | Not implemented — no genomic, transcriptomic, proteomic or metabolomic modeling infrastructure verified |
| Cellular | Not implemented — no cellular state simulation, cell populations or cell-level mechanisms verified |
| Tissue | Not implemented — no spatial or tissue-level simulation verified |
| Organ | Partial vertical slice — five named organ simulators and distribution components participate in the glucose reference system; these are not complete organ models |
| Whole-body | Partial vertical slice — whole-body glucose–insulin homeostasis is modeled; whole-body human physiology is not |

The most accurate description: *EVA has validated a modular whole-body
metabolic subsystem at the organ-model and systemic levels. It has not yet
implemented the other biological scales.* This distinction should govern every
subsequent milestone.

## 5. The revised master roadmap

I would not simply continue the original 20 phases in their earlier order. The
repository has already validated several architectural decisions that the old
roadmap proposed much later.

The revised roadmap should prioritize: strengthening the existing simulation
platform; adding the next physiologically connected subsystem; generalizing
whole-body coupling; establishing the molecular and cellular foundations;
building the multi-scale bridge; expanding disease and pharmacology;
personalizing the digital human; and completing the research interface and
validation infrastructure.

I recommend 24 implementation work packages, grouped into eight development
programs, sequenced from the current repository rather than restarting the
project. The glucose vertical slice remains the reference implementation
throughout.

| Program | Packages | Objective |
|---|---|---|
| I — Scientific hardening | WP-01 … WP-03 | Close reference provenance, establish continuous integration, formalize the module contracts |
| II — Whole-body physiological expansion | WP-04 … WP-07 | Cardiovascular circulation, respiratory gas exchange, renal physiology, endocrine regulation |
| III — Physiological integration | WP-08 … WP-10 | Systemic control, metabolic expansion, coupled multi-organ dynamics |
| IV — Molecular and cellular biology | WP-11 … WP-14 | Biological data ingestion, knowledge graph, multi-omics AI, cellular mechanisms |
| V — Multi-scale integration | WP-15 … WP-17 | Tissue modeling, molecular-to-organ mapping, cross-scale simulation |
| VI — Disease and pharmacology | WP-18 … WP-20 | Mechanistic disease models, PBPK/PD, systemic intervention simulation |
| VII — Personalized digital human | WP-21 … WP-22 | Patient-specific calibration, data assimilation, longitudinal modeling |
| VIII — Research platform completion | WP-23 … WP-24 | Visualization, experimentation, uncertainty, benchmarking, integrated validation |

Each should be tracked as an independently reviewable engineering milestone.

---

### Program I — Scientific hardening

*Objective: ensure the existing foundation is trustworthy and safe to extend.*

#### WP-01 — Reference Model Provenance Closure

**Priority: critical.**

Current situation: SBML source is pinned; SHA-256 is recorded; a curated SBML
reproduction exists; the original paper cross-check is explicitly incomplete;
discrepancies have been documented.

Tasks:

1. Obtain an authorized copy of the original paper or a legitimate accessible
   version.
2. Extract and independently review the complete model equations.
3. Build an equation-to-SBML-to-Python traceability table.
4. Verify all forty parameters, units and initial conditions.
5. Resolve or explicitly preserve every discrepancy.
6. Verify the renal threshold implementation against the original model.
7. Document the exact scope of the equivalence test.
8. Obtain independent scientific review of the transcription.

Deliverables:

```
research/
└── literature/
    ├── dalla_man_2007_review.md
    ├── equation_traceability.csv
    ├── parameter_traceability.csv
    └── discrepancy_ledger.md
```

**Acceptance:** every equation and parameter has an auditable source or an
explicit unresolved status. No statement claims a paper cross-check until one
has actually occurred.

#### WP-02 — Continuous Integration and Engineering Quality

**Priority: critical.**

Implement GitHub Actions, Python 3.11 environment installation, uv dependency
locking, full pytest execution, Ruff linting, formatting validation, type
checking, coverage measurement, numerical regression tests, reference checksum
verification and build verification.

Suggested workflows:

```
.github/workflows/
├── backend-ci.yml
├── scientific-validation.yml
├── dependency-audit.yml
└── release.yml
```

Add separate gates for unit tests, integration tests, numerical tests,
scientific reference comparisons and coverage registry consistency. The
workflow must run on pull requests and pushes to `main`.

**Acceptance:** a change to an organ module cannot enter `main` without passing
its relevant scientific and engineering tests.

#### WP-03 — Organ Contract V2 and Coupling Generalization

**Priority: critical.** Do not rewrite the current contract. Evolve it
carefully.

Extend the existing interface to support pool declarations, signal
declarations, typed physical quantities, flux semantics, unit conversion,
algebraic dependencies, delayed signals, transport mechanisms, event
scheduling, conservation constraints, model evidence metadata and model
capability declarations.

The major engineering challenge is that whole-body physiology has feedback
loops. A simple topological order works for acyclic instantaneous dependencies.
It will not be sufficient for every physiological feedback system. For example:

```
Heart output
    |
    v
Renal perfusion
    |
    v
Fluid balance
    |
    v
Blood volume
    |
    v
Cardiac preload
    |
    +----------> Heart output
```

This is a genuine feedback cycle. EVA needs to distinguish between a genuine
algebraic dependency cycle, a legitimate differential feedback loop, a delayed
dependency, and a cyclic graph that can be solved using an appropriate coupled
or implicit numerical method.

The existing engine should remain the default for compatible systems, while a
more general coupling strategy is introduced for advanced systems.

**Acceptance:** the glucose reference system must retain its equivalence result
after the upgrade. A separate feedback test must prove that legitimate cyclic
physiological dynamics can run without weakening module isolation.

---

### Program II — Whole-body physiological expansion

*The objective is to evolve EVA from a glucose–insulin subsystem into a broader
physiological model.*

#### WP-04 — Cardiovascular Physiology

*Recommended first major expansion.*

Submodules: cardiac pump, heart chambers, systemic circulation, pulmonary
circulation, arterial compartments, venous compartments, blood volume, cardiac
output, vascular resistance, blood pressure.

Model progressively — Stage A: lumped circulation and pressure-flow
relationships. Stage B: multi-compartment hemodynamics. Stage C: cardiovascular
feedback and autonomic control. Stage D: cardiac electrical and mechanical
modeling where justified.

Use validated lumped-parameter cardiovascular models initially. Later,
incorporate more detailed cardiac and vascular models using established
physiological resources.

Crucially, EVA's existing blood-pool abstraction must be generalized to
represent blood volume and constituent transport consistently.

Outputs: cardiac output, arterial pressure, venous pressure, organ perfusion,
circulatory flow, blood volume.

**Acceptance:** the cardiovascular simulator independently reproduces selected
reference hemodynamic behaviors and can couple to existing EVA metabolic models
without changing their internal implementation.

#### WP-05 — Respiratory Physiology

Build pulmonary ventilation, alveolar gas exchange, oxygen transport, carbon
dioxide transport, hemoglobin oxygen binding, pulmonary circulation coupling
and gas exchange abnormalities.

The respiratory and cardiovascular models must communicate through pulmonary
blood flow and oxygen/carbon dioxide transport.

Important research challenge: oxygen and carbon dioxide transport should be
represented using appropriate concentration, partial-pressure and
hemoglobin-binding relationships, rather than mixing these quantities in one
generic pool.

**Acceptance:** EVA reproduces selected gas-exchange and ventilation reference
behaviors and connects respiratory outputs to the cardiovascular model.

#### WP-06 — Complete Renal Physiology

The existing kidney model is primarily a glucose-excretion component. Expand it
into an independent renal simulator.

Submodules: glomerular filtration, renal blood flow, tubular reabsorption,
tubular secretion, sodium regulation, potassium regulation, water handling,
acid-base regulation, urine formation, renin–angiotensin–aldosterone signaling.

Connect renal physiology with circulation, blood volume, electrolytes,
metabolism and endocrine regulation. The original glucose-excretion mechanism
must remain a separately testable component.

**Acceptance:** the renal model reproduces selected nephron and whole-kidney
reference behaviors while retaining the original glucose-system equivalence.

#### WP-07 — Endocrine Regulation Expansion

The existing pancreatic beta-cell mechanism becomes the beginning of a broader
endocrine subsystem.

Add pituitary regulation, hypothalamic regulation, thyroid, adrenal glands,
cortisol, growth hormone, thyroid hormones, catecholamines, fluid-regulatory
hormones and calcium-regulatory hormones.

Do not implement these as isolated hormone concentration predictors. Build
physiological secretion, transport, feedback, receptor and clearance mechanisms
where evidence supports them.

**Acceptance:** a defined collection of endocrine feedback loops can run
independently and integrate with the cardiovascular, renal and metabolic
simulators.

---

### Program III — Physiological integration

#### WP-08 — Systemic Control and Homeostasis

Develop the control mechanisms that coordinate multiple organs: autonomic
nervous regulation, baroreflex, fluid homeostasis, thermoregulation, glucose
homeostasis, electrolyte homeostasis, acid-base control.

This is not the full nervous system; it is the physiological control
functionality required for the integrated models.

#### WP-09 — Expanded Metabolism and Gastrointestinal Physiology

Extend the existing meal model into broader whole-body metabolism: lipid
metabolism, protein metabolism, amino-acid transport, glycogen metabolism,
fatty-acid oxidation, ketone metabolism, energy expenditure, meal composition,
nutrient absorption, gut hormones.

The next important expansion is connecting adipose tissue to hepatic and
muscular metabolism. Adipose tissue should become an actual independently
modeled component, rather than merely a missing organ registry entry.

#### WP-10 — Integrated Whole-Body Physiology

Integrate the cardiovascular, respiratory, renal, endocrine, gastrointestinal,
hepatic, pancreatic, peripheral metabolic and adipose components.

The key engineering deliverable is a whole-body physiological coupling model
that preserves mass balance, unit consistency and reproducibility. At this
stage EVA should be able to simulate several physiological processes together,
including metabolic responses to a meal, circulatory changes and renal
regulation.

**Completion criterion:** independently validated organ simulators operate as
one coupled physiological system and produce reference-consistent whole-body
trajectories in the defined scenarios.

---

### Program IV — Molecular and cellular biology

*This is where EVA starts fulfilling the original five-scale vision rather than
remaining an organ-level physiological system.*

#### WP-11 — Biological Data Infrastructure

```
backend/data/
├── ingestion/
├── preprocessing/
├── harmonization/
├── quality_control/
├── provenance/
└── registry/
```

| Modality | Priority sources |
|---|---|
| Genomics | NCBI, Ensembl, gnomAD |
| Transcriptomics | GEO, GTEx |
| Proteomics | PRIDE, UniProt |
| Metabolomics | Metabolomics Workbench |
| Single-cell | CELLxGENE |
| Spatial omics | HuBMAP, suitable spatial repositories |
| Molecular interactions | Reactome, BioGRID |

The system must support identifier harmonization, tissue metadata, sample
metadata, experimental conditions, missingness tracking, batch-effect analysis,
dataset versioning and provenance manifests.

Avoid downloading every available dataset. Build a carefully curated reference
collection first.

**Acceptance:** at least two modalities are ingested, harmonized, QC'd and
queryable with complete sample provenance.

#### WP-12 — Biological Knowledge Graph

```
Gene
 |
Protein
 |
Protein Complex
 |
Biochemical Reaction
 |
Pathway
 |
Cell Type
 |
Tissue
 |
Organ
 |
Physiological Function
```

Additional entities: genetic variants, metabolites, diseases, drugs, receptors,
biological processes, experimental evidence.

Implement a graph ontology, entity resolution, evidence-aware edges,
tissue-specific relationships, organ-specific relationships, regulatory
relationship types, provenance and versioned graph snapshots.

Use Neo4j as one practical implementation, while keeping an exportable
representation for interoperability.

**Acceptance:** a query can follow documented molecular relationships across
multiple biological levels and return the source and confidence of each
relationship.

#### WP-13 — Multi-Omics AI

| Model | Primary purpose |
|---|---|
| Genomic encoder | Variant and genomic feature representation |
| Transcriptomic encoder | Expression representation |
| Proteomic encoder | Protein abundance and interaction representation |
| Metabolomic encoder | Metabolic state representation |
| Epigenomic encoder | Regulatory-state representation |
| Single-cell encoder | Cell-specific molecular states |

Then implement cross-modal fusion. Research methods: variational autoencoders,
multimodal VAEs, transformer-based fusion, graph neural networks, contrastive
learning, tissue-aware latent representation learning.

Do not train a foundation model on arbitrary datasets just to claim that EVA
has its own biological LLM. Start with reproducible benchmarkable models, and
move toward larger pretrained biological models where they offer measurable
advantages.

**Acceptance:** a multi-omics model outperforms relevant simple baselines on
held-out biological data and preserves tissue/context information.

#### WP-14 — Cellular Simulation Engine

Initial cell types should be selected based on the physiology already
implemented: hepatocytes, pancreatic beta cells, renal tubular epithelial
cells, cardiomyocytes, endothelial cells, skeletal myocytes, adipocytes, immune
cells.

Develop cell state models, gene regulatory networks, intracellular signaling,
metabolic state, receptor-mediated signaling, cell population models and
cellular response dynamics.

Different cell types will need different mathematical abstractions. Some are
best represented as reaction networks, some as ODE systems, and others as
stochastic or agent-based populations.

**Acceptance:** at least one cellular model produces experimentally supported
behavior and exposes a properly typed interface to a tissue or organ model.

---

### Program V — Multi-scale biological integration

*Arguably the most important research program in EVA. The objective is to build
the connection between the scales, not merely implement models at each scale
independently.*

#### WP-15 — Tissue Simulation Engine

Components: tissue structure, cellular composition, cell-cell interactions,
spatial arrangement, extracellular matrix, intercellular transport, diffusion,
tissue metabolism, local signaling.

Use PDEs where spatial fields matter, agent-based models where cell-level
heterogeneity matters, and population balance models where aggregate cell
behavior is sufficient.

Potential initial tissue targets: liver lobule, pancreatic islet, renal nephron
tissue, cardiac tissue, skeletal muscle tissue. These should be developed
selectively, based on available experimental reference data.

**Acceptance:** EVA can represent a spatial or heterogeneous tissue model and
connect its aggregated outputs to the corresponding organ simulator.

#### WP-16 — Molecular-to-Organ Bridge

*One of the core research contributions I would target.*

```
GENETIC STATE
      |
      v
PROTEIN ABUNDANCE / FUNCTION
      |
      v
BIOCHEMICAL REACTION RATES
      |
      v
CELLULAR STATE
      |
      v
TISSUE BEHAVIOR
      |
      v
ORGAN PARAMETERS
      |
      v
PHYSIOLOGICAL DYNAMICS
```

Submodules: variant interpretation adapter, gene-expression-to-protein mapping,
protein-function mapping, pathway activity estimator, metabolic flux estimator,
cellular phenotype mapper, tissue aggregation, organ parameter calibration.

There is a major challenge here: gene expression is not automatically
equivalent to protein activity, and protein abundance is not automatically
equivalent to reaction flux. EVA must use appropriate mechanistic or
empirically supported transformations.

**Acceptance:** one complete perturbation chain from a molecular input to an
organ-level output is demonstrated with supporting validation at every
intermediate stage.

#### WP-17 — Multi-Scale Temporal Coupling

Molecular reactions, intracellular signaling, cellular adaptation, organ
responses and whole-body physiology do not necessarily evolve on the same time
scale.

Implement multi-rate integration, event-triggered coupling, quasi-steady-state
approximations, reduced-order models, stiff system solvers, hierarchical time
stepping, state synchronization, cross-scale mass balance and error
propagation.

Do not require the entire body to update at the fastest molecular time step;
this would be computationally wasteful. Instead, model each subsystem at a
suitable resolution and define scientifically justified exchange and
synchronization boundaries.

**Acceptance:** integrated simulations can combine different time scales
without uncontrolled numerical instability or inconsistent biological state
updates.

---

### Program VI — Disease and pharmacology

#### WP-18 — Mechanistic Disease Engine

| Disease family | Required modeling |
|---|---|
| Diabetes | Insulin resistance, beta-cell dysfunction |
| Cardiovascular | Hemodynamic dysfunction and remodeling |
| Kidney disease | Filtration impairment and renal adaptation |
| Inflammatory disease | Cytokines and immune signaling |
| Cancer | Tumor growth and tissue interactions |
| Genetic disease | Variant-to-function mechanisms |
| Respiratory disease | Ventilation and gas-exchange abnormalities |

Each disease should be an independently versioned model specification. The
current T2D perturbation must not silently become a validated patient model.

A disease should progress through explicit maturity levels:

```
PROPOSED -> IMPLEMENTED -> PARAMETER SOURCED -> CALIBRATED
         -> REFERENCE VALIDATED -> EXTERNALLY VALIDATED
```

#### WP-19 — Advanced Drug and PBPK Platform

The current one-compartment PK and Emax PD implementation is a useful
foundation. Expand it into a general PBPK system.

Compartments: plasma, liver, kidney, lung, heart, brain, muscle, adipose,
gastrointestinal tissue.

Mechanisms: absorption, tissue partitioning, protein binding, hepatic
metabolism, renal elimination, transporters, enzyme inhibition and induction,
target binding, receptor occupancy, pharmacodynamic response.

Advanced research: drug-drug interactions, organ toxicity, population PBPK
variability, genotype-dependent drug metabolism, personalized pharmacology.

**Acceptance:** at least one PBPK model is validated against an appropriate
independent reference dataset and connected to the relevant organ simulators.

#### WP-20 — Systemic Intervention Simulation

Combines WP-18 and WP-19. Develop disease versus healthy comparison, disease
plus intervention, multiple intervention comparisons, drug-drug interactions,
organ toxicity propagation, molecular intervention effects, counterfactual
physiological trajectories, and long-term intervention scenarios where
validated models exist.

The system should report beneficial, adverse, neutral and uncertain predicted
consequences. It should never turn a model scenario into a recommendation to
treat an actual individual.

---

### Program VII — Personalized digital human

#### WP-21 — Personalization Engine

Inputs: genomic profile, clinical measurements, physiological time series,
relevant molecular measurements, tissue or cell measurements where available.

Capabilities: reference population selection, parameter adaptation, state
initialization, personalized metabolic modeling, patient-specific physiological
calibration, missing-measurement estimation with uncertainty, individual-level
model comparison.

Important design distinction: EVA should be able to tell the difference between
an individual's measured biological characteristics and population-derived
assumptions. A personalized model is not automatically a clinically validated
digital twin.

#### WP-22 — Data Assimilation and Lifelong Twin Updating

Add sequential Bayesian estimation, Kalman filtering where appropriate,
particle filters, state estimation, longitudinal observation integration,
parameter drift analysis, adaptive calibration and observation quality control.

A patient's new measurements should update the appropriate state estimate,
without silently rewriting established biological parameters or past
experimental history.

**Acceptance:** a defined personalized model can update as new observations
arrive, with reproducible state history and uncertainty reporting.

---

### Program VIII — Research platform completion

#### WP-23 — EVA Research Interface

*Only now would I prioritize the complete frontend.*

- **Workspace 1 — Digital Human:** 3D anatomy, organ state visualization,
  physiological system map, biological scale navigation, evidence status
  display.
- **Workspace 2 — Molecular Biology:** gene explorer, protein explorer,
  metabolite explorer, pathway network, variant information, evidence graph.
- **Workspace 3 — Organ Systems:** organ selection, physiological variable
  monitoring, organ parameter explorer, internal model visualization,
  organ-specific simulations.
- **Workspace 4 — Simulation Studio:** create a biological subject, select
  physiological conditions, configure meals, introduce disease models,
  administer simulated interventions, set simulation time, configure numerical
  accuracy, run simulation scenarios.
- **Workspace 5 — Experiment Lab:** compare two or more simulations, parameter
  sweeps, sensitivity analysis, scenario branching, counterfactual experiments,
  experiment reports.
- **Workspace 6 — Scientific Validation:** model evidence tiers, parameter
  provenance, model coverage, validation results, numerical diagnostics,
  uncertainty visualization, reproducibility records.

The interface must never display a missing organ as if it were being simulated
simply because a 3D anatomical illustration is available.

#### WP-24 — Research Completion and Validation

Implement cross-scale model benchmarking, independent physiological validation,
disease model validation, PBPK validation, multi-organ integration validation,
personalized model evaluation, uncertainty calibration, reproducibility
benchmarking, scientific documentation, model release management and a research
publication pipeline.

The final deliverable must include an independently reviewable account of
exactly what EVA can simulate, under what assumptions, against which
references, and with what predictive accuracy.

---

## 6. The dependency architecture

The 24 packages should not be implemented blindly in numerical order. Several
can run in parallel, while others have strict dependencies.

```
WP-01 Provenance closure ─┐
WP-02 CI and quality ─────┼─> WP-03 Organ contract V2
                          │        |
                          │        v
                          │   WP-04 Cardiovascular ─> WP-05 Respiratory
                          │        |                       |
                          │        +-> WP-06 Renal ────────+
                          │        |                       |
                          │        +-> WP-07 Endocrine ────+
                          │                                |
                          │                                v
                          │   WP-08 Systemic control ─> WP-10 Integrated
                          │   WP-09 Expanded metabolism ──┘  physiology
                          │                                |
WP-11 Data infrastructure ─> WP-12 Knowledge graph          |
         |                        |                         |
         +-> WP-13 Multi-omics AI ┘                         |
                  |                                         |
                  v                                         |
             WP-14 Cellular engine ─> WP-15 Tissue engine    |
                                           |                |
                                           v                |
                                  WP-16 Molecular-to-organ bridge
                                           |                |
                                           v                v
                                  WP-17 Multi-scale temporal coupling
                                           |
                                           v
             WP-18 Disease engine ─> WP-20 Intervention simulation
             WP-19 PBPK platform ───┘        |
                                             v
                      WP-21 Personalization ─> WP-22 Data assimilation
                                                       |
                                                       v
                      WP-23 Research interface ─> WP-24 Scientific validation
```

A key distinction: WP-11 through WP-13 can begin while the physiological
program is being expanded. They do not need to wait for every additional organ
simulator. Similarly, UI foundations and design prototypes can begin earlier,
even though the complete research interface is a later milestone.

## 7. What should the next organ actually be?

My recommendation is cardiovascular physiology, but not because a complete
heart simulator is the simplest next task. It is because cardiovascular
modeling offers the greatest architectural leverage.

EVA currently has shared glucose pools, shared insulin pools, transport
components and five biological organ modules in the metabolic model. A real
whole-body system requires a much richer transport environment.

The cardiovascular system introduces blood volume, cardiac output, arterial and
venous compartments, organ perfusion, pressure gradients and
circulation-dependent transport. This will force EVA's architecture to evolve
from exchanging a handful of shared quantities to managing a physically
meaningful circulation model.

It also prepares the infrastructure for kidney perfusion, lung oxygenation,
liver substrate delivery, brain oxygen supply, drug distribution, hormonal
transport and immune-cell circulation.

The important caution: do not redefine the glucose pools in a way that changes
the reference model's behavior. Instead, add an explicit transport and
physiological coupling layer with compatible interfaces and independently
tested conservation rules.

### The next practical engineering milestone

**EVA Reference Experiment 002 — cardiovascular–metabolic coupling.**

*Scope:* introduce a cardiovascular simulator alongside the existing
glucose–insulin model.

*What to implement:* circulatory compartment model, blood volume and flow,
organ perfusion interfaces, substrate transport, metabolic coupling,
hemodynamic reference tests, coupled system validation, original glucose
reference regression.

*Scientific claim to test:* a new physiologically meaningful circulation
subsystem can be integrated into EVA's existing organ-module architecture
without breaking previously validated metabolic behavior.

*Exit condition:* the original glucose experiment remains reproducible, the new
cardiovascular subsystem passes independent reference tests, and the coupled
experiment passes conservation and numerical validation.

I would make this a complete vertical slice, exactly as you did with Reference
Experiment 001.

## 8. Development and GitHub execution

```
main
 |
 +-- integration
       |
       +-- wp-01-provenance
       +-- wp-02-ci
       +-- wp-03-contract-v2
       +-- wp-04-cardiovascular
       +-- wp-05-respiratory
       +-- wp-06-renal
       +-- ...
```

Use `main` for validated, stable development; `integration` for coordinating
completed work packages; feature branches for isolated changes; release tags for
scientific milestones.

Each work package should have a detailed design specification, a mathematical
modeling document, a source and parameter provenance document, an
implementation plan, unit tests, integration tests, scientific validation
tests, evidence registry updates, documentation and a completion report.

Work-package completion protocol:

```
DESIGN -> SCIENTIFIC SOURCE REVIEW -> MATHEMATICAL MODEL -> IMPLEMENTATION
       -> UNIT TESTING -> INTEGRATION TESTING -> SCIENTIFIC VALIDATION
       -> EVIDENCE REGISTRY -> PULL REQUEST -> REVIEW AND MERGE -> RELEASE
```

Do not mark a work package complete just because its tests pass. The evidence
tier must also reflect what those tests actually establish.

## 9. New architecture components EVA will need

| New subsystem | Responsibility | Target |
|---|---|---|
| `backend/data/` | Scientific data pipeline | WP-11 |
| `backend/knowledge_graph/` | Biological knowledge representation | WP-12 |
| `backend/multiomics/` | Omics AI models | WP-13 |
| `backend/cellular/` | Cell simulations | WP-14 |
| `backend/tissues/` | Tissue simulations | WP-15 |
| `backend/physiology/` | Systemic physiological control | WP-08 |
| `backend/circulation/` | General circulation infrastructure | WP-04 |
| `backend/cross_scale/` | Molecular-to-organ mapping | WP-16 |
| `backend/simulation/multirate/` | Multi-scale integration | WP-17 |
| `backend/personalization/` | Individual twin construction | WP-21 |
| `backend/assimilation/` | Longitudinal data assimilation | WP-22 |
| `backend/calibration/` | Parameter calibration | WP-15 onward |
| `backend/uncertainty/` | Uncertainty quantification | WP-16 onward |
| `backend/validation/` | Scientific validation framework | WP-01 onward |
| `frontend/` | Research interface | WP-23 |

These modules should be introduced when their work packages begin, not as empty
folders now.

## 10. What needs to be researched before each subsystem?

A major mistake in projects like EVA is jumping directly from an architecture
diagram to writing equations. Every simulator needs a scientific
model-selection process.

| Research area | Initial model/resource | Why |
|---|---|---|
| Glucose metabolism | Dalla Man / BIOMD0000000379 | Existing reference experiment |
| Cardiovascular | Physiome Model Repository | Reusable cardiovascular models |
| Cellular metabolism | BioModels | Published mathematical models |
| Metabolic network reconstruction | BiGG Models | Genome-scale metabolic models |
| Cell signaling | Reactome | Curated signaling pathways |
| Human molecular knowledge | UniProt | Protein annotations |
| Single-cell biology | CELLxGENE | Human single-cell references |
| Tissue mapping | HuBMAP | Human tissue atlas |
| Drug modeling | FDA drug resources | Regulatory drug information |
| Pharmacological model validation | EMA | Pharmacology and regulatory resources |

For each subsystem, use this model acquisition procedure:

1. Identify peer-reviewed models.
2. Check whether equations and parameters are available.
3. Check licensing and reuse conditions.
4. Download machine-readable model files where available.
5. Pin exact versions and hashes.
6. Establish reference simulation outputs.
7. Reproduce the model independently.
8. Validate its interfaces before coupling it to EVA.

The Physiome and BioModels resources should be especially important because
they can save significant implementation work while providing reproducible
reference models.

## 11. Definition of done

| Area | Final acceptance condition |
|---|---|
| Organ architecture | Independently developed, tested and coupled organ modules |
| Whole-body physiology | Validated coupled physiological systems |
| Molecular biology | Integrated genomic, transcriptomic, proteomic and metabolomic inputs |
| Cellular biology | Validated cellular-state models |
| Tissue biology | Validated tissue and spatial models |
| Cross-scale integration | Traceable molecular-to-organ perturbation chains |
| Temporal dynamics | Hybrid mechanistic and learned continuous-time simulation |
| Disease | Evidence-backed disease-specific models |
| Pharmacology | Validated PK/PD and PBPK capabilities |
| Personalization | Individual model calibration with uncertainty |
| Experimentation | Reproducible intervention and counterfactual experiments |
| Explainability | Mechanistic and evidence provenance |
| Visualization | Complete multi-scale research interface |
| Validation | Independent benchmark and generalization evidence |

The final EVA should support three operational modes:

1. **Reference Human Simulation** — run a reference computational human model
   under specified physiological conditions.
2. **Experimental Human Simulation** — introduce molecular, cellular,
   physiological, disease and drug perturbations and examine modeled downstream
   consequences.
3. **Personalized Digital Twin** — construct and continuously calibrate an
   individual-specific computational representation using available biological
   and physiological measurements.

## 12. Audit verdict and immediate priorities

| Subsystem | Verdict at audit time |
|---|---|
| Organ contract | Implemented |
| Coupling engine | Implemented |
| Glucose–insulin simulation | Reproduced against SBML |
| Digital human state | Initial foundation |
| Mass-balance validation | Implemented |
| Experiment reproducibility | Initial foundation |
| Disease modeling | Limited, unvalidated |
| Pharmacology | Limited, unvalidated |
| Cardiovascular physiology | Not implemented |
| Respiratory physiology | Not implemented |
| Complete renal physiology | Not implemented |
| Omics integration | Not implemented |
| Knowledge graph | Not implemented |
| Cellular simulation | Not implemented |
| Tissue simulation | Not implemented |
| Personalization | Not implemented |
| Research frontend | Not implemented |
| Automated CI | Not verified |

These statuses distinguish the actual implementation from future architecture.

Recommended execution order: WP-01 close the glucose reference model's
scientific provenance; WP-02 establish GitHub Actions and automated scientific
regression testing; WP-03 strengthen the organ contract for whole-body
physiological feedback; WP-04 build the cardiovascular vertical slice; WP-05
integrate respiratory gas exchange; WP-06 expand renal physiology; WP-07 expand
endocrine control mechanisms.

In parallel, start WP-11's data infrastructure design and dataset curation.
This avoids postponing molecular research until the entire physiology program
is complete.

One final architectural recommendation: keep Reference Experiment 001
permanently intact as EVA's golden regression benchmark. Every future change to
the coupling engine, state representation, solver infrastructure or transport
layer must continue to prove that the original glucose–insulin slice works.

That gives EVA a scientific foundation that grows rather than gets repeatedly
rewritten.

The destination is still the original vision: a computational human spanning
molecular, cellular, tissue, organ and whole-body biology. This revised plan
makes the path toward it considerably more rigorous, while preserving the work
already done.
