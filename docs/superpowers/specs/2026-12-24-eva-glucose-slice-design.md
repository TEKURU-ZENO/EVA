# EVA Reference Experiment 001 — Design

**Date:** 2026-12-24
**Status:** Approved 2026-12-24
**Scope:** First vertical slice of the EVA platform — multi-organ glucose homeostasis

---

## 1. Intent and why

EVA's long-term aim is a modular computational human: molecular, cellular, tissue, organ
and whole-body models connected tightly enough that a perturbation at one scale propagates
to the others, with uncertainty and evidence attached at every step. The platform is meant
to be credible to scientists — a research instrument, not a demonstration.

This design covers the **first slice only**. Its purpose is not to show a working glucose
model; published glucose models already exist. Its purpose is to **prove the architecture's
load-bearing contracts against real equations** before the rest of the platform is built on
top of them.

The contracts in question are the expensive ones to get wrong: the organ-module interface,
the typed state representation, the inter-organ coupling engine, and the experiment/
provenance record. If those are designed in a document and first exercised at Phase 8, every
layer built in between is resting on guesses. If they are exercised now, in anger, by a
system whose correct answer is already known from the literature, everything built afterwards
attaches to interfaces that have been shown to work.

## 2. Goals

1. A coupled multi-organ glucose–insulin simulation, assembled from independent organ
   modules that exchange quantities through a shared blood compartment.
2. **The equivalence test** (see §6): the decomposed, multi-module system reproduces the
   published monolithic model's trajectories to within solver tolerance. This is the slice's
   central claim and its main deliverable.
3. One disease scenario and one drug intervention, each running through the same machinery.
4. Every run reproducible from its stored configuration alone.
5. A model coverage registry carrying a real entry at each evidence tier, not a stub.

## 3. Non-goals

- Any frontend. No Next.js, no Three.js, no 3D anatomy. Results are files and plots.
- Neo4j, the knowledge graph, and any omics ingestion or encoder. Nothing in this slice
  needs a graph or a neural network.
- Docker, CI, authentication, job queues, Kubernetes.
- Personalization. This slice is a reference physiology, explicitly not a patient twin.
- Organs beyond those listed in §5.

## 4. Anti-goals

These would make the slice a failure even if it ran:

- **A simulation whose numbers nobody can trace to a source.** Every parameter carries a
  citation or is marked as unsourced.
- **Passing the equivalence test by collapsing the modules.** If the modules end up sharing
  mutable state or calling into each other directly, the test passes and proves nothing. The
  coupling engine must be the only path between modules.
- **A drug model presented as validated.** The metformin component (§5) is illustrative. If
  the output does not say so, the slice has damaged the thing it was built to establish.
- **Equations transcribed from memory.** Everything comes from the paper and the SBML file.

## 5. Constraints

| Constraint | Consequence |
|---|---|
| Python 3.14.3 is the installed interpreter | The scientific stack has no 3.14 wheels. **Python 3.11 must be installed first**; this is a prerequisite, not a task. 3.11 rather than 3.12 because the SBML reference simulator's Windows wheel coverage is confirmed for 3.11 and unconfirmed for 3.12 (§12). Nothing in this slice needs 3.12. |
| No `uv` or `conda` present | Install `uv`, then `uv python install 3.11`. `uv` provides the interpreter, so Python need not be installed separately. |
| Single developer | Scope held to what one person can finish and validate. |
| RTX 5050, 8 GB | Irrelevant here — this slice is CPU-only. Noted so no GPU work creeps in. |
| Not yet a git repository | `git init` is step one. |
| Dalla Man 2007 is lumped, not organ-partitioned | Drives the central design decision in §6. |

## 6. Approaches considered

**A — Follow the 20-phase order as written.** Phase 0 produces ten documents, Phase 1 a
full stack with PostgreSQL, Neo4j, Redis and a Next.js frontend, and the first organ
simulator arrives at Phase 8. *Rejected:* the architectural decisions most expensive to
reverse are validated last, and the infrastructure is chosen before anything is known about
what the models need from it.

**B — Implement Dalla Man 2007 as a single whole-body module.** Fastest route to correct
glucose curves. *Rejected:* it exercises the solver and the experiment runner but never the
coupling engine, which is the piece this slice exists to validate. A correct result that
tests nothing architectural.

**C — Decompose the published model across organ modules, and prove the decomposition
equals the original. (Chosen.)**

Dalla Man 2007 is structured as subsystems that correspond closely to organs: gastro-
intestinal rate of appearance, endogenous glucose production, insulin-dependent and
-independent utilization, beta-cell secretion, renal excretion, and the glucose and insulin
distribution compartments. The slice implements the published equations **unchanged**, but
partitions them across independent `OrganSimulator` modules that may exchange glucose and
insulin only through a shared plasma compartment managed by the coupling engine.

The reference model also exists as curated SBML in BioModels (`BIOMD0000000379`), which
makes the comparison machine-checkable rather than visual.

This gives the slice a sharp, falsifiable claim:

> If the organ-module contract and the coupling engine are correct, the partitioned system
> reproduces the monolithic published model to solver tolerance. If they are wrong, it does
> not.

Approach C is chosen because it is the only one of the three whose success tells us
something we did not already know.

## 7. Module decomposition

| Module | Covers | Exchanges |
|---|---|---|
| `gut` | Gastric emptying and intestinal absorption (solid, liquid, gut compartments); meal input | glucose → plasma |
| `liver` | Endogenous glucose production with its delayed insulin signal; hepatic insulin extraction | glucose → plasma; consumes plasma insulin |
| `pancreas` | Beta-cell secretion, dynamic and static components | insulin → portal pool |
| `kidney` | Renal glucose excretion above threshold | removes plasma glucose |
| `periphery` | Insulin-dependent utilization via the remote insulin compartment, plus insulin-independent utilization | removes plasma glucose |

**`blood` is not an organ module.** The plasma and tissue glucose compartments, and the
plasma and portal insulin pools, are the shared medium, owned by the coupling engine. No
organ module owns a shared pool; the liver owns insulin *extraction kinetics* but not the
portal pool it draws from. This keeps the anti-goal in §4 structurally enforced rather than
merely intended, and it is why no `cardiovascular` module appears here — Dalla Man 2007 has
no heart, and creating one to hold the blood would be scaffolding pretending to be physiology.

Each organ module implements `initialize / step / get_outputs / validate / serialize`. Each
owns its own state and parameters, declares its units, and is independently testable with its
inputs held at fixed values.

**Equations and parameter values are transcribed from Dalla Man, Rizza & Cobelli (2007),
IEEE Trans. Biomed. Eng. 54(10):1740–1749, cross-checked against `BIOMD0000000379`. None are
written from memory.** Where the curated SBML and the paper disagree, the discrepancy is
recorded rather than silently resolved.

## 8. Scenarios

1. **Baseline** — normal-subject parameters, mixed meal. Reproduces the published
   postprandial glucose and insulin curves.
2. **Disease** — type 2 diabetes. Uses the T2D parameter set published in the same paper, so
   the disease scenario is sourced rather than invented.
3. **Intervention** — metformin: one-compartment PK, Emax effect reducing endogenous glucose
   production. **This component is illustrative and unvalidated**, and is labelled as such in
   every output. Its direction of effect is well established; its magnitude and kinetics here
   are not calibrated against data.

Each scenario runs the same engine. Comparison outputs: baseline vs. disease vs. treated,
plus a sensitivity sweep over the parameters with the weakest provenance.

## 9. Validation

| Test | Criterion |
|---|---|
| **Equivalence** | Partitioned system vs. SBML reference trajectory: maximum relative deviation below 1e-4 on plasma glucose and plasma insulin across the simulation window, with both integrations run at tolerances at least an order tighter. The slice's primary result. |
| **Conservation** | Glucose *balance*, not closed-system conservation: inputs (meal appearance + endogenous production) minus outputs (peripheral and insulin-independent utilization + renal excretion) minus the change in stored compartment mass must sum to zero within tolerance. Glucose legitimately leaves the system; a test written as a closed invariant would be wrong. A residual above threshold fails the build. |
| **Module isolation** | Each organ module runs standalone with clamped inputs and produces its documented behaviour. |
| **Numerical** | Convergence under tolerance refinement; stiffness handled; results independent of step size. |
| **Reproducibility** | A stored configuration, replayed in the pinned environment, regenerates its trajectories to within 1e-12 relative. Not stated as bit-for-bit: adaptive solvers across library versions do not guarantee it, and a test that demands it will fail for the wrong reason. |
| **Unit consistency** | Checked at every module boundary; mismatches raise, never coerce. |

## 10. Coverage registry

The registry ships with this slice, populated, with one real entry per tier:

- *Reproduced from published model* — the Dalla Man glucose–insulin system.
- *Published parameters, not independently calibrated* — the T2D parameter set.
- *Approximate / unvalidated* — metformin PK/PD.
- *Not implemented* — every other organ and scale, listed explicitly.

Any prediction that depends on an unvalidated component says so in its output.

## 11. Stack

Python 3.11, `uv`, SciPy (`solve_ivp`, stiff solvers), NumPy, Pydantic v2 for state and
parameter schemas, pytest, Matplotlib. FastAPI is deferred until something outside the
process needs to call in — nothing in this slice does.

**SBML reference simulator.** `libsbml` parses SBML but cannot simulate it, so it is not
sufficient for the equivalence test in §9 — that test needs the reference model *run*.
`tellurium` / `libroadrunner` is the simulator of record, which is also what BioSimulations
used for this model. Fallback in §12 if its wheel is unavailable.

**Reference model provenance.** `BIOMD0000000379` is downloaded once to
`models/published/BIOMD0000000379.xml` and accompanied by a manifest recording its source
URL, SHA-256, and retrieval date. The file is committed; it is small, and the reproduction
claim is meaningless if the reference can drift underneath it.

Repository layout follows the agreed full tree, but only the directories this slice needs are
created: `backend/organs/{base,hepatic,endocrine,renal,gastrointestinal,periphery}`,
`backend/simulation/{core,solvers,coupling,parameters,standards}`,
`backend/digital_human/state`, `backend/disease/metabolic`, `backend/pharmacology/{pk,pd}`,
`backend/{experiments,validation,registry}`, `models/published`, `tests/`, `docs/`.
Empty scaffolding for unused layers is not created.

## 12. Risks and fallbacks

| Risk | Fallback |
|---|---|
| **`libroadrunner` has no usable Windows wheel on the chosen interpreter.** The equivalence test depends on it. Wheel coverage is documented for 3.8–3.11 and unconfirmed for 3.12, which is why §5 pins 3.11. | If it still fails: translate the SBML to Python ODEs by hand and validate that translation against the figures published in the paper. Weaker — a human transcription is exactly what the test is meant to check — so this is a last resort, and the registry entry drops from *reproduced* to *transcribed, figure-checked*. |
| **The published T2D parameter set may not be a complete table.** The 2007 paper extends the model to type 2 diabetes using a smaller database; whether it prints a full parameter set has not been confirmed. | Verify against the paper before building scenario 2. If incomplete, implement the disease as an explicit perturbation of insulin sensitivity and beta-cell responsivity, and record it in the registry as *perturbation, not a sourced parameter set*. Do not present a hand-tuned set as published. |
| **Paper and curated SBML disagree.** Common in BioModels. | Record the discrepancy in the manifest and treat the paper as authoritative; do not silently resolve it. |

## 13. Left to the builder

- Solver selection and tolerances, subject to the numerical tests in §9.
- Coupling scheme — whether the modules are assembled into one combined right-hand side or
  stepped with an explicit exchange step — provided the equivalence and isolation tests both
  pass and modules never touch each other's state directly.
- On-disk format for trajectories and run records.
- Internal representation of units.
- Test organisation, fixtures, and plotting.

## 14. Open question for the next slice, not this one

Dalla Man's liver is a term in a whole-body equation, not a hepatocyte. The route from
molecular state to organ parameter — EVA's central research problem — is untouched here and
is deliberately out of scope. What this slice establishes is the machinery that route will
need to plug into.
