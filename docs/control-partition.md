# The control partition (WP-08)

WP-08 asks for the mechanisms that coordinate several organs at once:
autonomic regulation, the baroreflex, fluid homeostasis, thermoregulation,
glucose homeostasis, electrolyte homeostasis, acid-base control. Four of
those seven already existed in EVA before this package. This document
records what the other three became, what the reference turned out to be,
and the three things it cannot do.

## What already existed

| Area | Where it lives | Since |
|---|---|---|
| Autonomic regulation | `backend/organs/cardiovascular/control.py` (`NervousSystem`) | WP-04 |
| Baroreflex | the same module's `NeurohumoralControl` | WP-04 |
| Fluid homeostasis | `backend/organs/renal/regulation.py` | WP-06 |
| Glucose homeostasis | `backend/organs/metabolic/` | WP-01, WP-07 |

WP-06 had already restored the sympathetic drive into the nephron:
`Nervous_system__RSNA`, `alpha_map`, `alpha_rap` and `Renin__v_RSNA` are
computed rather than frozen, which is 28 of that reference's 41 previously
frozen variables. The 13 still frozen are the six Frank-Starling and
chamber weights, `FS_threshold`, `SV_max`, `Hct`, `RO_2` and `ksi_map`.

So WP-08's real work was electrolyte homeostasis, which WP-06 had recorded
as an absence, plus an honest accounting of thermoregulation and acid-base.

## The reference

Guyton, Coleman and Granger's 1972 overall-regulation model, deposited in
BioModels as **seventeen separate submodels** sharing one citation
(PMID 4334846), all `NON_CURATED`. All seventeen are pinned under
`models/published/control/` with a manifest recording each file's SHA-256,
its curation status, and the states it owns.

Pinning all seventeen rather than the three that filled gaps was deliberate:
the submodels read each other, and a partial deposit could not have been
checked for the consistency properties below.

### What was checked before they were merged

| Property | Result |
|---|---|
| Every file parses and loads in roadrunner | 17 of 17 |
| Each submodel's derivatives against roadrunner | relative 1e-12, all 16 with states |
| A quantity computed by two submodels | none, across 209 computed names |
| Constants carried by more than one file | 11 shared, all 11 agree |
| A topological order for the 176 assignment rules | exists; no algebraic cycle |
| The manifest's states against the files' rate rules | identical |

The formulas are read from the committed SBML and compiled. Nothing in this
package is a retyped equation.

## The partition is forced, not chosen

The nine organs are the strongly-connected components of the reference's
own cross-link graph. A component is the smallest group that cannot be
split without cutting a feedback loop, so the partition is a property of
Guyton's model and not a design decision:

| EVA organ | Submodels | States |
|---|---|---|
| `body_fluid_control` | aldosterone, antidiuretic hormone, autonomics, capillary dynamics, electrolytes, pulmonary fluid, pulmonary oxygen, red cells, thirst and salt appetite | 19 |
| `angiotensin_control` | angiotensin | 2 |
| `cardiac_adaptation` | heart hypertrophy | 3 |
| `non_muscle_flow_autoregulation` | non-muscle blood flow | 3 |
| `muscle_flow_autoregulation` | muscle blood flow | 2 |
| `vascular_stress_relaxation` | stress relaxation | 2 |
| `atrial_natriuretic_peptide_control` | atrial natriuretic peptide | 1 |
| `atrial_volume_receptors` | volume receptors | 1 |
| `heart_rate_and_stroke_volume` | heart rate and stroke volume | 0 (algebraic) |

**Body-fluid control cannot be cut into independent pieces.** Seventeen of
the reference's twenty-one cross-links stay inside it; only four cross an
organ boundary, carrying three signals — `ANM` from angiotensin into
body-fluid control, and `AUR` and `HMD` into heart rate and stroke volume.
That ratio is the evidence for calling it irreducible rather than merely
large.

Condensing a graph by its components always yields an acyclic graph, which
is what lets these assemble: EVA's engine refuses a cycle in the signal
graph, so a system that builds is a system whose loops were cut in the
right places. The engine orders them angiotensin → … → body-fluid control →
heart rate, every producer before its consumer.

**The nine organs exchanging signals compute the same floats, exactly, as
one undivided evaluation of the same 176 rules.**
(`tests/organs/test_control_partition.py`)

## The one structural defect, and its repair

`PA1 = piecewise(PA - EXE, CRRFLX > 1e-7, CRRFLX)`. The autonomics file
leaves `CRRFLX` at zero, so `PA1` — the pressure the baroreceptors see,
read by `ADHPA`, `AUB`, `AUC` and `AUN` — is zero. **As deposited, that
submodel's baroreflex sees no pressure at all**, and the antidiuretic
hormone's derivative is 144 against a state near 1.

The repair is not a guess. The antidiuretic-hormone file, frozen at the
same operating point, carries `PA1 = 103.525`, and `PA - EXE` in the merged
set is 103.525 to every digit. The reference says which branch was
intended. One flag is moved above its own threshold
(`control_network.SWITCH_REPAIR`) and nothing else.

With it, the hormone's derivative lands within 2% of what the pinned file
computes, and the autonomic adaptation states fall from driving hard
(`AU6` = 10.8) to near equilibrium (−1.7e-04). The restored network is more
self-consistent than the deposited one, which is the evidence that the
repair is right rather than merely tidier.

## What the cross-links say about the deposit

Each submodel was frozen at its own operating point and the seventeen were
never equilibrated together, so a link can disagree with its producer
without either being wrong. `control_network.consistency()` measures all
twenty-one: **nine agree to the last digit**, the rest differ by the
distance between two operating points. Judged on each quantity's own scale,
not relatively — a near-zero pulmonary driving pressure off by 5e-04 mmHg
is not a defect, which is the `worst_deviation` lesson from the endocrine
axes.

Of the 33 derivatives, 19 are untouched by restoring the links and 26 are
within 5%. Sodium balance changes sign (`NAE` +1.77e-03 → −6.62e-04), which
is what restoring thirst, aldosterone and the antidiuretic hormone to a
sodium balance should do.

## The three things this cannot do

**1. It does not close the loop on a circulation.** Every pressure the
control layer acts on is a constant in these files: systemic arterial at
103.525, right atrial at 0.0085, left atrial at 2, pulmonary arterial at
15.64 — each read by several rules and computed by none. These seventeen
are Guyton's control layer deposited without his circulatory core. The
control layer regulates constants. Searching for the restored union's
steady state reduces the residual by three orders of magnitude and does not
reach zero, drifting to a plasma volume of 10.3 L against a physiological
3.0, which is what a controller with no plant does. EVA has that plant in
its cardiovascular partition; joining them is blocked by the clock.

**2. The clock is unsettled, and the knob that looks like it is not one.**
`volume_receptors` defines `time` as seconds, `pulmonary_oxygen` as
minutes, eleven name a `time` unit they never define, and four define no
units at all. `tu`, frozen at 1 in eleven files and dividing a time
constant in seventeen rate rules, looks like the knob that would move this
model on to another clock. **It reaches only 17 of the 33 rate rules and
never touches the other 16, even through an assignment.** Setting it would
rescale half the system's time constants and leave the rest, and the result
would integrate without complaint while no longer being the reference.

**3. It is a right-hand side, not a trajectory.** The stiffness ratio at
the reference's own start is 9.8e10 — fastest time constant 3.4e-04,
slowest 3.3e07 — and one state begins at zero with a negative derivative,
so the submodels' own initial values are not a consistent state for the
coupled system. A consistent one cannot be found while the plant is absent
and the clock unsettled.

## Thermoregulation and acid-base: why there is nothing here

Both were searched for properly before being declared absent.

**Thermoregulation.** BioModels searches for thermoregulation, body
temperature, heat production, fever and hypothermia return an interleukin-21
PK/PD study in monkeys and two cellular thermal-dose models; the Physiome
Model Repository returns the same monkey study. The Physiome module library
has a CC0 `thermal_volume` component — one well-mixed volume of given heat
capacity — but its own citation file marks it unpublished with a
placeholder reference. HumMod has thermoregulation and its licence reserves
modification and redistribution to the licensee; partitioning a model is
modification. Physiomodel (BSD-3) and the Pulse Physiology Engine
(Apache-2.0) both carry it and are openly licensed, but one is acausal
Modelica and the other a C++ engine, and EVA can load neither without a
solver layer it has not built.

**Acid-base.** The BioModels and Physiome matches for acid-base,
bicarbonate and pH regulation are epithelial transport models of the rat
distal tubule and outer medullary collecting duct (Weinstein 1998, 2000;
Chang and Fujita 2001) and a pancreatic duct secretion model: tubule-level,
mostly rat, not human whole-body regulation. Guyton 1972 has no acid-base
submodel, so pinning its control layer did not bring one.

Transcribing Stolwijk or Fiala by hand is the one route left for
thermoregulation, and this project does not retype formulas.

## Where to look

| | |
|---|---|
| Pinned files and manifest | `models/published/control/` |
| Loader, drift check, per-submodel reproduction | `backend/simulation/standards/control_reference.py` |
| The merged network, consistency, repair, findings | `backend/simulation/standards/control_network.py` |
| The nine organs and their assembly | `backend/organs/control/partition.py` |
| All 209 rules, traced | `research/literature/control_equation_traceability.csv` |
| What is claimed and what is absent | `backend/registry/entries.py` |
