# Partitioning the cardiovascular reference

How `MODEL2202160001` — one monolithic SBML file, 109 variables, 10 events,
21 modules by name — became 23 EVA modules that reproduce it pointwise.

The reference: Kutumova, Kiselev, Sharipov, Lifshits & Kolpakov (2021),
*Frontiers in Physiology* 12:746300, open access. BioModels records the entry
as **NON_CURATED**; there is no curated whole-circulation model on BioModels
at all. The file is SHA-256 pinned in
`models/published/cardiovascular/manifest.json` and every load is
checksum-gated.

## The finding

**The reference's dependency graph is acyclic variable by variable and
cyclic module by module.** EVA orders modules, not variables, so the
partition cannot simply follow the reference's own module names.

`Systemic_arteries` is the clearest case. It publishes `P_AL`, the systemic
arterial pressure, which almost everything upstream reads — the baroreceptor
drive, the renal perfusion chain, the left ventricle's afterload. It also
publishes `F_ALVL`, the systemic capillary flow, which needs the venous
pressure and therefore everything downstream. Taken as one module, systemic
arteries must be evaluated both before and after the rest of the systemic
circuit. Taken as individual equations, there is no cycle: `P_AL` depends on
nothing that depends on `F_ALVL`.

Three resolutions, each chosen on evidence rather than taste.

### 1. Shared integrated state goes in pools, not signals

A pool imposes no evaluation order, because its value is known before the
right-hand side starts. Every cycle that ran through `H` (heart rate drive),
`AT1_ANGII`, `DO_2`, `VO_2` or the cardiac timing dissolved once those
quantities became pools rather than published signals.

The uncomfortable part: this makes pools of variables that are discrete and
event-set, not continuous — `Systole_L`, `Systole_R`, `Cycle_Time`,
`Cycle_Length`. A pool is normally a physical quantity with a unit and a
conservation story. These are phase flags with no such story, and
`backend/simulation/coupling/circulation.py` says so in its own docstring
rather than dressing them up.

### 2. Split at the seam where a module's signal set forces a false cycle

Four moves, which is why there are 23 modules and not 21:

| Moved | From | To | Because |
|---|---|---|---|
| `LA_PULSE`, `RA_PULSE` | the ventricles | new `LeftAtrium`, `RightAtrium` | the atrial pulse is read by the ventricle whose module computed it |
| `F_ALVL`, `F_ARVR` | the arteries | the microvessels | the conductance `Y_ALVL` that governs the flow already lives there |
| `Fi_filsod`, `Fi_md_sod` | `Sodium` | `GlomerularFiltration` | `sigma_tgf`'s rate rule reads the macula densa flow, which reads `GFR` |
| the sodium submodel | one module | `SodiumDistribution`, `TubularSodium` | plasma concentration is read upstream, tubular handling downstream |

No equation changed in any of these. What changed is which module owns it,
and `research/literature/cardiovascular_equation_traceability.csv` records
the move rule by rule.

### 3. Events needed signals

Four of the reference's ten triggers and two of its effects read a
*pressure*. A pressure in this model is an assignment rule owned by a
compartment, not a state variable. A trigger restricted to pools and its own
module's state would have had to recompute another module's equation to find
its own crossing. So `EventTrigger` and `apply_event` gained a `signals`
argument, restricted to what the module declared it requires plus what it
publishes itself — an event is not a way around the interface.

Result: `cardiovascular_system()` assembles 23 modules with **no implicit
groups**. No Picard iteration stands in for an ordering the model does not
require.

## What the reference does not run

41 variables are declared non-constant and then given no rule and no event
assignment. They are frozen, whatever the paper says about them:

- **All of aldosterone** (6 of its 9 variables; the other 3 are real
  constants). The RAAS is open-loop downstream of angiotensin II.
- **Renin secretion and its three gains** — so it is open-loop upstream of
  angiotensin I as well.
- **The entire distal tubular regulatory layer**: every sodium reabsorption
  fraction and every gain modulating it. The kidney's sodium handling
  responds to nothing.
- **The thirst arm**: ADH concentration and plasma osmolality.
- `RSNA`, `alpha_map`, `alpha_rap` in the nervous system.

**EVA reproduces the encoding, not the paper.** Writing the paper's
equations in would make the renal and endocrine modules something this
reference can no longer check, and the reproduction claim would quietly
become unfalsifiable. The gap is recorded in
`research/literature/cardiovascular_frozen_variables.csv`, generated from
the file, and asserted by name in
`tests/registry/test_cardiovascular_traceability.py`.

**Twenty-eight of the forty-one are no longer frozen — elsewhere.** WP-06
recovered their equations from the authors' own repository, pinned by commit
with a checksum per diagram, and put them in a second layer that leaves every
module described here untouched: `backend/organs/renal/regulated.py`, assembled
by `backend/organs/renal/regulated_system.py`. The reasoning above is why that
layer is separate rather than merged. Each restored equation is checked against
the constant this encoding froze it at — which is the value the equation takes
at this encoding's operating point, a target nobody chose — and the regulated
system lands on the same whole-kidney operating point as the partition
described here. The remaining thirteen are genuine constants of the model, not
omissions; `research/literature/renal_equation_traceability.csv` has the
restored twenty-eight with their formulas and how far each landed.

Two further rules — `R_a_dyne` and `R_e_dyne`, resistances restated in
dyne·s·cm⁻⁵ — are read by nothing at all. Reproduced anyway, and pinned as
the *only* two, so a rule becoming dead in future is noticed.

## Blood volume stays algebraic

The reference closes blood volume by subtraction:
`V_VL = V − V_AL − V_AR − V_HL − V_HR − V_VR`. A sixth volume pool with
transports in and out would be EVA's natural form and would make
conservation structural. It would also not reproduce the reference: the two
forms agree only to integration accuracy, and that error would propagate
into every pressure reading the venous volume.

The reference's form is kept. The asymmetry shows up as two plain fluxes
among four transports, and `tests/organs/test_circulation_closure.py`
measures what the choice is worth.

## What the events exposed in the engine

Running the partition for the first time hit the firing cap at t = 0.09 s.
Six of the reference's ten events are *recorders*: they capture a flow at a
valve crossing and change nothing their own trigger reads. A root-finder
that resumes exactly at the crossing finds the same root again, for ever.

Closing that needed three things, all now pinned by
`tests/coupling/test_event_rearming.py`:

1. **Re-arming.** A terminal event that fires is disarmed and re-arms only
   once its trigger has become false, which is SBML's own rule. The
   direction is what makes "false" definable, so a terminal event must now
   declare one.
2. **The crossing state.** `_run_with_events` was resuming from the last
   *sampled* column of the segment, not the interpolated crossing — a
   pre-existing defect that computed each effect from the wrong instant and
   rewound the state while advancing the clock. It was invisible to the
   existing tests because their effects were absolute assignments; a
   relative one (`level := 2 * level`) showed a 41% error.
3. **Coincident crossings.** `solve_ivp` reports a step's roots only up to
   the first terminal one, so a second event on the same instant never
   appears at all. Both ventricles record a peak flow on `Systole == 1`; the
   engine now detects the coincidence itself by asking which armed event was
   false when the segment opened and is true at the crossing.

## The claim

Assembled through the coupling engine, the 23 modules reproduce the
monolithic encoding pointwise:

| | worst deviation | criterion |
|---|---|---|
| 40 state variables | 2.6 × 10⁻⁶ | 10⁻⁴ |
| 71 derived observables | 2.8 × 10⁻⁵ | 10⁻⁴ |

excluding the two gated peak-flow observables the manifest already excludes.
Tested in `tests/validation/test_cardiovascular_equivalence.py` against a
committed trace of the monolith pinned at rtol 10⁻⁹.

The residual is dominated by event timing, not by the right-hand sides: the
smooth renin–angiotensin chain agrees to ~10⁻¹⁴ while the valve-reset
ventricular volumes sit at ~10⁻⁶. That ordering is itself an assertion in
the equivalence test, because it localises the remaining difference and
would catch a future change that made the equations themselves disagree.
