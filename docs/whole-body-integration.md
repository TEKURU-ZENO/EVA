# The whole-body union: what joins, and what does not

WP-10 asked for the cardiovascular, respiratory, renal, endocrine,
gastrointestinal, hepatic, pancreatic, peripheral metabolic and adipose
components to "operate as one coupled physiological system and produce
reference-consistent whole-body trajectories", preserving mass balance,
unit consistency and reproducibility.

This document records what that produced, including the part that is a
negative result. The negative result is the more useful half.

## What was already there

`integrated_system` already held the cardiovascular, renal, endocrine and
metabolic organs in one engine with WP-06's nephron swaps applied: 49
modules, 99 states, 68 pools. WP-10 adds the last three partitions —
respiratory, control and adipose — and nothing here rebuilds any partition.

## Integration is where stand-ins stop being free

Every partition validated alone had to supply, from somewhere, the
quantities its own reference does not compute. Alone, a held value is
honest: it is declared, and its module says `UNVALIDATED`. In a union it
becomes a claim competing with a mechanism, and the engine says so — it
refuses a signal with two producers.

Across all 67 modules there were **exactly two** such collisions, and
**no signal left without a producer**.

### 1. Arterial oxygen content

The cardiovascular reference computes it as `He * C_H * SpO_2 / 1000` with
the saturation **pinned at 0.98**, because that model has no lungs. The
respiratory partition computes it from alveolar gas and the Spencer curves.

WP-07 had already built `OxygenCoupledTissueMetabolism`, which takes the
measured saturation instead of assuming it — **and nothing used it.** Until
this assembly the cardiovascular system still ran on the constant.

In the union the respiratory mechanism owns `arterial_oxygen_content`, and
the cardiovascular copy becomes `cardiovascular_arterial_oxygen_content`:
still computed, still the reference's own `AO_2`, no longer claiming to be
the body's.

### 2. Pulmonary blood flow

`RespiratoryBoundary` holds it when the lungs run alone.
`PulmonaryFlowBridge` computes it from the cardiovascular pulmonary
capillary flow, converting mL/s to m³/s. In the union the bridge owns it
and the boundary stops supplying it.

### The achievement

**The cardiorespiratory loop is now closed in both directions** — the first
assembly in which it is:

| direction | carrier | what it replaces |
|---|---|---|
| lungs → circulation | `arterial_oxygen_saturation` | a constant 0.98 |
| circulation → lungs | `pulmonary_blood_flow` via the bridge | a held value |

Both ends were validated pointwise against their own references before
being joined. What is new is that they are joined.

## The two assemblies

| | modules | states | integrates |
|---|---|---|---|
| `whole_body_system` | 67 | — | no |
| `trajectory_system` | 58 | 123 | yes, verified to t = 60 |

The difference is exactly the nine Guyton control organs, named in
`TRAJECTORY_EXCLUSIONS`. The structural union exists because "the
interfaces agree" is a real claim worth making and testing; the trajectory
union exists because the control layer cannot carry a trajectory and a
whole-body run that diverges is worse than one that declares its exclusion.

## The negative result

**The eight metabolic organs share nothing with the other fifty.** No
signal in either direction. No pool in either direction. Measured across
the whole union, not assumed.

```
signals metabolic publishes that the rest reads: NONE
signals the rest publishes that metabolic reads: NONE
pools  metabolic contributes that the rest requires: NONE
pools  the rest contributes that metabolic requires: NONE
```

So the assembly is **one system in the engineering sense and two in the
physiological one**. Cardiac output does not reach hepatic perfusion. A
meal does not reach the circulation. The glucose trajectory inside the
union is identical to the standalone partition's to 1e-6 relative — which
is the only reference consistency the union can honestly claim, and is
simultaneously the symptom: it is identical *because nothing touches it*.

WP-10's engineering deliverable — one engine, agreeing interfaces, mass
balance, reproducibility — is met. Its physiological criterion is met for
the cardiovascular, respiratory, renal and endocrine half and **not** for
the metabolic half.

### Why joining them is not a matter of adding a signal

The two halves keep **different time bases**:

- the cardiovascular half is written in **seconds**, and the renal,
  endocrine and body-fluid modules carry an explicit `time_scale`
  (60 s/min, 3600 s/h) to convert their rates into it;
- the metabolic half is written in **minutes** (`1/min`, `mg/kg/min`) and
  converts nothing.

The engine integrates one time variable. So one unit of `t` is a second to
the heart and a minute to the liver. Two independent measurements agree:

1. the glucose states in the union match the standalone partition exactly,
   so the metabolic half is advancing in minutes;
2. the right ventricle's events fire at **1.32 beats per unit of t**, which
   is **79 per minute if the unit is a second** — a physiological heart
   rate.

The engine checks the units of every signal and not the time base those
units are *per*. Nothing crosses between the halves today, which is exactly
why this has been harmless — and it stops being harmless with the first
signal that does.

## What else the union cannot do

- **A trajectory including systemic control.** The Guyton layer fails at
  ten minutes with the solver's own "Result too large", *alone*, with no
  union around it. WP-08 measured its stiffness ratio at 9.8e10 and found
  its circulatory plant never deposited. Inherited, not caused here.
- **A meal horizon.** The circulation is beat-resolved: the right ventricle
  alone declares five terminal events per cardiac cycle, and a 420-unit run
  reaches the engine's thousand-event guard at t = 151.9. Seven hours needs
  a cardiac-averaged circulation or a multi-rate integrator. Neither is
  built, and neither should be faked by loosening the guard.
- **The venous side of the gas loop.** Three values stay held and nothing
  can compute them: mixed venous oxygen content, mixed venous carbon
  dioxide content, the peripheral chemoreceptor firing rate. `STILL_HELD`
  names all three, and the module supplying them declares itself
  `UNVALIDATED`. The circulation is not yet a circuit.

## Why subclasses rather than edits

Each partition's reproduction rests on the module it was validated with.
Editing `TissueMetabolism` or `RespiratoryBoundary` in place would trade a
verified reproduction for an unverified coupling, and every standalone
builder would change under every earlier test. The swaps live at the
integration site, where the decision belongs and where a reader can see
which stand-in stopped being exercised.

## Where to look

| file | what it holds |
|---|---|
| `backend/organs/body/whole_body.py` | both assemblies, the swaps, the exclusions |
| `tests/organs/test_whole_body.py` | the structural claims and the negative result |
| `backend/organs/respiratory/coupling.py` | WP-07's two coupled classes |
| `docs/control-partition.md` | why the control layer has no trajectory |
