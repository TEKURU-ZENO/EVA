# The organ contract, version 2

Version 1 enforced **structure**. A module could not read a pool it had not
declared, write a flux to one it had not declared, or publish a signal it had
not declared, and `OrganSimulator.step` did the enforcing so the guarantee did
not rest on the coupling engine remembering to be careful.

Version 2 adds declarations about **what a module is and what it needs**, each
with enforcement behind it. A declaration nothing checks is decoration, and a
decoration in a scientific codebase reads like a guarantee while being a
comment. Every item below either refuses something or changes what the engine
does.

The glucose reference system's equivalence result is unchanged by all of it:
**1.728620e-09** on plasma glucose and **1.003468e-08** on plasma insulin
against the pinned BIOMD0000000379 trajectory, the same digits as before V2.
That is the point of the constraint, not a happy result: a contract upgrade
that moved the number would have been a change to the model.

## What a module declares

| Declaration | What enforces it |
|---|---|
| `evidence()` | Defaults to `UNVALIDATED`. `unvalidated_components` labels a run that includes an unvalidated module even when the registry has no entry for it; `conflicting_evidence` refuses a module whose tier contradicts the registry entry covering it. |
| `capabilities()` | Compared at assembly against `used_capabilities()`, which is derived from the other declarations. A mismatch in either direction raises `UndeclaredCapability`. |
| `conserved_quantities()` | The engine merges them by name and refuses a declared rate that `get_outputs()` does not report. `backend.validation.conservation` closes any declared book without knowing what an organ is. |
| `transported_pairs()` | A transfer to an undeclared pair raises. The engine applies one rate with opposite signs, so the two ends cancel bit-exactly. |
| `signal_units()` / `required_signal_units()` | Checked where a signal crosses between modules. A mismatch raises at assembly, before the first evaluation. |
| `signal_conversions()` | The only conversion EVA performs. It names both units, the factor, and why converting is correct; the note is required. |
| `events()` / `apply_event()` | The engine finds the crossing with the solver's root-finder, stops at a terminal one, applies the module's effect, and restarts. The effect is held to the module's interface: its own variables, and only pools it declared. |
| `delayed_signals()` | The engine serves the value from a recorded history and caps the solver's step at the shortest lag. A delayed dependency creates no ordering constraint, which is how a delay legitimately breaks a cycle. |
| `implicit_signal_guess()` | Opting a signal cycle into being solved rather than refused. Every module in the cycle must opt in, and each must supply a starting value for every cyclic signal it publishes. |

`required_pools`, `contributed_pools`, `provided_signals`, `required_signals`,
`non_negative_state`, `breakpoints`, `max_step` and `initial_state` are
unchanged from V1.

## What the engine does differently

* **Transport** is applied inside the contributing module's own turn, so a
  module that switches from two fluxes to one transfer adds its contributions
  in the same order and the sum does not move.
* **Signal units** are resolved once at assembly. Conversions are compiled to
  `(signal, factor, offset)` tuples so the right-hand side does no lookups it
  can avoid.
* **Events** take a separate run path, used only when some module declares
  one. A system with no events takes exactly the path it took before events
  existed.
* **Delays** are served from a per-integration history, cleared when the
  right-hand side is built.
* **Cycles** are grouped by strongly connected component, not by "everything
  still waiting" -- a module downstream of a cycle is stuck too, and folding
  it in would make it iterate as part of an algebraic system it has nothing to
  do with.

## What this does not do

Stated here rather than discovered later.

* **The delay is not a delay-differential solver.** The history is built from
  right-hand-side evaluations, which an adaptive solver makes at times it later
  discards; `SignalHistory.record` drops anything at or after each new time, on
  the assumption that a forward integrator's rejected probes lie ahead of its
  accepted points. The delayed value is linearly interpolated, so it carries an
  error first order in the step. A result that turns finely on a lag should be
  checked against a real DDE solver.
* **Implicit cycles are solved by Picard iteration.** It converges for a loop
  whose gain is below one and not otherwise. A loop that will not settle raises
  `ImplicitSignalsDidNotConverge` and names the signals, which is a better
  answer than a number nobody can defend. A Newton solve would be more general
  at the cost of a root-find inside every right-hand-side evaluation.
* **Unit conversion is still refused by default.** V2 did not relax
  `units.py`'s rule; it added the explicit, reasoned alternative the rule's own
  error message already pointed at.
* **`backend/validation/balance.py` is still there.** It knows glucose by hand
  and the generic validator knows nothing, and a test asserts the two agree to
  1e-12. The hand-written one is what the reproduction claim was checked with,
  so it stays as the reference rather than being replaced by the thing it is
  meant to check.

## The cycle the audit worried about

A repository audit asserted that the engine's topological ordering "will not be
sufficient for every physiological feedback system", drawing cardiac output ->
renal perfusion -> fluid balance -> blood volume -> cardiac preload -> cardiac
output. `tests/coupling/test_feedback.py` builds exactly that loop and runs it
**on the unchanged V1 engine**: it assembles, settles on its analytic steady
state to 1e-6, and corrects a fourfold disturbance. A pool imposes no ordering
on its readers, because it closes the loop by integration over time rather than
within one evaluation of the right-hand side, so there was never anything for a
topological sort to reject.

What the engine does reject is a cycle in *instantaneous signals*, and that
rejection is correct. V2 keeps it as the default and adds the opt-in for the
genuine case: two quantities defined in terms of each other at the same instant,
which is an algebraic system and is solved as one.
