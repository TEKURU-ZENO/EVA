# Dalla Man, Rizza & Cobelli (2007) — review status

**Status: NOT REVIEWED. The paper has not been obtained.**

> Dalla Man C, Rizza RA, Cobelli C. *Meal simulation model of the glucose–insulin
> system.* IEEE Trans Biomed Eng. 2007;54(10):1740–1749. doi:10.1109/TBME.2007.893506

This file exists so that the gap is a documented item with a name, rather than an
absence a reader has to notice. WP-01 is **not closed**.

## What was actually done

Every equation and every parameter in EVA's glucose slice was transcribed from
the curated SBML encoding, not from the paper:

| | |
|---|---|
| Source | BioModels `BIOMD0000000379` |
| File | `models/published/BIOMD0000000379.xml` |
| SHA-256 | `89001a3eb4a00c298e59ffa95bc97d49c5bdbe9a65e60063c8d81163012528a6` |
| Retrieved | 2026-12-24T15:35:31Z |
| Extracted | 12 rate rules, 17 assignment rules, 40 parameters |

The transcription is machine-checkable in both directions:

- `research/literature/equation_traceability.csv` — every rule, its SBML
  formula, and the EVA module that owns it.
- `research/literature/parameter_traceability.csv` — every parameter, its SBML
  value, and the EVA parameter set that holds it.
- `tests/registry/test_traceability.py` — fails if either table drifts from the
  model or the code.

The `paper_equation` and `paper_value` columns in both tables are **empty**, and
every row carries `UNVERIFIED - source paper not obtained (IEEE paywall)`.

## The evidence claim this supports

EVA's glucose–insulin system is **reproduced against the pinned SBML
implementation**, to 1.729e-09 relative on plasma glucose and 1.003e-08 on
plasma insulin.

It is **not** independently verified against the original published equations.
A curated SBML file is a secondary source, and this one is known to differ from
the paper's structure in at least three places — see `discrepancy_ledger.md`.

Nothing in this repository may state or imply that the paper was checked.
`tests/registry/test_traceability.py::test_no_row_claims_the_paper_was_checked`
enforces that for the generated tables; the rest is on the reader of a diff.

## What closing WP-01 requires

1. **Obtain the paper** through an authorized route — institutional access, an
   IEEE subscription, or purchase. This is the blocking step and it is not one
   an automated agent can take.
2. Fill the `paper_equation` column for all 29 rules.
3. Fill the `paper_value` column for all 40 parameters, with units.
4. Confirm the 12 initial conditions.
5. Resolve each entry in `discrepancy_ledger.md` against the paper's own text —
   in particular the renal excretion rule, where EVA currently implements a
   form the curated file does not contain.
6. Replace `PAPER_STATUS` in `backend/registry/traceability.py` per row, and
   update `paper_cross_check` in `models/published/manifest.json`.
7. Have someone other than the transcriber check the result. A transcription
   reviewed only by its author shares the author's misreadings.

Steps 2–6 are mechanical once step 1 is done; the tables are already shaped to
receive them.
