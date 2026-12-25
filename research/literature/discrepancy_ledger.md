# Scientific discrepancy ledger

Places where EVA's implementation does **not** match the curated SBML it was
transcribed from. Each is deliberate and each is a standing claim about the
reference model that no one has yet checked against the paper.

Generated from `models/published/manifest.json`; that file is the machine-
readable copy, this one is the reviewable one.

---

## A caveat that applies to all three

Each entry below has a "what the paper does" claim. **None of those claims
comes from reading the paper** — it has not been obtained
(`dalla_man_2007_review.md`). They are inferences from the curated file's own
leftovers: parameters that are declared and then referenced by no rule.

That inference is strong but it is still an inference. `k_e1 = 0.0005` and
`k_e2 = 339.0` sitting unused next to a hardcoded `E = 0` is good evidence that
a rule was dropped in curation. It is not evidence of what that rule's exact
form was. Read every "paper" row below as *reconstructed*, not *verified*.

---

## D-01 — Renal glucose excretion

| | |
|---|---|
| Quantity | `E` |
| Severity | **Highest of the three.** The only one that changes a number in any scenario EVA runs. |

**SBML:** `E = 0`, hardcoded as an assignment rule. `k_e1 = 0.0005` and
`k_e2 = 339.0` are declared and referenced by nothing.

**Reconstructed paper form:** a threshold process on plasma glucose mass, `k_e1`
the rate and `k_e2` the threshold.

**EVA implements:** the threshold form, using the file's own `k_e1` and `k_e2`
(`backend/organs/renal/kidney.py`).

**Effect on the baseline:** none. `G_p` peaks at 308.216 mg/kg against a
threshold of 339.0, so the rule evaluates to zero throughout and equivalence
with the SBML is unaffected.

**Effect elsewhere:** real. The type 2 diabetes scenario reaches `G_p` = 377.91,
crosses the threshold, and excretes. **In that scenario EVA deliberately
diverges from `BIOMD0000000379`.** That divergence is intended, and it is the
one place where a reader comparing EVA against the pinned file will find a
difference that is not a bug.

**Open:** confirm the exact functional form and whether `k_e2` is a threshold on
plasma glucose *mass* (`G_p`, mg/kg) or *concentration* (`G`, mg/dL). EVA
assumes mass. A unit misreading here changes when the kidney engages.

---

## D-02 — Beta-cell provision, lower bound

| | |
|---|---|
| Quantity | `Y` |
| Severity | Low — unreached in every scenario run so far. |

**SBML:** `dY/dt = -alpha * (Y - beta * (G - G_b))`, no floor. `S_b_minus = -1.8`
declared, referenced by nothing.

**Reconstructed paper form:** the provision target is floored at `-S_b`, which
is what keeps portal secretion at or above zero when glucose is low.

**EVA implements:** the floor, using the file's own `S_b`
(`backend/organs/endocrine/pancreas.py`).

**Effect on the baseline:** none. Provision ranges −0.377…7.087 against a floor
of −1.8.

**Open:** whether the floor is `-S_b` or `S_b_minus` used directly. Both are
−1.8 here, so no scenario can currently tell them apart.

---

## D-03 — Endogenous glucose production, lower bound

| | |
|---|---|
| Quantity | `EGP` |
| Severity | Low — unreached, but the unclamped form is unphysical wherever it is reached. |

**SBML:** `EGP = k_p1 - k_p2*G_p - k_p3*I_d - k_p4*I_po`, unclamped; the rule can
return a negative production rate.

**Reconstructed paper form:** EGP is constrained non-negative.

**EVA implements:** clamped at zero (`backend/organs/hepatic/liver.py`). A liver
that consumes glucose through its *production* pathway is wrong in any scenario
that reaches it, independently of what the paper says.

**Effect on the baseline:** none. EGP ranges 0.628…1.879 mg/kg/min.

**Open:** nothing blocking. The clamp stands on physiology, not on the paper.

---

## How to close an entry

Obtain the paper, read the rule, then either delete the entry (the file and the
paper agree, EVA follows both) or rewrite it as a confirmed defect in the
curated file with the paper's equation quoted. Until then all three stay open,
and the renal one in particular should be re-read before anyone relies on a
scenario that crosses the threshold.
