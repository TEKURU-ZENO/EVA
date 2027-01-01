# Adipose tissue, and the metabolism WP-09 pins around it

WP-09 asked for two things. Broad: extend the meal model into lipid and
protein metabolism, amino-acid transport, glycogen, fatty-acid oxidation,
ketones, energy expenditure, meal composition, nutrient absorption and gut
hormones. Narrow and named as the priority: *"connecting adipose tissue to
hepatic and muscular metabolism. Adipose tissue should become an actual
independently modelled component, rather than merely a missing organ
registry entry."*

Both are done, and the second is done to the bit. This document records
what was built, what was pinned and not built, and what was searched for
and does not exist.

## Adipose tissue is now an organ

The registry used to carry this sentence: *"No adipose tissue as a
compartment. Fat's contribution appears only inside lumped peripheral
glucose uptake."* It is gone, and a guard in
`tests/registry/test_coverage.py` keeps it from quietly returning.

`backend/organs/adipose/` carries six states, from Sips 2015
(MODEL1806080001, PMID 26356502):

| id | name | what it is |
|---|---|---|
| `species_1` | `I_d4` | first stage of the insulin delay chain |
| `species_2` | `I_d5` | second stage |
| `species_3` | `I_d6` | third stage |
| `species_4` | `NEFA` | plasma non-esterified fatty acids |
| `species_5` | `N_d1` | the delayed fatty-acid signal |
| `species_6` | `I_d7` | a second, slower insulin state |

The real names live only in SBML `name` attributes; the ids say nothing.
The fatty-acid balance is insulin-independent clearance, insulin-dependent
clearance, constant basal lipolysis, and a meal appearance term that is a
**quartic polynomial in time** — the deposit's own fit to measured
postprandial appearance, not a mechanism, and nothing here pretends it is.

The equations are compiled from the committed SBML by
`backend/simulation/standards/lipid_network.py` and none is retyped. They
reproduce the deposit **exactly — zero difference, not a tolerance — at
every one of four hundred points across a seven-hour postprandial window**,
checked against roadrunner.

The pool starts at 410 in the file's units, a fasting plasma NEFA in
micromoles per litre. After a meal it falls to a nadir near 159 as insulin
suppresses lipolysis, then rebounds past baseline to around 600 as insulin
falls. That shape is the reason the deposit exists.

### Why the fatty-acid pool is not an EVA pool

A pool is a mass in a shared compartment that several organs draw on. The
liver and periphery do read a fatty-acid quantity here — but they read
`species_5`, the *delayed* signal, not the pool. The pool itself is read
only by its own clearance terms. A delay is a signal, not a compartment,
so publishing the pool as shared would claim a coupling the reference does
not have.

## The two arms

Both are in the reference. Neither was invented here, and both gains are
read from the deposit at assembly time.

**Adipose to liver.** Endogenous glucose production gains an additive term:

```
EGP = (k_p1 - k_p2*G_p - k_p3*I_d - k_p4*(I_po + .../gamma)) + parameter_3 * species_5
```

A fatty-acid load raises hepatic glucose output. `parameter_3` = 4.0448e-4.

**Adipose to muscle.** The maximal insulin-dependent uptake rate *divides*
its remote-insulin term by the same signal:

```
V_mmax = (1 - part) * (V_m0 + parameter_4 * X / species_5)
```

A fatty-acid load lowers the ceiling on glucose disposal. `parameter_4` =
20.7635.

Finding this took a dependency closure, not a search for direct mentions.
Read naively, `species_4` is mentioned only by its own clearance and the
coupling looks one-way — glucose driving lipid. The closure shows `G_p`,
`G_t` and `I_po` all reach `species_5`, and the arms above are how.

Both are **opt-in**: `Liver(nefa_signal=..., nefa_coefficient=...)` and
`Periphery(nefa_signal=..., nefa_coefficient=...)`, following the
`suppression_signal` pattern already in the liver. With the arguments left
out, both organs are exactly the published Dalla Man organs, which is why
Reference Experiment 001 still reproduces at 1.7e-09.

## The assembled system

`lipid_coupled_system()` builds eight modules and **eighteen states — the
same eighteen the deposit carries**: twelve glucose states in the organs
that already existed, six in adipose.

That it assembles at all is the structural claim. The engine refuses a
cycle in the signal graph. Adipose reads plasma insulin as a *pool* and
publishes the fatty-acid *signal*, so the loop closes through the blood
rather than through the graph, and adipose sorts first in the evaluation
order, ahead of both organs that read it.

Wiring it in moves glucose in the direction the physiology predicts:

| minutes | uncoupled | coupled | difference |
|---|---|---|---|
| 60 | 306.4 | 305.9 | −0.5 |
| 120 | 274.2 | 250.6 | −23.6 |
| 180 | 218.5 | 193.0 | −25.4 |
| 300 | 179.0 | 185.8 | +6.8 |
| 420 | 171.6 | 183.0 | +11.4 |

While the fatty-acid pool is suppressed, the uptake ceiling rises and
glucose runs *below* the uncoupled model. Once the pool rebounds above
baseline, the ceiling falls, production rises, and glucose runs *above* it.
That is the Randle effect, emerging from two coefficients in a deposit
rather than from anything asserted here.

## What this is not: the mixed parameterisation

**Sips 2015 is not Dalla Man 2007 plus six equations.** Ten of the twelve
glucose rate rules are byte-identical and the other two gain clamps — but
at least **twenty-two shared parameters were refit**, several by orders of
magnitude:

| parameter | Dalla Man | Sips |
|---|---|---|
| `k_abs` | 0.057 | 16.75 |
| `k_p3` | 0.009 | 1.57e-11 |
| `part` | 0.2 | 0 |
| `d` | 0.01 | 0.232 |
| `cc` | 0.0032 | 1.08e-4 |

EVA's glucose organs carry Dalla Man's values, because Reference
Experiment 001 pins them there. Adipose carries Sips's. So the coupled
assembly runs **the mechanism of Sips on the numbers of Dalla Man**: useful
for asking what the coupling does, and not a quantitative reproduction of
either paper. The registry records that as an absence rather than letting
the mixture pass for a result, and a deliberate Sips parameter set — not a
blend — is what reproducing Sips would need.

## The nine deposits

| key | id | curation | covers |
|---|---|---|---|
| `glucose_nefa` | MODEL1806080001 | NON_CURATED | lipid metabolism, lipolysis, adipose |
| `weight_dynamics` | BIOMD0000000901 | CURATED | energy expenditure, fat and lean mass |
| `meal_response` | MODEL2403070001 | NON_CURATED | meal composition (E-DES 1.0) |
| `adipocyte_normal` | BIOMD0000000448 | CURATED | adipocyte insulin signalling, normal |
| `adipocyte_diabetic` | BIOMD0000000449 | CURATED | the same, diabetic |
| `hepatic_glucose` | BIOMD0000000633 | CURATED | glycogen synthesis and degradation |
| `fatty_acid_oxidation` | BIOMD0000000505 | CURATED | β-oxidation |
| `metabolic_syndrome` | MODEL1803200001 | NON_CURATED | integrated glucose and lipid |
| `energy_pools` | BIOMD0000000579 | CURATED | whole-body energy pools (HEPNet) |

Six of nine are CURATED — better provenance than WP-08's set, where
BioModels had certified nothing. Every one parses, loads, integrates, and
has a derivative for every state it declares; all nine verify by SHA-256.

**One deposit was rejected after inspection.** Koenig 2012
(MODEL1204270001), hepatic glucose metabolism, carries 35 reactions, **zero
kinetic laws and zero parameters**. Nothing in it can be integrated. Its
title was right and its contents were empty, which is why the check reads
the file rather than the label. Glycogen comes from Bulik 2016 instead.

### Two roadrunner conventions, established against the files

- A **reaction network** answers a `NAME'` derivative selection.
- A **rate-rule deposit** holds its states as boundary species and answers
  that selection with a column literally named `ERROR` — it does not raise.
  Those go through `getRatesOfChange()` paired with
  `getRateRuleSymbols()`, an ordering validated against central
  differences of each deposit's own trajectory (agreement to 1.9e-08 or
  better).
- `getRatesOfChange()` is **not** aligned with `getFloatingSpeciesIds()`.
  Pairing them silently mismatches every value.

A probe that only checked whether `simulate` raised reported the first
convention as working for both. It does not.

## Declared absences

Each was searched for before it was declared, and the searches are recorded
in `metabolic_reference.not_pinned()`.

- **Ketone metabolism.** Searches for "ketone body", "ketogenesis" and
  "beta-hydroxybutyrate" return one model between them, a genome-scale
  cardiac reconstruction. Chow and Hall carry a ketone term inside energy
  balance, as a fraction of fat oxidation rather than a pool.
- **Gut hormones and the incretin effect.** "GLP-1",
  "glucagon-like peptide" and "incretin GLP-1" return *no models at all*.
  Whatever incretin effect EVA has is fitted inside the Dalla Man
  secretion parameters and is not separable from them.
- **Whole-body protein and amino-acid turnover.** Searches return a rat
  vitamin-A model, microbial genome-scale networks, and intracellular
  kinase cascades. Chow and Hall carry lean mass; a lean mass is not a
  protein balance.
- **Leptin and adipose endocrine signalling.** "leptin" returns no models.
  The adipocyte deposits carry insulin signalling *into* the fat cell, not
  adipokine secretion *out* of it — so adipose here is a metabolic organ
  and not yet an endocrine one.
- **Six of the nine deposits as organs.** Pinned, verified, reproduced as
  references; not partitioned. Five are reaction networks of 23 to 240
  species, and a network is not partitioned the way a rate-rule model is.
  Chow and Hall 2008 *is* rate-rule and could be — energy expenditure
  simply has no consumer in EVA until body mass feeds back into a
  metabolic rate, which nothing does yet.

## Where to look

| file | what it holds |
|---|---|
| `backend/simulation/standards/metabolic_reference.py` | the nine deposits, loaded and verified |
| `backend/simulation/standards/lipid_network.py` | the six equations, compiled from SBML |
| `backend/organs/adipose/tissue.py` | the organ |
| `backend/organs/adipose/coupling.py` | the assembled coupled system |
| `backend/registry/metabolic_traceability.py` | rule-by-rule trace to organs |
| `research/literature/metabolic_equation_traceability.csv` | the generated table |
| `models/published/metabolic/` | the nine files and their manifest |
