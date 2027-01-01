# The endocrine partition

WP-07 asked for pituitary and hypothalamic regulation, thyroid, adrenal
glands, cortisol, growth hormone, thyroid hormones, catecholamines, and
fluid- and calcium-regulatory hormones — built as secretion, transport,
feedback, receptor and clearance mechanisms rather than as hormone
concentration predictors. This is what was built, what it was measured
against, and what is missing and why.

## Three axes, nineteen organs, thirty-nine pools

| Axis | Deposit | Curation | Organs | What it carries |
|---|---|---|---|---|
| Hypothalamic-pituitary-adrenal | MODEL1006230036 (Gupta 2007) | non-curated | 5 | Releasing hormone, corticotropin, cortisol, glucocorticoid receptor, stress schedule |
| Growth hormone | MODEL0912096133 (Farhy 2007) | non-curated | 6 | Somatotrophs, two somatostatin nuclei, releasing neurons, injected bolus, secretagogue dose |
| Calcium, phosphate and bone | BIOMD0000000613 (Peterson 2010) | **curated** | 8 | Parathyroid gland, vasculature, gut, bone, osteoblast interior, kidney, intracellular phosphate, teriparatide dose |

Fluid-regulatory hormones are not here. Renin, angiotensin, aldosterone and
the antidiuretic hormone come from the cardiovascular and renal reference
and live in `backend/organs/endocrine/raas.py`,
`backend/organs/endocrine/hormonal.py` and `backend/organs/body/fluids.py`,
where WP-04 and WP-06 put them.

## Hormones are pools, not signals

Every endocrine axis is a feedback loop, and EVA's signal graph may not
contain a cycle: the engine refuses one. Publishing cortisol as a signal
would make adrenal → hypothalamus → pituitary → adrenal a cycle and the
system would not assemble.

So a hormone in blood is a pool — a mass in a shared compartment that
several organs draw on, which is what pools are for. Signals carry what is
not a hormone in transit: a stress schedule, a drug exposure, a receptor
density read by one consumer. That is a physiological distinction as much as
an engineering one, and it is the same choice WP-04 made for angiotensin.

## What each partition was measured against

Derivatives are compared against the reference's own, taken from roadrunner
rather than restated in a test: a test that recomputed the right-hand side
would pass whenever the partition and the test made the same mistake.
Trajectories are compared against each quantity's own peak, because several
of these pass through zero and plain relative error there measures rounding,
not disagreement (see `worst_deviation` in `sbml_reference.py`).

| Axis | Derivatives | Trajectory |
|---|---|---|
| HPA | 1e-12 | 1.6e-07 of range over 24 h |
| Growth hormone | 1e-12 | 8.4e-09 of range over 12 h at 0.05 h |
| Calcium | **bit-exact, 0.0** | 2.1e-08 of range over 96 h, three dosing events |

## The calcium network is read, not retyped

Thirty-one species, fifty-eight reactions, one hundred and forty-one
assignment rules, two hundred and sixty-eight parameters. Transcribing that
by hand would be 141 chances to mistype a subscript, and the mistyped one
would still integrate. `calcium_network.py` reads the formulas from the
committed file and compiles them, the way `biouml_reference.py` does for the
cardiovascular equations, and checks its own 31 derivatives against
roadrunner's to the last bit.

The partition is the deposit's own: every species is already declared in one
of seven anatomical compartments, and those compartments are the organs. Six
reactions cross a boundary, which is transport, and each goes to the organ
that drives it. Every reaction is owned exactly once — a reaction owned
twice double-counts a flux and one owned by nobody vanishes from the
balance, and both integrate cleanly.

Each organ resolves only the assignment rules its own reactions reach: 12 of
141 for the parathyroid gland, 66 for bone.

## What "integrates with the other simulators" is shown to mean

All 42 organs EVA has assemble into one engine over 63 pools and 87 state
variables. That assembly is itself the claim, because the engine refuses a
pool with two producers, a signal with none or two, a unit mismatch at a
boundary, and a cycle in the signal graph. Inside the union, with the heart
beating, every endocrine pool follows its standalone trajectory to 1.1e-08.

It is **composition, not coupling**. No hormone from these three axes acts on
the cardiovascular, renal or metabolic equations, because no pinned deposit
carries a coefficient for it. Cortisol raises blood pressure and opposes
insulin; growth hormone is diabetogenic; parathyroid hormone acts on the
renal tubule. All three are real and none is quantified here, so the gains
are recorded as absent rather than invented.

## Findings worth knowing before using these axes

- **The growth-hormone deposit does not pulse.** It carries no delay and
  settles to a fixed point. What it reproduces is one secretagogue bolus,
  peaking near 80.4 ng/mL at t = 2.245 h — and that peak is sharp enough
  that the output grid decides whether it is seen at all (40.04 at 0.5 h,
  72.13 at 0.1 h, 80.4 only at 0.05 h or finer).
- **The calcium deposit is a drug experiment, not a baseline.** Three 20
  microgram subcutaneous teriparatide doses at hours 12, 36 and 60.
  Parathyroid hormone peaks at 427 pg/mL about 21 minutes after each. Coarse
  sampling hides all of it and makes the run look like homeostasis.
- **All three deposits state time in hours.** A run to `t_end=1440` is sixty
  days, not a day of minutes.
- **The HPA deposit has no units at all.** Only shapes and ratios from that
  axis may meet data.
- **The calcium species `OB` is inert.** No reaction touches it and no rule
  assigns it. The osteoblast populations that work are `OBfast`, `OBslow`
  and `ROB1`.
- **Repeated identical stressors give falling cortisol peaks.** Five
  stressors, five peaks, each lower than the last. That is habituation, and
  a model feeding cortisol back directly cannot produce it — it is the
  receptor's doing, and it is why Gupta 2007 was pinned rather than a
  simpler HPA model.

## What is absent, and why

- **Thyroid axis.** No thyrotropin, thyroxine or triiodothyronine. Searches
  for thyroid, TSH, thyroxine, levothyroxine, the T3/T4 axis, Eisenberg and
  Bangsgaard returned nothing pinnable. `MODEL1006230060` is catalogued as
  the hypothalamic-pituitary-thyroid axis but the deposited file's own notes
  describe the **adrenal** axis by different authors with a DOI belonging to
  neither, and its five states are unannotated `x1…x5` — the file cannot
  settle which axis it encodes, so it was not pinned. Thyrosim's hosts do not
  resolve and its repositories report no licence.
- **Catecholamines.** One BioModels match for the search, and not a
  secretion-and-clearance mechanism. What EVA has instead is sympathetic
  drive as a signal inside the cardiovascular reference, which is nervous
  outflow rather than a circulating hormone.
- **Endocrine action on circulation and metabolism.** No coefficients; see
  above.
- **Multi-scale integration.** The cardiovascular partition resolves
  individual heartbeats, each a terminal event. A day of the union needs
  tens of thousands of event restarts against a guard of 1000. Running the
  union over an endocrine span needs averaging, multi-rate stepping or a
  beat-free circulation, none of which EVA has.
- **Validation against patient data.** All three axes are checked against
  their deposits. None has met a measured hormone trajectory from a person.
