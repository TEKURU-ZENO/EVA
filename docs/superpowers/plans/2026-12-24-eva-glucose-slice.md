# EVA Reference Experiment 001 Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Build a coupled multi-organ glucose–insulin simulation from independent organ modules, and prove the decomposition reproduces the published monolithic model it was partitioned from.

**Architecture:** The Dalla Man 2007 meal model is implemented unchanged but partitioned across five organ modules (gut, liver, pancreas, kidney, periphery). Modules own only their own state; all exchange goes through plasma and portal pools owned by the coupling engine, which assembles the modules into a single right-hand side for SciPy. Correctness is established by comparing the assembled system against the curated SBML reference (`BIOMD0000000379`) run under libRoadRunner.

**Tech Stack:** Python 3.11, uv, NumPy, SciPy, Pydantic v2, pytest, Matplotlib, tellurium/libroadrunner.

**Spec:** [`docs/superpowers/specs/2026-12-24-eva-glucose-slice-design.md`](../specs/2026-12-24-eva-glucose-slice-design.md)

## Global Constraints

- **Python 3.11 exactly.** Not 3.12, not the installed 3.14.3. `uv python install 3.11`.
- **No equation or parameter value written from memory.** Every one is transcribed from Dalla Man, Rizza & Cobelli (2007), *IEEE Trans. Biomed. Eng.* 54(10):1740–1749, cross-checked against `BIOMD0000000379`. Where paper and SBML disagree, record the discrepancy in the manifest and treat the paper as authoritative.
- **Every parameter carries a citation field, or is explicitly marked unsourced.** No unattributed numbers.
- **Organ modules never touch each other's state or call each other.** The coupling engine is the only path between them. A test enforces this structurally (Task 3).
- **Any output depending on an unvalidated component must say so in that output.**
- Equivalence criterion: **max relative deviation < 1e-4** on plasma glucose and plasma insulin, both integrations at tolerances at least an order tighter.
- Reproducibility criterion: replay in the pinned environment to **1e-12 relative**. Not bit-for-bit.
- `models/published/BIOMD0000000379.xml` is committed and pinned by SHA-256.
- Out of scope entirely: frontend, Neo4j, omics, Docker, CI, auth, GPU.

## Review Focus

Failure modes the spec implies but which no task's primary tests would otherwise exercise. Each has a test assigned to the task owning the code.

1. **A failed integration returning partial results as if valid.** `solve_ivp` reports failure in `.success` rather than raising; a non-converged run must never reach a plot or a registry output. → Task 4.
2. **Physically impossible state reached numerically.** Negative or NaN glucose/insulin is reachable mid-integration; it must be detected, not propagated. → Task 4.
3. **A mistyped parameter name silently falling back to a default.** Pydantic ignores unknown keys unless told not to; one typo would invalidate every result downstream while every test still passed. → Task 3.
4. **Degenerate meal input.** Zero dose, zero duration, or a simulation window shorter than gastric emptying. Zero dose must mean no appearance; invalid duration must be rejected, not integrated. → Task 5.
5. **A drifted reference model.** If `BIOMD0000000379.xml` changes or is re-fetched, the reproduction claim is void; a checksum mismatch must fail loudly rather than continue. → Task 2.

---

### Task 1: Repository, environment, and wheel de-risking

Confirms the one risk that invalidates the plan's primary deliverable (§12 of the spec) before any modelling work is done.

**Files:**
- Create: `pyproject.toml`, `.python-version`, `.gitignore`, `README.md`, `backend/__init__.py`
- Test: `tests/test_environment.py`

**Interfaces:**
- Consumes: nothing.
- Produces: an installed environment on Python 3.11 with `numpy`, `scipy`, `pydantic>=2`, `matplotlib`, `pytest`, `tellurium` importable.

- [ ] **Step 1: Initialise the repository**

```bash
cd "C:/Users/Dev Mehta/Desktop/EVA"
git init
uv python install 3.11
uv init --python 3.11 --no-workspace
```

- [ ] **Step 2: Write the failing environment test**

`tests/test_environment.py` — `test_interpreter_is_311` asserts `sys.version_info[:2] == (3, 11)`; `test_scientific_stack_imports` imports `numpy`, `scipy.integrate.solve_ivp`, `pydantic` (asserting `pydantic.VERSION` starts `"2"`), `matplotlib`; `test_sbml_simulator_available` imports `roadrunner` and asserts `roadrunner.__version__` is non-empty.

- [ ] **Step 3: Run it and watch it fail**

Run: `uv run pytest tests/test_environment.py -v`
Expected: FAIL — modules not installed.

- [ ] **Step 4: Add dependencies**

```bash
uv add numpy scipy "pydantic>=2" matplotlib tellurium
uv add --dev pytest
```

If `tellurium`/`libroadrunner` fails to install on 3.11, **stop and report** — this triggers the §12 fallback, which changes Task 2 and weakens the registry tier in Task 15. Do not work around it silently.

- [ ] **Step 5: Run the test to verify it passes**

Run: `uv run pytest tests/test_environment.py -v`
Expected: PASS, 3 tests.

- [ ] **Step 6: Create the directory skeleton**

Only the directories the spec lists in §11. Each package gets an `__init__.py`. No placeholder modules for unused layers.

- [ ] **Step 7: Commit**

```bash
git add -A
git commit -m "initialise EVA repository on Python 3.11 with pinned scientific stack"
```

---

### Task 2: Reference model acquisition and simulation

**Files:**
- Create: `scripts/fetch_reference_model.py`, `backend/simulation/standards/sbml_reference.py`, `models/published/manifest.json`
- Test: `tests/standards/test_sbml_reference.py`

**Interfaces:**
- Produces:
  - `fetch_reference_model(dest_dir: Path) -> Path`
  - `verify_checksum(path: Path, manifest: Path) -> None` — raises `ReferenceDrift` on mismatch
  - `load_reference(path: Path) -> ReferenceModel`
  - `ReferenceModel.simulate(t_end_min: float, n_points: int, rtol: float, atol: float) -> ReferenceTrajectory`
  - `ReferenceTrajectory` — `.time` (minutes), `.plasma_glucose`, `.plasma_insulin`, `.species: dict[str, np.ndarray]`, all `np.ndarray`
  - `save_golden(traj: ReferenceTrajectory, path: Path) -> None` and `load_golden(path: Path) -> ReferenceTrajectory` — the fixture round-trip used by Task 10

- [ ] **Step 1: Write the failing tests**

`test_checksum_mismatch_raises` — corrupt a copy of the XML by one byte, assert `verify_checksum` raises `ReferenceDrift` naming the file. *(Review Focus 5.)*
`test_checksum_matches_manifest` — the committed file verifies clean.
`test_reference_exposes_glucose_and_insulin` — `load_reference` returns a model whose species include the plasma glucose and plasma insulin variables; assert by the names found in the SBML, recorded in the manifest.
`test_postprandial_glucose_peaks_then_returns` — simulate 420 min; plasma glucose rises above its t=0 value, peaks before 120 min, and at 420 min is within 15% of its t=0 value.

- [ ] **Step 2: Run them and watch them fail**

Run: `uv run pytest tests/standards/ -v`
Expected: FAIL — module not found.

- [ ] **Step 3: Write the fetch script**

`scripts/fetch_reference_model.py` downloads `BIOMD0000000379` from BioModels to `models/published/BIOMD0000000379.xml` and writes `manifest.json` recording `source_url`, `sha256`, `retrieved_utc`, `biomodels_id`, and a `species_map` naming which SBML variables are plasma glucose and plasma insulin. Run it once; commit both files.

- [ ] **Step 4: Implement the reference wrapper**

`sbml_reference.py` wraps roadrunner: load the SBML, select the species in `species_map`, integrate, return `ReferenceTrajectory`. Units: the SBML's own; record them in the manifest and convert nowhere in this task.

- [ ] **Step 5: Save the golden trajectory**

Write the 420-minute reference run to `tests/fixtures/reference_trajectory.npz`, committed. Task 11 compares against this fixture so the equivalence test does not re-run roadrunner.

- [ ] **Step 6: Run tests to verify they pass**

Run: `uv run pytest tests/standards/ -v`
Expected: PASS, 4 tests.

- [ ] **Step 7: Commit**

```bash
git add -A
git commit -m "pin and simulate BIOMD0000000379 as the reference model"
```

---

### Task 3: Units, typed state, and the organ contract

**Files:**
- Create: `backend/digital_human/state/units.py`, `backend/digital_human/state/schema.py`, `backend/simulation/core/contracts.py`
- Test: `tests/state/test_units.py`, `tests/state/test_schema.py`, `tests/core/test_contracts.py`

**Interfaces:**
- Produces:
  - `UnitMismatch(Exception)`; `check_units(expected: str, actual: str, context: str) -> None`
  - `Pool(BaseModel)` — `name: str`, `value: float`, `unit: str`
  - `OrganState(BaseModel)`, `DigitalHumanState(BaseModel)` — both `model_config = ConfigDict(extra="forbid")`; `DigitalHumanState` holds `time_min: float`, `organs: dict[str, OrganState]`, `pools: dict[str, Pool]`, `provenance: dict[str, str]`
  - `OrganSimulator` ABC — `initialize(self, parameters: ParameterSet, initial_state: OrganState) -> None`, `step(self, t: float, inputs: Mapping[str, float], state: OrganState) -> OrganDerivatives`, `get_outputs(self) -> Mapping[str, float]`, `validate(self) -> None`, `serialize(self) -> dict`
  - `OrganDerivatives` — mapping of state-variable name to d/dt, plus `fluxes: Mapping[str, float]` naming the pools it adds to or draws from
  - `ParameterSet(BaseModel)` — `values: dict[str, float]`, `units: dict[str, str]`, `citation: str | None`, `unsourced: list[str]`; validator raises if a key appears in neither `citation` coverage nor `unsourced`

- [ ] **Step 1: Write the failing tests**

`test_unit_mismatch_raises` — `check_units("mg/dL", "mmol/L", "plasma glucose")` raises `UnitMismatch` whose message names the context.
`test_unknown_parameter_key_rejected` — constructing a `ParameterSet` or `OrganState` with an unexpected field raises `ValidationError`. *(Review Focus 3.)*
`test_parameter_without_citation_or_unsourced_marker_rejected` — a `ParameterSet` with a value in neither bucket raises.
`test_state_round_trips` — `DigitalHumanState` → `model_dump_json` → reload is equal.
`test_contract_conformance` — a minimal two-variable `FakeOrgan` implementing the ABC satisfies a shared `assert_conforms_to_contract(organ)` helper.
`test_organ_cannot_mutate_inputs` — `FakeOrgan.step` receives a `Mapping`; attempting `inputs["plasma_glucose"] = 0` raises `TypeError`. *(Enforces the spec's §4 anti-goal structurally.)*

- [ ] **Step 2: Run them and watch them fail**

Run: `uv run pytest tests/state/ tests/core/ -v`
Expected: FAIL — modules not found.

- [ ] **Step 3: Implement units, schemas and the ABC**

Units are declared as strings and checked at boundaries only; the integrator works in raw floats, so no unit objects enter the right-hand side. Inputs are passed to `step` as `MappingProxyType` so immutability is enforced by the type, not by convention.

- [ ] **Step 4: Run tests to verify they pass**

Run: `uv run pytest tests/state/ tests/core/ -v`
Expected: PASS, 6 tests.

- [ ] **Step 5: Commit**

```bash
git add -A
git commit -m "add typed state, boundary unit checks, and the organ simulator contract"
```

---

### Task 4: Integrator

**Files:**
- Create: `backend/simulation/solvers/integrator.py`
- Test: `tests/solvers/test_integrator.py`

**Interfaces:**
- Consumes: nothing from earlier tasks.
- Produces:
  - `IntegrationFailed(Exception)`, `NonPhysicalState(Exception)`
  - `integrate(rhs: Callable[[float, np.ndarray], np.ndarray], y0: np.ndarray, t_span: tuple[float, float], t_eval: np.ndarray, rtol: float = 1e-8, atol: float = 1e-10, method: str = "LSODA", non_negative: Sequence[int] | None = None) -> Trajectory`
  - `Trajectory` — `.time: np.ndarray`, `.y: np.ndarray` (shape `(n_vars, n_times)`), `.names: list[str]`

- [ ] **Step 1: Write the failing tests**

`test_matches_analytic_solution` — `dy/dt = -0.5y`, `y0=[1.0]`; integrated result matches `exp(-0.5t)` to 1e-9 relative.
`test_failed_integration_raises` — an `rhs` returning `inf` after t>1 raises `IntegrationFailed`, and no partial `Trajectory` is returned. *(Review Focus 1.)*
`test_nan_detected` — an `rhs` producing NaN raises `IntegrationFailed`.
`test_negative_state_detected` — with `non_negative=[0]`, an `rhs` driving y below zero raises `NonPhysicalState` naming the variable. *(Review Focus 2.)*
`test_stiff_system_integrates` — a stiff linear 2-variable system integrates without error at default settings.

- [ ] **Step 2: Run them and watch them fail**

Run: `uv run pytest tests/solvers/ -v`
Expected: FAIL.

- [ ] **Step 3: Implement `integrate`**

Wrap `scipy.integrate.solve_ivp`. After the call, raise `IntegrationFailed` unless `sol.success`; raise on any non-finite value in `sol.y`; raise `NonPhysicalState` if any index in `non_negative` goes below a small negative tolerance. Never return a truncated trajectory.

- [ ] **Step 4: Run tests to verify they pass**

Run: `uv run pytest tests/solvers/ -v`
Expected: PASS, 5 tests.

- [ ] **Step 5: Commit**

```bash
git add -A
git commit -m "add integrator with failure and non-physical state detection"
```

---

### Task 5: Blood pools and coupling engine

**Files:**
- Create: `backend/simulation/coupling/blood.py`, `backend/simulation/coupling/engine.py`
- Test: `tests/coupling/test_engine.py`

**Interfaces:**
- Consumes: `OrganSimulator`, `OrganDerivatives`, `Pool` (Task 3); `integrate`, `Trajectory` (Task 4).
- Produces:
  - `BloodCompartment` — owns `plasma_glucose`, `tissue_glucose`, `plasma_insulin`, `portal_insulin`; exposes `pool_names() -> list[str]`
  - `CouplingEngine(modules: Mapping[str, OrganSimulator], blood: BloodCompartment)` with `assemble_rhs() -> Callable[[float, np.ndarray], np.ndarray]`, `initial_vector() -> np.ndarray`, `variable_names() -> list[str]`, `run(t_span, t_eval, **solver_kw) -> Trajectory`

The engine builds one combined right-hand side: it slices the state vector per module, calls each module's `step` with a read-only view of the pools it declared, and sums the returned `fluxes` into the pool derivatives. Modules are never passed another module's state.

- [ ] **Step 1: Write the failing tests**

`test_two_modules_exchange_through_pool` — a `Source` module adding 1.0/min to a pool and a `Sink` module removing a first-order fraction reach the analytic steady state to 1e-8.
`test_flux_to_undeclared_pool_raises` — a module returning a flux naming a pool it did not declare raises `KeyError` naming the pool.
`test_modules_receive_only_declared_pools` — a module declaring only `plasma_glucose` receives a mapping whose keys are exactly `{"plasma_glucose"}`.
`test_state_vector_round_trips` — `initial_vector` then unpacking reproduces each module's initial state exactly.

- [ ] **Step 2: Run them and watch them fail**

Run: `uv run pytest tests/coupling/ -v`
Expected: FAIL.

- [ ] **Step 3: Implement the blood compartment and engine**

- [ ] **Step 4: Run tests to verify they pass**

Run: `uv run pytest tests/coupling/ -v`
Expected: PASS, 4 tests.

- [ ] **Step 5: Commit**

```bash
git add -A
git commit -m "add blood pools and the inter-organ coupling engine"
```

---

### Task 6: Gut module

**Files:**
- Create: `backend/organs/gastrointestinal/gut.py`
- Test: `tests/organs/test_gut.py`

**Interfaces:**
- Consumes: `OrganSimulator`, `ParameterSet` (Task 3).
- Produces: `Gut(OrganSimulator)`; `Meal(BaseModel)` — `dose_mg: float`, `start_min: float`, `duration_min: float`; validator rejects `dose_mg < 0` and `duration_min < 0`.

State variables and equations: the three gastro-intestinal compartments (solid stomach, liquid stomach, gut) and the rate of appearance. **Transcribe from the paper's gastro-intestinal tract section, cross-checked against the SBML.** Record the paper's equation numbers in the module docstring.

- [ ] **Step 1: Write the failing tests**

`test_zero_dose_gives_no_appearance` — `Meal(dose_mg=0, ...)` yields `Ra == 0` at every sampled time. *(Review Focus 4.)*
`test_negative_duration_rejected` — raises `ValidationError`. *(Review Focus 4.)*
`test_all_ingested_glucose_appears` — integrating `Ra` over 600 min recovers the dose times the published bioavailability fraction, to 1e-6 relative.
`test_appearance_is_delayed_then_peaks` — `Ra` is zero at t=0, rises, and peaks before 120 min.
`test_conforms_to_contract` — via `assert_conforms_to_contract`.

- [ ] **Step 2: Run them and watch them fail** — `uv run pytest tests/organs/test_gut.py -v`

- [ ] **Step 3: Implement `Gut`, transcribing equations and parameters with citations**

- [ ] **Step 4: Run tests to verify they pass** — Expected: PASS, 5 tests.

- [ ] **Step 5: Commit**

```bash
git add -A && git commit -m "add gut module with transcribed gastro-intestinal absorption"
```

---

### Task 7: Liver module

**Files:**
- Create: `backend/organs/hepatic/liver.py`
- Test: `tests/organs/test_liver.py`

**Interfaces:**
- Produces: `Liver(OrganSimulator)` — endogenous glucose production with its delayed insulin signal, and hepatic insulin extraction. Declares pools `plasma_glucose`, `plasma_insulin`, `portal_insulin`. Exposes `egp()` in `get_outputs` so Task 14's drug effect and Task 12's balance check can read it.

Transcribe the endogenous-production and insulin-delay equations from the paper; cite equation numbers in the docstring.

- [ ] **Step 1: Write the failing tests**

`test_basal_egp_at_steady_state` — with plasma glucose and insulin clamped at their basal values, EGP equals the published basal value to 1e-6 relative.
`test_egp_suppressed_by_insulin` — EGP at twice basal insulin is strictly below basal EGP.
`test_egp_is_non_negative` — EGP clamped at zero for very high insulin, never negative.
`test_delayed_insulin_signal_lags` — step increase in plasma insulin; the delayed signal reaches 63% of its new value later than the step, not instantly.
`test_conforms_to_contract`

- [ ] **Step 2: Run and watch fail** — `uv run pytest tests/organs/test_liver.py -v`
- [ ] **Step 3: Implement `Liver`**
- [ ] **Step 4: Run to verify pass** — Expected: PASS, 5 tests.
- [ ] **Step 5: Commit**

```bash
git add -A && git commit -m "add hepatic module with endogenous glucose production"
```

---

### Task 8: Pancreas module

**Files:**
- Create: `backend/organs/endocrine/pancreas.py`
- Test: `tests/organs/test_pancreas.py`

**Interfaces:**
- Produces: `Pancreas(OrganSimulator)` — beta-cell secretion with its dynamic and static components; flux into `portal_insulin`.

- [ ] **Step 1: Write the failing tests**

`test_basal_secretion_at_basal_glucose` — glucose clamped at basal gives the published basal secretion rate to 1e-6 relative.
`test_dynamic_component_responds_to_rate_of_change` — a rising glucose ramp produces higher secretion than the same glucose level held constant.
`test_static_component_increases_with_glucose` — monotone in clamped glucose above threshold.
`test_secretion_non_negative` — below threshold, secretion is zero or basal, never negative.
`test_conforms_to_contract`

- [ ] **Step 2: Run and watch fail** — [ ] **Step 3: Implement** — [ ] **Step 4: Run to verify pass** (5 tests)

- [ ] **Step 5: Commit**

```bash
git add -A && git commit -m "add pancreatic beta-cell secretion module"
```

---

### Task 9: Kidney and periphery modules

Grouped: both are glucose sinks drawing from plasma, each small, and a reviewer would accept or reject them together.

**Files:**
- Create: `backend/organs/renal/kidney.py`, `backend/organs/periphery/periphery.py`
- Test: `tests/organs/test_kidney.py`, `tests/organs/test_periphery.py`

**Interfaces:**
- Produces: `Kidney(OrganSimulator)` — renal excretion above threshold; `Periphery(OrganSimulator)` — insulin-dependent utilization via the remote insulin compartment plus insulin-independent utilization.

- [ ] **Step 1: Write the failing tests**

Kidney: `test_no_excretion_below_threshold` (zero, exactly); `test_excretion_above_threshold_is_positive_and_monotone`; `test_conforms_to_contract`.
Periphery: `test_insulin_independent_utilization_at_basal` matches the published value; `test_insulin_dependent_utilization_rises_with_remote_insulin`; `test_remote_insulin_lags_plasma_insulin`; `test_utilization_non_negative`; `test_conforms_to_contract`.

- [ ] **Step 2: Run and watch fail** — [ ] **Step 3: Implement both** — [ ] **Step 4: Run to verify pass** (8 tests)

- [ ] **Step 5: Commit**

```bash
git add -A && git commit -m "add renal excretion and peripheral utilization modules"
```

---

### Task 10: Baseline assembly and the equivalence test

**This is the plan's primary deliverable.** Everything before it is machinery; this task is the claim.

**Files:**
- Create: `backend/simulation/parameters/sets.py`, `backend/experiments/config.py`, `backend/validation/equivalence.py`
- Test: `tests/validation/test_equivalence.py`

**Interfaces:**
- Consumes: all five organ modules, `CouplingEngine`, `ReferenceTrajectory` and the golden fixture from Task 2.
- Produces:
  - `NORMAL_SUBJECT: ParameterSet` — the published normal-subject parameter set, every value cited.
  - `ScenarioConfig(BaseModel)` — `name`, `parameters`, `meal: Meal`, `t_end_min`, `rtol`, `atol`, `interventions: list`
  - `BASELINE_CONFIG: ScenarioConfig` — `NORMAL_SUBJECT` parameters with the paper's mixed-meal dose, `t_end_min=420`
  - `build_baseline(config: ScenarioConfig) -> CouplingEngine`
  - `max_relative_deviation(a: np.ndarray, b: np.ndarray) -> float`

- [ ] **Step 1: Write the failing test**

```python
def test_partitioned_system_reproduces_reference():
    ref = load_golden("tests/fixtures/reference_trajectory.npz")
    traj = build_baseline(BASELINE_CONFIG).run(
        t_span=(0.0, 420.0), t_eval=ref.time, rtol=1e-9, atol=1e-11
    )
    assert max_relative_deviation(traj["plasma_glucose"], ref.plasma_glucose) < 1e-4
    assert max_relative_deviation(traj["plasma_insulin"], ref.plasma_insulin) < 1e-4
```

Plus `test_every_parameter_is_cited_or_marked_unsourced` over `NORMAL_SUBJECT`.

- [ ] **Step 2: Run it and watch it fail**

Run: `uv run pytest tests/validation/test_equivalence.py -v`
Expected: FAIL.

- [ ] **Step 3: Transcribe the normal-subject parameter set and wire the baseline**

If the test fails on numbers rather than on wiring, debug by comparing per-species trajectories against the reference, not by adjusting parameters to fit. **A parameter changed to make this test pass invalidates the whole slice** — if agreement cannot be reached, stop and report the discrepancy.

- [ ] **Step 4: Run it to verify it passes**

Expected: PASS. Record the achieved deviation in the commit message.

- [ ] **Step 5: Commit**

```bash
git add -A
git commit -m "partitioned organ system reproduces BIOMD0000000379 within 1e-4"
```

---

### Task 11: Balance and numerical validation

**Files:**
- Create: `backend/validation/balance.py`, `backend/validation/numerical.py`
- Test: `tests/validation/test_balance.py`, `tests/validation/test_numerical.py`

**Interfaces:**
- Produces: `glucose_balance_residual(traj: Trajectory, engine: CouplingEngine) -> np.ndarray`; `convergence_report(config, tolerances: Sequence[float]) -> dict`

- [ ] **Step 1: Write the failing tests**

`test_glucose_balance_closes` — inputs (gut appearance + EGP) minus outputs (peripheral + insulin-independent utilization + renal excretion) minus change in stored compartment mass sums to zero within 1e-6 of total throughput. **Not a closed-system invariant** — glucose leaves via urine and utilization.
`test_balance_detects_a_lost_flux` — a deliberately broken engine that drops one flux produces a residual above threshold, proving the test can fail.
`test_results_converge_under_tolerance_refinement` — tightening rtol by 100× changes plasma glucose by less than 1e-6 relative.
`test_result_independent_of_output_grid` — doubling `t_eval` density leaves shared time points unchanged to 1e-9.

- [ ] **Step 2: Run and watch fail** — [ ] **Step 3: Implement** — [ ] **Step 4: Run to verify pass** (4 tests)

- [ ] **Step 5: Commit**

```bash
git add -A && git commit -m "add glucose balance and numerical convergence validation"
```

---

### Task 12: Experiment runner, provenance, and reproducibility

**Files:**
- Create: `backend/experiments/runner.py`, `backend/experiments/record.py`
- Test: `tests/experiments/test_runner.py`

**Interfaces:**
- Produces:
  - `run_experiment(config: ScenarioConfig, out_dir: Path) -> RunRecord`
  - `RunRecord(BaseModel)` — `run_id`, `config`, `git_commit`, `package_versions: dict[str, str]`, `reference_sha256`, `created_utc`, `trajectory_path`, `unvalidated_components: list[str]`
  - `replay(record_path: Path) -> Trajectory`

- [ ] **Step 1: Write the failing tests**

`test_replay_reproduces_trajectory` — run, then replay from the record alone; agreement to 1e-12 relative.
`test_record_captures_environment` — `git_commit`, `package_versions` and `reference_sha256` are all populated and non-empty.
`test_replay_fails_on_reference_drift` — mutating the stored `reference_sha256` makes `replay` raise `ReferenceDrift`. *(Review Focus 5, end-to-end.)*
`test_record_round_trips_through_json`

- [ ] **Step 2: Run and watch fail** — [ ] **Step 3: Implement** — [ ] **Step 4: Run to verify pass** (4 tests)

- [ ] **Step 5: Commit**

```bash
git add -A && git commit -m "add experiment runner with full provenance and replay"
```

---

### Task 13: Type 2 diabetes scenario

**Files:**
- Create: `backend/disease/metabolic/t2d.py`
- Test: `tests/disease/test_t2d.py`

**Interfaces:**
- Produces: `T2D_PARAMETERS: ParameterSet`; `apply_t2d(base: ParameterSet) -> ParameterSet`; `DiseaseSpec(BaseModel)` — `name`, `mechanism`, `changed_parameters: dict[str, float]`, `evidence_tier: str`.

- [ ] **Step 1: Check the source before writing code**

Read the paper's type 2 diabetes section. If it prints a complete parameter set, use it and tier the entry *published parameters*. If it does not, implement the disease as an explicit perturbation of insulin sensitivity and beta-cell responsivity, and tier it *perturbation, not a sourced parameter set*. **Record which case holds in the module docstring.** Do not present a hand-tuned set as published.

- [ ] **Step 2: Write the failing tests**

`test_fasting_glucose_elevated_vs_baseline` — T2D steady-state plasma glucose exceeds baseline.
`test_postprandial_excursion_larger_and_slower` — peak glucose higher and time-to-return longer than baseline.
`test_every_changed_parameter_is_tiered` — each entry in `changed_parameters` has an evidence tier and a citation or unsourced marker.

- [ ] **Step 3: Run and watch fail** — [ ] **Step 4: Implement** — [ ] **Step 5: Run to verify pass** (3 tests)

- [ ] **Step 6: Commit**

```bash
git add -A && git commit -m "add type 2 diabetes scenario with sourced evidence tier"
```

---

### Task 14: Metformin PK/PD

**Files:**
- Create: `backend/pharmacology/pk/one_compartment.py`, `backend/pharmacology/pd/emax.py`, `backend/pharmacology/intervention.py`
- Test: `tests/pharmacology/test_pk.py`, `tests/pharmacology/test_pd.py`

**Interfaces:**
- Produces:
  - `OneCompartmentPK(OrganSimulator)` — first-order absorption and elimination; state `depot`, `central`
  - `emax_effect(concentration: float, e_max: float, ec50: float) -> float`
  - `Intervention(BaseModel)` — `drug`, `dose_mg`, `times_min: list[float]`, `target: str`, `evidence_tier: Literal["unvalidated"]`

`evidence_tier` is typed as a literal so an unvalidated component cannot be labelled anything else.

- [ ] **Step 1: Write the failing tests**

`test_pk_matches_analytic_one_compartment` — single oral dose against the closed-form Bateman solution, 1e-8 relative.
`test_repeated_dosing_accumulates_to_steady_state` — trough concentrations approach the analytic steady state.
`test_emax_bounds` — effect is 0 at zero concentration, `e_max/2` at `ec50`, and asymptotes below `e_max`.
`test_effect_reduces_egp` — applied to the liver, EGP under drug is strictly below EGP without it, other inputs held equal.
`test_intervention_tier_cannot_be_overridden` — `Intervention(..., evidence_tier="validated")` raises `ValidationError`.

- [ ] **Step 2: Run and watch fail** — [ ] **Step 3: Implement** — [ ] **Step 4: Run to verify pass** (5 tests)

- [ ] **Step 5: Commit**

```bash
git add -A && git commit -m "add one-compartment PK and Emax PD, labelled unvalidated"
```

---

### Task 15: Coverage registry and labelled outputs

**Files:**
- Create: `backend/registry/coverage.py`, `backend/registry/entries.py`
- Test: `tests/registry/test_coverage.py`

**Interfaces:**
- Produces:
  - `EvidenceTier` — enum: `REPRODUCED`, `PUBLISHED_PARAMETERS`, `CALIBRATED`, `LEARNED`, `UNVALIDATED`, `NOT_IMPLEMENTED`
  - `CoverageEntry(BaseModel)` — `component`, `tier: EvidenceTier`, `citation: str | None`, `notes: str`
  - `REGISTRY: list[CoverageEntry]` — populated per spec §10, including an explicit `NOT_IMPLEMENTED` entry for every organ and scale named in the vision but absent here
  - `unvalidated_components(engine: CouplingEngine) -> list[str]`

- [ ] **Step 1: Write the failing tests**

`test_registry_has_an_entry_at_each_populated_tier` — `REPRODUCED`, `PUBLISHED_PARAMETERS` (or the §12 fallback tier) and `UNVALIDATED` each have at least one real entry.
`test_unimplemented_organs_listed_explicitly` — every organ in spec §7 of the vision that this slice does not implement appears with tier `NOT_IMPLEMENTED`.
`test_run_touching_metformin_is_flagged` — a `RunRecord` for a treated scenario has `unvalidated_components` containing the metformin PD component. *(Enforces the §4 anti-goal.)*
`test_baseline_run_is_not_flagged` — baseline carries an empty `unvalidated_components`.

- [ ] **Step 2: Run and watch fail** — [ ] **Step 3: Implement, and wire `unvalidated_components` into `RunRecord`** — [ ] **Step 4: Run to verify pass** (4 tests)

- [ ] **Step 5: Commit**

```bash
git add -A && git commit -m "add model coverage registry and unvalidated-output labelling"
```

---

### Task 16: Scenario comparison and sensitivity sweep

**Files:**
- Create: `backend/experiments/compare.py`, `backend/experiments/sensitivity.py`, `scripts/run_reference_experiment_001.py`
- Test: `tests/experiments/test_compare.py`, `tests/experiments/test_sensitivity.py`

**Interfaces:**
- Produces:
  - `compare_scenarios(records: Sequence[RunRecord]) -> ComparisonReport`
  - `ComparisonReport` — per-scenario fasting glucose, peak glucose, time-to-peak, AUC, and the union of `unvalidated_components`
  - `sweep(config: ScenarioConfig, parameter: str, values: Sequence[float]) -> list[RunRecord]`
  - `scripts/run_reference_experiment_001.py` — runs baseline, disease and treated end to end, writes the report and plots to `experiments/outputs/`

- [ ] **Step 1: Write the failing tests**

`test_scenarios_order_as_expected` — fasting glucose: baseline < treated < disease.
`test_report_carries_unvalidated_flag` — the report naming the treated scenario lists the metformin component.
`test_sweep_runs_one_experiment_per_value` — `len(sweep(...)) == len(values)`, each with a distinct `run_id`.
`test_sweep_rejects_unknown_parameter` — sweeping a name absent from the parameter set raises rather than silently doing nothing.

- [ ] **Step 2: Run and watch fail** — [ ] **Step 3: Implement comparison, sweep and the top-level script** — [ ] **Step 4: Run to verify pass** (4 tests)

- [ ] **Step 5: Run the full suite and the experiment end to end**

```bash
uv run pytest -v
uv run python scripts/run_reference_experiment_001.py
```

Expected: all tests pass; three plots and a report written to `experiments/outputs/`, the treated scenario's output carrying its unvalidated label.

- [ ] **Step 6: Commit**

```bash
git add -A
git commit -m "add scenario comparison, sensitivity sweep, and reference experiment 001"
```

---

## Self-review notes

- **Spec coverage.** §7 modules → Tasks 6–9. §8 scenarios → Tasks 10, 13, 14, 16. §9 validation: equivalence → 10, balance → 11, isolation → 6–9, numerical → 11, reproducibility → 12, unit consistency → 3. §10 registry → 15. §11 stack → 1, 2. §12 risks → 1 Step 4 (wheel), 13 Step 1 (T2D), 2 Step 3 (SBML/paper disagreement). §13 builder choices left open where the spec leaves them.
- **Review Focus coverage.** (1) Task 4 `test_failed_integration_raises`; (2) Task 4 `test_negative_state_detected`; (3) Task 3 `test_unknown_parameter_key_rejected`; (4) Task 6 zero-dose and negative-duration tests; (5) Task 2 `test_checksum_mismatch_raises` and Task 12 `test_replay_fails_on_reference_drift`.
- **Deliberately absent.** No equation bodies or parameter values appear in this plan. The spec forbids writing them from memory, so they are transcribed at implementation time from the paper and the SBML; every such step names its source and asks for the equation numbers in the docstring.
- **Falsifiability.** Tasks 11 and 15 each contain a test that proves its own checker can fail (`test_balance_detects_a_lost_flux`, `test_baseline_run_is_not_flagged`), so neither validation layer can pass vacuously.
