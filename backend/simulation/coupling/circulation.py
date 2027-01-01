"""The shared state of the cardiovascular-renal system.

`blood.py` holds the glucose decomposition's pools. This holds the second
reference's, and the two are deliberately separate: a pool set is the list of
things a particular decomposition shares, not a registry of everything EVA can
represent, and merging them would make every module's wiring check pass
against pools nothing in its own system owns.

**What counts as a pool here.** A pool is integrated state that more than one
module reads. That rule decides every entry below, and it decides them against
the alternative -- publishing the value as a signal -- for a concrete reason:
signals impose an evaluation order, and the order is per module. The
reference's dependency graph is acyclic variable by variable but not module by
module, because a module like the systemic arteries publishes both a pressure
that everything upstream needs and a flow that needs everything downstream.
State has no such problem: it is already known when the right-hand side
starts, so a module reading it imposes no order at all. Putting the shared
state in pools is therefore what makes the system assemble without either
false cycles or Picard iteration standing in for an ordering the model does
not actually require. See `docs/cardiovascular-partition.md`.

Three groups of entries are not what the word "pool" first suggests, and are
here for that reason:

* **Cardiac timing.** `cardiac_cycle_length`, the two cycle clocks, the two
  systole flags and the two systole lengths are discrete state: the beat
  events set them and nothing integrates them except the clocks. They are
  shared -- the atria, the right ventricle and the systolic coordination all
  read them -- so they are pools. In the reference they are SBML parameters
  mutated by events, which is the same thing said in another notation.
* **The neurohumoral drive** `heart_rate_drive` is a rate, not a mass. Six
  modules read it.
* **Oxygen** `oxygen_debt` and `oxygen_consumption` are the reference's own
  `DO_2` and `VO_2`, in its own units.

**Systemic venous volume is not here, and that is the reference's doing.**
The encoding computes it as `V - V_AL - V_AR - V_HL - V_HR - V_VR`, an
algebraic closure on the total blood volume, rather than integrating the
flows into and out of it. Making it a sixth volume pool with transports would
be EVA's natural form and would give conservation structurally -- and it
would not reproduce the reference, because the two forms agree only to
integration accuracy. The reference's form is kept, and
`tests/organs/test_circulation_closure.py` measures what the difference is
worth.

Model: Kutumova, Kiselev, Sharipov, Lifshits & Kolpakov (2021),
Front. Physiol. 12:746300, as encoded in BioModels MODEL2202160001
(SHA-256 pinned in models/published/cardiovascular/manifest.json).
"""

from __future__ import annotations

from backend.digital_human.state.schema import Pool
from backend.simulation.coupling.blood import BloodCompartment

__all__ = [
    "CARDIOVASCULAR_POOL_UNITS",
    "INITIAL_POOL_VALUES",
    "cardiovascular_compartment",
]

#: Every shared quantity of the cardiovascular-renal decomposition, with the
#: unit the reference's own SBML declares for it. Insertion order fixes the
#: state-vector layout, so it is grouped by subsystem and never reordered
#: casually: a reordering changes nothing physical and every golden
#: trajectory at once.
CARDIOVASCULAR_POOL_UNITS: dict[str, str] = {
    # -- blood volumes (mL) ------------------------------------------------
    "left_ventricular_volume": "mL",
    "systemic_arterial_volume": "mL",
    "right_ventricular_volume": "mL",
    "pulmonary_arterial_volume": "mL",
    "pulmonary_venous_volume": "mL",
    # -- cardiac timing and drive -----------------------------------------
    "heart_rate_drive": "1/s",
    "cardiac_cycle_length": "s",
    "left_cycle_time": "s",
    "right_cycle_time": "s",
    "left_systole": "dimensionless",
    "right_systole": "dimensionless",
    "left_systole_length": "s",
    "right_systole_length": "s",
    # -- oxygen ------------------------------------------------------------
    "oxygen_debt": "mL",
    "oxygen_consumption": "dimensionless",
    # -- body fluid and solute --------------------------------------------
    "total_body_water": "L",
    "body_sodium": "mEq",
    # -- renin-angiotensin -------------------------------------------------
    "plasma_renin_concentration": "pg/mL",
    "angiotensin_i": "fmol/mL",
    "angiotensin_ii": "fmol/mL",
    "angiotensin_iv": "fmol/mL",
    "angiotensin_1_7": "fmol/mL",
    "at1_bound_angiotensin_ii": "fmol/mL",
    "at2_bound_angiotensin_ii": "fmol/mL",
}

#: The reference's own initial values, read from the SBML's parameter
#: declarations rather than chosen here. They are the steady state the
#: authors settled the model at, to the precision their export carried;
#: `tests/standards/test_cardiovascular_reference.py` checks them against the
#: committed file, so a drift in either is a test failure rather than a quiet
#: change of starting point.
INITIAL_POOL_VALUES: dict[str, float] = {
    "left_ventricular_volume": 88.78402724619599,
    "systemic_arterial_volume": 612.5805829950823,
    "right_ventricular_volume": 83.06485282843046,
    "pulmonary_arterial_volume": 157.62864580281968,
    "pulmonary_venous_volume": 418.44125018742596,
    "heart_rate_drive": 1.3113587289620692,
    "cardiac_cycle_length": 0.7578427796975813,
    "left_cycle_time": 0.5673356596183584,
    "right_cycle_time": 0.5673356596183584,
    "left_systole": 0.0,
    "right_systole": 0.0,
    "left_systole_length": 0.2641762715088758,
    "right_systole_length": 0.2641745898818304,
    "oxygen_debt": 10.820504981399063,
    "oxygen_consumption": 0.13692856080710486,
    "total_body_water": 37.70372889523893,
    "body_sodium": 2831.3985125674694,
    "plasma_renin_concentration": 27.394761482702332,
    "angiotensin_i": 7.505229887340935,
    "angiotensin_ii": 4.718022805484282,
    "angiotensin_iv": 1.3329722759385432,
    "angiotensin_1_7": 14.123265173905127,
    "at1_bound_angiotensin_ii": 16.063731351632587,
    "at2_bound_angiotensin_ii": 5.309201144760308,
}


def cardiovascular_compartment(
    values: dict[str, float] | None = None,
) -> BloodCompartment:
    """The pool set, at the reference's initial state unless overridden.

    `values` replaces individual entries, so a scenario can perturb one pool
    without restating the other twenty-three. A name that is not a pool
    raises rather than being ignored: a typo in a scenario would otherwise
    run the unperturbed model and report a perturbation.
    """
    values = values or {}
    unknown = sorted(set(values) - set(CARDIOVASCULAR_POOL_UNITS))
    if unknown:
        raise KeyError(
            f"not pools of the cardiovascular decomposition: {unknown}. "
            f"Available: {sorted(CARDIOVASCULAR_POOL_UNITS)}"
        )
    return BloodCompartment(
        pools={
            name: Pool(
                name=name,
                value=values.get(name, INITIAL_POOL_VALUES[name]),
                unit=unit,
            )
            for name, unit in CARDIOVASCULAR_POOL_UNITS.items()
        }
    )
