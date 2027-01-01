"""The name-by-name claim the cardiovascular partition makes.

`backend/organs/cardiovascular/` and `backend/organs/renal/` hold 23 modules
cut out of one monolithic SBML encoding, `MODEL2202160001`. The claim is not
that they behave plausibly; it is that each named quantity in the partition
is the reference's identically named quantity, to a tolerance a test states.

The two maps below are that claim written down. Left: the name EVA knows a
quantity by. Right: the reference's own identifier for it. Nothing else in
the codebase relates the two vocabularies, so a wrong pairing here would be
a test that passes against the wrong variable -- which is why they live in
`backend/` beside the modules they describe rather than inside a test file,
and why `test_cardiovascular_reference.py` checks that every name on the
left is one a module actually publishes.

The reference is NON_CURATED on BioModels. See the package docstring of
`backend.organs.cardiovascular` for what that means for the evidence tier,
and `models/published/cardiovascular/manifest.json` for the two gated
observables no pointwise criterion may include.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

__all__ = [
    "CARDIOVASCULAR_OBSERVABLE_MAP",
    "CARDIOVASCULAR_STATE_MAP",
    "GATED_OBSERVABLES",
    "REFERENCE_PATH",
    "load_trace",
    "save_trace",
    "simulate_cardiovascular_reference",
]

REFERENCE_PATH = Path("models/published/cardiovascular/MODEL2202160001_flat.xml")
MANIFEST_PATH = Path("models/published/cardiovascular/manifest.json")

#: Read either 0 or a full value depending on which side of a crossing the
#: sample lands, so no pointwise criterion may include them. Recorded in the
#: manifest for the same reason.
GATED_OBSERVABLES = ("Left_ventricle__F_HLAL_p", "Right_ventricle__F_HRAR_p")

#: Integrated state: 24 pools the engine owns, then the 22 variables the
#: reference carries as event-assigned parameters and EVA carries as module
#: state. Together these are the reference's whole state vector.
CARDIOVASCULAR_STATE_MAP: dict[str, str] = {
    "left_ventricular_volume": "Left_ventricle__V_HL",
    "systemic_arterial_volume": "Systemic_arteries__V_AL",
    "right_ventricular_volume": "Right_ventricle__V_HR",
    "pulmonary_arterial_volume": "Pulmonary_arteries__V_AR",
    "pulmonary_venous_volume": "Pulmonary_veins__V_VR",
    "heart_rate_drive": "Neurohumoral_control__H",
    "cardiac_cycle_length": "Left_ventricle__Cycle_Length",
    "left_cycle_time": "Left_ventricle__Cycle_Time",
    "right_cycle_time": "Right_ventricle__Cycle_Time",
    "left_systole": "Left_ventricle__Systole_L",
    "right_systole": "Right_ventricle__Systole_R",
    "left_systole_length": "Left_ventricle__Systole_Length_L",
    "right_systole_length": "Right_ventricle__Systole_Length_R",
    "oxygen_debt": "Tissue_metabolism__DO_2",
    "oxygen_consumption": "Tissue_metabolism__VO_2",
    "total_body_water": "Body_fluids__TBW",
    "body_sodium": "Sodium__M_sod",
    "plasma_renin_concentration": "Renin__PRC",
    "angiotensin_i": "Angiotensin__ANGI",
    "angiotensin_ii": "Angiotensin__ANGII",
    "angiotensin_iv": "Angiotensin__ANGIV",
    "angiotensin_1_7": "Angiotensin__ANG17",
    "at1_bound_angiotensin_ii": "Angiotensin__AT1_ANGII",
    "at2_bound_angiotensin_ii": "Angiotensin__AT2_ANGII",
    "left_ventricle.P_HL_S": "Left_ventricle__P_HL_S",
    "left_ventricle.V_HL_KD": "Left_ventricle__V_HL_KD",
    "left_ventricle.V_HL_KS": "Left_ventricle__V_HL_KS",
    "left_ventricle.SV": "Left_ventricle__SV",
    "left_ventricle.P_S": "Left_ventricle__P_S",
    "left_ventricle.P_D": "Left_ventricle__P_D",
    "left_ventricle.Systole_Length_L_Exp": "Left_ventricle__Systole_Length_L_Exp",
    "right_ventricle.P_HR_S": "Right_ventricle__P_HR_S",
    "right_ventricle.V_HR_KD": "Right_ventricle__V_HR_KD",
    "right_ventricle.V_HR_KS": "Right_ventricle__V_HR_KS",
    "right_ventricle.Systole_Length_R_Exp": "Right_ventricle__Systole_Length_R_Exp",
    "right_ventricle.P_AR_S": "Right_ventricle__P_AR_S",
    "right_ventricle.P_AR_D": "Right_ventricle__P_AR_D",
    "glomerular_filtration.P_go": "Glomerular_filtration__P_go",
    "glomerular_filtration.sigma_tgf": "Glomerular_filtration__sigma_tgf",
    "glomerular_filtration.sigma_myo": "Glomerular_filtration__sigma_myo",
}

#: Derived quantities: signals a module publishes, against the reference's
#: assignment rules. These are most of the model -- 85 of its 109 variables
#: are assignment rules -- so a comparison restricted to state would leave
#: every pressure, every flow and the whole renal chain unchecked.
CARDIOVASCULAR_OBSERVABLE_MAP: dict[str, str] = {
    "systemic_arterial_pressure": "Systemic_arteries__P_AL",
    "systemic_arterial_elastance": "Systemic_arteries__G_AL",
    "blood_viscosity": "Systemic_arteries__Vis",
    "at1_vasoconstriction": "Systemic_arteries__psi_AT1_ALVL",
    "haematocrit": "Systemic_arteries__Hct",
    "systemic_capillary_flow": "Systemic_arteries__F_ALVL",
    "systemic_venous_pressure": "Systemic_veins__P_VL",
    "systemic_venous_volume": "Systemic_veins__V_VL",
    "pulmonary_arterial_pressure": "Pulmonary_arteries__P_AR",
    "pulmonary_arterial_elastance": "Pulmonary_arteries__G_AR",
    "pulmonary_capillary_flow": "Pulmonary_arteries__F_ARVR",
    "pulmonary_venous_pressure": "Pulmonary_veins__P_VR",
    "left_atrial_pulse": "Left_ventricle__LA_PULSE",
    "right_atrial_pulse": "Right_ventricle__RA_PULSE",
    "left_ventricular_pressure": "Left_ventricle__P_HL",
    "left_ventricular_diastolic_pressure": "Left_ventricle__P_HL_D",
    "left_ventricular_contractility": "Left_ventricle__K_L",
    "left_expected_systole": "Left_ventricle__Systole_L_Exp",
    "left_systole_mismatch": "Left_ventricle__DTS_L",
    "mitral_conductance": "Left_ventricle__Y_VRHL",
    "mitral_flow": "Left_ventricle__F_VRHL",
    "aortic_flow": "Left_ventricle__F_HLAL",
    "heart_rate": "Left_ventricle__Heart_Rate",
    "cardiac_output": "Left_ventricle__CO",
    "mean_arterial_pressure": "Left_ventricle__MAP",
    "total_peripheral_resistance": "Left_ventricle__TPR",
    "left_ejection_fraction": "Left_ventricle__EF",
    "right_ventricular_pressure": "Right_ventricle__P_HR",
    "right_ventricular_diastolic_pressure": "Right_ventricle__P_HR_D",
    "right_ventricular_contractility": "Right_ventricle__K_R",
    "right_expected_systole": "Right_ventricle__Systole_R_Exp",
    "right_systole_mismatch": "Right_ventricle__DTS_R",
    "tricuspid_conductance": "Right_ventricle__Y_VLHR",
    "tricuspid_flow": "Right_ventricle__F_VLHR",
    "pulmonary_valve_flow": "Right_ventricle__F_HRAR",
    "systole": ("Coordination_of_LV_and_RV_systolic_time_intervals__Systole"),
    "ventricular_contractility_drive": "Neurohumoral_control__nH",
    "baroreceptor_drive": "Neurohumoral_control__nB",
    "oxygen_debt_drive": "Neurohumoral_control__nD",
    "oxygen_consumption_drive": "Neurohumoral_control__nV",
    "stress_drive": "Neurohumoral_control__nS",
    "total_chronotropic_drive": "Neurohumoral_control__nSum",
    "at1_baroreceptor_gain": "Neurohumoral_control__psi_AT1_Baro",
    "at1_stress_gain": "Neurohumoral_control__psi_AT1_Stress",
    "right_atrial_pressure": "Nervous_system__P_ra",
    "renal_sympathetic_activity": "Nervous_system__RSNA",
    "oxygen_delivery": "Tissue_metabolism__gO_2",
    "arterial_oxygen_content": "Tissue_metabolism__AO_2",
    "total_blood_volume": "Body_fluids__V",
    "extracellular_fluid_volume": "Body_fluids__V_ecf",
    "water_intake": "Body_fluids__Fi_win",
    "plasma_sodium_concentration": "Sodium__C_sod",
    "glomerular_filtration_rate": "Glomerular_filtration__GFR",
    "macula_densa_sodium_flow": "Sodium__Fi_md_sod",
    "filtered_sodium_load": "Sodium__Fi_filsod",
    "renal_blood_flow": "Glomerular_filtration__RBF",
    "renal_plasma_flow": "Glomerular_filtration__RPF",
    "filtration_fraction": "Glomerular_filtration__FF",
    "glomerular_capillary_pressure": "Glomerular_filtration__P_gh",
    "afferent_arteriolar_resistance": "Glomerular_filtration__R_a",
    "efferent_arteriolar_resistance": "Glomerular_filtration__R_e",
    "renal_vascular_resistance": "Glomerular_filtration__RVR",
    "plasma_protein_concentration": "Glomerular_filtration__C_M",
    "distal_sodium_delivery": "Sodium__Fi_dt_sod",
    "urinary_sodium_excretion": "Sodium__Fi_u_sod",
    "urine_flow": "Diuresis__Fi_u",
    "plasma_angiotensin_i_production": "Angiotensin__PRA",
    "aldosterone_concentration": "Aldosterone__C_al",
    "natriuretic_peptide": "Hormonal_system__C_anp",
    "adh_concentration": "Hormonal_system__C_adh",
    "plasma_osmolality": "Hormonal_system__osmolality",
}


def simulate_cardiovascular_reference(
    t_end: float,
    samples: int,
    *,
    model: Path | None = None,
    relative_tolerance: float = 1e-9,
    absolute_tolerance: float = 1e-14,
) -> dict[str, np.ndarray]:
    """Run the monolithic reference, checksum-gated, at a pinned tolerance.

    A fresh `RoadRunner` every call, deliberately: reusing one while
    reassigning `integrator.relative_tolerance` corrupts the comparison, a
    hazard `tests/standards/test_cardiovascular_reference.py` pins and the
    manifest's `measurement_protocol` records.

    Imports roadrunner inside the function so that loading the golden trace
    -- which is what the equivalence tests actually do -- needs neither
    roadrunner nor the 213 KB model on disk.
    """
    import roadrunner

    from backend.simulation.standards.sbml_reference import verify_checksum

    path = Path(model) if model is not None else REFERENCE_PATH
    verify_checksum(path, MANIFEST_PATH)

    wanted = list(CARDIOVASCULAR_STATE_MAP.values()) + list(
        CARDIOVASCULAR_OBSERVABLE_MAP.values()
    )
    runtime = roadrunner.RoadRunner(str(path))
    runtime.integrator.relative_tolerance = relative_tolerance
    runtime.integrator.absolute_tolerance = absolute_tolerance
    runtime.timeCourseSelections = ["time", *wanted]
    result = np.array(runtime.simulate(0.0, t_end, samples))

    trace = {"time": result[:, 0]}
    trace.update({name: result[:, index] for index, name in enumerate(wanted, start=1)})
    return trace


def save_trace(trace: dict[str, np.ndarray], path: Path) -> None:
    """Write a reference trace to `.npz`, names as unicode not pickles.

    The names go in as a `U` array so the fixture loads without
    `allow_pickle`: reading a committed fixture must never execute code.
    """
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    names = sorted(name for name in trace if name != "time")
    arrays: dict[str, np.ndarray] = {
        "time": trace["time"],
        "trace_names": np.array(names, dtype="U96"),
    }
    arrays.update({f"trace__{name}": trace[name] for name in names})
    np.savez_compressed(path, **arrays)  # type: ignore[arg-type]


def load_trace(path: Path) -> dict[str, np.ndarray]:
    """Read back a trace written by `save_trace`."""
    with np.load(Path(path)) as archive:
        names = [str(name) for name in archive["trace_names"]]
        trace = {"time": archive["time"]}
        trace.update({name: archive[f"trace__{name}"] for name in names})
    return trace
