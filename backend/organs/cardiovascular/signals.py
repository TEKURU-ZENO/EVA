"""Signal names the cardiovascular-renal modules exchange.

Defined in one place because a signal name is a contract between two modules
that import nothing from each other: the producer declares it in
`provided_signals`, the consumer in `required_signals`, and a typo in either
is a `SignalCycle` or a missing-signal `KeyError` at assembly rather than a
wrong number at runtime. Putting the strings here makes the typo impossible
instead of merely loud.

The comment on each name says what the reference calls it, so a reader with
the SBML open can follow either way.
"""

from __future__ import annotations

__all__ = [
    "AT1_VASOCONSTRICTION",
    "BLOOD_VISCOSITY",
    "CARDIAC_OUTPUT",
    "DISTAL_SODIUM_DELIVERY",
    "EXTRACELLULAR_FLUID_VOLUME",
    "GLOMERULAR_FILTRATION_RATE",
    "LEFT_ATRIAL_PULSE",
    "LEFT_VENTRICULAR_PRESSURE",
    "MACULA_DENSA_SODIUM_FLOW",
    "MEAN_ARTERIAL_PRESSURE",
    "NATRIURETIC_PEPTIDE",
    "PLASMA_ANGIOTENSIN_I_PRODUCTION",
    "PLASMA_SODIUM_CONCENTRATION",
    "PULMONARY_ARTERIAL_PRESSURE",
    "PULMONARY_CAPILLARY_FLOW",
    "PULMONARY_VENOUS_PRESSURE",
    "RIGHT_ATRIAL_PRESSURE",
    "RIGHT_ATRIAL_PULSE",
    "RIGHT_VENTRICULAR_PRESSURE",
    "SYSTEMIC_ARTERIAL_PRESSURE",
    "SYSTEMIC_CAPILLARY_FLOW",
    "SYSTEMIC_VENOUS_PRESSURE",
    "SYSTOLE",
    "TOTAL_BLOOD_VOLUME",
    "URINE_FLOW",
    "VENTRICULAR_CONTRACTILITY_DRIVE",
]

#: `Systemic_arteries__P_AL`, mmHg.
SYSTEMIC_ARTERIAL_PRESSURE = "systemic_arterial_pressure"
#: `Systemic_veins__P_VL`, mmHg.
SYSTEMIC_VENOUS_PRESSURE = "systemic_venous_pressure"
#: `Pulmonary_arteries__P_AR`, mmHg.
PULMONARY_ARTERIAL_PRESSURE = "pulmonary_arterial_pressure"
#: `Pulmonary_veins__P_VR`, mmHg.
PULMONARY_VENOUS_PRESSURE = "pulmonary_venous_pressure"
#: `Left_ventricle__P_HL`, mmHg.
LEFT_VENTRICULAR_PRESSURE = "left_ventricular_pressure"
#: `Right_ventricle__P_HR`, mmHg.
RIGHT_VENTRICULAR_PRESSURE = "right_ventricular_pressure"
#: `Left_ventricle__LA_PULSE`, mmHg. Published by the left atrium here; the
#: reference computes it inside the left ventricle's submodel.
LEFT_ATRIAL_PULSE = "left_atrial_pulse"
#: `Right_ventricle__RA_PULSE`, mmHg. Likewise moved to the right atrium.
RIGHT_ATRIAL_PULSE = "right_atrial_pulse"
#: `Systemic_arteries__F_ALVL`, mL/s. Published by the systemic microvessels
#: here; the reference computes it inside the arterial submodel.
SYSTEMIC_CAPILLARY_FLOW = "systemic_capillary_flow"
#: `Pulmonary_arteries__F_ARVR`, mL/s. Likewise moved to the microvessels.
PULMONARY_CAPILLARY_FLOW = "pulmonary_capillary_flow"
#: `Systemic_arteries__Vis`, cP. One rule, read by four modules; the
#: reference duplicates the same body in the glomerular submodel.
BLOOD_VISCOSITY = "blood_viscosity"
#: `Systemic_arteries__psi_AT1_ALVL`, dimensionless.
AT1_VASOCONSTRICTION = "at1_vasoconstriction"
#: `Coordination_of_LV_and_RV_systolic_time_intervals__Systole`.
SYSTOLE = "systole"
#: `Neurohumoral_control__nH`, dimensionless.
VENTRICULAR_CONTRACTILITY_DRIVE = "ventricular_contractility_drive"
#: `Left_ventricle__CO`, L/min.
CARDIAC_OUTPUT = "cardiac_output"
#: `Left_ventricle__MAP`, mmHg.
MEAN_ARTERIAL_PRESSURE = "mean_arterial_pressure"
#: `Nervous_system__P_ra`, dimensionless in the encoding despite the name.
RIGHT_ATRIAL_PRESSURE = "right_atrial_pressure"
#: `Hormonal_system__C_anp`, ng/L.
NATRIURETIC_PEPTIDE = "natriuretic_peptide"
#: `Body_fluids__V`, mL.
TOTAL_BLOOD_VOLUME = "total_blood_volume"
#: `Body_fluids__V_ecf`, L.
EXTRACELLULAR_FLUID_VOLUME = "extracellular_fluid_volume"
#: `Glomerular_filtration__GFR`, L/min.
GLOMERULAR_FILTRATION_RATE = "glomerular_filtration_rate"
#: `Sodium__Fi_md_sod`, mEq/min.
MACULA_DENSA_SODIUM_FLOW = "macula_densa_sodium_flow"
#: `Sodium__Fi_dt_sod`, mEq/min.
DISTAL_SODIUM_DELIVERY = "distal_sodium_delivery"
#: `Sodium__C_sod`, mEq/L.
PLASMA_SODIUM_CONCENTRATION = "plasma_sodium_concentration"
#: `Diuresis__Fi_u`, L/min.
URINE_FLOW = "urine_flow"
#: `Angiotensin__PRA`, fmol/(mL*min).
PLASMA_ANGIOTENSIN_I_PRODUCTION = "plasma_angiotensin_i_production"
