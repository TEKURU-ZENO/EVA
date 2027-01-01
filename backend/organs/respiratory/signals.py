"""Signal names the respiratory system publishes and reads.

`ARTERIAL_OXYGEN_CONTENT` is deliberately the name the cardiovascular
`TissueMetabolism` already publishes, with the same unit and the same
meaning. That module computes it as `He * C_H * SpO_2 / 1000` with the
saturation pinned at a constant 0.98; this system computes it from the
alveolar gas and the Spencer dissociation curves. In a coupled engine only
one of the two may provide it, and the respiratory one is the one that
answers to a partial pressure.
"""

from __future__ import annotations

__all__ = [
    "ALVEOLAR_CARBON_DIOXIDE_FRACTION",
    "ALVEOLAR_CARBON_DIOXIDE_TENSION",
    "ALVEOLAR_OXYGEN_FRACTION",
    "ALVEOLAR_OXYGEN_TENSION",
    "ALVEOLAR_VOLUME",
    "ARTERIAL_CARBON_DIOXIDE_CONTENT",
    "ARTERIAL_CARBON_DIOXIDE_TENSION",
    "ARTERIAL_OXYGEN_CONTENT",
    "ARTERIAL_OXYGEN_SATURATION",
    "ARTERIAL_OXYGEN_TENSION",
    "BRONCHIAL_FLOW",
    "CARBON_DIOXIDE_OUTPUT",
    "CENTRAL_CHEMORECEPTOR_DRIVE",
    "DEAD_SPACE_VOLUME",
    "MIXED_VENOUS_CARBON_DIOXIDE_CONTENT",
    "MIXED_VENOUS_OXYGEN_CONTENT",
    "MOUTH_FLOW",
    "OXYGEN_UPTAKE",
    "PERIPHERAL_CHEMORECEPTOR_DRIVE",
    "PERIPHERAL_CHEMORECEPTOR_FIRING",
    "PULMONARY_BLOOD_FLOW",
    "RESPIRATORY_MUSCLE_PRESSURE",
    "RESPIRATORY_RATE_INCREMENT",
    "SYSTEMIC_ARTERIAL_CARBON_DIOXIDE_CONTENT",
    "SYSTEMIC_ARTERIAL_CARBON_DIOXIDE_TENSION",
    "SYSTEMIC_ARTERIAL_OXYGEN_CONTENT",
    "SYSTEMIC_ARTERIAL_OXYGEN_SATURATION",
    "SYSTEMIC_ARTERIAL_OXYGEN_TENSION",
    "THORACIC_PRESSURE",
]

#: Alveolar partial pressures, from the alveolar gas compartment (Pa).
ALVEOLAR_OXYGEN_TENSION = "alveolar_oxygen_tension"
ALVEOLAR_CARBON_DIOXIDE_TENSION = "alveolar_carbon_dioxide_tension"

#: Blood flow through the pulmonary capillary (m3/s). Supplied by the
#: cardiovascular system in a coupled run.
PULMONARY_BLOOD_FLOW = "pulmonary_blood_flow"

#: The mixed venous point entering the lung (mL/mL).
MIXED_VENOUS_OXYGEN_CONTENT = "mixed_venous_oxygen_content"
MIXED_VENOUS_CARBON_DIOXIDE_CONTENT = "mixed_venous_carbon_dioxide_content"

#: Arterial blood leaving the lung, after shunt mixing.
ARTERIAL_OXYGEN_CONTENT = "arterial_oxygen_content"
ARTERIAL_CARBON_DIOXIDE_CONTENT = "arterial_carbon_dioxide_content"
ARTERIAL_OXYGEN_SATURATION = "arterial_oxygen_saturation"
ARTERIAL_OXYGEN_TENSION = "arterial_oxygen_tension"
ARTERIAL_CARBON_DIOXIDE_TENSION = "arterial_carbon_dioxide_tension"

#: Gas crossing the alveolar membrane (m3/s). Positive into the blood for
#: oxygen, positive into the alveolus for carbon dioxide.
OXYGEN_UPTAKE = "oxygen_uptake"
CARBON_DIOXIDE_OUTPUT = "carbon_dioxide_output"

#: The systemic arterial point, downstream of the lung's own outlet after the
#: arterial compartment has mixed it. These are what a chemoreceptor reads
#: and what the tissues are perfused with; the ARTERIAL_* names above are the
#: lung's immediate output, before that mixing.
SYSTEMIC_ARTERIAL_OXYGEN_CONTENT = "systemic_arterial_oxygen_content"
SYSTEMIC_ARTERIAL_CARBON_DIOXIDE_CONTENT = "systemic_arterial_carbon_dioxide_content"
SYSTEMIC_ARTERIAL_OXYGEN_TENSION = "systemic_arterial_oxygen_tension"
SYSTEMIC_ARTERIAL_CARBON_DIOXIDE_TENSION = "systemic_arterial_carbon_dioxide_tension"
SYSTEMIC_ARTERIAL_OXYGEN_SATURATION = "systemic_arterial_oxygen_saturation"

#: Air flows, from lung mechanics (m3/s). `MOUTH_FLOW` is positive into the
#: body at the airway opening; `BRONCHIAL_FLOW` is positive from the dead
#: space into the alveoli. Both reverse sign on expiration, and the alveolar
#: gas equations take only the positive part of each, because a compartment
#: is filled by whichever neighbour is upstream at that instant.
MOUTH_FLOW = "mouth_flow"
BRONCHIAL_FLOW = "bronchial_flow"

#: Compartment volumes, from lung mechanics (m3).
DEAD_SPACE_VOLUME = "dead_space_volume"
ALVEOLAR_VOLUME = "alveolar_volume"

#: The alveolar gas composition itself, as fractions. Reported alongside the
#: tensions because a fraction is what the compartment conserves and a
#: tension is what drives diffusion; the two differ by the dry-gas pressure.
ALVEOLAR_OXYGEN_FRACTION = "alveolar_oxygen_fraction"
ALVEOLAR_CARBON_DIOXIDE_FRACTION = "alveolar_carbon_dioxide_fraction"

#: The chemoreceptor loop's two outputs, from the efferent effector.
#: `RESPIRATORY_MUSCLE_PRESSURE` is an increment on the inspiratory muscle
#: pressure (Pa, negative deepens the breath); `RESPIRATORY_RATE_INCREMENT`
#: is an increment on respiratory frequency (1/s), added to the reciprocal
#: of the nominal period rather than scaling it.
RESPIRATORY_MUSCLE_PRESSURE = "respiratory_muscle_pressure_increment"
RESPIRATORY_RATE_INCREMENT = "respiratory_rate_increment"

#: Intrathoracic pressure (Pa). In the reference this is the thoracic cavity
#: module, which is a pass-through of the respiratory muscle pressure; it is
#: published here because it is the quantity through which breathing acts on
#: venous return, and so the second place the two systems could meet.
THORACIC_PRESSURE = "thoracic_pressure"

#: The two chemoreceptor drives, as the afferent pathway computes them.
#: Both are deviations from a nominal, so zero is the resting state and the
#: sign says which way the controller is being pushed: the central drive in
#: pascals of arterial CO2 above normal, the peripheral in spikes per second
#: above the carotid body's resting rate.
CENTRAL_CHEMORECEPTOR_DRIVE = "central_chemoreceptor_drive"
PERIPHERAL_CHEMORECEPTOR_DRIVE = "peripheral_chemoreceptor_drive"

#: The carotid body's afferent firing rate (1/s). In the full Albanese model
#: this answers to arterial oxygen and carbon dioxide through a separate
#: module; the pinned rig has no such module and holds it at its nominal
#: 3.7, which makes the peripheral drive exactly zero. EVA takes it as a
#: signal so that a hypoxic scenario has somewhere to drive it from.
PERIPHERAL_CHEMORECEPTOR_FIRING = "peripheral_chemoreceptor_firing_rate"
