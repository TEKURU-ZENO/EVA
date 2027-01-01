"""Gas exchange abnormalities, as parameter changes to the normal system.

WP-05 asks for gas exchange abnormalities. The useful form for them is not a
separate model but a named change to the healthy one, because that is what
makes the comparison meaningful: a scenario is a diff against a reference
run, and the diff is the finding.

Four mechanisms, each acting on a different parameter, because they are
physiologically different things and a model that collapsed them into one
"impaired gas exchange" knob would answer the clinically important question
-- *why* is this person hypoxaemic -- with a shrug:

- **Shunt** raises `shunt_fraction`: blood bypasses ventilated alveoli
  entirely, so it leaves at the mixed venous point. Hypoxaemia from shunt is
  the kind that supplemental oxygen barely helps, because the shunted blood
  never meets the higher alveolar tension.
- **Diffusion impairment** lowers `k_O2`: the membrane conductance falls, so
  capillary blood leaves before equilibrating. It affects oxygen far more
  than carbon dioxide, because the reference's `k_CO2` is 29 times `k_O2`
  and has that much more margin.
- **Hypoventilation** weakens the inspiratory muscle, `P_mus_min`, *and*
  suppresses the chemoreceptor response with `flag_P_mus_control` and
  `flag_RR_control`. Both halves are needed, and finding that out is the
  most useful thing this file records. Weakening the muscle alone leaves the
  arterial gases *better* than healthy: the rising carbon dioxide engages the
  central chemoreceptors, whose authority (up to -1000 Pa of extra muscle
  pressure) exceeds the deficit, and the loop overshoots. So this scenario is
  a sedated or neurologically suppressed patient, not merely a weak one --
  which is the case ventilators exist for. The value also has to stay *below*
  `P_plEE` (-490 Pa): the waveform runs from `P_plEE` down to `P_mus_min` and
  back, so a "weak" muscle set above the end-expiratory pressure inverts it
  and inflates the lung.
- **Dead space** raises the three unstressed airway volumes five-fold, from a
  60 mL anatomical dead space to 300 mL. It is kept here, and tested, even
  though **it barely changes the arterial gases at all** -- about 0.3 mmHg of
  oxygen on a 500 mL tidal volume, where a conduit of that size should cost
  tens. The reason is structural: the reference's dead space is a
  *well-mixed compartment*, so 500 mL of fresh air washes it to nearly
  inspired composition within the breath that delivers it. A real dead space
  is a *conduit*: it returns the previous breath's alveolar gas to the
  alveoli first, and only then fresh air. This model therefore cannot
  represent dead-space disease, and a scenario quietly deleted for producing
  no effect would have hidden that. `q_D_min` is not the knob either: it is a
  10 mL floor that stops a division by zero and never binds in a running
  model.

**What these are not.** Each is a plausible mechanism expressed in the
reference's own parameters, not a calibrated disease model. The magnitudes
are chosen to be clearly outside the normal range and no more; none is
sourced to a clinical study, and none should be read as describing a
particular patient or severity. `EvidenceTier.UNVALIDATED` is what a run
using one of them reports, which is the honest answer.
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass

from backend.digital_human.state.schema import ParameterSet

__all__ = ["ABNORMALITIES", "Abnormality", "apply_abnormality"]


@dataclass(frozen=True)
class Abnormality:
    """A named parameter change against the healthy system.

    `module` is the module whose parameters change, so a scenario cannot be
    applied to the wrong one by accident; `rationale` says why this
    parameter and not another, because a scenario without a mechanism is a
    number nobody can argue with.
    """

    name: str
    module: str
    changes: Mapping[str, float]
    rationale: str
    expected: str


ABNORMALITIES: Mapping[str, Abnormality] = {
    "shunt": Abnormality(
        name="shunt",
        module="pulmonary_gas_exchange",
        changes={"shunt_fraction": 0.30},
        rationale=(
            "Thirty per cent of pulmonary blood flow bypassing ventilated "
            "alveoli, against the reference's physiological 1.7%. The "
            "arterial point becomes a weighted mean of end-capillary and "
            "mixed venous blood, and because the oxygen dissociation curve "
            "is flat where capillary blood sits and steep where venous "
            "blood sits, the mixture loses far more tension than content."
        ),
        expected="Arterial P_O2 falls steeply; P_CO2 rises only a little.",
    ),
    "diffusion_impairment": Abnormality(
        name="diffusion_impairment",
        module="pulmonary_gas_exchange",
        changes={"k_O2": 1.7e-09},
        rationale=(
            "A tenfold fall in the alveolar-capillary oxygen conductance, "
            "leaving carbon dioxide's untouched. The reference's k_CO2 is 29 "
            "times k_O2 already, which is why a membrane problem presents as "
            "hypoxaemia with normal or low carbon dioxide rather than as "
            "both."
        ),
        expected="Arterial P_O2 falls; P_CO2 is near normal or low.",
    ),
    "dead_space": Abnormality(
        name="dead_space",
        module="lung_mechanics",
        changes={"q_l_us": 1.72e-04, "q_t_us": 3.315e-05, "q_b_us": 9.35e-05},
        rationale=(
            "The three unstressed airway volumes raised five-fold, from a "
            "60 mL anatomical dead space to 300 mL. Physiologically this "
            "should cut alveolar ventilation at unchanged minute "
            "ventilation; in this model it does almost nothing, because the "
            "dead space is a well-mixed compartment rather than a conduit. "
            "Kept as a recorded limitation of the reference rather than as a "
            "usable scenario."
        ),
        expected=(
            "Almost no change: under 1 mmHg in either gas. The model cannot "
            "represent dead-space disease."
        ),
    ),
    "hypoventilation": Abnormality(
        name="hypoventilation",
        module="lung_mechanics",
        changes={
            "P_mus_min": -600.0,
            "flag_P_mus_control": 0.0,
            "flag_RR_control": 0.0,
        },
        rationale=(
            "An inspiratory muscle pressure of -600 Pa against -980 -- still "
            "below the -490 Pa end-expiratory pressure, so the breath is "
            "weaker rather than reversed -- with the chemoreceptor response "
            "suppressed. The suppression is not optional: with the loop "
            "intact, the central response to the rising carbon dioxide more "
            "than covers the deficit and the arterial gases end up better "
            "than healthy. Sedation or neurological suppression, therefore, "
            "and not muscle weakness alone."
        ),
        expected="Both gases move: P_CO2 up by ~7 mmHg, P_O2 down by ~26.",
    ),
    "compensated_weakness": Abnormality(
        name="compensated_weakness",
        module="lung_mechanics",
        changes={"P_mus_min": -600.0},
        rationale=(
            "The same weakened muscle with the chemoreceptor loop left "
            "intact, kept as a scenario in its own right because the "
            "comparison with `hypoventilation` is the finding: identical "
            "mechanics, opposite outcome, and the difference is entirely the "
            "control loop. It is also the reason a weak patient can look "
            "well on a blood gas until they tire."
        ),
        expected=("Arterial gases slightly better than healthy: the loop overshoots."),
    ),
}


def apply_abnormality(base: ParameterSet, abnormality: Abnormality) -> ParameterSet:
    """A copy of `base` with the scenario's changes applied.

    Every changed parameter joins `unsourced`, whatever it was before: a
    value chosen to demonstrate a mechanism is not a value read from a
    paper, and a scenario that inherited `sourced` from the parameter it
    overwrote would launder the claim.
    """
    unknown = sorted(set(abnormality.changes) - set(base.values))
    if unknown:
        raise KeyError(
            f"abnormality {abnormality.name!r} changes {unknown}, which "
            f"{abnormality.module!r} does not have. A scenario applied to "
            f"the wrong module would silently do nothing."
        )

    return ParameterSet(
        values={**base.values, **abnormality.changes},
        units=dict(base.units),
        citation=base.citation,
        unsourced=sorted(set(base.unsourced) | set(abnormality.changes)),
    )
