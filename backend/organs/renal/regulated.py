"""The nephron with its control loops closed.

Five modules that sit beside the pinned ones rather than inside them. Each
takes a quantity the SBML export froze and computes it from the reference's
own equation, read from
`models/published/cardiovascular/biouml_equations.json` and evaluated as
written -- see `backend.organs.renal.regulation` for why nothing here retypes
a formula.

What the loops are:

    angiotensin II --> aldosterone --> distal reabsorption --> urinary sodium
    sympathetic drive + angiotensin II --> proximal reabsorption
    plasma sodium --> osmolality --> ADH --> tubular water --> urine flow
    atrial pressure --> natriuretic peptide --> collecting duct

None of those edges exists in the pinned partition, because in the export
every quantity on them is a constant.

**What has been demonstrated, and what has not.** Each restored equation
reproduces the constant the export froze it at, to 1e-09, at the reference's
operating point, and each regulated module agrees with the pinned module it
replaces there. That is a pointwise check at one point. It is *not* a
trajectory comparison: the regulated model has more dynamics than the export
has, so the export cannot check them. The authors' own simulation output, in
the COMBINE archive as `BioUML_simulation.csv`, is the reference that could,
and `backend.registry.entries` records that comparison as absent.

**Parameters come from the reference, not from this file.** Every constant is
read out of the committed SBML by qualified name, so a parameter cannot be
mistyped here and there is one place it can be wrong.
"""

from __future__ import annotations

import math
from collections.abc import Mapping, Sequence

from backend.digital_human.state.schema import OrganState, ParameterSet
from backend.organs.body.fluids import ADH_CONCENTRATION
from backend.organs.cardiovascular import CITATION
from backend.organs.cardiovascular.control import RENAL_SYMPATHETIC_ACTIVITY
from backend.organs.cardiovascular.signals import (
    DISTAL_SODIUM_DELIVERY,
    GLOMERULAR_FILTRATION_RATE,
    MACULA_DENSA_SODIUM_FLOW,
    NATRIURETIC_PEPTIDE,
    PLASMA_SODIUM_CONCENTRATION,
    RIGHT_ATRIAL_PRESSURE,
    URINE_FLOW,
)
from backend.organs.cardiovascular.systemic import _Reproduced
from backend.organs.endocrine.hormonal import PLASMA_OSMOLALITY, HormonalSystem
from backend.organs.endocrine.raas import ALDOSTERONE_CONCENTRATION
from backend.organs.renal.glomerulus import (
    FILTERED_SODIUM_LOAD,
    GLOMERULUS_PARAMETERS,
    GlomerularFiltration,
)
from backend.organs.renal.regulation import recompute
from backend.organs.renal.tubules import (
    URINARY_SODIUM_EXCRETION,
    Diuresis,
    TubularSodium,
)
from backend.simulation.core.contracts import OrganDerivatives
from backend.simulation.standards import biouml_reference as reference

__all__ = [
    "PROXIMAL_SODIUM_REABSORPTION_FRACTION",
    "REGULATED_ALDOSTERONE_PARAMETERS",
    "REGULATED_DIURESIS_PARAMETERS",
    "REGULATED_GLOMERULUS_PARAMETERS",
    "REGULATED_HORMONAL_PARAMETERS",
    "REGULATED_TUBULAR_PARAMETERS",
    "RIGHT_ATRIAL_PRESSURE_FOR_PEPTIDE",
    "RegulatedAldosterone",
    "RegulatedDiuresis",
    "RegulatedGlomerularFiltration",
    "RegulatedHormonalSystem",
    "RegulatedTubularSodium",
    "build_regulated_nephron",
    "pinned_aldosterone_parameters",
]

#: The fraction of the filtered sodium load the proximal tubule reabsorbs.
#: Published as a signal because three modules read it -- the proximal tubule
#: that computes it, the macula densa load downstream of it, and the tubular
#: water reabsorption that follows the sodium.
PROXIMAL_SODIUM_REABSORPTION_FRACTION = "proximal_sodium_reabsorption_fraction"

#: The atrial pressure the natriuretic peptide responds to. The same signal
#: the pinned module reads, named here so that a reader of the regulated
#: hormonal system can see why a hormone module requires a pressure.
RIGHT_ATRIAL_PRESSURE_FOR_PEPTIDE = RIGHT_ATRIAL_PRESSURE

#: The state `Aldosterone__N_al` becomes in EVA. The reference calls it a
#: normalised secretion; it is a first-order lag on the stimulus, not a mass.
ALDOSTERONE_SECRETION_SIGNAL = "aldosterone_secretion_signal"

#: Seconds per minute. Every rate rule in the renal and endocrine half of the
#: reference divides by a root-level `timeScale_*` of 60, and each module
#: carries its own copy, exactly as the encoding does.
_TIME_SCALE = 60.0


def _from_reference(*qualified: str) -> dict[str, float]:
    """Reference values for the given qualified names, keyed by bare name."""
    state = reference.reference_steady_state()
    return {name.split("__", 1)[1]: state[name] for name in qualified}


def _units(**units: str) -> dict[str, str]:
    return dict(units)


REGULATED_ALDOSTERONE_PARAMETERS = ParameterSet(
    values={
        **_from_reference(
            "Aldosterone__C_al_norm",
            "Aldosterone__T_al",
            "Aldosterone__C_K",
            "Aldosterone__ksi_map",
        ),
        "time_scale": _TIME_SCALE,
    },
    units=_units(
        C_al_norm="pg/mL",
        T_al="min",
        C_K="mEq/L",
        ksi_map="dimensionless",
        time_scale="s/min",
    ),
    citation=CITATION,
    # `ksi_map` is the one quantity on the aldosterone path that the authors'
    # repository also leaves without an equation, so it stays the constant
    # 1.0 the export gives and the pressure arm of aldosterone secretion is
    # still open. `C_K` is a constant in this model too: potassium has no
    # balance here, so `ksi_k_sod` responds to a concentration that never
    # moves. Both are declared unsourced so a scenario built on them says so.
    unsourced=["ksi_map", "C_K"],
)

REGULATED_GLOMERULUS_PARAMETERS = ParameterSet(
    # The pinned glomerulus's own parameters, plus the nominal proximal
    # fraction the restored equation scales. `Fi_pt_sodreab` stays in the set
    # and stops being read: the regulated module computes it, and removing it
    # would make the two parameter sets disagree about what the module is.
    values={
        **GLOMERULUS_PARAMETERS.values,
        **_from_reference("Sodium__n_eta_pt"),
    },
    units={**GLOMERULUS_PARAMETERS.units, "n_eta_pt": "dimensionless"},
    citation=CITATION,
    unsourced=list(GLOMERULUS_PARAMETERS.unsourced),
)

REGULATED_TUBULAR_PARAMETERS = ParameterSet(
    values={
        **_from_reference(
            "Sodium__n_eps_dt",
            "Sodium__n_eta_cd",
            "Sodium__C_anp_norm",
            "Sodium__Fi_sodin",
        ),
        "time_scale": _TIME_SCALE,
    },
    units=_units(
        n_eps_dt="dimensionless",
        n_eta_cd="dimensionless",
        C_anp_norm="ng/L",
        Fi_sodin="mEq/min",
        time_scale="s/min",
    ),
    citation=CITATION,
)

REGULATED_DIURESIS_PARAMETERS = ParameterSet(
    values={},
    units={},
    citation=CITATION,
)

REGULATED_HORMONAL_PARAMETERS = ParameterSet(
    values=_from_reference(
        "Hormonal_system__C_anp_norm",
        "Hormonal_system__glucose",
        "Hormonal_system__urea",
    ),
    units=_units(C_anp_norm="ng/L", glucose="mmol/L", urea="mmol/L"),
    citation=CITATION,
    # Plasma glucose and urea are constants in this encoding, so two of the
    # three osmolality terms cannot move. Only the sodium term is live.
    unsourced=["glucose", "urea"],
)


def pinned_aldosterone_parameters() -> ParameterSet:
    """The frozen module's parameters, for comparing against the restored one."""
    return ParameterSet(
        values=_from_reference("Aldosterone__C_al"),
        units=_units(C_al="pg/mL"),
        citation=CITATION,
    )


class RegulatedAldosterone(_Reproduced):
    """Aldosterone secretion, driven by AT1-bound angiotensin II.

    One state: the reference's `N_al`, a normalised secretion relaxing towards
    its stimulus with time constant `T_al`. The stimulus is the product of a
    potassium term, a pressure term and an angiotensin term; only the last of
    the three moves in this encoding.
    """

    name = "regulated_aldosterone"

    def required_pools(self) -> frozenset[str]:
        """Angiotensin is read, not consumed: binding is not depletion here."""
        return frozenset({"at1_bound_angiotensin_ii"})

    def contributed_pools(self) -> frozenset[str]:
        return frozenset()

    def provided_signals(self) -> frozenset[str]:
        return frozenset({ALDOSTERONE_CONCENTRATION})

    def signal_units(self) -> Mapping[str, str]:
        return {ALDOSTERONE_CONCENTRATION: "pg/mL"}

    def initial_state(self) -> OrganState:
        return OrganState(
            variables={
                ALDOSTERONE_SECRETION_SIGNAL: reference.reference_steady_state()[
                    "Aldosterone__N_al"
                ]
            },
            units={ALDOSTERONE_SECRETION_SIGNAL: "dimensionless"},
        )

    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        p = self.parameters
        secretion = state.variables[ALDOSTERONE_SECRETION_SIGNAL]
        angiotensin = inputs["at1_bound_angiotensin_ii"]

        stimulus = recompute(
            "Aldosterone",
            "N_als",
            overrides={
                "Aldosterone__ksi_at": recompute(
                    "Aldosterone",
                    "ksi_at",
                    overrides={"Angiotensin__AT1_ANGII": angiotensin},
                ),
                "Aldosterone__ksi_k_sod": recompute(
                    "Aldosterone",
                    "ksi_k_sod",
                    overrides={"Aldosterone__C_K": p.require("C_K")},
                ),
                "Aldosterone__ksi_map": p.require("ksi_map"),
            },
        )
        rate = recompute(
            "Aldosterone",
            "N_al",
            overrides={
                "Aldosterone__N_al": secretion,
                "Aldosterone__N_als": stimulus,
                "Aldosterone__T_al": p.require("T_al"),
            },
        )
        concentration = recompute(
            "Aldosterone",
            "C_al",
            overrides={
                "Aldosterone__N_al": secretion,
                "Aldosterone__C_al_norm": p.require("C_al_norm"),
            },
        )
        return OrganDerivatives(
            derivatives={ALDOSTERONE_SECRETION_SIGNAL: rate / p.require("time_scale")},
            signals={ALDOSTERONE_CONCENTRATION: concentration},
        )


class RegulatedGlomerularFiltration(GlomerularFiltration):
    """The glomerulus, with a proximal tubule that responds.

    The pinned module subtracts a constant 13.85 mEq/min from the filtered
    load to get what reaches the macula densa. This one computes the
    proximal fraction from three multipliers the export froze -- the filtered
    load itself, AT1-bound angiotensin II, and the renal sympathetic drive --
    so the tubuloglomerular feedback downstream reads a load the tubule can
    actually move. That feedback is why the proximal arm lives here and not
    in a module of its own: the afferent arteriole's `sigma_tgf` is a state
    of this module, and a separate proximal module would have to publish a
    signal back into its own producer, which is a cycle the engine refuses
    and, worse, a claim that the nephron is two things.
    """

    name = "regulated_glomerular_filtration"

    # `required_pools` is not overridden: the pinned module already reads
    # AT1-bound angiotensin II for its arteriolar tone, so the regulated
    # proximal tubule needs nothing the glomerulus was not already given.

    def provided_signals(self) -> frozenset[str]:
        return super().provided_signals() | frozenset(
            {PROXIMAL_SODIUM_REABSORPTION_FRACTION}
        )

    def signal_units(self) -> Mapping[str, str]:
        return {
            **super().signal_units(),
            PROXIMAL_SODIUM_REABSORPTION_FRACTION: "dimensionless",
        }

    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        # The filtration half is the pinned module's, unchanged: what follows
        # replaces only the two quantities the export froze, and the one
        # derivative that reads them.
        computed = super()._compute(t, inputs, state, signals)
        filtered = computed.signals[FILTERED_SODIUM_LOAD]

        fraction = recompute(
            "Sodium",
            "eta_pt_sodreab",
            overrides={
                "Sodium__n_eta_pt": self.parameters.require("n_eta_pt"),
                "Sodium__gamma_filsod": recompute(
                    "Sodium", "gamma_filsod", overrides={"Sodium__Fi_filsod": filtered}
                ),
                "Sodium__gamma_at": recompute(
                    "Sodium",
                    "gamma_at",
                    overrides={
                        "Angiotensin__AT1_ANGII": inputs["at1_bound_angiotensin_ii"]
                    },
                ),
                "Sodium__gamma_rsna": recompute(
                    "Sodium",
                    "gamma_rsna",
                    overrides={
                        "Nervous_system__RSNA": signals[RENAL_SYMPATHETIC_ACTIVITY]
                    },
                ),
            },
        )
        reabsorbed = recompute(
            "Sodium",
            "Fi_pt_sodreab",
            overrides={
                "Sodium__Fi_filsod": filtered,
                "Sodium__eta_pt_sodreab": fraction,
            },
        )
        macula_densa = filtered - reabsorbed

        # The afferent feedback reads the load, so its derivative has to be
        # taken again at the load the regulated tubule actually delivers.
        # Its equation is the reference's own, not a copy of the pinned
        # module's line.
        feedback = recompute(
            "Glomerular_filtration",
            "sigma_tgf",
            overrides={
                "Sodium__Fi_md_sod": macula_densa,
                "Glomerular_filtration__sigma_tgf": state.variables["sigma_tgf"],
            },
        ) / self.parameters.require("time_scale")

        return OrganDerivatives(
            derivatives={**computed.derivatives, "sigma_tgf": feedback},
            fluxes=computed.fluxes,
            signals={
                **computed.signals,
                MACULA_DENSA_SODIUM_FLOW: macula_densa,
                PROXIMAL_SODIUM_REABSORPTION_FRACTION: fraction,
            },
        )


class RegulatedTubularSodium(TubularSodium):
    """Distal and collecting-duct reabsorption, driven by their hormones.

    The pinned module subtracts two constants from the macula densa load.
    This one computes each as a fraction of what reaches it: the distal
    fraction from aldosterone, the collecting-duct fraction from the load
    itself and from the natriuretic peptide.
    """

    name = "regulated_tubular_sodium"

    def required_signals(self) -> frozenset[str]:
        return frozenset(
            {MACULA_DENSA_SODIUM_FLOW, ALDOSTERONE_CONCENTRATION, NATRIURETIC_PEPTIDE}
        )

    def required_signal_units(self) -> Mapping[str, str]:
        return {
            MACULA_DENSA_SODIUM_FLOW: "mEq/min",
            ALDOSTERONE_CONCENTRATION: "pg/mL",
            NATRIURETIC_PEPTIDE: "ng/L",
        }

    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        p = self.parameters
        macula_densa = signals[MACULA_DENSA_SODIUM_FLOW]

        distal_fraction = recompute(
            "Sodium",
            "eta_dt_sodreab",
            overrides={
                "Sodium__n_eps_dt": p.require("n_eps_dt"),
                "Sodium__psi_al": recompute(
                    "Sodium",
                    "psi_al",
                    overrides={"Aldosterone__C_al": signals[ALDOSTERONE_CONCENTRATION]},
                ),
            },
        )
        distal_reabsorbed = recompute(
            "Sodium",
            "Fi_dt_sodreab",
            overrides={
                "Sodium__Fi_md_sod": macula_densa,
                "Sodium__eta_dt_sodreab": distal_fraction,
            },
        )
        delivered = macula_densa - distal_reabsorbed

        duct_fraction = recompute(
            "Sodium",
            "eta_cd_sodreab",
            overrides={
                "Sodium__n_eta_cd": p.require("n_eta_cd"),
                "Sodium__lambda_dt": recompute(
                    "Sodium", "lambda_dt", overrides={"Sodium__Fi_dt_sod": delivered}
                ),
                "Sodium__lambda_anp": recompute(
                    "Sodium",
                    "lambda_anp",
                    overrides={
                        "Hormonal_system__C_anp": signals[NATRIURETIC_PEPTIDE],
                        "Sodium__C_anp_norm": p.require("C_anp_norm"),
                    },
                ),
            },
        )
        duct_reabsorbed = recompute(
            "Sodium",
            "Fi_cd_sodreab",
            overrides={
                "Sodium__Fi_dt_sod": delivered,
                "Sodium__eta_cd_sodreab": duct_fraction,
            },
        )
        excreted = delivered - duct_reabsorbed

        return OrganDerivatives(
            derivatives={},
            fluxes={
                "body_sodium": (p.require("Fi_sodin") - excreted)
                / p.require("time_scale")
            },
            signals={
                DISTAL_SODIUM_DELIVERY: delivered,
                URINARY_SODIUM_EXCRETION: excreted,
            },
        )


class RegulatedDiuresis(Diuresis):
    """Urine flow, with tubular water reabsorption following the sodium.

    Water leaves with sodium in the proximal tubule and under the
    antidiuretic hormone's control beyond it, which is what the restored
    `Fi_t_wreab` says: the proximally reabsorbed fraction of the filtrate,
    plus the rest of it scaled by the hormone's piecewise response.
    """

    name = "regulated_diuresis"

    def required_signals(self) -> frozenset[str]:
        return frozenset(
            {
                GLOMERULAR_FILTRATION_RATE,
                ADH_CONCENTRATION,
                PROXIMAL_SODIUM_REABSORPTION_FRACTION,
            }
        )

    def required_signal_units(self) -> Mapping[str, str]:
        return {
            GLOMERULAR_FILTRATION_RATE: "L/min",
            ADH_CONCENTRATION: "pg/mL",
            PROXIMAL_SODIUM_REABSORPTION_FRACTION: "dimensionless",
        }

    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        filtration = signals[GLOMERULAR_FILTRATION_RATE]
        reabsorbed = recompute(
            "Diuresis",
            "Fi_t_wreab",
            overrides={
                "Glomerular_filtration__GFR": filtration,
                "Sodium__eta_pt_sodreab": signals[
                    PROXIMAL_SODIUM_REABSORPTION_FRACTION
                ],
                "Diuresis__mu_adh": recompute(
                    "Diuresis",
                    "mu_adh",
                    overrides={"Hormonal_system__C_adh": signals[ADH_CONCENTRATION]},
                ),
            },
        )
        return OrganDerivatives(
            derivatives={},
            signals={URINE_FLOW: filtration - reabsorbed},
        )


class RegulatedHormonalSystem(HormonalSystem):
    """The natriuretic peptide, and an antidiuretic hormone that now moves.

    Osmolality is the reference's weighted sum over plasma sodium, glucose and
    urea; the hormone is a threshold-linear function of it. Two of the three
    osmolality terms are constants in this encoding, so the hormone follows
    sodium alone -- which is still the difference between a thirst-and-water
    arm that exists and one that does not.
    """

    name = "regulated_hormonal_system"

    def required_signals(self) -> frozenset[str]:
        return frozenset({RIGHT_ATRIAL_PRESSURE, PLASMA_SODIUM_CONCENTRATION})

    def required_signal_units(self) -> Mapping[str, str]:
        return {
            RIGHT_ATRIAL_PRESSURE: "dimensionless",
            PLASMA_SODIUM_CONCENTRATION: "mEq/L",
        }

    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        p = self.parameters
        # The peptide equation is the pinned module's and is not frozen, so it
        # is written here as there rather than routed through the restored
        # table: the export rules it, and the two must stay identical.
        peptide = p.require("C_anp_norm") * (
            7.427 - 6.554 / (1.0 + math.exp(signals[RIGHT_ATRIAL_PRESSURE] - 3.762))
        )
        osmolality = recompute(
            "Hormonal_system",
            "osmolality",
            overrides={
                "Sodium__C_sod": signals[PLASMA_SODIUM_CONCENTRATION],
                "Hormonal_system__glucose": p.require("glucose"),
                "Hormonal_system__urea": p.require("urea"),
            },
        )
        hormone = recompute(
            "Hormonal_system",
            "C_adh",
            overrides={"Hormonal_system__osmolality": osmolality},
        )
        return OrganDerivatives(
            derivatives={},
            signals={
                NATRIURETIC_PEPTIDE: peptide,
                ADH_CONCENTRATION: hormone,
                PLASMA_OSMOLALITY: osmolality,
            },
        )


def build_regulated_nephron() -> Sequence[_Reproduced]:
    """The five regulated modules, initialised and validated."""
    built: list[_Reproduced] = []
    for organ, parameters in (
        (RegulatedAldosterone(), REGULATED_ALDOSTERONE_PARAMETERS),
        (RegulatedGlomerularFiltration(), REGULATED_GLOMERULUS_PARAMETERS),
        (RegulatedTubularSodium(), REGULATED_TUBULAR_PARAMETERS),
        (RegulatedDiuresis(), REGULATED_DIURESIS_PARAMETERS),
        (RegulatedHormonalSystem(), REGULATED_HORMONAL_PARAMETERS),
    ):
        organ.initialize(parameters, organ.initial_state())
        organ.validate()
        built.append(organ)
    return tuple(built)
