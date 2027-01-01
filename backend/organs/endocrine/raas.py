"""The renin-angiotensin-aldosterone system, as far as this encoding has one.

Renin secretion feeds angiotensin I; angiotensin I is converted to
angiotensin II by ACE and chymase and to angiotensin-(1-7) by neprilysin;
angiotensin II binds AT1 and AT2 receptors and is converted onward to
angiotensin IV. Six pools, six first-order rate rules, and every clearance
written as `ln(2) / half_life` rather than as a rate constant -- the
encoding's own form, kept because the equivalence claim is pointwise and
`ln(2)/h` is not bit-wise `k`.

The AT1-bound pool is the one that matters to the rest of the model: five
modules read it. It sets the systemic arteriolar tone, both the baroreceptor
and the stress gain in the chronotropic drive, and three separate vascular
resistances in the glomerulus.

**Two gaps, both the encoding's.** Renin secretion `R_sec` is declared a
variable and given no rule, so it is a constant 1.5823834984873006 pg/(mL*min)
here -- the whole macula-densa-to-renin and sympathetic-to-renin control is
absent, along with the three gain variables `v_MD_sod`, `v_RSNA` and
`v_AT1_ANGII` that would compute it. And `Aldosterone` has no rules at all:
every one of its nine variables is frozen. The RAAS in this file is therefore
open-loop upstream of angiotensin I and absent downstream of angiotensin II,
and what runs is the peptide cascade in between.

This is reproduced as found and recorded, not patched. See
`backend.organs.renal.tubules` for why.

**Provenance.** Transcribed from the committed
`models/published/cardiovascular/MODEL2202160001_flat.xml`:

    rate rule  Renin__PRC              -> Renin
    assignment Angiotensin__PRA        -> Angiotensin
    rate rule  Angiotensin__ANGI       -> Angiotensin
    rate rule  Angiotensin__ANGII      -> Angiotensin
    rate rule  Angiotensin__ANGIV      -> Angiotensin
    rate rule  Angiotensin__ANG17      -> Angiotensin
    rate rule  Angiotensin__AT1_ANGII  -> Angiotensin
    rate rule  Angiotensin__AT2_ANGII  -> Angiotensin
    (Aldosterone declares nine variables and no rules)  -> Aldosterone
"""

from __future__ import annotations

import math
from collections.abc import Mapping

from backend.digital_human.state.schema import OrganState, ParameterSet
from backend.organs.cardiovascular import CITATION
from backend.organs.cardiovascular.signals import PLASMA_ANGIOTENSIN_I_PRODUCTION
from backend.organs.cardiovascular.systemic import _Reproduced
from backend.simulation.core.contracts import OrganDerivatives
from backend.simulation.core.evidence import EvidenceTier

__all__ = [
    "ALDOSTERONE_PARAMETERS",
    "ANGIOTENSIN_PARAMETERS",
    "RENIN_PARAMETERS",
    "Aldosterone",
    "Angiotensin",
    "Renin",
]

ALDOSTERONE_CONCENTRATION = "aldosterone_concentration"

#: `ln(2)`, written once. The encoding writes `ln(2)` inline in all seven
#: clearance terms; a named constant here is the same value and one place to
#: look at when asking whether a half-life was read as a rate.
LN2 = math.log(2.0)

RENIN_PARAMETERS = ParameterSet(
    values={
        "R_sec": 1.5823834984873006,
        "h_renin": 12.0,
        "time_scale": 60.0,
    },
    units={
        "R_sec": "pg/(mL*min)",
        "h_renin": "min",
        "time_scale": "s/min",
    },
    citation=CITATION,
)

ANGIOTENSIN_PARAMETERS = ParameterSet(
    values={
        "X_PRC_PRA": 1.016666,
        "c_ACE": 0.9016666,
        "c_ACE2": 0.04,
        "c_ANGII_ANGIV": 0.3916666,
        "c_AT1": 0.1966666,
        "c_AT2": 0.065,
        "c_chym": 0.01833333,
        "c_nep": 0.01833333,
        "h_ANG17": 30.0,
        "h_ANGI": 0.25,
        "h_ANGII": 0.9,
        "h_ANGIV": 0.5,
        "h_AT1": 12.0,
        "h_AT2": 12.0,
        "time_scale": 60.0,
    },
    units={
        "X_PRC_PRA": "fmol/(min*pg)",
        "c_ACE": "1/min",
        "c_ACE2": "1/min",
        "c_ANGII_ANGIV": "1/min",
        "c_AT1": "1/min",
        "c_AT2": "1/min",
        "c_chym": "1/min",
        "c_nep": "1/min",
        "h_ANG17": "min",
        "h_ANGI": "min",
        "h_ANGII": "min",
        "h_ANGIV": "min",
        "h_AT1": "min",
        "h_AT2": "min",
        "time_scale": "s/min",
    },
    citation=CITATION,
)

ALDOSTERONE_PARAMETERS = ParameterSet(
    values={
        "C_K": 4.5,
        "C_al": 108.20909422518257,
        "C_al_norm": 85.0,
        "N_al": 1.273048167355089,
        "N_als": 1.2730482189565915,
        "T_al": 30.0,
        "ksi_at": 1.2730482189565915,
        "ksi_k_sod": 1.0,
        "ksi_map": 1.0,
    },
    units={
        "C_K": "mEq/L",
        "C_al": "pg/mL",
        "C_al_norm": "pg/mL",
        "N_al": "dimensionless",
        "N_als": "dimensionless",
        "T_al": "min",
        "ksi_at": "dimensionless",
        "ksi_k_sod": "dimensionless",
        "ksi_map": "dimensionless",
    },
    citation=CITATION,
)


class Renin(_Reproduced):
    """Plasma renin: a constant secretion against a 12-minute half-life."""

    name = "renin"

    def required_pools(self) -> frozenset[str]:
        return frozenset({"plasma_renin_concentration"})

    def contributed_pools(self) -> frozenset[str]:
        return frozenset({"plasma_renin_concentration"})

    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        p = self.parameters
        concentration = inputs["plasma_renin_concentration"]
        return OrganDerivatives(
            derivatives={},
            fluxes={
                "plasma_renin_concentration": (
                    p.require("R_sec") - (LN2 / p.require("h_renin")) * concentration
                )
                / p.require("time_scale")
            },
        )


class Angiotensin(_Reproduced):
    """The peptide cascade: six pools, six first-order balances."""

    name = "angiotensin"

    def required_pools(self) -> frozenset[str]:
        return frozenset(
            {
                "plasma_renin_concentration",
                "angiotensin_i",
                "angiotensin_ii",
                "angiotensin_iv",
                "angiotensin_1_7",
                "at1_bound_angiotensin_ii",
                "at2_bound_angiotensin_ii",
            }
        )

    def contributed_pools(self) -> frozenset[str]:
        """Six pools, and not the renin it reads.

        The conversions are *not* declared as transports even though each
        consumes one peptide to make another, because they do not conserve
        anything: `c_ACE * ANGI` becomes angiotensin II at a one-to-one
        molar ratio in this encoding, but the parallel clearances mean the
        pools' sum is not a conserved quantity. Declaring transport here
        would promise a book that does not balance.
        """
        return frozenset(
            {
                "angiotensin_i",
                "angiotensin_ii",
                "angiotensin_iv",
                "angiotensin_1_7",
                "at1_bound_angiotensin_ii",
                "at2_bound_angiotensin_ii",
            }
        )

    def provided_signals(self) -> frozenset[str]:
        return frozenset({PLASMA_ANGIOTENSIN_I_PRODUCTION})

    def signal_units(self) -> Mapping[str, str]:
        return {PLASMA_ANGIOTENSIN_I_PRODUCTION: "fmol/(mL*min)"}

    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        p = self.parameters
        scale = p.require("time_scale")

        ang_i = inputs["angiotensin_i"]
        ang_ii = inputs["angiotensin_ii"]
        ang_iv = inputs["angiotensin_iv"]
        ang_1_7 = inputs["angiotensin_1_7"]
        at1 = inputs["at1_bound_angiotensin_ii"]
        at2 = inputs["at2_bound_angiotensin_ii"]

        activity = inputs["plasma_renin_concentration"] * p.require("X_PRC_PRA")

        return OrganDerivatives(
            derivatives={},
            fluxes={
                "angiotensin_i": (
                    activity
                    - (p.require("c_ACE") + p.require("c_chym") + p.require("c_nep"))
                    * ang_i
                    - (LN2 / p.require("h_ANGI")) * ang_i
                )
                / scale,
                "angiotensin_ii": (
                    (p.require("c_ACE") + p.require("c_chym")) * ang_i
                    - (
                        p.require("c_ACE2")
                        + p.require("c_ANGII_ANGIV")
                        + p.require("c_AT1")
                        + p.require("c_AT2")
                    )
                    * ang_ii
                    - (LN2 / p.require("h_ANGII")) * ang_ii
                )
                / scale,
                "angiotensin_1_7": (
                    p.require("c_nep") * ang_i
                    + p.require("c_ACE2") * ang_ii
                    - (LN2 / p.require("h_ANG17")) * ang_1_7
                )
                / scale,
                "angiotensin_iv": (
                    p.require("c_ANGII_ANGIV") * ang_ii
                    - (LN2 / p.require("h_ANGIV")) * ang_iv
                )
                / scale,
                "at1_bound_angiotensin_ii": (
                    p.require("c_AT1") * ang_ii - (LN2 / p.require("h_AT1")) * at1
                )
                / scale,
                "at2_bound_angiotensin_ii": (
                    p.require("c_AT2") * ang_ii - (LN2 / p.require("h_AT2")) * at2
                )
                / scale,
            },
            signals={PLASMA_ANGIOTENSIN_I_PRODUCTION: activity},
        )


class Aldosterone(_Reproduced):
    """Nine declared variables, no rules, nothing downstream reads it.

    This module exists to say that out loud. The reference's `Aldosterone`
    submodel declares `C_al`, `N_al`, `N_als`, `ksi_at`, `ksi_k_sod` and
    `ksi_map` as variables and gives none of them a rule, so aldosterone is
    a constant 108.2 pg/mL in this encoding and the sodium reabsorption it
    would drive is frozen too. Dropping the module would make the partition
    look complete; keeping it, with this docstring, makes the gap part of
    what a reader of EVA's organ list sees.
    """

    name = "aldosterone"

    def evidence(self) -> EvidenceTier:
        """Published parameters, not a reproduced equation: there is no equation.

        `REPRODUCED` is for a module that reproduces a reference's dynamics.
        This one reproduces a constant, correctly, and claiming the stronger
        tier for it would make the tier mean "transcribed from a file"
        rather than "shown to agree with one".
        """
        return EvidenceTier.PUBLISHED_PARAMETERS

    def required_pools(self) -> frozenset[str]:
        return frozenset()

    def contributed_pools(self) -> frozenset[str]:
        return frozenset()

    def provided_signals(self) -> frozenset[str]:
        return frozenset({ALDOSTERONE_CONCENTRATION})

    def signal_units(self) -> Mapping[str, str]:
        return {ALDOSTERONE_CONCENTRATION: "pg/mL"}

    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        return OrganDerivatives(
            derivatives={},
            signals={ALDOSTERONE_CONCENTRATION: self.parameters.require("C_al")},
        )
