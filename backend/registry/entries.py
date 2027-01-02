"""The registry itself.

The `NOT_IMPLEMENTED` entries are this project's own enumeration of the scope
EVA's vision describes. The vision names twenty numbered modules; rather than
transcribe a numbered list that could not be checked against the source
document at the time of writing, the absent components are listed by organ
system and by biological scale, which is what a reader needs in order to know
what this slice does not do. See ledger Ruling 53.
"""

from __future__ import annotations

from backend.organs.respiratory import CITATION as RESPIRATORY_CITATION
from backend.pharmacology.intervention import METFORMIN_PD_COMPONENT
from backend.registry.coverage import CoverageEntry, EvidenceTier
from backend.simulation.standards import (
    control_reference,
    endocrine_reference,
    metabolic_reference,
)

__all__ = ["REGISTRY", "entry_for"]

_REFERENCE = (
    "Dalla Man, Rizza & Cobelli (2007), IEEE Trans. Biomed. Eng. "
    "54(10):1740-1749, as encoded in BioModels BIOMD0000000379"
)

#: The cardiovascular-renal reference. The curation status belongs in the
#: citation, not a footnote: BioModels curates a model by reproducing its
#: published figures, and this one has not been through that, so every tier
#: resting on it rests on EVA's own reproduction of the file and on the
#: file's agreement with resting human physiology -- not on anyone having
#: checked the file against the paper.
_CARDIOVASCULAR_REFERENCE = (
    "Kutumova, Kiselev, Sharipov, Lifshits & Kolpakov (2021), "
    "Front. Physiol. 12:746300, doi:10.3389/fphys.2021.746300, as encoded in "
    "BioModels MODEL2202160001 (NON_CURATED)"
)


def _endocrine(axis: str) -> str:
    """The pinned citation for one endocrine axis, with its curation bound.

    Read from the manifest rather than retyped, and carrying the curation
    status because that is the difference between "BioModels certified that
    this encoding reproduces its paper" and "nobody has checked".
    """
    entry = endocrine_reference.axis(axis)
    return (
        f"{entry.citation} BioModels {entry.model_id} "
        f"({entry.curation_status}), PMID {entry.pubmed}."
    )


def _guyton() -> str:
    """The pinned citation for the control layer, with its curation bound."""
    one = control_reference.submodel("electrolytes")
    every = ", ".join(
        sorted(
            control_reference.submodel(key).model_id
            for key in control_reference.SUBMODELS
        )
    )
    return (
        f"{one.citation} BioModels {every} (all {one.curation_status}), "
        f"PMID {one.pubmed}."
    )


def _metabolic(key: str) -> str:
    """The pinned citation for one WP-09 deposit, with its curation bound."""
    entry = metabolic_reference.deposit(key)
    return f"{entry.citation} BioModels {entry.model_id} ({entry.curation_status})."


def _metabolic_set() -> str:
    """Every WP-09 deposit by id, so no pinned file sits unclaimed.

    Read from the manifest rather than retyped, and carrying the curation
    split because six of the nine are CURATED and the three that are not
    are the three EVA leans on hardest.
    """
    curated = sorted(
        metabolic_reference.deposit(key).model_id
        for key in metabolic_reference.DEPOSITS
        if metabolic_reference.deposit(key).is_curated
    )
    rest = sorted(
        metabolic_reference.deposit(key).model_id
        for key in metabolic_reference.DEPOSITS
        if not metabolic_reference.deposit(key).is_curated
    )
    return (
        "BioModels "
        + ", ".join(curated)
        + " (CURATED) and "
        + ", ".join(rest)
        + " (NON_CURATED)."
    )


def _absent(component: str, notes: str) -> CoverageEntry:
    return CoverageEntry(
        component=component,
        tier=EvidenceTier.NOT_IMPLEMENTED,
        citation=None,
        notes=notes,
    )


REGISTRY: list[CoverageEntry] = [
    CoverageEntry(
        component="glucose-insulin system (gut, liver, pancreas, kidney, periphery)",
        tier=EvidenceTier.REPRODUCED,
        citation=_REFERENCE,
        notes=(
            "The partitioned system reproduces the monolithic published model "
            "to a maximum relative deviation of 1.7e-09 on plasma glucose and "
            "1.0e-08 on plasma insulin, against a criterion of 1e-4, with all "
            "twelve state variables compared separately. This is the only "
            "entry in the registry that rests on a demonstration rather than "
            "on an assertion."
        ),
        modules=[
            "gut",
            "liver",
            "pancreas",
            "kidney",
            "periphery",
            "glucose_distribution",
            "insulin_distribution",
        ],
    ),
    CoverageEntry(
        component="normal-subject parameter set",
        tier=EvidenceTier.PUBLISHED_PARAMETERS,
        citation=_REFERENCE,
        notes=(
            "Every value is transcribed from the curated SBML and carries that "
            "citation. None has been independently calibrated by this project, "
            "and the source paper itself could not be read to cross-check the "
            "transcription -- see the manifest's paper_cross_check field."
        ),
    ),
    CoverageEntry(
        component="renal excretion threshold rule",
        tier=EvidenceTier.PUBLISHED_PARAMETERS,
        citation=_REFERENCE + ", with the rule reconstructed from the paper",
        notes=(
            "The curated SBML hardcodes renal excretion to zero while "
            "declaring k_e1 and k_e2 and referencing neither. EVA implements "
            "the threshold form using those parameters. It contributes exactly "
            "zero to the baseline, so the reproduction claim is unaffected, "
            "but it is active in the type 2 diabetes scenario, which crosses "
            "the threshold. The parameters are published; the rule's exact "
            "form is inferred from their presence."
        ),
    ),
    CoverageEntry(
        component="type-2-diabetes",
        tier=EvidenceTier.UNVALIDATED,
        citation=None,
        notes=(
            "The design anticipated a published parameter set at tier "
            "'published parameters'. No such set was obtainable: the paper's "
            "diabetes section is paywalled and BioModels curates only the "
            "normal subject. The scenario is therefore an explicit "
            "perturbation -- peripheral and hepatic insulin sensitivity and "
            "beta-cell responsivity each halved -- whose directions are "
            "standard pathophysiology and whose magnitudes are this project's "
            "choice. It produces impaired glucose tolerance with a "
            "diabetic-range two-hour value, not frank fasting hyperglycaemia. "
            "It supports no quantitative claim about a patient."
        ),
    ),
    CoverageEntry(
        component=METFORMIN_PD_COMPONENT,
        tier=EvidenceTier.UNVALIDATED,
        citation=None,
        notes=(
            "One-compartment pharmacokinetics with Emax pharmacodynamics. The "
            "implementation reproduces its own Bateman closed form to 1e-8, "
            "which is a statement about the code and not about the drug. Every "
            "pharmacokinetic parameter is an illustrative placeholder, marked "
            "unsourced, chosen for shape. Nothing here is fitted to or checked "
            "against clinical data, and no dosing conclusion may be drawn. "
            "Concretely: at the illustrative E_max the treated arm's fasting "
            "glucose falls below the healthy subject's, which a real drug at a "
            "real dose would not do. The over-correction is left in and "
            "documented rather than tuned away, because tuning an unsourced "
            "parameter until the comparison tells a tidy story is how an "
            "unvalidated model starts looking validated."
        ),
        modules=["pharmacokinetics"],
    ),
    CoverageEntry(
        component=(
            "cardiovascular-renal system (four-chamber heart, two circuits, "
            "glomerular filtration, renin-angiotensin)"
        ),
        tier=EvidenceTier.REPRODUCED,
        citation=_CARDIOVASCULAR_REFERENCE,
        notes=(
            "Twenty-three modules partitioned out of the monolithic encoding "
            "reproduce it pointwise over eight cardiac cycles: worst relative "
            "deviation 2.6e-06 across all 40 state variables and 2.8e-05 "
            "across all 71 derived observables, against a criterion of 1e-4, "
            "excluding the two gated peak-flow observables the manifest "
            "excludes. All ten of the reference's events are reproduced, each "
            "declaring which published event it implements. The residual is "
            "dominated by event timing, not by the equations: the smooth "
            "renin-angiotensin chain agrees to 1e-14. The assembled system "
            "also sits inside resting human ranges on every quantity a "
            "clinician would read -- 79 beats/min, 90 mmHg mean arterial "
            "pressure, 4.95 L/min cardiac output, 62% ejection fraction, "
            "110 mL/min GFR -- which is a plausibility gate and not a "
            "validation against data. Forty-one of the reference's variables "
            "are declared dynamic and left without a rule, so the downstream "
            "renin-angiotensin arm, the distal tubular regulatory layer and "
            "the thirst arm do not run in these modules, which reproduce the "
            "encoding as deposited. Twenty-eight of those forty-one are "
            "restored from the authors' own repository in a separate layer "
            "that leaves these modules untouched -- see the regulated "
            "nephron entry below. See docs/cardiovascular-partition.md."
        ),
        modules=[
            "left_ventricle",
            "right_ventricle",
            "left_atrium",
            "right_atrium",
            "systolic_coordination",
            "systemic_arteries",
            "systemic_microvessels",
            "systemic_veins",
            "pulmonary_arteries",
            "pulmonary_microvessels",
            "pulmonary_veins",
            "neurohumoral_control",
            "nervous_system",
            "tissue_metabolism",
            "body_fluids",
            "sodium_distribution",
            "glomerular_filtration",
            "tubular_sodium",
            "diuresis",
            "renin",
            "angiotensin",
            "aldosterone",
            "hormonal_system",
        ],
    ),
    CoverageEntry(
        component="frozen subsystems of the cardiovascular reference",
        tier=EvidenceTier.NOT_IMPLEMENTED,
        citation=None,
        notes=(
            "Forty-one variables are declared non-constant in the reference "
            "and given no rule, so they are constants there and in the "
            "modules that reproduce it -- which is why those modules still "
            "reproduce it. Enumerated in "
            "research/literature/cardiovascular_frozen_variables.csv, "
            "generated from the file. Twenty-eight of the forty-one are "
            "restored in the regulated nephron from the authors' own "
            "repository and are no longer absent; this entry now covers the "
            "remaining thirteen, which are genuine constants of the model "
            "rather than omissions: haematocrit, maximum stroke volume, the "
            "Frank-Starling threshold, the oxygen ratio, the six nominal "
            "compliance weights, plasma potassium, and the pressure arm of "
            "aldosterone secretion (ksi_map), which the authors' repository "
            "also leaves without an equation. Restoring the remaining "
            "sympathetic terms reaches past the nephron into the baroreflex "
            "and is WP-08, not this work."
        ),
    ),
    CoverageEntry(
        component=(
            "respiratory system (ventilation, gas exchange, gas transport, "
            "chemoreceptor control)"
        ),
        tier=EvidenceTier.REPRODUCED,
        citation=RESPIRATORY_CITATION,
        notes=(
            "Six modules reproducing the generated reference: the "
            "chemoreceptor afferent and its four-limb efferent, the "
            "bond-graph airway with its muscle waveform, the dead-space and "
            "alveolar gas compartments, the alveolar-capillary unit and the "
            "arterial compartment. Eighteen coupled states, integrated "
            "together, agree with the reference's own trajectory to 2e-7 "
            "relative over 180 s -- the limit of two independent LSODA runs "
            "on breath-synchronous variables, not of the partition, whose "
            "derivatives match to 1e-9 at shared states. The Spencer (1979) "
            "dissociation curves are checked against Severinghaus (1979), an "
            "independent published fit, to within 0.027 saturation at "
            "20-30 mmHg and 0.007 above 50. Arterial P_O2 lands within 9.1% "
            "and P_CO2 within 6.2% of Albanese thesis Table 2-12. The "
            "reference is eleven CellML modules pinned by commit with 69 "
            "checksums; every one of them is marked reviewed: false by the "
            "library, and the diffusion conductances k_O2/k_CO2 are the "
            "library's addition to the paper, so what is reproduced is the "
            "encoding and not the publication."
        ),
    ),
    CoverageEntry(
        component=(
            "regulated nephron (proximal, distal and collecting-duct sodium "
            "reabsorption, aldosterone, antidiuretic hormone, tubular water)"
        ),
        tier=EvidenceTier.REPRODUCED,
        citation=_CARDIOVASCULAR_REFERENCE,
        notes=(
            "The SBML deposit of the cardiovascular-renal reference omits "
            "twenty-eight of the model's equations, leaving twenty-eight "
            "variables declared and never ruled; all twenty of its submodels "
            "together carry 109 rules where the authors' own repository "
            "carries 137. Those twenty-eight are restored here from that "
            "repository, pinned by commit 8bc2803 with a checksum per "
            "diagram, and evaluated as written rather than retyped as "
            "Python. Each one is checked against the constant the deposit "
            "froze it at, which is the value its equation takes at the "
            "deposit's own operating point: nineteen of the twenty-seven "
            "assignments agree to 1e-09, and the eight on the sympathetic "
            "chain to 1e-05, limited by the deposit's stored sample of the "
            "mean arterial pressure -- 3.9e-05 mmHg from the pressure the "
            "frozen drive implies -- and not by the equations, which are "
            "exact at that pressure. The one restored rate vanishes there, "
            "as a steady state requires. Five regulated modules close the "
            "loops this makes possible (angiotensin to aldosterone to the "
            "distal tubule; drive and angiotensin to the proximal tubule; "
            "sodium to osmolality to the hormone to tubular water) and each "
            "agrees with the pinned module it replaces at the reference "
            "point. Swapped into the assembled system one for one -- same "
            "count of modules, one added state -- it builds, which is the "
            "engine's own check that the restored loops close through the "
            "pools rather than through a signal cycle, and it lands on the "
            "pinned system's whole-kidney operating point: identical GFR of "
            "110 mL/min, aldosterone of 108.2 pg/mL and ADH of 3.27 pg/mL, "
            "urine flow and urinary sodium within 1e-3 relative, and sodium "
            "excretion equal to intake. Under a threefold rise in AT1-bound "
            "angiotensin II the pinned system's aldosterone cannot move at "
            "all and the regulated kidney retains sodium. The pinned modules "
            "are not modified, so the twenty-three-module reproduction above "
            "still holds. What is established is agreement at one operating "
            "point and the direction of each response, not a trajectory."
        ),
        modules=[
            "regulated_aldosterone",
            "regulated_glomerular_filtration",
            "regulated_tubular_sodium",
            "regulated_diuresis",
            "regulated_hormonal_system",
        ],
    ),
    _absent(
        "regulated nephron trajectory validation",
        "The restored equations are checked pointwise at the reference's "
        "operating point, which is the only thing the SBML deposit can "
        "check: the regulated model has dynamics the deposit does not have. "
        "The authors' own simulation output ships in their COMBINE archive "
        "as BioUML_simulation.csv and is the reference that could check "
        "them over time. It has not been compared against. Until it is, no "
        "claim may be made about how the regulated nephron behaves away "
        "from the operating point beyond the direction of each response.",
    ),
    _absent(
        "tubular secretion",
        "Reabsorption only. The reference models sodium and water moving "
        "from the tubule back into the blood and has no secretion of any "
        "solute into the tubule: no potassium secretion in the distal "
        "nephron, no proton or ammonium secretion, and no organic anion or "
        "cation transport. WP-06 names tubular secretion and nothing here "
        "implements it, so every claim about drug or solute clearance by "
        "secretion is out of scope, including the one a reader is most "
        "likely to assume follows from a working reabsorption model.",
    ),
    _absent(
        "potassium regulation",
        "Plasma potassium enters the aldosterone stimulus as the constant "
        "4.5 mEq/L that the reference gives it, so the potassium term of "
        "aldosterone secretion cannot move. There is no potassium pool, no "
        "intake, no renal handling and no transcellular shift. WP-06 names "
        "potassium regulation and this is the part of it that is absent.",
    ),
    _absent(
        "acid-base balance",
        "No pH, no bicarbonate, no buffering and no compensation, "
        "respiratory or metabolic. The respiratory system above carries "
        "carbon dioxide as a content and a partial pressure, which is what "
        "gas exchange needs, but says nothing about the hydrogen ion that "
        "carbon dioxide implies. Every acid-base claim is therefore out of "
        "scope, including the one a reader is most likely to assume follows "
        "from a working CO2 transport model.",
    ),
    _absent(
        "venous gas mixing and the carotid body",
        "Two of the respiratory system's three boundary conditions have no "
        "EVA module behind them. The mixed venous point is held at the "
        "reference's resting values rather than computed from tissue "
        "extraction, so systemic oxygen consumption does not reach the lung; "
        "the carotid body's afferent firing is held at its nominal 3.7/s, "
        "which makes the peripheral chemoreceptor drive exactly zero, so "
        "hypoxia produces no ventilatory response. The third, pulmonary "
        "blood flow, is supplied by the cardiovascular system through "
        "backend/organs/respiratory/coupling.py. These are declared by "
        "RespiratoryBoundary, which reports itself as unvalidated.",
    ),
    _absent(
        "nervous",
        "No central or peripheral nervous system. Insulin-independent glucose "
        "utilization, which is largely cerebral, appears only as a constant "
        "drain in the peripheral module.",
    ),
    _absent("immune", "No innate or adaptive immunity, and no inflammation."),
    _absent("musculoskeletal", "No muscle mechanics, bone or exercise response."),
    CoverageEntry(
        component="adipose tissue",
        tier=EvidenceTier.REPRODUCED,
        citation=_metabolic("glucose_nefa"),
        notes=(
            "The absence WP-09 was asked to close. This registry used to say "
            "of adipose: 'No adipose tissue as a compartment. Fat's "
            "contribution appears only inside lumped peripheral glucose "
            "uptake.' It is now an organ with six states of its own -- a "
            "three-stage insulin delay chain, a second slower insulin state, "
            "the plasma non-esterified fatty-acid pool with insulin-dependent "
            "and insulin-independent clearance and basal lipolysis, and the "
            "delayed fatty-acid signal through which the pool acts on the "
            "rest of the body. The equations are compiled from the pinned "
            "deposit and reproduce it exactly: bit-for-bit, on every one of "
            "sixty points across a seven-hour postprandial window, against "
            "roadrunner. The pool starts at 410 in the file's units, a "
            "fasting plasma NEFA in micromoles per litre, falls to a nadir "
            "as insulin suppresses lipolysis, and rebounds as insulin does. "
            "BOUNDS: NON_CURATED, and the deposit declares no unit for any "
            "quantity, so what is reproduced is the file. The fatty-acid "
            "pool is a module state and not an EVA pool, because the liver "
            "and periphery read the delayed signal rather than the pool, and "
            "a delay is a signal and not a compartment."
        ),
        modules=["adipose_tissue"],
    ),
    CoverageEntry(
        component="adipose tissue coupled to hepatic and muscular metabolism",
        tier=EvidenceTier.REPRODUCED,
        citation=_metabolic("glucose_nefa"),
        notes=(
            "WP-09's named priority, and both arms are in the reference "
            "rather than invented here. Endogenous glucose production takes "
            "the delayed fatty-acid signal additively with gain "
            "`parameter_3`, so a fatty-acid load raises hepatic glucose "
            "output; the maximal insulin-dependent uptake rate divides its "
            "remote-insulin term by the same signal scaled by `parameter_4`, "
            "so a load lowers the ceiling on glucose disposal. Both gains "
            "are read from the deposit at assembly time and neither is "
            "retyped. That the coupled system assembles is itself the "
            "structural claim: adipose reads plasma insulin as a pool and "
            "publishes the signal the liver and periphery consume, so the "
            "loop closes through the blood and not through the signal graph, "
            "which the engine requires to be acyclic. Eight modules, "
            "eighteen states -- the same eighteen the deposit carries. "
            "Wiring it in changes the glucose trajectory in the direction "
            "the physiology predicts: while the pool is suppressed, disposal "
            "improves and glucose runs below the uncoupled model; once it "
            "rebounds, glucose runs above it."
        ),
        modules=["adipose_tissue", "liver", "periphery"],
    ),
    CoverageEntry(
        component="metabolism beyond glucose (nine pinned deposits)",
        tier=EvidenceTier.REPRODUCED,
        citation=_metabolic_set(),
        notes=(
            "WP-09's reference set, covering seven of its ten named areas: "
            "lipid metabolism and adipose (Sips 2015), energy expenditure "
            "with fat and lean mass (Chow and Hall 2008), meal composition "
            "(E-DES 1.0), adipose at the cellular scale in a normal and a "
            "diabetic variant (Brannmark 2013), glycogen synthesis and "
            "degradation (Bulik 2016), fatty-acid oxidation (van Eunen "
            "2013), integrated glucose and lipid dynamics (Rozendaal 2018) "
            "and whole-body energy pools (Sengupta 2015). Every one parses, "
            "loads, integrates and has a derivative for every state it "
            "declares, and all nine verify against their manifest digests. "
            "Six of the nine are CURATED, which is a better provenance than "
            "WP-08's set, where BioModels had certified nothing. Two "
            "conventions had to be established against the files rather than "
            "assumed: a reaction network answers a named derivative "
            "selection, while a rate-rule deposit holds its states as "
            "boundary species and answers that selection with a column "
            "literally named ERROR, so those go through `getRatesOfChange` "
            "paired with `getRateRuleSymbols` -- an ordering checked against "
            "central differences of each deposit's own trajectory."
        ),
    ),
    _absent(
        "six of the nine deposits as EVA organs",
        "Pinned, verified and reproduced as references, but not partitioned "
        "into organs: Brannmark 2013's adipocyte signalling, Bulik 2016's "
        "glycogen, van Eunen 2013's fatty-acid oxidation, Rozendaal 2018's "
        "lipid-glucose integration and Sengupta 2015's energy pools. These "
        "are reaction networks of 23 to 240 species, and a network is not "
        "partitioned the way a rate-rule model is -- the calcium network of "
        "WP-07 is carried as a reference for the same reason. What is "
        "claimed for them is that each loads, integrates and reproduces its "
        "own derivatives; what is not claimed is an organ. Chow and Hall "
        "2008 is a rate-rule deposit and could be partitioned, and is not "
        "yet: energy expenditure has no consumer in EVA until body mass "
        "feeds back into a metabolic rate, which nothing here does.",
    ),
    _absent(
        "a quantitative reproduction of Sips 2015 end to end",
        "The coupled system is structurally faithful and numerically mixed, "
        "and this is the entry that keeps that from passing for a result. "
        "Ten of Sips's twelve glucose rate rules are byte-identical to Dalla "
        "Man 2007 and the other two gain clamps, but at least twenty-two "
        "shared parameters were refit, several by orders of magnitude: "
        "k_abs from 0.057 to 16.75, k_p3 from 0.009 to 1.6e-11, part from "
        "0.2 to 0. EVA's glucose organs carry Dalla Man's values, because "
        "Reference Experiment 001 pins them to that model at 1.7e-09, while "
        "adipose carries Sips's. So the coupled assembly runs the mechanism "
        "of Sips on the numbers of Dalla Man. Reproducing Sips would need "
        "its refit glucose parameters as a second parameter set, deliberately "
        "chosen rather than blended, and that is not built.",
    ),
    CoverageEntry(
        component=(
            "cardiorespiratory coupling (arterial saturation measured, not assumed)"
        ),
        tier=EvidenceTier.REPRODUCED,
        citation=f"{_CARDIOVASCULAR_REFERENCE}; and {RESPIRATORY_CITATION}",
        notes=(
            "WP-07 built both ends of this and nothing used them, so until "
            "WP-10 the cardiovascular system still ran on an arterial "
            "saturation pinned at 0.98 -- a constant in its reference, "
            "because that model has no lungs -- and the lungs still ran on a "
            "held pulmonary blood flow. In the whole-body assembly the loop "
            "is closed in both directions: pulmonary gas exchange publishes "
            "the saturation that tissue metabolism consumes, and the "
            "pulmonary flow bridge converts the cardiovascular pulmonary "
            "capillary flow from mL/s to m3/s for the lungs. Both ends were "
            "validated pointwise against their own references before being "
            "joined; what is new here is that they are joined. The two "
            "ownership collisions this exposed are recorded in "
            "`WHOLE_BODY_SWAPS`, since a stand-in that stops being "
            "exercised should be visible rather than merely absent."
        ),
        modules=[
            "pulmonary_gas_exchange",
            "tissue_metabolism",
            "pulmonary_flow_bridge",
        ],
    ),
    CoverageEntry(
        component="whole-body structural union (sixty-seven organ modules)",
        tier=EvidenceTier.UNVALIDATED,
        citation=None,
        notes=(
            "Every partition in one engine: cardiovascular, respiratory, "
            "renal, endocrine, gastrointestinal, hepatic, pancreatic, "
            "peripheral metabolic, adipose and the Guyton control layer. "
            "That it assembles is a real result, because the engine refuses "
            "a signal with two producers, a signal with none, a unit "
            "mismatch across a boundary, a flux to an undeclared pool and a "
            "cycle in the signal graph -- so a union that builds is a union "
            "whose declared interfaces agree. Across all sixty-seven "
            "modules there were exactly two ownership collisions and no "
            "signal left without a producer. UNVALIDATED, and deliberately: "
            "the partitions inside it are each reproduced, the union itself "
            "reproduces no published whole-body trajectory, and it contains "
            "a module that declares itself UNVALIDATED because it holds "
            "values nothing computes. A union is not more validated than "
            "its stand-ins."
        ),
    ),
    CoverageEntry(
        component="whole-body trajectory system (fifty-eight modules)",
        tier=EvidenceTier.UNVALIDATED,
        citation=None,
        notes=(
            "The runnable assembly: the structural union minus the control "
            "layer, at 123 states over 68 pools. It integrates, and the "
            "glucose trajectory inside it is identical to the validated "
            "partition's own trajectory to 1e-6 relative -- which is the "
            "only form of reference consistency the union can honestly "
            "claim, and is also a symptom: it is identical because nothing "
            "in the other fifty organs touches it. Verified to t = 60; "
            "beyond that see the meal-horizon absence. UNVALIDATED for the "
            "same reason as the structural union."
        ),
    ),
    _absent(
        "the metabolic organs joined to the circulation",
        "The finding WP-10 exists to surface, and the reason its completion "
        "criterion is only half met. The eight metabolic organs -- gut, "
        "liver, pancreas, kidney, periphery, the two distributions and "
        "adipose -- share no signal and no pool with the other fifty, in "
        "either direction, measured over the whole union rather than "
        "assumed. They co-integrate in one engine without interacting, so "
        "the assembly is one system in the engineering sense and two in the "
        "physiological one: cardiac output does not reach hepatic "
        "perfusion, and a meal does not reach the circulation. WP-10's "
        "engineering deliverable -- one engine, agreeing interfaces, mass "
        "balance, reproducibility -- is met; 'operate as one coupled "
        "physiological system' is met for the cardiovascular, respiratory, "
        "renal and endocrine half and not for the metabolic half.",
    ),
    _absent(
        "one time base across the union",
        "Why joining the two halves is not a matter of adding a signal. The "
        "cardiovascular half is written in seconds, and the renal, "
        "endocrine and body-fluid modules carry an explicit `time_scale` -- "
        "60 s/min, 3600 s/h -- to convert their rates into it. The "
        "metabolic half is written in minutes (`1/min`, `mg/kg/min`) and "
        "converts nothing. The engine integrates one time variable, so one "
        "unit of t is a second to the heart and a minute to the liver. Two "
        "independent measurements agree on this: the glucose states in the "
        "union match the standalone partition's minutes exactly, and the "
        "right ventricle's events fire at 1.32 beats per unit of t, which "
        "is 79 per minute if the unit is a second. Nothing crosses between "
        "the halves today, which is exactly why this has been harmless -- "
        "and it stops being harmless with the first signal that does. The "
        "engine checks the units of every signal and not the time base they "
        "are per.",
    ),
    _absent(
        "a whole-body trajectory including systemic control",
        "The nine Guyton control organs are in the structural union and "
        "cannot be in a trajectory. WP-08 measured the deposit's stiffness "
        "ratio at 9.8e10 and found its circulatory plant -- the arterial, "
        "atrial and pulmonary pressures its every loop closes through -- "
        "never deposited, so the layer runs against frozen inputs. "
        "Integrated alone, with no union around it, it fails at ten "
        "minutes with the solver's own 'Result too large', and it fails at "
        "the same horizon inside the union. That is inherited from the "
        "deposit and not caused by the assembly, which is why "
        "`trajectory_system` excludes it by name rather than publishing a "
        "whole-body run that diverges.",
    ),
    _absent(
        "a whole-body trajectory over a meal horizon",
        "What limits which scenarios are reachable. The cardiovascular "
        "partition is beat-resolved: the right ventricle alone declares "
        "five terminal events per cardiac cycle, and a 420-unit run reaches "
        "the engine's thousand-event guard at t = 151.9. So the union runs "
        "for tens of units and not for the seven hours a meal scenario "
        "needs. Reaching that horizon needs either a cardiac-averaged "
        "circulation or a multi-rate integrator that lets the beat and the "
        "meal advance on different clocks; neither is built, and neither "
        "should be faked by loosening the guard.",
    ),
    _absent(
        "the venous side of the gas loop",
        "Three values remain held in the whole-body union and nothing in "
        "any partition can compute them: mixed venous oxygen content, mixed "
        "venous carbon dioxide content, and the peripheral chemoreceptor "
        "firing rate. The union closes the arterial half of the gas loop -- "
        "that is the cardiorespiratory coupling above -- and leaves the "
        "venous half open, so the circulation is not a circuit. They are "
        "named in `STILL_HELD` and supplied by a module that declares "
        "itself UNVALIDATED, because a held value is not a model.",
    ),
    CoverageEntry(
        component="biological data infrastructure (two modalities, curated)",
        tier=EvidenceTier.REPRODUCED,
        citation=(
            "GTEx Consortium, Science 2020;369:1318-1330, "
            "doi:10.1126/science.aaz1776, release gtex_v10 (open access); and "
            "The UniProt Consortium, UniProtKB reviewed human entries "
            "(CC BY 4.0)"
        ),
        notes=(
            "WP-11's acceptance, met: two modalities ingested, harmonized, "
            "quality-controlled and queryable with complete provenance. "
            "Twenty-nine molecules, each the correlate of something EVA "
            "already models -- the hormone a partition secretes, the "
            "transporter a flux passes through, the enzyme a rate rule is "
            "named after -- across twelve organs, 29 reviewed protein "
            "entries and 1566 tissue medians over 54 tissues. Curated and "
            "not crawled, as WP-11 asks: 232 KB in total. What is "
            "reproduced is what the sources served, verified by SHA-256 on "
            "every read rather than only at fetch time, so a query cannot "
            "answer from an edited file. Only open-access summary data was "
            "taken: medians over tissues, never individual-level genotypes "
            "or donor metadata, which are protected and held in dbGaP. Both "
            "licences are recorded as fields rather than prose, because "
            "UniProt asks that its copyright statement travel with each "
            "copy and the GTEx Portal asks a redistributor to state which "
            "release it carries."
        ),
    ),
    CoverageEntry(
        component="identifier harmonization across modalities",
        tier=EvidenceTier.REPRODUCED,
        citation=(
            "Measured across the pinned gtex_v10 and UniProtKB releases in "
            "data/reference/manifest.json"
        ),
        notes=(
            "The finding that justifies the subpackage. Both sources name a "
            "gene with an Ensembl accession and a release suffix, and they "
            "usually disagree on the suffix: joining the two modalities on "
            "the identifier as given matches 9 of 29 molecules, while "
            "joining on the accession matches 29 of 29. The failure is "
            "silent in both directions -- UniProt simply has no row to "
            "join, and GTEx's expression endpoint answers an unknown "
            "version with zero rows and an HTTP 200 rather than an error -- "
            "so a pipeline that got this wrong would report two thirds of "
            "its genes as unexpressed rather than as unmatched. The rule is "
            "to join on the accession and keep each source's versioned "
            "identifier as provenance, since the suffix is what records "
            "which annotation release a number was computed against. One "
            "protein in the collection maps to two gene identifiers, which "
            "is a real case and not a parsing error."
        ),
    ),
    CoverageEntry(
        component="EVA's organ assignments checked against an external atlas",
        tier=EvidenceTier.REPRODUCED,
        citation=("GTEx Consortium, Science 2020;369:1318-1330, release gtex_v10"),
        notes=(
            "A falsifiable prediction about EVA's own partition, tested "
            "against data EVA had no part in producing: if EVA assigns a "
            "molecule to an organ, that organ's tissue should be where the "
            "transcript is most abundant. Twenty-three of twenty-nine hold, "
            "some emphatically -- insulin is 5223-fold higher in pancreas "
            "than in the next tissue, growth hormone and "
            "proopiomelanocortin are pituitary at tens of thousands of TPM, "
            "atrial natriuretic peptide is 29335 TPM in the atrial "
            "appendage. The six that fail are not reassignments: each is a "
            "documented limit of bulk tissue transcriptomics, in four "
            "classes. Rare-cell dilution (SST, GCK, EPO: islets are one to "
            "two percent of the pancreas, and the fibroblasts that make "
            "erythropoietin are rarer still). Isoform invisibility (ACE: the "
            "testis expresses a distinct germinal isoform a gene-level "
            "median cannot separate). Name against expression (PYGL: liver "
            "glycogen phosphorylase is named for where its role was "
            "described, and whole blood ranks first). Atlas coverage (PTH: "
            "GTEx samples no parathyroid, so its apparent maximum of 0.18 "
            "TPM is noise). None is a reason to move a molecule in EVA; all "
            "four are reasons not to let a bulk median arbitrate where a "
            "molecule acts."
        ),
    ),
    CoverageEntry(
        component="biological knowledge graph (ten levels, evidence-aware)",
        tier=EvidenceTier.REPRODUCED,
        citation=(
            "Reactome current release (CC0), via ContentService; GTEx "
            "release gtex_v10; UniProtKB reviewed human entries (CC BY 4.0)"
        ),
        notes=(
            "WP-12's acceptance, met: 1421 nodes and 2768 edges over ten of "
            "the sixteen entity levels WP-12 names, and eight of the nine in "
            "its hierarchy. A query runs from a gene to a quantity EVA "
            "computes -- insulin measured at 2898.83 TPM in pancreas, then "
            "pancreas the organ EVA simulates -- and from a gene to a "
            "literature citation, insulin to protein P01308 to pathway "
            "R-HSA-210745 to PubMed 12591178. Every edge carries its source "
            "and its warrant, and the warrants are not interchangeable: "
            "1303 measured (a GTEx median, the value carried in the edge), "
            "1111 curated and 88 electronically inferred (Reactome's own "
            "distinction, not a guess at it), 254 declared by EVA's module "
            "contract, and 12 asserted by this project. Those twelve are "
            "the whole of what the project claims for itself: the step from "
            "a GTEx tissue to the EVA organ it stands for. Everything below "
            "that step comes from a database and everything above it from "
            "EVA's own declarations, which is why the join is marked rather "
            "than blended in. 263 expression measurements of zero were not "
            "written as edges, because a measurement of zero is not "
            "expression."
        ),
    ),
    CoverageEntry(
        component="regulatory edges taken from EVA's own coupling graph",
        tier=EvidenceTier.REPRODUCED,
        citation=f"{_CARDIOVASCULAR_REFERENCE}; and {RESPIRATORY_CITATION}",
        notes=(
            "WP-12 asks for regulatory relationship types. EVA already has "
            "a regulatory structure and it is exact rather than read off the "
            "literature: 70 edges, one for each case where a module "
            "publishes a signal another module requires. The coupling "
            "engine refuses to assemble at all when a required signal has no "
            "producer or has two, so this is the dependency graph the "
            "simulation is actually wired on. Self-edges are dropped: a "
            "module consuming a signal it publishes describes its own state "
            "rather than regulating anything. The citation names the two "
            "references the edges mostly express: the circulation and the "
            "respiratory chain supply the largest share, systemic_arteries "
            "alone driving ten, with the renal and endocrine partitions "
            "behind most of the rest."
        ),
    ),
    CoverageEntry(
        component="two databases, opposite conventions for 'nothing found'",
        tier=EvidenceTier.REPRODUCED,
        citation=(
            "Measured against Reactome current release and GTEx gtex_v10 in "
            "data/reference/manifest.json"
        ),
        notes=(
            "Between them, WP-11's and WP-12's sources cover both ways a "
            "lookup can go wrong, and neither convention is guessable from "
            "the other. GTEx answers a query matching nothing with an HTTP "
            "200 and an empty body: silent, and it corrupts a naive "
            "pipeline's data, which is how joining on an Ensembl version "
            "suffix loses two thirds of a collection without raising "
            "anything. Reactome answers the same condition with an HTTP 404 "
            "on every one of its mapping endpoints: loud, and it breaks a "
            "naive pipeline's run. MYH7 is the real case here -- beta "
            "myosin heavy chain is in no curated Reactome pathway, reaction "
            "or complex, and all three endpoints 404. Both are handled, and "
            "the retry policy was corrected alongside: a 4xx other than 429 "
            "is the server's considered answer and is no longer retried four "
            "times with widening backoff."
        ),
    ),
    CoverageEntry(
        component="versioned graph snapshots",
        tier=EvidenceTier.REPRODUCED,
        citation=(
            "data/knowledge/snapshot.json, pinning Reactome current release, "
            "gtex_v10 and UniProtKB reviewed human entries as recorded in "
            "data/reference/manifest.json"
        ),
        notes=(
            "A snapshot records the graph's own digest together with the "
            "digest of all six files it was built from, so two snapshots "
            "agree only if the graph and every input agrees. The committed "
            "export is checked against a fresh build by the suite, which is "
            "what catches a code change that moves the graph silently. Two "
            "representations are written: portable JSON, which needs nothing "
            "installed to read, and Cypher, so a Neo4j instance could "
            "ingest it."
        ),
    ),
    _absent(
        "a Neo4j instance",
        "WP-12 names Neo4j as one practical implementation while asking for "
        "an exportable representation for interoperability. The exportable "
        "representation is the one built; the Cypher is generated and "
        "digested, never executed, and nothing here connects to a database, "
        "so a successful export is not evidence that the graph loads. "
        "Reactome itself runs on Neo4j, which is a fair argument that the "
        "shape suits the data and no argument at all that this project has "
        "tested it.",
    ),
    _absent(
        "the cell type level, between pathway and tissue",
        "The one gap in WP-12's nine-level hierarchy, and WP-11 predicted "
        "it. Resolving which cell in a tissue expresses a transcript needs "
        "single-cell data, which WP-11 declared absent, and a bulk median "
        "cannot be disaggregated into cell types after the fact. This is the "
        "same gap as the rare-cell dilution behind three of WP-11's six "
        "organ-assignment disagreements, seen from the other side: islet "
        "delta cells are invisible in a homogenate whether you approach "
        "them from the transcript or from the tissue.",
    ),
    _absent(
        "five of WP-12's additional entity levels",
        "Metabolite, disease, drug, receptor and genetic variant, each for "
        "its own reason and none for want of trying. Metabolites are "
        "reachable but not reached: they are reaction participants, and "
        "expanding participants for every reaction multiplies the fetch by "
        "an order of magnitude. Disease is refused on principle -- Reactome "
        "marks an event disease-related with a boolean, which names no "
        "disease, so the flag is carried on the reaction and pathway nodes "
        "where it is honest and no disease node is invented from it. "
        "Receptors are not in the curated collection, which is ligands, "
        "transporters and enzymes, so a receptor node would have nothing "
        "here to attach to. Variants need the genomics modality WP-11 "
        "declared absent. Drugs need a pharmacology package keyed to drug "
        "identifiers, which EVA's is not.",
    ),
    CoverageEntry(
        component=(
            "the gene-by-tissue expression matrix the multi-omics benchmark runs on"
        ),
        tier=EvidenceTier.REPRODUCED,
        citation=("GTEx Consortium, Science 2020;369:1318-1330, release gtex_v10"),
        notes=(
            "230 genes by 54 tissues of median TPM, complete, no missing "
            "entries. The gene set is derived rather than chosen: every "
            "human gene participating in any Reactome pathway that any of "
            "WP-11's twenty-nine curated molecules takes part in. One gene "
            "of the 231 Reactome names is absent from the release and is "
            "recorded as unresolved rather than dropped silently. This is a "
            "second transcriptomic file, not a replacement for WP-11's "
            "curated collection: twenty-nine rows cannot support a held-out "
            "split whose result means anything, and the curated collection "
            "is a reference, not a training set."
        ),
        modules=[],
    ),
    CoverageEntry(
        component="the transcriptomic encoder (low-rank gene-by-tissue interaction)",
        tier=EvidenceTier.LEARNED,
        citation=None,
        notes=(
            "Alternating least squares over mu + gene effect + tissue "
            "effect + a low-rank interaction, fitted on the committed "
            "matrix. Learned, not published: every parameter comes from "
            "the data and none from a paper, which is why this is not a "
            "reproduction and is not tiered as one. It beats the additive "
            "baseline by 0.1995 RMSE on log2 expression (1.4269 to 1.2274), "
            "on held-out entries, on all five seeds, paired p = 0.0004 -- "
            "which is WP-13's acceptance criterion. Rank is chosen on a "
            "validation split and never on the test split. The tissue "
            "factors preserve context: for 48.5% of the 33 tissues in a "
            "GTEx family the nearest neighbour shares that family, against "
            "10.4% expected by chance."
        ),
        modules=[],
    ),
    CoverageEntry(
        component=("the cross-modal fusion of expression with pathway membership"),
        tier=EvidenceTier.LEARNED,
        citation=None,
        notes=(
            "The second modality entering the first: genes sharing a "
            "Reactome pathway are pulled toward similar latent vectors by "
            "a graph-Laplacian penalty over 6270 co-membership edges. "
            "**It does not convincingly beat the unfused model.** The mean "
            "gain is 0.0097 RMSE, which is smaller than the seed-to-seed "
            "spread; it helps on three of five seeds and hurts on two; "
            "paired p = 0.67. Recorded because it is the honest result and "
            "not because it is the hoped-for one. Worth noting for anyone "
            "repeating this: validation chose a non-zero graph weight on "
            "every one of the five seeds, and that preference did not "
            "survive to the test split -- a working demonstration of why "
            "the hyperparameter search is not allowed to see test data."
        ),
        modules=[],
    ),
    _absent(
        "the genomic encoder",
        "No variant data. GTEx's individual genotypes are controlled "
        "access under dbGaP phs000424 and are not redistributable, and the "
        "open-access tier this project uses carries tissue medians with no "
        "per-individual genotype behind them. This is a limit of what the "
        "repository may hold, not an omission to be fixed by fetching more.",
    ),
    _absent(
        "the proteomic abundance encoder",
        "No protein abundance. Twenty-nine reviewed UniProt entries are "
        "held, but what UniProt carries for them is sequence, length and "
        "mass -- not how much of each protein a tissue contains. The "
        "interaction half of this modality does exist, as WP-12's Reactome "
        "graph, and is fused into the transcriptomic model; the abundance "
        "half has no data at all.",
    ),
    _absent(
        "the metabolomic encoder",
        "No measured metabolite concentrations. EVA simulates glucose, "
        "insulin and free fatty acid dynamics from published ODE models, "
        "and training an encoder on those trajectories would learn the "
        "model rather than the biology -- a circularity that would look "
        "like a result and be none.",
    ),
    _absent(
        "the epigenomic encoder",
        "No methylation, chromatin accessibility or histone-mark data. "
        "Nothing in the data layer carries a regulatory state; the nearest "
        "thing held is pathway membership, which is annotation rather than "
        "measurement.",
    ),
    _absent(
        "the single-cell encoder",
        "No single-cell data. The expression held is bulk tissue median "
        "TPM, in which a rare cell type's signal is diluted by every other "
        "cell in the sample -- the limit WP-11 measured directly, where "
        "somatostatin and erythropoietin fail to mark the organs that "
        "secrete them.",
    ),
    _absent(
        "deep multi-omics models (variational autoencoders, transformer "
        "fusion, graph neural networks, contrastive learning)",
        "None built, and this is a decision rather than a gap. WP-13 names "
        "these as methods to research and warns in the same breath against "
        "training a foundation model on arbitrary data 'just to claim that "
        "EVA has its own biological LLM'. Neither torch nor any deep "
        "learning framework is a dependency. On 12,420 expression values a "
        "deep model could not be distinguished from the linear one by any "
        "held-out measurement this repository can make, so it would add "
        "parameters and claims without adding evidence. The estimators "
        "built instead are checkable: a synthetic matrix with a known "
        "rank-3 interaction is recovered, the fit provably never reads a "
        "held-out entry, and the objective is shown to descend. WP-13 sets "
        "the condition for moving to larger pretrained biological models -- "
        "that they 'offer measurable advantages' -- and at this data scale "
        "no such advantage could be measured either way, which is a reason "
        "to wait rather than a reason against.",
    ),
    _absent(
        "the graph driving the simulation",
        "Still true of WP-12 as it was of WP-11, and for a sharper reason. "
        "The graph now reaches EVA -- a path ends at a quantity a module "
        "computes -- but an edge is a documented relationship, not a "
        "parameter, and nothing in the graph sets a rate, an initial "
        "condition or a gain. That it could is the temptation WP-12 is "
        "placed to resist: 'GCK is expressed in liver' does not give a "
        "glucokinase Vmax, and a graph that quietly supplied one would be "
        "the unfounded calibration the evidence tiers exist to prevent. "
        "What the graph does give the simulation is an audit trail: for any "
        "quantity EVA computes, the molecular claims that bear on it, each "
        "with a source and a warrant.",
    ),
    _absent(
        "the data collection connected to the simulation",
        "Nothing in EVA reads it yet. The collection is queryable and the "
        "organ-assignment check compares it against the registry's own "
        "assignments, but no organ module takes a parameter, an initial "
        "condition or a rate from it, and no scenario is configured by it. "
        "That is deliberate at this stage -- a number from a bulk median is "
        "not a rate constant, and inferring one would be exactly the "
        "unfounded calibration the evidence tiers exist to prevent -- but it "
        "does mean WP-11 delivers a data layer beside the simulation rather "
        "than underneath it.",
    ),
    _absent(
        "per-sample data, and therefore batch-effect analysis",
        "WP-11 asks for sample metadata, experimental conditions and "
        "batch-effect analysis. None is possible on what was ingested, and "
        "saying so is more useful than a batch-correction routine with "
        "nothing to correct. The transcriptomic modality is medians over "
        "tissues: one number per gene per tissue, with no donors, no "
        "batches, no collection sites and no conditions. Per-sample GTEx "
        "data is protected, held in dbGaP behind an access request, and "
        "nothing here asks for it. Missingness is tracked at the level the "
        "data has -- which molecules and which tissues are present -- and "
        "not at a sample level that does not exist.",
    ),
    _absent(
        "five of WP-11's seven modalities",
        "Two are ingested. Genomics (NCBI, Ensembl, gnomAD), metabolomics "
        "(Metabolomics Workbench), single-cell (CELLxGENE), spatial omics "
        "(HuBMAP) and molecular interactions (Reactome, BioGRID) are not. "
        "The acceptance criterion asks for at least two, and the curation "
        "principle WP-11 states -- build a careful collection rather than "
        "download everything -- argues against adding the rest before "
        "anything consumes the first two. Single-cell is the one that would "
        "most change what is here: it is the modality that would resolve "
        "the rare-cell dilution behind three of the six disagreements "
        "above, because islet delta cells are only invisible in a "
        "homogenate.",
    ),
    _absent(
        "ketone metabolism",
        "No ketone bodies, no ketogenesis, no beta-hydroxybutyrate. "
        "BioModels searches for all four of those terms return one match "
        "between them, Karlstaedt 2012 CardioNet, which is a genome-scale "
        "cardiac reconstruction and not a kinetic model of ketone turnover. "
        "Chow and Hall 2008 carries a ketone term inside its energy balance, "
        "but as a fraction of fat oxidation rather than a pool with its own "
        "kinetics.",
    ),
    _absent(
        "gut hormones and the incretin effect",
        "No GLP-1, no GIP, no enteroendocrine secretion. Searches for "
        "'GLP-1', 'glucagon-like peptide' and 'incretin GLP-1' return no "
        "models at all. The incretin effect reaches EVA only as whatever of "
        "it is already fitted into the Dalla Man secretion parameters, which "
        "is not separable from them.",
    ),
    _absent(
        "whole-body protein and amino-acid turnover",
        "No protein synthesis or breakdown, no amino-acid pools, no "
        "nitrogen balance. Searches for 'protein turnover', 'amino acid "
        "metabolism' and 'muscle protein synthesis' return a rat vitamin-A "
        "model, microbial and yeast genome-scale networks, and "
        "intracellular kinase cascades. Chow and Hall 2008 divides body mass "
        "into fat and lean and so carries lean-mass change, but a lean mass "
        "is not a protein balance.",
    ),
    _absent(
        "leptin and adipose endocrine signalling",
        "A BioModels search for 'leptin' returns no models. The adipocyte "
        "deposits pinned here carry insulin signalling into the fat cell, "
        "not adipokine secretion out of it, so adipose tissue in EVA is a "
        "metabolic organ and not yet an endocrine one.",
    ),
    _absent("lymphatic", "No lymphatic transport or drainage."),
    _absent("reproductive", "No reproductive endocrinology or pregnancy."),
    _absent("integumentary", "No skin, thermoregulation or wound response."),
    _absent(
        "haematologic",
        "No blood cells or haemostasis. Haematocrit and arterial oxygen "
        "content appear in the cardiovascular reference as constants feeding "
        "blood viscosity and oxygen delivery, which is a carriage coefficient "
        "and not an erythrocyte population.",
    ),
    CoverageEntry(
        component="hypothalamic-pituitary-adrenal axis",
        tier=EvidenceTier.REPRODUCED,
        citation=_endocrine("hpa"),
        notes=(
            "Four organs and a stressor, partitioned out of the deposit's four "
            "rate rules: hypothalamus, anterior pituitary, adrenal cortex, and "
            "the glucocorticoid receptor whose bound complex -- not cortisol "
            "itself -- gates the pituitary. Every derivative matches the "
            "reference's own at its initial state to 1e-12, taken from "
            "roadrunner rather than restated, and a 24-hour run agrees to "
            "1.6e-07 of each quantity's range. The five identical daily "
            "stressors produce five falling cortisol peaks, which is "
            "habituation, and a model feeding cortisol back directly cannot "
            "produce it: that result is the receptor's, and it is why this "
            "deposit was pinned. BOUNDS: the deposit is in BioModels' "
            "non-curated branch, so nobody has certified that it reproduces "
            "Gupta 2007; it declares no unit for any of its four states, so "
            "nothing here is in pg/mL and only shapes and ratios may meet "
            "data; and its stress schedule has five windows and no period, so "
            "a run past hour 17 is an unstressed axis. The paper's bistability "
            "is not demonstrated by reproducing one trajectory and is not "
            "claimed."
        ),
        modules=[
            "circadian_stressor",
            "hypothalamus",
            "anterior_pituitary",
            "adrenal_cortex",
            "glucocorticoid_receptor",
        ],
    ),
    CoverageEntry(
        component="growth-hormone axis",
        tier=EvidenceTier.REPRODUCED,
        citation=_endocrine("growth_hormone"),
        notes=(
            "Five organs and a secretagogue dose: pituitary somatotrophs, two "
            "hypothalamic somatostatin nuclei that answer to different inputs "
            "and restrain different targets, the arcuate releasing-hormone "
            "neurons they gate together, and the injected bolus compartment. "
            "Derivatives match the reference's to 1e-12; a 12-hour run at 0.05 "
            "h agrees to 8.4e-09 of each quantity's range. Units are the "
            "deposit's own: growth hormone in ng/mL, the neuropeptides in "
            "pg/mL. BOUNDS: non-curated, and -- the important one -- the "
            "deposit does NOT reproduce the paper's spontaneous pulsatility. "
            "It carries no delay, and after the bolus every state is constant "
            "to 1e-09 for the rest of the run. What it reproduces is one "
            "secretagogue experiment: 10000 pg/(mL*h) from the second hour for "
            "0.2 h, peaking near 80.4 ng/mL at t=2.245 h. That peak is sharp "
            "enough that the output grid decides whether it is seen at all "
            "(40.04 at 0.5 h, 72.13 at 0.1 h, 80.4 only at 0.05 h or finer), so "
            "any measurement of it must state its grid."
        ),
        modules=[
            "secretagogue_exposure",
            "somatotrophs",
            "periventricular_nucleus",
            "arcuate_somatostatin_neurons",
            "arcuate_ghrh_neurons",
            "ghrh_bolus",
        ],
    ),
    CoverageEntry(
        component="calcium, phosphate and bone homeostasis",
        tier=EvidenceTier.REPRODUCED,
        citation=_endocrine("calcium"),
        notes=(
            "The largest partition in EVA: 31 species, 58 reactions, 141 "
            "assignment rules and 268 parameters, split into eight organs by "
            "the deposit's own seven anatomical compartments -- parathyroid "
            "gland, vasculature, gut, bone, osteoblast interior, kidney, an "
            "intracellular phosphate pool -- plus the teriparatide dose, kept "
            "separate because it is an intervention and a study should be able "
            "to leave it out. The formulas are read from the committed file "
            "rather than retyped: the loader's 31 derivatives are bit-identical "
            "to roadrunner's, 0.0 relative deviation, and each organ resolves "
            "only the rules its own reactions reach (12 of 141 for the gland, "
            "66 for bone). Every reaction is owned exactly once. A 96-hour run "
            "through three dosing events found by root-finding agrees with the "
            "reference to 2.1e-08 on parathyroid hormone and 2.3e-08 on plasma "
            "calcium, with the hormone peaking at 426.58 pg/mL. BOUNDS: curated "
            "means the encoding reproduces the paper's figure, not that the "
            "paper is right. The deposit is a drug experiment, not a baseline "
            "-- three 20 microgram subcutaneous doses at hours 12, 36 and 60 -- "
            "and sampling coarsely enough to miss the 21-minute peak makes it "
            "look like homeostasis. Bone mineral moves only 9.1e-05 across the "
            "run, so its 1.5e-07 deviation is a sixth of a percent of its "
            "movement. And the species `OB` is inert: no reaction touches it "
            "and no rule assigns it, so a reader taking it for 'the "
            "osteoblasts' would be reading a constant; the populations that "
            "work are OBfast, OBslow and ROB1."
        ),
        modules=[
            "parathyroid_gland",
            "calcium_vasculature",
            "calcium_gut",
            "bone_remodelling",
            "osteoblast_signalling",
            "renal_calcitriol",
            "intracellular_phosphate",
            "teriparatide_dose",
        ],
    ),
    CoverageEntry(
        component="endocrine, cardiovascular and renal organs in one engine",
        tier=EvidenceTier.REPRODUCED,
        citation=_endocrine("calcium"),
        notes=(
            "WP-07's acceptance, and exactly what it is shown to mean. The "
            "cardiovascular partition with WP-06's regulated nephron, the three "
            "endocrine axes and the glucose-insulin organs of Reference "
            "Experiment 001 -- 49 organs over 68 pools and 99 state variables "
            "-- assemble into one engine, which is itself the claim: the "
            "engine refuses a pool "
            "with two producers, a signal with none or two, a unit mismatch at a "
            "boundary and a cycle in the signal graph, so a union that builds "
            "is a union whose interfaces agree. No pool, signal or organ name "
            "collides across the three endocrine axes or with the "
            "cardiovascular and renal partition. Inside the union, with the "
            "heart beating, every endocrine pool follows its standalone "
            "trajectory to 1.1e-08 over eight seconds and 5.0e-08 over sixty, "
            "so composition perturbs nothing. The fluid-regulatory hormones "
            "WP-07 lists are in the union from the cardiovascular and renal "
            "reference, not from these three axes. The respiratory partition "
            "is the one that does not join; see its own absence entry. BOUNDS: "
            "this is composition, "
            "not coupling. No hormone from the three axes acts on the "
            "circulation or on metabolism here, because no pinned deposit "
            "carries a coefficient for it; see the absence entries."
        ),
        modules=[],
    ),
    _absent(
        "thyroid axis",
        "No thyrotropin, thyroxine or triiodothyronine, and no thyroid gland. "
        "Not for want of looking: BioModels searches for thyroid, TSH, "
        "thyroxine, levothyroxine, 'T3 T4 thyroid axis', 'Eisenberg thyroid' "
        "and 'Bangsgaard' returned nothing pinnable, and the four hits for "
        "'thyroid' are one adrenal-axis model, one cancer-signalling model "
        "and two genome-scale metabolic reconstructions of thyroid tissue -- "
        "no hypothalamic-pituitary-thyroid axis at all. MODEL1006230060 "
        "carries three inconsistent attributions: its catalogue publication "
        "is the hypothalamic-pituitary-thyroid axis (Li, Liu and Liu 1995, "
        "PMID 7772725), its catalogue name is Liu1999_PulsatileSecretion, and "
        "the deposited file's own notes describe the pulsatile secretion of "
        "the hypothalamo-pituitary-ADRENAL axis by different authors with a "
        "DOI belonging to neither. Its five states are unannotated x1..x5, so "
        "nothing in the file settles which axis it encodes, and it was not "
        "pinned. Thyrosim's hosts do not resolve, and "
        "its repositories report no licence, so neither is redistributable.",
    ),
    _absent(
        "catecholamines",
        "No adrenaline or noradrenaline as secreted hormones, and no adrenal "
        "medulla. A BioModels search for 'catecholamine' returns one model, "
        "which is not a secretion-and-clearance mechanism. What EVA has "
        "instead is sympathetic drive as a signal inside the cardiovascular "
        "reference -- renal sympathetic nerve activity and the chronotropic "
        "drive -- which is nervous outflow, not a circulating hormone.",
    ),
    _absent(
        "endocrine action on the circulation and on metabolism",
        "Cortisol raises blood pressure and opposes insulin, growth hormone is "
        "diabetogenic, and parathyroid hormone acts on the renal tubule. All "
        "three are real and none is quantified by anything pinned here: the "
        "three endocrine deposits carry no coefficient linking their hormones "
        "to the cardiovascular, renal or metabolic equations. The axes "
        "therefore compose with those simulators without acting on them, and "
        "the gains are left absent rather than invented.",
    ),
    CoverageEntry(
        component="systemic control layer (Guyton 1972, seventeen submodels)",
        tier=EvidenceTier.REPRODUCED,
        citation=_guyton(),
        notes=(
            "WP-08's reference, pinned whole: seventeen submodels, 176 "
            "assignment rules, 33 rate rules, 406 parameters, every one of "
            "which parses and loads. Each submodel's derivatives reproduce "
            "roadrunner's at the reference's own initial state to a relative "
            "1e-12, with its cross-links left frozen exactly as the file has "
            "them. Three properties were checked before the seventeen were "
            "merged rather than assumed: no quantity is computed by two of "
            "them, so every name has one owner; the eleven constants carried "
            "by more than one file agree on their value; and the union's 176 "
            "assignment rules admit a topological order, so the loops in this "
            "reference are state-to-state and not algebraic. The formulas are "
            "read from the committed files and compiled, never retyped. "
            "BOUNDS: NON_CURATED throughout -- BioModels has not certified "
            "any of the seventeen against the paper. Four declare every "
            "quantity dimensionless, including the sodium mass, the potassium "
            "mass and the body-water volumes; fifteen never define the time "
            "unit they name; one says that unit is seconds and one says "
            "minutes. What is reproduced is the file, not a measured "
            "physiology, and no absolute rate from this set is citable in "
            "physical units."
        ),
    ),
    CoverageEntry(
        component="electrolyte homeostasis (sodium, potassium, body water)",
        tier=EvidenceTier.REPRODUCED,
        citation=_guyton(),
        notes=(
            "The gap WP-06 recorded as 'potassium regulation', now carried by "
            "a mechanism: extracellular sodium, total body potassium, and the "
            "division of body water between the intracellular and "
            "extracellular compartments with the osmotic coupling between "
            "them. Plasma potassium was a constant in the renal reference's "
            "aldosterone stimulus; here it is a state with a balance behind "
            "it, and the aldosterone that responds to it reaches back. "
            "BOUNDS: this is the submodel with no units at all -- every "
            "quantity in it is declared dimensionless -- so its shapes and "
            "ratios may meet data and its absolute values may not, even "
            "though they start at values right for a 70 kg adult."
        ),
        modules=["body_fluid_control"],
    ),
    CoverageEntry(
        component="the control layer partitioned into nine EVA organs",
        tier=EvidenceTier.REPRODUCED,
        citation=_guyton(),
        notes=(
            "The partition is forced, not chosen: the nine organs are the "
            "strongly-connected components of the reference's own cross-link "
            "graph, and a component is the smallest group that cannot be "
            "split without cutting a feedback loop. Eight submodels stand "
            "alone; nine of them -- aldosterone, the antidiuretic hormone, "
            "the autonomic drive, capillary dynamics, electrolytes, pulmonary "
            "fluid, pulmonary oxygen, red cells, and thirst and salt appetite "
            "-- mutually determine one another over nineteen states. "
            "Body-fluid control cannot be cut into independent pieces, and "
            "that is the finding. Condensing by components always gives an "
            "acyclic graph, so the nine assemble in an engine that refuses a "
            "cycle in the signal graph, and the engine's own order puts every "
            "producer before its consumer. Seventeen of the reference's "
            "twenty-one cross-links stay inside one organ; only four cross a "
            "boundary, carrying three signals -- which is the measurement "
            "behind calling body-fluid control irreducible rather than merely "
            "large. The "
            "nine organs exchanging signals compute the same floats, exactly, "
            "as one undivided evaluation of the same 176 rules."
        ),
        modules=[
            "body_fluid_control",
            "angiotensin_control",
            "atrial_natriuretic_peptide_control",
            "cardiac_adaptation",
            "heart_rate_and_stroke_volume",
            "muscle_flow_autoregulation",
            "non_muscle_flow_autoregulation",
            "vascular_stress_relaxation",
            "atrial_volume_receptors",
        ],
    ),
    CoverageEntry(
        component="the baroreflex switch the deposited reference leaves off",
        tier=EvidenceTier.REPRODUCED,
        citation=_guyton(),
        notes=(
            "One structural defect in the deposit, found by restoring the "
            "cross-links and repaired from the reference itself. "
            "`PA1 = piecewise(PA - EXE, CRRFLX > 1e-7, CRRFLX)`, and the "
            "autonomics file leaves CRRFLX at zero, so PA1 -- the pressure "
            "the baroreceptors see, read by ADHPA, AUB, AUC and AUN -- is "
            "zero. As deposited, that submodel's baroreflex sees no pressure "
            "at all, and the antidiuretic hormone's derivative is 144 against "
            "a state near 1. The repair is not a guess: the "
            "antidiuretic-hormone file, frozen at the same operating point, "
            "carries PA1 = 103.525, and PA - EXE in the merged set is 103.525 "
            "to every digit, so the reference says which branch was intended. "
            "One flag is moved above its own threshold and nothing else. With "
            "it, the hormone's derivative lands within two percent of what "
            "the pinned file computes, and the autonomic adaptation states "
            "fall from driving hard to near equilibrium -- which is the "
            "evidence that the repair is right rather than merely tidier."
        ),
    ),
    _absent(
        "thermoregulation",
        "No skin, no heat balance, no body temperature as a regulated "
        "variable. Not for want of looking: BioModels searches for "
        "thermoregulation, body temperature, heat production, fever and "
        "hypothermia return an interleukin-21 PK/PD study in monkeys and two "
        "cellular thermal-dose models, and the Physiome Model Repository "
        "returns the same monkey study. The Physiome module library carries a "
        "thermal_volume component under CC0 -- one well-mixed volume of given "
        "heat capacity -- but its own citation file marks it unpublished, "
        "with a note to replace the reference when one exists. HumMod has "
        "thermoregulation and its licence reserves modification and "
        "redistribution to the licensee, and partitioning a model is "
        "modification. Physiomodel (BSD-3) and the Pulse Physiology Engine "
        "(Apache-2.0) are openly licensed and both carry thermoregulation, "
        "but one is acausal Modelica and the other a C++ engine, and EVA can "
        "load neither without a solver layer it has not built. Transcribing "
        "Stolwijk or Fiala by hand is the one route left, and this project "
        "does not retype formulas.",
    ),
    _absent(
        "acid-base control",
        "No whole-body acid-base regulation. The BioModels and Physiome "
        "matches for acid-base, bicarbonate and pH regulation are epithelial "
        "transport models of the rat distal tubule and outer medullary "
        "collecting duct (Weinstein 1998, 2000; Chang and Fujita 2001) and a "
        "pancreatic duct secretion model: tubule-level, mostly rat, and not "
        "human whole-body regulation. Guyton 1972 has no acid-base submodel "
        "of its own, so pinning its control layer did not bring one.",
    ),
    _absent(
        "the circulation the control layer regulates",
        "The seventeen submodels are Guyton's control layer deposited "
        "without his circulatory core. Every pressure the loops act on is a "
        "constant in these files: systemic arterial at 103.525, right atrial "
        "at 0.0085, left atrial at 2, pulmonary arterial at 15.64, each read "
        "by several rules and computed by none. The control layer regulates "
        "constants. Searching for the restored union's steady state reduces "
        "the residual by three orders of magnitude and does not reach zero, "
        "drifting to a plasma volume of 10.3 litres against a physiological "
        "3.0 -- which is what a controller with no plant does. EVA has that "
        "plant in its cardiovascular partition; joining them is the next step "
        "and is barred today by the clock, recorded separately.",
    ),
    _absent(
        "a settled clock for the control layer",
        "The seventeen disagree about what one unit of time means: "
        "volume_receptors defines `time` as seconds, pulmonary_oxygen as "
        "minutes, eleven name a `time` unit they never define, and four "
        "define no units at all. `tu`, frozen at 1 in eleven files and "
        "dividing a time constant in seventeen rate rules, looks like the "
        "knob that would move this model on to another clock; it is not one. "
        "It never reaches the other sixteen rate rules, even through an "
        "assignment, so setting it would rescale half the system's time "
        "constants and leave the rest -- and the result would integrate "
        "without complaint while no longer being the reference. Until the "
        "clock is settled against the paper, the control layer runs on the "
        "reference's own time axis and cannot be joined to a simulator that "
        "knows what a second is.",
    ),
    _absent(
        "the restored control layer as a running trajectory",
        "The nine organs assemble and every derivative is reproduced, but "
        "the restored union is not integrated over a span. Its stiffness "
        "ratio at the reference's own start is 9.8e10 -- the fastest state "
        "has a time constant of 3.4e-04 and the slowest 3.3e07 -- and one "
        "state begins at zero with a negative derivative, so the submodels' "
        "own initial values are not a consistent state for the coupled "
        "system. A consistent one cannot be found while the plant is absent "
        "and the clock unsettled, both recorded above. What is claimed here "
        "is the right-hand side, checked against roadrunner, and not a "
        "trajectory.",
    ),
    _absent(
        "respiratory composition with the cardiovascular partition",
        "The respiratory organs do not join the integrated system. "
        "`pulmonary_gas_exchange` publishes the arterial oxygen content and so "
        "does the cardiovascular partition's `tissue_metabolism`, and the "
        "engine refuses a signal with two producers. The refusal is right: the "
        "two compute the same quantity by different routes, one from alveolar "
        "gas and one from the cardiovascular reference's own equation, and "
        "choosing between them is a modelling judgement about which is "
        "authoritative -- the same kind of substitution WP-06 made for the "
        "nephron, which took a restored equation set to justify. Nothing in "
        "the union consumes the signal today, so the collision costs nothing "
        "until it is resolved, and it is not resolved by silently dropping "
        "one producer.",
    ),
    _absent(
        "multi-scale integration of beat-resolved circulation with endocrine time",
        "The cardiovascular partition resolves individual heartbeats, each a "
        "terminal event the engine stops and restarts at, while the endocrine "
        "axes run over hours and days. Measured, a day of the union needs tens "
        "of thousands of event restarts against a guard of 1000, and a "
        "24-hour attempt spends 461 seconds before being refused. Running the "
        "union over an endocrine span needs averaging, multi-rate stepping or "
        "a beat-free circulation model, none of which EVA has.",
    ),
    _absent(
        "endocrine axes against patient data",
        "All three axes are checked against their deposits and, for calcium, "
        "against a curated encoding of its paper's figure. None has been "
        "compared with measured hormone trajectories from people. The HPA "
        "deposit's quantities are dimensionless, so for that axis such a "
        "comparison needs a scale the deposit does not supply.",
    ),
    _absent(
        "molecular scale",
        "No gene expression, protein interaction or signalling networks. "
        "Insulin's action is a rate constant, not a receptor.",
    ),
    _absent(
        "cellular scale",
        "No individual cells. The beta cell appears as a secretion rate, not "
        "as a population of cells with their own state.",
    ),
    _absent(
        "tissue scale",
        "No spatial structure, diffusion or mechanics. Every compartment is "
        "well mixed by assumption.",
    ),
    _absent(
        "temporal scale",
        "No ageing, disease progression or adaptation. A simulation covers "
        "hours; nothing in the model changes over years.",
    ),
]


def entry_for(component: str) -> CoverageEntry | None:
    """The registry entry for a component, or None."""
    for entry in REGISTRY:
        if entry.component == component:
            return entry
    return None
