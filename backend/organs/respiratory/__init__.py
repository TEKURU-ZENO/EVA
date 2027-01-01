"""EVA's respiratory system, partitioned from the pinned CellML reference.

The reference is eleven CellML modules from physiome-modules, pinned by
commit in `models/published/respiratory/manifest.json`. Unlike the
cardiovascular reference, which is one SBML file, nothing can run these as
they stand: see `backend/simulation/standards/cellml_composition` for how
EVA composes them and `respiratory_reference` for how it runs the result.

Read the manifest's `curation_status` and `defects_found_in_the_library`
before citing any of this. Every module in that library carries
`reviewed: false`, two of them are marked UNPUBLISHED by the library itself,
and one of the eleven cannot be run at all.
"""

from __future__ import annotations

REFERENCE_LIBRARY = "physiomelinks/physiome-modules"
REFERENCE_COMMIT = "09b965a45deed9818d7dee9d679da1bdca326f47"
CITATION = (
    "Albanese A, Cheng L, Ursino M, Chbat NW. An integrated mathematical "
    "model of the human cardiopulmonary system: model development. Am J "
    "Physiol Heart Circ Physiol. 2016;310(7):H899-H921. "
    "doi:10.1152/ajpheart.00230.2014. Encoded as CellML modules by "
    f"{REFERENCE_LIBRARY}@{REFERENCE_COMMIT[:7]} (UNREVIEWED); parameter "
    "values checked against Albanese A, PhD thesis, Columbia University, "
    "2014, doi:10.7916/D8JQ0Z52 (open access)."
)
SPENCER_CITATION = (
    "Spencer JL, Firouztale E, Mellins RB. Computational expressions for "
    "blood oxygen and carbon dioxide concentrations. Ann Biomed Eng. "
    "1979;7(1):59-66. doi:10.1007/BF02364439"
)
SEVERINGHAUS_CITATION = (
    "Severinghaus JW. Simple, accurate equations for human blood O2 "
    "dissociation computations. J Appl Physiol. 1979;46(3):599-602. "
    "doi:10.1152/jappl.1979.46.3.599"
)

__all__ = [
    "CITATION",
    "REFERENCE_COMMIT",
    "REFERENCE_LIBRARY",
    "SEVERINGHAUS_CITATION",
    "SPENCER_CITATION",
]
