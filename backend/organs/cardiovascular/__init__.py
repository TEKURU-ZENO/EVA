"""The cardiovascular-renal decomposition of `MODEL2202160001`.

Every module in this package and in `backend.organs.renal`,
`backend.organs.endocrine` and `backend.organs.body` that cites `CITATION`
below is a partition of one published model. The claim they make together is
narrow and checkable: assembled through the coupling engine they reproduce the
monolithic encoding pointwise, to the tolerance
`tests/validation/test_cardiovascular_equivalence.py` states, excluding the
two gated peak-flow observables the reference's manifest already excludes.

They make no claim at all about reproducing the *paper*. The encoding is
NON_CURATED in BioModels -- nobody has certified that it reproduces its own
publication -- and the manifest records both that and the variables this
encoding freezes which the paper describes as dynamic. Read
`models/published/cardiovascular/manifest.json` before citing any of this.
"""

from __future__ import annotations

__all__ = ["CITATION", "REFERENCE_ID"]

REFERENCE_ID = "MODEL2202160001"

CITATION = (
    "Kutumova, Kiselev, Sharipov, Lifshits & Kolpakov (2021), "
    "Front. Physiol. 12:746300, doi:10.3389/fphys.2021.746300, as encoded in "
    "BioModels MODEL2202160001 (NON_CURATED; SHA-256 pinned in "
    "models/published/cardiovascular/manifest.json)"
)
