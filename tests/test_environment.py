"""Environment guarantees the rest of the slice depends on.

Python 3.11 is pinned deliberately: libRoadRunner's documented Windows wheel
coverage reaches 3.11 and is unconfirmed beyond it, and the equivalence test
in Task 10 cannot run without a working SBML simulator. See the design
document, section 12.
"""

import sys


def test_interpreter_is_311():
    assert sys.version_info[:2] == (3, 11), (
        f"EVA pins Python 3.11; running {sys.version_info[:2]}"
    )


def test_scientific_stack_imports():
    import matplotlib  # noqa: F401
    import numpy  # noqa: F401
    import pydantic
    from scipy.integrate import solve_ivp  # noqa: F401

    assert pydantic.VERSION.startswith("2"), (
        f"EVA requires Pydantic v2; found {pydantic.VERSION}"
    )


def test_sbml_simulator_available():
    import roadrunner

    assert roadrunner.__version__, "roadrunner reports no version"
