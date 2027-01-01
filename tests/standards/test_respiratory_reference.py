"""The pinned respiratory CellML modules, and what it takes to load one.

These tests are about the reference itself, not about EVA's partition of it.
They pin three things the library does not advertise: that the bytes are the
bytes recorded in the manifest, that a module file alone does NOT validate,
and that merging its companion units file makes it validate exactly.
"""

from __future__ import annotations

import json

import libcellml
import pytest

from backend.simulation.standards.cellml_reference import (
    COMPOSABLE_MODULES,
    DEFECTIVE_MODULES,
    MANIFEST_PATH,
    PINNED_MODULES,
    RESPIRATORY_ROOT,
    load_cellml_module,
    module_ports,
    parse_cellml,
    verify_module_checksums,
)
from backend.simulation.standards.sbml_reference import ReferenceDrift


def test_every_pinned_file_matches_its_recorded_checksum() -> None:
    verify_module_checksums()


def test_a_tampered_file_is_reported_as_drift(tmp_path) -> None:
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    name = next(iter(manifest["files"]))
    manifest["files"][name]["sha256"] = "0" * 64
    forged = tmp_path / "manifest.json"
    forged.write_text(json.dumps(manifest), encoding="utf-8")

    with pytest.raises(ReferenceDrift, match=name.split("/")[-1]):
        verify_module_checksums(manifest_path=forged)


def test_a_module_file_alone_does_not_validate() -> None:
    """The finding that makes the loader necessary.

    Every unit the equations use lives in a separate file, so the module on
    its own refers to units no model defines. A loader that forgot this would
    get a model that parses, reports no parse error, and is unusable.
    """
    path = RESPIRATORY_ROOT / "respiratory/pulmonary_GE/Albanese2016_v01"
    model = parse_cellml(path / "pulmonary_GE_Albanese2016_v01_modules.cellml")

    validator = libcellml.Validator()
    validator.validateModel(model)

    assert validator.errorCount() == 28


def test_merging_the_units_file_makes_a_module_validate() -> None:
    model = load_cellml_module("respiratory", "pulmonary_GE", "Albanese2016_v01")

    validator = libcellml.Validator()
    validator.validateModel(model)

    assert validator.errorCount() == 0


@pytest.mark.parametrize(("category", "module", "version"), COMPOSABLE_MODULES)
def test_every_composable_module_validates(
    category: str, module: str, version: str
) -> None:
    model = load_cellml_module(category, module, version)

    validator = libcellml.Validator()
    validator.validateModel(model)

    descriptions = [
        validator.error(i).description() for i in range(validator.errorCount())
    ]
    assert descriptions == []


@pytest.mark.parametrize(("category", "module", "version"), PINNED_MODULES)
def test_declared_ports_name_variables_the_module_defines(
    category: str, module: str, version: str
) -> None:
    """A port naming a variable that does not exist could not be connected."""
    model = load_cellml_module(category, module, version)
    defined = {
        model.component(c).variable(v).name()
        for c in range(model.componentCount())
        for v in range(model.component(c).variableCount())
    }

    ports = module_ports(category, module, version)
    named = {
        variable
        for side in ("entrance_ports", "exit_ports", "general_ports")
        for port in ports.get(side, [])
        for variable in port["variables"]
    }

    assert named <= defined


@pytest.mark.parametrize(("entry", "undeclared"), sorted(DEFECTIVE_MODULES.items()))
def test_a_defective_module_fails_for_exactly_the_recorded_reason(
    entry: tuple[str, str, str], undeclared: tuple[str, ...]
) -> None:
    """One pinned module cannot be run, and this is why.

    Pinned rather than quietly skipped: if the library ever fixes it the
    assertion fails and the module can be promoted into COMPOSABLE_MODULES,
    and if a different module breaks the same way nobody has to rediscover
    what the failure looks like.
    """
    model = load_cellml_module(*entry)

    validator = libcellml.Validator()
    validator.validateModel(model)

    reported = []
    for index in range(validator.errorCount()):
        description = validator.error(index).description()
        assert "does not correspond with any variable names" in description
        reported.append(description.split("child text '")[1].split("'")[0])

    assert tuple(reported) == undeclared


def test_the_defective_module_has_a_sound_sibling() -> None:
    """Nothing is lost from the loop: GE_capillary carries the same physics."""
    assert ("respiratory", "GE_capillary", "Albanese2016_v01") in COMPOSABLE_MODULES
