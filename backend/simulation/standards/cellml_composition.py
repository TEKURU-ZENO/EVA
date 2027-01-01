"""Composing the pinned respiratory modules into a runnable reference.

The library these modules come from composes them with its own runner, which
depends on `libcuflynx @ git+...@master` -- a moving branch, so not a pin.
EVA composes them here instead, from the modules' own declared ports, so the
whole reference is fixed by one commit hash and 66 checksums.

The composition rule is read off the library's configs, not invented: two
modules connect through a port type they both declare, and within that port
the `variables` lists correspond by position. The names differ across a
connection -- pulmonary_GE exits `gas_port` as (C_CO2_a, C_O2_a) and
gas_transport_simple enters it as (C_CO2_in, C_O2_in) -- so position is the
only thing that can carry the correspondence, and the port type is what says
the two lists mean the same quantities in the same order.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import libcellml

from backend.simulation.standards.cellml_reference import (
    load_cellml_module,
    module_parameters,
    module_ports,
)
from backend.simulation.standards.sbml_reference import ReferenceDrift

__all__ = [
    "BOUNDARY_CONDITIONS",
    "PULMONARY_RIG",
    "RESPIRATORY_LOOP",
    "RIG_BOUNDARY",
    "Connection",
    "apply_parameterisation",
    "compose",
    "compose_pulmonary_rig",
    "compose_respiratory_loop",
    "loop_modules",
    "port_of",
    "unconnected_entrances",
]

ModuleEntry = tuple[str, str, str]

#: The name every module gives its variable of integration.
VARIABLE_OF_INTEGRATION = "t"


@dataclass(frozen=True)
class Connection:
    """One port-to-port join: `source`'s exit port feeds `target`'s entrance."""

    source: ModuleEntry
    target: ModuleEntry
    port_type: str

    @property
    def label(self) -> str:
        return f"{self.source[1]}-{self.port_type}-{self.target[1]}"


_AFFERENT = ("control", "afferent_to_respiratory_efferent", "Albanese2016_v01")
_EFFERENT = ("control", "efferent_respiratory_effector", "Albanese2016_v01")
_MECHANICS = ("respiratory", "lung_mechanics", "ArgusUNPUBLISHED_v01")
_THORAX = ("respiratory", "thoracic_cavity", "Albanese2016_v01")
_GAS_TRANSPORT = ("respiratory", "respiratory_gas_transport", "Albanese2016_v01")
_PULMONARY_GE = ("respiratory", "pulmonary_GE", "Albanese2016_v01")
_ARTERIAL = ("respiratory", "gas_transport_simple", "Albanese2016_v01")
_TISSUE = ("respiratory", "tissue_GE_simple", "Ursino2001_v02")
_VENOUS = ("respiratory", "venous_gas_mixing", "ArgusUNPUBLISHED_v01")

#: What the loop cannot compute for itself, with where each value comes from.
#: These are not modelling choices dressed as constants: every one is an
#: entrance the loop leaves open, and in EVA's coupled system each is
#: supplied by the cardiovascular partition instead. Fixing them here is what
#: makes the reference a closed, runnable system to compare against.
BOUNDARY_CONDITIONS: dict[tuple[str, str], tuple[float, str]] = {
    ("afferent_to_respiratory_efferent", "f_apc"): (
        3.7,
        "The module's own f_apc_nom, sourced to Magosso 2001 in its parameter "
        "file. At rest the peripheral chemoreceptor fires at its nominal "
        "rate, so the added respiratory drive is zero at the operating point "
        "-- which is the resting condition the validation data describes.",
    ),
    ("gas_transport_simple", "v"): (
        8.3333333333333e-05,
        "5 L/min in m3/s. The library's own harness for these modules uses "
        "'steady pulmonary flow (pp_I terminal, 5 L/min)' per pulmonary_GE's "
        "tests.yaml. EVA's cardiovascular partition measured a resting "
        "cardiac output of 4.950 L/min, so the two agree to 1%.",
    ),
    ("tissue_GE_simple", "v"): (
        8.3333333333333e-05,
        "The same flow: at steady state tissue perfusion is cardiac output. "
        "Open for the same reason and supplied from the same place.",
    ),
}

#: The closed cardiopulmonary loop, in the order WP-05 names its parts:
#: ventilation, alveolar gas exchange, oxygen and carbon dioxide transport,
#: tissue exchange, venous return, and the chemoreceptor feedback that sets
#: the ventilation from arterial partial pressures.
RESPIRATORY_LOOP: tuple[Connection, ...] = (
    # --- ventilation drive
    Connection(_AFFERENT, _EFFERENT, "efferent_respiratory_port"),
    Connection(_EFFERENT, _MECHANICS, "respiratory_rate_port"),
    Connection(_EFFERENT, _MECHANICS, "respiratory_lung_muscle_pressure_port"),
    Connection(_MECHANICS, _THORAX, "thoracic_pressure_port"),
    # --- alveolar gas
    Connection(_GAS_TRANSPORT, _MECHANICS, "lung_flow_and_volume_port"),
    Connection(
        _PULMONARY_GE, _GAS_TRANSPORT, "gas_volume_rate_and_partial_pressure_port"
    ),
    # --- arterial transport and tissue exchange
    Connection(_PULMONARY_GE, _ARTERIAL, "gas_port"),
    Connection(_ARTERIAL, _TISSUE, "gas_port"),
    Connection(_TISSUE, _VENOUS, "gas_flux_port"),
    # --- venous return closes the circuit
    Connection(_VENOUS, _PULMONARY_GE, "gas_port"),
    Connection(_VENOUS, _PULMONARY_GE, "flow_port"),
    # --- chemoreceptor feedback closes the control loop
    Connection(_ARTERIAL, _AFFERENT, "partial_pressure_port"),
)


def loop_modules() -> tuple[ModuleEntry, ...]:
    """Every module the loop mentions, in first-appearance order."""
    seen: list[ModuleEntry] = []
    for connection in RESPIRATORY_LOOP:
        for entry in (connection.source, connection.target):
            if entry not in seen:
                seen.append(entry)
    return tuple(seen)


def port_of(entry: ModuleEntry, port_type: str, side: str) -> dict[str, Any]:
    """One declared port of a module, by type and side."""
    config = module_ports(*entry)
    matches = [port for port in config.get(side, []) if port["port_type"] == port_type]
    if not matches:
        raise ReferenceDrift(
            f"{entry[1]} declares no {port_type} among its {side}; the "
            f"composition names one. Declared: "
            f"{[p['port_type'] for p in config.get(side, [])]}"
        )
    return matches[0]


def unconnected_entrances() -> dict[tuple[str, str], tuple[str, ...]]:
    """Entrance ports the loop leaves open: the boundary conditions EVA owes.

    Declared rather than discovered at run time. An open entrance is a
    variable nothing computes, which makes the composed system
    underdetermined; naming them here is what lets the reference runner
    supply them deliberately instead of the analyser reporting them as
    unknown types.
    """
    connected = {
        (connection.target[1], connection.port_type) for connection in RESPIRATORY_LOOP
    }

    missing: dict[tuple[str, str], tuple[str, ...]] = {}
    for entry in loop_modules():
        config = module_ports(*entry)
        for port in config.get("entrance_ports", []):
            key = (entry[1], port["port_type"])
            if key not in connected:
                missing[key] = tuple(port["variables"])

    return missing


def compose(
    modules: tuple[ModuleEntry, ...],
    connections: tuple[Connection, ...],
    *,
    name: str,
    boundary: dict[tuple[str, str], tuple[float, str]] | None = None,
) -> libcellml.Model:
    """Build one model holding every module's component, ports joined."""
    boundary = BOUNDARY_CONDITIONS if boundary is None else boundary
    model = libcellml.Model()
    model.setName(name)

    components: dict[str, libcellml.Component] = {}
    for entry in modules:
        source = load_cellml_module(*entry, verify=False)
        for index in range(source.unitsCount()):
            units = source.units(index)
            if not model.hasUnits(units.name()):
                model.addUnits(units.clone())
        for index in range(source.componentCount()):
            component = source.component(index).clone()
            model.addComponent(component)
            components[entry[1]] = component

    for connection in connections:
        exit_port = port_of(connection.source, connection.port_type, "exit_ports")
        entry_port = port_of(connection.target, connection.port_type, "entrance_ports")
        left = components[connection.source[1]]
        right = components[connection.target[1]]

        for outgoing, incoming in zip(
            exit_port["variables"], entry_port["variables"], strict=True
        ):
            a = left.variable(outgoing)
            b = right.variable(incoming)
            if a is None or b is None:
                raise ReferenceDrift(
                    f"{connection.label}: {outgoing!r} or {incoming!r} is not a "
                    f"variable of its component"
                )
            a.setInterfaceType("public")
            b.setInterfaceType("public")
            libcellml.Variable.addEquivalence(a, b)

    _join_variable_of_integration(model, components.values())
    for entry in modules:
        if entry[1] in components:
            apply_parameterisation(components[entry[1]], entry)
    _apply_boundary_conditions(components, boundary)
    model.linkUnits()
    return model


def _apply_boundary_conditions(
    components: dict[str, libcellml.Component],
    boundary: dict[tuple[str, str], tuple[float, str]],
) -> tuple[str, ...]:
    """Fix the open entrances, returning the ones that were already supplied."""
    already: list[str] = []
    for (module, name), (value, _why) in boundary.items():
        component = components.get(module)
        if component is None:
            continue
        variable = component.variable(name)
        if variable is None:
            raise ReferenceDrift(
                f"{module} has no variable {name!r} to hold a boundary condition"
            )
        if _equivalence_set_is_initialised(variable):
            already.append(f"{module}.{name}")
            continue
        variable.setInitialValue(repr(float(value)))
    return tuple(already)


def apply_parameterisation(
    component: libcellml.Component, entry: ModuleEntry
) -> tuple[str, ...]:
    """Set the module's default parameter values, returning what was skipped.

    The modules declare their parameters but carry no values: the values live
    in `parameterisations/default/default_parameters.json`, and without them
    the composed model is underconstrained -- libcellml reports every one as
    "The type of variable ... is unknown" and yields no states.

    Two kinds of entry are skipped. Any variable taking part in a
    connection: its value comes from the connection, and the parameter files
    list port variables too (gas_transport_simple's `C_O2_in`,
    venous_gas_mixing's `v`), because each module is parameterised to run
    alone. Initialising one of those makes the composed model
    *overconstrained* -- the variable then has both a value and an equation
    computing it -- and the complaint surfaces several modules away from the
    file that caused it. And a value of `"TODO"`, which is how the library
    writes "the harness supplies this": set literally it makes the model
    invalid rather than merely underconstrained, hiding every other finding
    behind a parse complaint.
    """
    parameters = module_parameters(*entry)
    skipped: list[str] = []

    specs: dict[str, Any] = {}
    for key, value in parameters.items():
        if key == "schema_version":
            continue
        if key == "global":
            specs.update(value)
        else:
            specs[key] = value

    for name, spec in specs.items():
        variable = component.variable(name)
        if variable is None:
            skipped.append(name)
            continue
        if variable.equivalentVariableCount() or variable.initialValue():
            skipped.append(name)
            continue
        value = spec["value"]
        if not isinstance(value, (int, float)) or isinstance(value, bool):
            skipped.append(name)
            continue
        variable.setInitialValue(repr(float(value)))

    return tuple(skipped)


def _equivalence_set_is_initialised(variable: libcellml.Variable) -> bool:
    """Whether this variable or anything equivalent to it already has a value."""
    if variable.initialValue():
        return True
    return any(
        variable.equivalentVariable(index).initialValue()
        for index in range(variable.equivalentVariableCount())
    )


def _join_variable_of_integration(model: libcellml.Model, components: Any) -> None:
    """Make every component's `t` the same variable.

    Each module declares its own variable of integration, because each is
    written to stand alone. CellML allows exactly one: left unjoined, the
    analyser reports "Variable 't' in component A and variable 't' in
    component B cannot both be the variable of integration" once per equation
    that uses it, and yields no states. Joining them is not a modelling
    choice -- it is what makes several modules one system in the same time.
    """
    anchor: libcellml.Variable | None = None
    for component in components:
        clock = component.variable(VARIABLE_OF_INTEGRATION)
        if clock is None:
            continue
        clock.setInterfaceType("public")
        if anchor is None:
            anchor = clock
        else:
            libcellml.Variable.addEquivalence(anchor, clock)


def compose_respiratory_loop() -> libcellml.Model:
    """The pinned modules composed into the closed cardiopulmonary loop."""
    return compose(loop_modules(), RESPIRATORY_LOOP, name="eva_respiratory_reference")


#: The rig pulmonary_GE's own tests.yaml describes, and the only
#: configuration the pinned validation targets apply to: "steady pulmonary
#: flow (pp_I terminal, 5 L/min), constant mixed-venous blood
#: (gas_transport_simple held at 15/53 ml/dl), an arterial
#: gas_transport_simple sink, respiratory_gas_transport and the
#: simple_lung_bg lung (library values)".
#:
#: It is open where the loop is closed: the mixed-venous point is held rather
#: than produced by tissue, so the lung is tested against a fixed load. The
#: closed loop is the physiological system; this is the measurement.
PULMONARY_RIG: tuple[Connection, ...] = (
    Connection(_AFFERENT, _EFFERENT, "efferent_respiratory_port"),
    Connection(_EFFERENT, _MECHANICS, "respiratory_rate_port"),
    Connection(_EFFERENT, _MECHANICS, "respiratory_lung_muscle_pressure_port"),
    Connection(_MECHANICS, _THORAX, "thoracic_pressure_port"),
    Connection(_GAS_TRANSPORT, _MECHANICS, "lung_flow_and_volume_port"),
    Connection(
        _PULMONARY_GE, _GAS_TRANSPORT, "gas_volume_rate_and_partial_pressure_port"
    ),
    Connection(_PULMONARY_GE, _ARTERIAL, "gas_port"),
    Connection(_ARTERIAL, _AFFERENT, "partial_pressure_port"),
)

#: What the rig holds fixed, each with its source.
RIG_BOUNDARY: dict[tuple[str, str], tuple[float, str]] = {
    ("afferent_to_respiratory_efferent", "f_apc"): (
        3.7,
        "The module's own f_apc_nom (Magosso 2001): at rest the peripheral "
        "chemoreceptor fires at its nominal rate.",
    ),
    ("pulmonary_GE", "v"): (
        8.3333333333333e-05,
        "5 L/min, the steady pulmonary flow the rig's own description names.",
    ),
    ("pulmonary_GE", "C_O2_v"): (
        0.15,
        "Mixed venous oxygen content 15 ml/dl = 0.15 ml/ml, from "
        "albanese2014physiology Table 2-12 via the library's SOURCES.md.",
    ),
    ("pulmonary_GE", "C_CO2_v"): (
        0.53,
        "Mixed venous carbon dioxide content 53 ml/dl = 0.53 ml/ml, same "
        "table and same source.",
    ),
    ("gas_transport_simple", "v"): (
        8.3333333333333e-05,
        "The arterial sink carries the same steady flow.",
    ),
}


def compose_pulmonary_rig() -> libcellml.Model:
    """The library's own validation rig, composed from the pinned modules."""
    modules: list[ModuleEntry] = []
    for connection in PULMONARY_RIG:
        for entry in (connection.source, connection.target):
            if entry not in modules:
                modules.append(entry)
    return compose(
        tuple(modules),
        PULMONARY_RIG,
        name="eva_pulmonary_rig",
        boundary=RIG_BOUNDARY,
    )
