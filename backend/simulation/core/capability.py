"""What a module says it uses, checked against what its declarations show.

Contract V1 enforced structure: a module could not reach a pool or publish a
signal it had not declared. V2 adds features -- transport, declarable
conservation, state-triggered events, delayed signals, explicit unit
conversion, implicit signal cycles -- and each is a way for a module to ask
the engine for behaviour beyond integrating a right-hand side.

A capability is the module's claim about which of those it uses. The claim is
worth nothing unless something checks it, so `OrganSimulator.used_capabilities`
derives the answer from the module's own declarations and the engine refuses
any module whose claim and declarations disagree, in either direction. An
author cannot forget to declare a feature they use, and cannot leave a
declaration behind after removing the feature.
"""

from __future__ import annotations

from enum import Enum

__all__ = ["CONSENT_ONLY", "Capability", "UndeclaredCapability"]


class Capability(str, Enum):
    """A contract V2 feature a module may use."""

    #: Moves mass between two pools as one declared transfer.
    TRANSPORT = "transport"
    #: Declares a quantity whose conservation a validator can check.
    CONSERVATION = "conservation"
    #: Declares events found by state, not by time.
    STATE_EVENTS = "state events"
    #: Consumes a signal as it stood some time ago.
    DELAYED_SIGNALS = "delayed signals"
    #: Declares a conversion applied to a signal at the boundary.
    UNIT_CONVERSION = "unit conversion"
    #: Takes part in a signal cycle solved to a fixed point each evaluation.
    IMPLICIT_SIGNALS = "implicit signals"


#: Capabilities a module may declare without using, because they are
#: consent rather than use. Whether a module takes part in a signal cycle
#: is a property of the assembled system, not of the module: it cannot
#: know, so declaring willingness and then not being in one is correct.
#: The reverse -- using the feature without declaring it -- is still
#: refused, so the asymmetry costs nothing.
CONSENT_ONLY: frozenset[Capability] = frozenset({Capability.IMPLICIT_SIGNALS})


class UndeclaredCapability(Exception):
    """A module's capability claim does not match what it declares."""
