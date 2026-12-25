# EVA — Embodied Virtual Anatomy

A multi-scale computational human simulation platform.

## What this repository currently contains

EVA's long-term design spans molecular, cellular, tissue, organ and whole-body
scales. **Almost none of that is implemented yet.** This repository is at its
first vertical slice.

That slice — Reference Experiment 001 — takes a published whole-body
glucose–insulin model (Dalla Man, Rizza & Cobelli 2007), partitions it across
independent organ modules that exchange glucose and insulin only through a
coupling engine, and proves the partitioned system reproduces the original.

The point is not the glucose model, which already exists. The point is that
the organ contract, the state representation and the coupling engine are
validated against a system whose correct answer is known, before anything else
is built on them.

**What EVA can and cannot currently claim is recorded in the model coverage
registry** (`backend/registry/`). Every organ and scale not implemented is
listed there explicitly, and any simulation output that depends on an
unvalidated component says so in that output.

## Documents

- Design: [`docs/superpowers/specs/2026-12-24-eva-glucose-slice-design.md`](docs/superpowers/specs/2026-12-24-eva-glucose-slice-design.md)
- Implementation plan: [`docs/superpowers/plans/2026-12-24-eva-glucose-slice.md`](docs/superpowers/plans/2026-12-24-eva-glucose-slice.md)

## Requirements

Python 3.11 (pinned — see the design document, section 12) and [uv](https://docs.astral.sh/uv/).

```bash
uv sync
uv run pytest
```

## Scientific status

This is research software under construction. It is not a clinical tool, not a
patient digital twin, and makes no individual-level predictions.
