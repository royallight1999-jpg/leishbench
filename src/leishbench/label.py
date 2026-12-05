"""Labelling — protocol section 4.

Heterogeneous readouts are never merged into one task. Dose-response values
(IC50/EC50) and percent-inhibition readouts live in different tasks, and the
grey zone between active and inactive is excluded from the binary tasks
rather than being forced to one side.
"""
from __future__ import annotations

import math
from collections import defaultdict
from dataclasses import dataclass
from typing import Iterable, Sequence

UNIT_TO_UM = {"uM": 1.0, "µM": 1.0, "nM": 1e-3, "mM": 1e3, "M": 1e6, "pM": 1e-6}

# Mass-per-volume units appear in ChEMBL under several spellings. Converting them
# needs a molecular weight and adds error nobody measures, so dose-response tasks
# exclude them and the count is reported. Protocol section 4.
MASS_UNITS = {"ug.mL-1", "ug ml-1", "ug/ml", "mg.kg-1", "mg kg-1", "nmol/L"} - {"nmol/L"}

DOSE_RESPONSE = {"IC50", "EC50", "XC50", "Potency"}
PERCENT = {"Inhibition", "Activity", "Percent_Inhibition"}


@dataclass
class Record:
    skeleton: str
    smiles: str
    species: str
    stage: str              # intracellular_amastigote | promastigote | axenic_amastigote | unknown
    readout_type: str
    value: float
    units: str
    concentration_um: float | None
    assay_id: str
    document_id: str
    year: int | None
    source: str
    has_metal: bool = False


def to_micromolar(value: float, units: str) -> float | None:
    factor = UNIT_TO_UM.get(units)
    return None if factor is None else value * factor


def p_value(um: float) -> float:
    """pIC50 from a micromolar concentration."""
    return -math.log10(um * 1e-6)


def task_of(rec: Record) -> str | None:
    if rec.readout_type in DOSE_RESPONSE:
        if rec.stage == "intracellular_amastigote":
            return "T1"
        if rec.stage == "promastigote":
            return "T2"
        return None
    if rec.readout_type in PERCENT:
        return "T3" if rec.concentration_um is not None else None
    return None


def binary_label(um: float, active_max: float, inactive_min: float) -> int | None:
    if um <= active_max:
        return 1
    if um >= inactive_min:
        return 0
    return None  # grey zone


def resolve(
    records: Iterable[Record],
    *,
    active_max_um: float,
    inactive_min_um: float,
    percent_inhibition_active: float,
    conflict_fold_threshold: float,
) -> tuple[list[dict], list[dict]]:
    """Group, resolve conflicts, and emit one labelled row per (task, molecule).

    Returns (rows, conflicts). Conflicts are dropped from the rows and logged.
    """
    buckets: dict[tuple, list[Record]] = defaultdict(list)
    for rec in records:
        task = task_of(rec)
        if task is None:
            continue
        buckets[(task, rec.skeleton, rec.species, rec.stage, rec.readout_type)].append(rec)

    rows: list[dict] = []
    conflicts: list[dict] = []

    for (task, skeleton, species, stage, readout), group in buckets.items():
        if task == "T3":
            fracs = [r.value for r in group]
            label = int(_median(fracs) >= percent_inhibition_active)
            rows.append(_row(task, group, label=label, value=_median(fracs)))
            continue

        ums = [u for u in (to_micromolar(r.value, r.units) for r in group) if u and u > 0]
        if not ums:
            continue
        lo, hi = min(ums), max(ums)
        if hi / lo > conflict_fold_threshold:
            conflicts.append(
                {
                    "task": task, "skeleton": skeleton, "species": species, "stage": stage,
                    "readout": readout, "n": len(ums), "min_um": lo, "max_um": hi,
                    "fold": hi / lo, "reason": "spread_above_threshold",
                    "sources": sorted({r.source for r in group}),
                }
            )
            continue

        labels = {binary_label(u, active_max_um, inactive_min_um) for u in ums}
        if 0 in labels and 1 in labels:
            conflicts.append(
                {"task": task, "skeleton": skeleton, "species": species, "stage": stage,
                 "readout": readout, "n": len(ums), "reason": "direction_conflict",
                 "sources": sorted({r.source for r in group})}
            )
            continue

        med = _median(ums)
        label = binary_label(med, active_max_um, inactive_min_um)
        # the grey zone is excluded from the binary tasks and kept only for regression
        if label is not None:
            rows.append(_row(task, group, label=label, value=med, p_value=p_value(med)))
        if task == "T1":
            rows.append(_row("T4", group, label=None, value=med, p_value=p_value(med)))

    return rows, conflicts


def _median(xs: Sequence[float]) -> float:
    s = sorted(xs)
    n = len(s)
    return s[n // 2] if n % 2 else (s[n // 2 - 1] + s[n // 2]) / 2


def _row(task: str, group: list[Record], *, label, value, p_value=None) -> dict:
    first = group[0]
    return {
        "task": task,
        "skeleton": first.skeleton,
        "smiles": first.smiles,
        "species": first.species,
        "stage": first.stage,
        "readout_type": first.readout_type,
        "label": label,
        "value": value,
        "p_value": p_value,
        "n_measurements": len(group),
        "assay_ids": sorted({r.assay_id for r in group}),
        "document_ids": sorted({r.document_id for r in group}),
        "year": min([r.year for r in group if r.year] or [0]) or None,
        "sources": sorted({r.source for r in group}),
        "has_metal": any(r.has_metal for r in group),
    }
