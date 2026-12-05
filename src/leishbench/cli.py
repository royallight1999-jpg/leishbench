"""LeishBench pipeline — build, split, audit.

  python -m leishbench.cli build
  python -m leishbench.cli splits
  python -m leishbench.cli audit

Every stage writes a report; the reports are part of the deliverable, not a
by-product. See the protocol document for what each number means.
"""
from __future__ import annotations

import argparse
import csv
import json
from collections import Counter
from pathlib import Path

import yaml

from .label import MASS_UNITS, Record, resolve
from .leakage import audit as leakage_audit
from .splits import check_test_actives, split, write_indices
from .stage import classify
from .standardize import Attrition, standardise

ROOT = Path(__file__).resolve().parents[2]
BINARY_TASKS = ("T1", "T2", "T3")


def load_config(path: Path) -> dict:
    return yaml.safe_load(path.read_text())


def _chembl_records(
    path: Path, cfg: dict, att: Attrition, stages: Counter, skipped: Counter
) -> list[Record]:
    """Records fit for the antileishmanial tasks.

    An assay whose ORGANISM is Leishmania still carries activities measured
    against other organisms: in a 600-activity sample of ChEMBL_37, 227 had
    target_organism = Homo sapiens (counter-screens and cytotoxicity) and 175
    had none (whole-cell phenotypic work, which is what T1 and T2 want).
    Inhibiting human DHFR is not antileishmanial activity, so a named
    non-Leishmania target is excluded here and kept for the selectivity column.
    """
    out: list[Record] = []
    std = cfg["standardize"]
    for line in path.read_text().splitlines():
        act = json.loads(line)
        smiles = act.get("canonical_smiles")
        value = act.get("standard_value")
        if not smiles or value is None:
            skipped["no_structure_or_value"] += 1
            continue

        org = act.get("target_organism")
        if org and "leishmania" not in org.lower():
            skipped[f"non_leishmania_target:{org}"] += 1
            continue

        if act.get("data_validity_comment"):      # ChEMBL's own flag on the record
            skipped[f"chembl_flag:{act['data_validity_comment']}"] += 1
            continue

        if act.get("standard_units") in MASS_UNITS:
            skipped["mass_per_volume_units"] += 1
            continue
        s = standardise(
            smiles,
            organic_elements=std["organic_elements"],
            mw_min=std["mw_min"],
            mw_max=std["mw_max"],
            max_heavy_atoms_counterion=std["max_heavy_atoms_counterion"],
            tautomer_canonicalize=std["tautomer_canonicalize"],
            attrition=att,
        )
        if s.skeleton is None:
            continue
        stage = classify(act.get("assay_description"))
        stages[stage] += 1
        out.append(
            Record(
                skeleton=s.skeleton, smiles=s.smiles, species=act.get("target_organism")
                or act.get("assay_organism") or "unknown",
                stage=stage, readout_type=act.get("standard_type") or "unknown",
                value=float(value), units=act.get("standard_units") or "",
                concentration_um=None, assay_id=act.get("assay_chembl_id") or "",
                document_id=act.get("document_chembl_id") or "",
                year=act.get("document_year"), source="chembl", has_metal=s.has_metal,
            )
        )
    return out


def cmd_build(cfg: dict, args) -> None:
    raw = Path(args.raw)
    att, stages, skipped = Attrition(), Counter(), Counter()
    records: list[Record] = []

    chembl = raw / "chembl_activities.jsonl"
    if chembl.exists():
        records += _chembl_records(chembl, cfg, att, stages, skipped)
    else:
        print(f"! {chembl} missing — run pull_chembl first")

    lab = cfg["labels"]
    rows, conflicts = resolve(
        records,
        active_max_um=lab["active_max_um"],
        inactive_min_um=lab["inactive_min_um"],
        percent_inhibition_active=lab["percent_inhibition_active"],
        conflict_fold_threshold=lab["conflict_fold_threshold"],
    )

    out = Path(args.interim)
    out.mkdir(parents=True, exist_ok=True)
    with (out / "rows.jsonl").open("w") as fh:
        for r in rows:
            fh.write(json.dumps(r) + "\n")

    reports = Path(args.reports)
    reports.mkdir(parents=True, exist_ok=True)
    with (reports / "attrition.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["step", "records", "unique_structures"])
        w.writeheader()
        w.writerows(att.to_rows())
    (reports / "attrition_reasons.json").write_text(json.dumps(dict(att.reasons), indent=1))
    (reports / "stage_assignment.json").write_text(json.dumps(dict(stages), indent=1))
    (reports / "skipped_records.json").write_text(json.dumps(dict(skipped), indent=1))
    with (reports / "conflicts.jsonl").open("w") as fh:
        for c in conflicts:
            fh.write(json.dumps(c) + "\n")

    per_task = Counter(r["task"] for r in rows)
    metals = sum(1 for r in rows if r["has_metal"])
    print(f"rows={len(rows)} per_task={dict(per_task)} conflicts={len(conflicts)} metal_rows={metals}")
    print(f"stages={dict(stages)}")
    print(f"skipped={sum(skipped.values())} kinds={len(skipped)}")


def _load_rows(path: Path) -> list[dict]:
    return [json.loads(l) for l in path.read_text().splitlines()]


def cmd_splits(cfg: dict, args) -> None:
    rows_all = _load_rows(Path(args.interim) / "rows.jsonl")
    sp, out_dir = cfg["splits"], Path(args.splits)
    summary = []
    for task in BINARY_TASKS:
        rows = [r for r in rows_all if r["task"] == task and r["label"] is not None]
        if not rows:
            continue
        for regime in sp["regimes"]:
            for seed in sp["seeds"]:
                parts = split(rows, regime, seed, sp["ratios"])
                n_act = check_test_actives(rows, parts, sp["min_actives_in_test"])
                usable = n_act >= sp["min_actives_in_test"]
                write_indices(
                    out_dir / f"{task}_{regime}_s{seed}.json", rows, parts,
                    {"task": task, "regime": regime, "seed": seed,
                     "protocol_version": cfg["protocol_version"],
                     "test_actives": n_act, "usable": usable},
                )
                summary.append({"task": task, "regime": regime, "seed": seed,
                                "sizes": {k: len(v) for k, v in parts.items()},
                                "test_actives": n_act, "usable": usable})
    Path(args.reports).mkdir(parents=True, exist_ok=True)
    (Path(args.reports) / "splits_summary.json").write_text(json.dumps(summary, indent=1))
    bad = [s for s in summary if not s["usable"]]
    print(f"{len(summary)} splits written; {len(bad)} below the test-actives floor")


def cmd_audit(cfg: dict, args) -> None:
    rows_all = _load_rows(Path(args.interim) / "rows.jsonl")
    edges = cfg["leakage"]["novelty_tiers"]
    report = {}
    for path in sorted(Path(args.splits).glob("*.json")):
        payload = json.loads(path.read_text())
        meta = payload["meta"]
        rows = [r for r in rows_all if r["task"] == meta["task"] and r["label"] is not None]
        by_key = {r["skeleton"]: i for i, r in enumerate(rows)}
        parts = {k: [by_key[s] for s in v if s in by_key] for k, v in payload["partitions"].items()}
        report[path.stem] = leakage_audit(rows, parts, tier_edges=edges)
    Path(args.reports).mkdir(parents=True, exist_ok=True)
    (Path(args.reports) / "leakage.json").write_text(json.dumps(report, indent=1))
    print(f"audited {len(report)} splits -> {args.reports}/leakage.json")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("command", choices=["build", "splits", "audit"])
    ap.add_argument("--config", default=str(ROOT / "config.yaml"))
    ap.add_argument("--raw", default=str(ROOT / "data/raw"))
    ap.add_argument("--interim", default=str(ROOT / "data/interim"))
    ap.add_argument("--splits", default=str(ROOT / "data/splits"))
    ap.add_argument("--reports", default=str(ROOT / "reports"))
    args = ap.parse_args()
    cfg = load_config(Path(args.config))
    {"build": cmd_build, "splits": cmd_splits, "audit": cmd_audit}[args.command](cfg, args)


if __name__ == "__main__":
    main()
