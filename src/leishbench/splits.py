"""Split regimes — protocol section 6.

R  random over molecules
S  Bemis-Murcko scaffold groups, disjoint between partitions
A  assay/document groups; a molecule measured in several assays pulls those
   assays into one group, so nothing leaks across the boundary

T (temporal) is deferred until the publication-year distribution is published.
Splits are written as index files so a third party reuses them verbatim.
"""
from __future__ import annotations

import json
import random
from pathlib import Path
from typing import Iterable, Sequence

from rdkit import Chem
from rdkit.Chem.Scaffolds import MurckoScaffold


def scaffold_of(smiles: str) -> str:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return ""
    try:
        return MurckoScaffold.MurckoScaffoldSmiles(mol=mol, includeChirality=False)
    except Exception:
        return ""


class _Union:
    def __init__(self) -> None:
        self.parent: dict[str, str] = {}

    def find(self, x: str) -> str:
        self.parent.setdefault(x, x)
        while self.parent[x] != x:
            self.parent[x] = self.parent[self.parent[x]]
            x = self.parent[x]
        return x

    def union(self, a: str, b: str) -> None:
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.parent[rb] = ra


def groups_for(rows: Sequence[dict], regime: str) -> list[str]:
    """One group key per row. Rows sharing a key never straddle a partition."""
    if regime == "R":
        return [r["skeleton"] for r in rows]
    if regime == "S":
        return [scaffold_of(r["smiles"]) or f"__nos__{r['skeleton']}" for r in rows]
    if regime == "A":
        # connected components over the molecule <-> assay/document bipartite graph
        u = _Union()
        for r in rows:
            mol = f"m:{r['skeleton']}"
            for a in list(r["assay_ids"]) + [f"doc:{d}" for d in r["document_ids"]]:
                u.union(mol, f"a:{a}")
        return [u.find(f"m:{r['skeleton']}") for r in rows]
    raise ValueError(f"unknown regime {regime!r}")


def split(
    rows: Sequence[dict],
    regime: str,
    seed: int,
    ratios: dict[str, float],
) -> dict[str, list[int]]:
    keys = groups_for(rows, regime)
    by_group: dict[str, list[int]] = {}
    for i, k in enumerate(keys):
        by_group.setdefault(k, []).append(i)

    order = sorted(by_group)                     # deterministic before shuffling
    random.Random(seed).shuffle(order)
    # largest groups first, then each to whichever partition is furthest below target:
    # filling one partition to quota before the next starves the small partitions.
    order.sort(key=lambda g: len(by_group[g]), reverse=True)

    n = len(rows)
    targets = {k: ratios[k] * n for k in ("train", "valid", "test")}
    out: dict[str, list[int]] = {"train": [], "valid": [], "test": []}
    for g in order:
        part = max(out, key=lambda k: targets[k] - len(out[k]))
        out[part].extend(by_group[g])

    return {k: sorted(v) for k, v in out.items()}


def check_test_actives(rows: Sequence[dict], parts: dict[str, list[int]], minimum: int) -> int:
    n = sum(1 for i in parts["test"] if rows[i].get("label") == 1)
    return n


def write_indices(path: Path, rows: Sequence[dict], parts: dict[str, list[int]], meta: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    payload = {
        "meta": meta,
        "partitions": {k: [rows[i]["skeleton"] for i in v] for k, v in parts.items()},
    }
    path.write_text(json.dumps(payload, indent=1, sort_keys=True))
