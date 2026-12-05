"""Leakage measurement — protocol section 5.

Leakage is measured and reported layer by layer, never silently removed:
L1 exact duplicates, L2 near analogues, L3 the same molecule across assays,
L4 matched pairs that straddle a partition.
"""
from __future__ import annotations

from collections import Counter
from typing import Sequence

from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator

from .splits import scaffold_of


def fingerprints(smiles: Sequence[str], radius: int = 2, n_bits: int = 2048):
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=radius, fpSize=n_bits)
    out = []
    for s in smiles:
        mol = Chem.MolFromSmiles(s)
        out.append(gen.GetFingerprint(mol) if mol is not None else None)
    return out


def max_similarity(test_fps, train_fps) -> list[float]:
    """Highest Tanimoto from each test molecule to any training molecule."""
    train = [f for f in train_fps if f is not None]
    sims = []
    for f in test_fps:
        if f is None or not train:
            sims.append(float("nan"))
            continue
        sims.append(max(DataStructs.BulkTanimotoSimilarity(f, train)))
    return sims


def novelty_tier(sim: float, edges: Sequence[float]) -> str:
    hi, mid, lo = edges                       # e.g. 0.9, 0.7, 0.5
    if sim != sim:                            # NaN
        return "unknown"
    if sim >= hi:
        return f">={hi}"
    if sim >= mid:
        return f"{mid}-{hi}"
    if sim >= lo:
        return f"{lo}-{mid}"
    return f"<{lo}"


def audit(rows: Sequence[dict], parts: dict[str, list[int]], tier_edges=(0.9, 0.7, 0.5)) -> dict:
    """Return the leakage report for one split: L1-L4 plus the tier histogram."""
    train_i, test_i = parts["train"], parts["test"]
    train_keys = {rows[i]["skeleton"] for i in train_i}
    test_keys = {rows[i]["skeleton"] for i in test_i}

    l1 = len(train_keys & test_keys)

    train_fps = fingerprints([rows[i]["smiles"] for i in train_i])
    test_fps = fingerprints([rows[i]["smiles"] for i in test_i])
    sims = max_similarity(test_fps, train_fps)
    tiers = Counter(novelty_tier(s, tier_edges) for s in sims)

    train_assays = {a for i in train_i for a in rows[i]["assay_ids"]}
    l3 = sum(
        1
        for i in test_i
        if rows[i]["skeleton"] in train_keys and set(rows[i]["assay_ids"]) - train_assays
    )

    train_scaffolds = {scaffold_of(rows[i]["smiles"]) for i in train_i}
    l4 = sum(1 for i in test_i if scaffold_of(rows[i]["smiles"]) in train_scaffolds)

    return {
        "L1_exact_duplicates": l1,
        "L3_assay_leakage": l3,
        "L4_shared_scaffold": l4,          # proxy for matched pairs; a true MMP count needs mmpdb
        "novelty_tiers": dict(tiers),
        "test_similarity": {
            "median": _median([s for s in sims if s == s]),
            "n": len(sims),
        },
    }


def _median(xs):
    if not xs:
        return None
    s = sorted(xs)
    n = len(s)
    return s[n // 2] if n % 2 else (s[n // 2 - 1] + s[n // 2]) / 2
