"""Chemical standardisation — protocol section 3.

The seven steps run in a fixed order; changing the order changes how many
molecules survive, and therefore the result. Every drop is counted so the
attrition table can be published.

Metal-containing compounds (antimonials included) are KEPT and flagged with
`has_metal`; they are never silently removed. See protocol section 3.
"""
from __future__ import annotations

from collections import Counter
from dataclasses import dataclass, field
from typing import Iterable

from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors
from rdkit.Chem.MolStandardize import rdMolStandardize
from rdkit.Chem.SaltRemover import SaltRemover

RDLogger.DisableLog("rdApp.*")

STEPS = (
    "parsed",
    "salts_stripped",
    "neutralised",
    "tautomer_canonical",
    "single_fragment",
    "keyed",
    "filters_applied",
)


@dataclass
class Standardised:
    smiles: str | None
    inchikey: str | None
    skeleton: str | None          # first InChIKey block — the identity key
    has_metal: bool = False
    metal_stripped: bool = False  # a metal was present before salt stripping and is now gone
    dropped_at: str | None = None
    reason: str | None = None


@dataclass
class Attrition:
    """Record count and unique-structure count after each step."""

    records: Counter = field(default_factory=Counter)
    reasons: Counter = field(default_factory=Counter)
    keys: dict[str, set[str]] = field(default_factory=dict)

    def passed(self, step: str, key: str | None = None) -> None:
        self.records[step] += 1
        if key is not None:
            self.keys.setdefault(step, set()).add(key)

    def dropped(self, step: str, reason: str) -> None:
        self.reasons[f"{step}:{reason}"] += 1

    def to_rows(self) -> list[dict[str, object]]:
        return [
            {
                "step": s,
                "records": self.records.get(s, 0),
                "unique_structures": len(self.keys.get(s, ())) or None,
            }
            for s in STEPS
        ]


_SALT_REMOVER = SaltRemover()
_UNCHARGER = rdMolStandardize.Uncharger()
_TAUTOMER = rdMolStandardize.TautomerEnumerator()


# Alkali / alkaline-earth cations are counterions of ordinary salts: they are
# stripped like any salt. Every other non-organic element is treated as part of
# the active entity (antimonials, arsenicals, gold and platinum complexes) and
# the molecule is kept whole. Protocol section 3.
COUNTERION_METALS = frozenset({"Li", "Na", "K", "Rb", "Cs", "Mg", "Ca", "Sr", "Ba"})


def _elements(mol: Chem.Mol) -> set[str]:
    return {a.GetSymbol() for a in mol.GetAtoms()}


def _active_metals(mol: Chem.Mol, organic: set[str]) -> set[str]:
    return _elements(mol) - organic - COUNTERION_METALS


def standardise(
    smiles: str,
    *,
    organic_elements: Iterable[str],
    mw_min: float,
    mw_max: float,
    max_heavy_atoms_counterion: int = 5,
    tautomer_canonicalize: bool = True,
    attrition: Attrition | None = None,
) -> Standardised:
    organic = set(organic_elements)
    att = attrition or Attrition()

    # 1. parse
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        att.dropped("parsed", "unparseable")
        return Standardised(None, None, None, dropped_at="parsed", reason="unparseable")
    att.passed("parsed")

    has_metal = bool(_active_metals(mol, organic))
    metal_stripped = False

    if has_metal:
        # Metal entities (antimonials and the like) bypass salt stripping, neutralisation,
        # tautomer canonicalisation and the single-fragment rule. For a metallodrug the
        # counter-component IS part of the drug, and RDKit's SaltRemover strips the organic
        # component and leaves the bare metal. They are kept whole and flagged.
        for step in ("salts_stripped", "neutralised", "tautomer_canonical", "single_fragment"):
            att.passed(step)
    else:
        # 2. strip salts and solvents (standard list only — not "largest fragment")
        try:
            mol = _SALT_REMOVER.StripMol(mol, dontRemoveEverything=True)
        except Exception:  # pragma: no cover - rdkit edge cases
            pass
        frags = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=False)
        if len(frags) > 1:
            frags = tuple(
                f for f in frags
                if not (_elements(f) <= COUNTERION_METALS)      # drop bare counterions
            ) or frags
            big = [f for f in frags if f.GetNumHeavyAtoms() > max_heavy_atoms_counterion]
            if len(big) == 1:
                mol = big[0]
            else:
                att.dropped("salts_stripped", "mixture")
                return Standardised(None, None, None, dropped_at="salts_stripped", reason="mixture")
        att.passed("salts_stripped")

        # 3. neutralise
        try:
            mol = _UNCHARGER.uncharge(mol)
        except Exception:  # pragma: no cover
            att.dropped("neutralised", "uncharge_failed")
        att.passed("neutralised")

        # 4. canonical tautomer
        if tautomer_canonicalize:
            try:
                mol = _TAUTOMER.Canonicalize(mol)
            except Exception:
                att.dropped("tautomer_canonical", "tautomer_failed")
        att.passed("tautomer_canonical")

        # 5. one fragment only
        if len(Chem.GetMolFrags(mol)) > 1:
            att.dropped("single_fragment", "multi_fragment")
            return Standardised(None, None, None, dropped_at="single_fragment", reason="multi_fragment")
        att.passed("single_fragment")

    # 6. identity key
    try:
        Chem.SanitizeMol(mol)
        inchikey = Chem.MolToInchiKey(mol)
    except Exception:
        inchikey = ""
    if not inchikey:
        att.dropped("keyed", "no_inchikey")
        return Standardised(None, None, None, dropped_at="keyed", reason="no_inchikey")
    skeleton = inchikey.split("-")[0]
    att.passed("keyed", skeleton)

    # 7. filters — molecular weight only; elements are flagged, never excluded
    mw = Descriptors.MolWt(mol)
    if not (mw_min <= mw <= mw_max):
        att.dropped("filters_applied", "mw_out_of_range")
        return Standardised(None, None, None, dropped_at="filters_applied", reason="mw_out_of_range")
    att.passed("filters_applied", skeleton)

    return Standardised(
        smiles=Chem.MolToSmiles(mol),
        inchikey=inchikey,
        skeleton=skeleton,
        has_metal=has_metal,
        metal_stripped=metal_stripped,
    )
