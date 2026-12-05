"""Parasite-stage assignment from assay text — protocol section 4.

The stage is the single most consequential piece of curation: an
intracellular-amastigote assay and a promastigote assay are different tasks.
The rules are keyword-based, conservative, and auditable. Anything that does
not match cleanly becomes `unknown` and is excluded from T1 and T2 rather
than guessed into one of them.
"""
from __future__ import annotations

import re

INTRACELLULAR = re.compile(
    r"intracellular|infected\s+(macrophage|mouse|human|thp-?1|raw)|amastigote[s]?\s+in\s+",
    re.I,
)
AXENIC = re.compile(r"axenic", re.I)
AMASTIGOTE = re.compile(r"amastigote", re.I)
PROMASTIGOTE = re.compile(r"promastigote", re.I)


def classify(text: str | None) -> str:
    """-> intracellular_amastigote | axenic_amastigote | promastigote | unknown"""
    if not text:
        return "unknown"
    has_ama, has_pro = bool(AMASTIGOTE.search(text)), bool(PROMASTIGOTE.search(text))
    if has_ama and has_pro:
        return "unknown"                      # one description covering both: not assignable
    if has_ama:
        if AXENIC.search(text):
            return "axenic_amastigote"
        if INTRACELLULAR.search(text):
            return "intracellular_amastigote"
        return "unknown"                      # amastigote with no form stated
    if has_pro:
        return "promastigote"
    return "unknown"
