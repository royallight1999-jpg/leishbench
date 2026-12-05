"""Pull Leishmania bioactivity from ChEMBL — protocol section 2.

The database version is pinned at pull time and written next to the data.
Nothing is edited by hand; re-running this script is the only way to refresh,
and a refresh mid-study invalidates comparability.

Verified against ChEMBL_37 (released 2026-05-01) on 2026-12-03.
"""
from __future__ import annotations

import argparse
import json
import time
import urllib.parse
import urllib.request
from pathlib import Path

BASE = "https://www.ebi.ac.uk/chembl/api/data"
UA = {"User-Agent": "LeishBench/1.0 (research; contact in repository)"}
PAGE = 1000


def _get(url: str, retries: int = 4, pause: float = 2.0) -> dict:
    last: Exception | None = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=90) as fh:
                return json.loads(fh.read().decode())
        except Exception as exc:  # pragma: no cover - network
            last = exc
            time.sleep(pause * (attempt + 1))
    raise RuntimeError(f"GET failed after {retries} attempts: {url}") from last


def chembl_version() -> dict:
    return _get(f"{BASE}/status.json")


def iter_assay_ids(organism: str) -> list[str]:
    """Leishmania assay ids from the ASSAY endpoint.

    The activity endpoint is useless for this: `assay_organism__icontains` is not
    one of its filters and ChEMBL ignores unknown filters SILENTLY, returning the
    whole activity table (24.5M rows, none of them Leishmania). Its
    `target_organism__icontains` is a filter but times out. Verified 2026-12-03
    against ChEMBL_37.
    """
    ids: list[str] = []
    offset = 0
    while True:
        q = urllib.parse.urlencode(
            {"assay_organism__icontains": organism, "limit": PAGE,
             "offset": offset, "format": "json"}
        )
        page = _get(f"{BASE}/assay.json?{q}")
        rows = page.get("assays", [])
        if not rows:
            break
        for row in rows:
            org = row.get("assay_organism") or ""
            if organism.lower() not in org.lower():      # filter must have applied
                raise RuntimeError(
                    f"assay {row.get('assay_chembl_id')} has assay_organism={org!r}: "
                    "the organism filter did not apply — refusing to build on it"
                )
            ids.append(row["assay_chembl_id"])
        offset += PAGE
        if not page.get("page_meta", {}).get("next"):
            break
    return ids


def iter_activities(organism: str, limit: int | None = None):
    """Activities of those assays, fetched in batches of assay ids."""
    assay_ids = iter_assay_ids(organism)
    print(f"{len(assay_ids)} {organism} assays")
    seen = 0
    for i in range(0, len(assay_ids), 20):
        batch = assay_ids[i : i + 20]
        offset = 0
        while True:
            q = urllib.parse.urlencode(
                {"assay_chembl_id__in": ",".join(batch), "limit": PAGE,
                 "offset": offset, "format": "json"}
            )
            page = _get(f"{BASE}/activity.json?{q}")
            rows = page.get("activities", [])
            if not rows:
                break
            for row in rows:
                yield row
                seen += 1
                if limit and seen >= limit:
                    return
            offset += PAGE
            if not page.get("page_meta", {}).get("next"):
                break


def main() -> None:
    ap = argparse.ArgumentParser(description="Pull Leishmania activities from ChEMBL")
    ap.add_argument("--organism", default="Leishmania")
    ap.add_argument("--out", type=Path, default=Path("data/raw"))
    ap.add_argument("--limit", type=int, default=None, help="cap rows (for a smoke test)")
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    version = chembl_version()
    (args.out / "chembl_version.json").write_text(
        json.dumps({"status": version, "pulled_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}, indent=1)
    )

    rows = list(iter_activities(args.organism, args.limit))
    # document_year is already a field on the activity record (ChEMBL_37) — no second pass

    path = args.out / "chembl_activities.jsonl"
    with path.open("w") as fh:
        for r in rows:
            fh.write(json.dumps(r) + "\n")
    print(f"{len(rows)} activities -> {path}; ChEMBL {version.get('chembl_db_version')}")


if __name__ == "__main__":
    main()
