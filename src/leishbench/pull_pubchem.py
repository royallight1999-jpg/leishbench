"""Pull a PubChem bioassay as CSV — protocol section 2 (AID 1063, AID 1258).

AID 1063 is large (196,173 substances); expect a slow download. As with the
ChEMBL puller, this has not been run from the development sandbox.
"""
from __future__ import annotations

import argparse
import time
import urllib.request
from pathlib import Path

BASE = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
UA = {"User-Agent": "LeishBench/1.0 (research; contact in repository)"}


def fetch(aid: int, out_dir: Path) -> Path:
    out_dir.mkdir(parents=True, exist_ok=True)
    url = f"{BASE}/assay/aid/{aid}/CSV"
    dest = out_dir / f"pubchem_aid{aid}.csv"
    req = urllib.request.Request(url, headers=UA)
    with urllib.request.urlopen(req, timeout=900) as fh, dest.open("wb") as out:
        while chunk := fh.read(1 << 20):
            out.write(chunk)
    (out_dir / f"pubchem_aid{aid}.meta.txt").write_text(
        f"url={url}\npulled_at={time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}\n"
    )
    return dest


def main() -> None:
    ap = argparse.ArgumentParser(description="Download PubChem assays as CSV")
    ap.add_argument("--aids", type=int, nargs="+", default=[1063, 1258])
    ap.add_argument("--out", type=Path, default=Path("data/raw"))
    args = ap.parse_args()
    for aid in args.aids:
        path = fetch(aid, args.out)
        print(f"AID {aid} -> {path} ({path.stat().st_size/1e6:.1f} MB)")


if __name__ == "__main__":
    main()
