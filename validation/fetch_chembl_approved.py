"""Download the approved small-molecule set used by benchmark_chembl.py.

The molecules come from the ChEMBL web services at EMBL-EBI: every entry with
max_phase 4 (approved) and molecule_type "Small molecule" that has a structure.
Each record keeps its ChEMBL id, preferred name, route flags, year of first approval
and canonical SMILES.

ChEMBL data is released under CC BY-SA 3.0 while this package is MIT licensed, so the
set is downloaded into data/public/ (not tracked by git) rather than redistributed here.
Cite ChEMBL if you publish anything derived from it.

Run (takes a few minutes, about 3,300 molecules):

    python validation/fetch_chembl_approved.py
"""

import csv
import json
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TARGET = ROOT / "data" / "public" / "chembl_approved.csv"
BASE = ("https://www.ebi.ac.uk/chembl/api/data/molecule.json"
        "?max_phase=4&molecule_type=Small%20molecule&limit=1000&offset=")
FIELDS = ["chembl_id", "name", "oral", "parenteral", "topical", "first_approval", "smiles"]


def fetch_page(offset: int) -> dict:
    with urllib.request.urlopen(BASE + str(offset), timeout=120) as response:
        return json.load(response)


def main() -> int:
    if TARGET.exists():
        print(f"already present: {TARGET.relative_to(ROOT)} (delete it to re-download)")
        return 0

    rows, offset = [], 0
    while True:
        try:
            page = fetch_page(offset)
        except (urllib.error.URLError, TimeoutError, OSError) as exc:
            print(f"download failed at offset {offset}: {exc}")
            return 1
        for molecule in page["molecules"]:
            smiles = (molecule.get("molecule_structures") or {}).get("canonical_smiles")
            if not smiles:
                continue
            rows.append({"chembl_id": molecule["molecule_chembl_id"],
                         "name": molecule.get("pref_name") or "",
                         "oral": molecule.get("oral"),
                         "parenteral": molecule.get("parenteral"),
                         "topical": molecule.get("topical"),
                         "first_approval": molecule.get("first_approval") or "",
                         "smiles": smiles})
        offset += 1000
        print(f"  {len(rows)} molecules so far", flush=True)
        if not page["page_meta"].get("next"):
            break
        time.sleep(0.3)

    TARGET.parent.mkdir(parents=True, exist_ok=True)
    with TARGET.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(rows)
    print(f"written: {TARGET.relative_to(ROOT)} ({len(rows)} molecules)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
