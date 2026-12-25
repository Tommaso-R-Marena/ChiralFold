#!/usr/bin/env python3
"""Method, processing site and first release date of every PDB entry in a snapshot.

The wwPDB validation reports do not give these in a uniform way, so they are read from the
RCSB Data API (GraphQL, 500 entries a request, four at a time, about 2 minutes).

Writes entry_details_<snapshot>.csv.gz: pdb_id, method, process_site, released.
Usage: python entry_details.py --tables DIR --snapshot 20260101 [--years 2005 2013]
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import time
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from analyse_fate import table

QUERY = """query($ids:[String!]!){entries(entry_ids:$ids){rcsb_id
 rcsb_entry_info{experimental_method}
 pdbx_database_status{process_site}
 rcsb_accession_info{initial_release_date}}}"""


def ask(ids: list[str]) -> list[tuple]:
    body = json.dumps({"query": QUERY, "variables": {"ids": ids}}).encode()
    req = urllib.request.Request("https://data.rcsb.org/graphql", data=body,
                                 headers={"Content-Type": "application/json"})
    for attempt in range(6):
        try:
            with urllib.request.urlopen(req, timeout=90) as r:
                got = json.load(r)["data"]["entries"]
            return [(e["rcsb_id"].lower(), (e["rcsb_entry_info"] or {}).get("experimental_method") or "",
                     (e["pdbx_database_status"] or {}).get("process_site") or "",
                     (e["rcsb_accession_info"]["initial_release_date"] or "")[:10]) for e in got if e]
        except (urllib.error.URLError, TimeoutError, KeyError, TypeError):
            time.sleep(2 * (attempt + 1))
    raise RuntimeError(f"no answer for {ids[0]}..{ids[-1]}")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tables", type=Path, required=True)
    ap.add_argument("--snapshot", required=True)
    ap.add_argument("--years", type=int, nargs=2, default=(0, 9999), help="first and last deposition year")
    a = ap.parse_args()
    ids = [r["pdb_id"].upper() for r in table(a.tables, "entries", a.snapshot)
           if a.years[0] <= int(r["deposited"][:4] or 0) <= a.years[1]]
    with ThreadPoolExecutor(4) as ex:
        rows = [r for part in ex.map(ask, [ids[i:i + 500] for i in range(0, len(ids), 500)]) for r in part]
    with gzip.open(a.tables / f"entry_details_{a.snapshot}.csv.gz", "wt", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["pdb_id", "method", "process_site", "released"])
        w.writerows(sorted(rows))
    print(f"{len(rows)} of {len(ids)} entries")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
