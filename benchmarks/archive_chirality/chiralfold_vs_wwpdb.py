#!/usr/bin/env python3
"""Does ChiralFold's auditor find the same wrong-hand residues as the wwPDB reports?

Takes every entry of the D-residue survey with a mismatch or a flat centre, plus a random
sample (fixed seed) of entries that the wwPDB flags and of entries it does not, and runs
``chiralfold.audit_pdb`` on the archive's legacy-format file. Compared residue by residue,
first model only, for the 20 standard residues, MSE and the 19 D codes. Residues with an
unmodelled backbone or CB, and centres that either program calls flat, are not scored.

Any other residue that ChiralFold reports is counted separately, because the auditor
guesses the expected hand of a residue it does not know.

Usage: python chiralfold_vs_wwpdb.py --tables DIR --snapshot 20260101 --out DIR
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import random
import tempfile
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path

from analyse_fate import STANDARD, table
from survey_d_residues import BUCKET, D_TO_L, fetch

KNOWN = STANDARD | set(D_TO_L)


def audit(path: str) -> tuple[list[tuple], list[tuple], int]:
    from chiralfold.auditor import audit_pdb

    c = audit_pdb(path)["chirality"]
    bad = [(v["chain"].strip(), str(v["resseq"]), v["resname"]) for v in c["violations"]]
    return ([b for b in bad if b[2] in KNOWN], [b for b in bad if b[2] not in KNOWN],
            c["n_correct"] + c["n_wrong"])


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tables", type=Path, required=True)
    ap.add_argument("--snapshot", required=True)
    ap.add_argument("--survey", type=Path,
                    default=Path(__file__).resolve().parents[2] / "results" / "d_residue_verification.csv")
    ap.add_argument("--sample", type=int, default=150, help="flagged and unflagged entries to draw, each")
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()

    wrong, flat = defaultdict(set), defaultdict(set)
    for r in table(a.tables, "flags", a.snapshot):
        if r["atom"] == "CA" and r["resname"] in KNOWN:
            # flags of models after the first are kept aside, so they cannot count as misses
            first = r["model"] in ("", "1")
            key = (r["chain"], r["resnum"], r["resname"])
            (wrong if r["problem"] == "WRONG HAND" and first else flat)[r["pdb_id"]].add(key)
    entries = [r["pdb_id"] for r in table(a.tables, "entries", a.snapshot)
               if r["status"] == "ok" and int(r["n_residues"]) <= 5000]
    with a.survey.open(newline="") as f:
        d_entries = {r["pdb_id"].lower() for r in csv.DictReader(f) if r["is_error"] == "True" or r["chirality"] == "planar"}
    rng = random.Random(20260101)
    groups = {"D-residue mismatches and flat centres": sorted(d_entries),
              "random, flagged": rng.sample([e for e in entries if e in wrong and e not in d_entries], a.sample),
              "random, not flagged": rng.sample([e for e in entries if e not in wrong and e not in d_entries], a.sample)}

    out = {"snapshot": a.snapshot, "seed": 20260101, "groups": {}}
    with tempfile.TemporaryDirectory() as tmp:
        def get(p: str) -> str | None:
            raw = fetch(f"{BUCKET}/{a.snapshot}/pub/pdb/data/structures/divided/pdb/{p[1:3]}/pdb{p}.ent.gz")
            if raw is None:
                return None
            path = Path(tmp) / f"{p}.pdb"
            path.write_bytes(gzip.decompress(raw))
            return str(path)

        for name, ids in groups.items():
            with ThreadPoolExecutor(12) as ex:
                files = {p: f for p, f in zip(ids, ex.map(get, ids)) if f}
            with ProcessPoolExecutor(4) as ex:
                results = dict(zip(files, ex.map(audit, files.values())))
            c, misses, extra, others = Counter(), [], [], Counter()
            for p, (bad, unknown, n) in results.items():
                bad = set(bad)
                c["residues_scored"] += n
                c["found_by_both"] += len(bad & wrong[p])
                misses += [[p, *k] for k in sorted(wrong[p] - bad)]
                extra += [[p, *k] for k in sorted(bad - wrong[p] - flat[p])]
                others.update(k[2] for k in unknown)
            out["groups"][name] = {"entries": len(results), "entries_without_legacy_file": len(ids) - len(results), **c,
                                   "wwpdb_only": misses, "chiralfold_only": extra,
                                   "reported_with_unknown_residue_names": dict(others.most_common())}
    (a.out / "chiralfold_vs_wwpdb.json").write_text(json.dumps(out, indent=1) + "\n")
    for name, g in out["groups"].items():
        print(name, {k: (len(v) if isinstance(v, list) else v) for k, v in g.items()})
        print("   wwPDB only:", g["wwpdb_only"][:8], "\n   ChiralFold only:", g["chiralfold_only"][:8])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
