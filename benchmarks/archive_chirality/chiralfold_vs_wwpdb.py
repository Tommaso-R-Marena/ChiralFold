#!/usr/bin/env python3
"""Does ChiralFold's auditor find the same wrong-hand residues as the wwPDB reports?

Takes every entry of the D-residue survey with a mismatch or a flat centre, plus a random
sample (fixed seed) of entries that the wwPDB flags and of entries it does not, and runs
``chiralfold.audit_pdb`` on the archive's legacy-format file. Compared residue by residue,
first model only, for every component the chemical component dictionary gives a hand to:
the 20 standard residues, the D codes and the modified residues alike. Residues with an
unmodelled backbone or CB, and centres that either program calls flat, are not scored.

Up to v3.6.0 the auditor read the expected hand from the record type, so it reported
modified L residues (all of them HETATM) as wrong; those reports were counted apart
rather than as disagreements. They are included here, and there is nothing left to
count apart: a component with no stated hand is no longer reported at all.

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

from chiralfold.ccd_chirality import expected_hand

KNOWN = STANDARD | set(D_TO_L)


def comparable(resname: str) -> bool:
    """Is this a component the dictionary gives a C-alpha hand to?"""
    return expected_hand(resname) is not None


def audit(path: str) -> tuple[list[tuple], list[tuple], int]:
    from chiralfold.auditor import audit_pdb

    c = audit_pdb(path)["chirality"]
    bad = [(v["chain"].strip(), str(v["resseq"]), v["resname"]) for v in c["violations"]]
    return ([b for b in bad if comparable(b[2])], [b for b in bad if not comparable(b[2])],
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
        if r["atom"] == "CA" and comparable(r["resname"]):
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
                others.update(k[2] for k in unknown)  # empty since v3.7.0
            out["groups"][name] = {"entries": len(results), "entries_without_legacy_file": len(ids) - len(results), **c,
                                   "wwpdb_only": misses, "chiralfold_only": extra,
                                   "modified_residues_among_the_agreements": dict(
                                       Counter(k[2] for p, (bad, _u, _n) in results.items()
                                               for k in set(bad) & wrong[p]
                                               if k[2] not in KNOWN).most_common()),
                                   "reported_for_a_component_with_no_stated_hand": dict(others.most_common())}
    (a.out / "chiralfold_vs_wwpdb.json").write_text(json.dumps(out, indent=1) + "\n")
    for name, g in out["groups"].items():
        print(name, {k: (len(v) if isinstance(v, list) else v) for k, v in g.items()})
        print("   wwPDB only:", g["wwpdb_only"][:8], "\n   ChiralFold only:", g["chiralfold_only"][:8])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
