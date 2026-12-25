#!/usr/bin/env python3
"""Archive-wide counts of wwPDB chirality flags, by residue class and deposition year.

Reads entries_<snapshot>.csv.gz and flags_<snapshot>.csv.gz from scan_reports.py and
writes flags_by_year_<snapshot>.csv and archive_summary_<snapshot>.json. If
entry_details_<snapshot>.csv.gz (entry_details.py) is there, it also writes
wrong_hand_by_year_method_<snapshot>.csv, compares X-ray entries deposited in
2006-2009 with those deposited in 2010-2013, at each wwPDB processing site, and gives
the same count by quarter of deposition for 2008-2011.

A centre is one (entry, chain, residue number, insertion code, residue name, atom);
alternate conformers and NMR models of the same residue count once.

Usage: python summarise_archive.py --tables DIR --snapshot 20260101 --out DIR
"""
from __future__ import annotations

import argparse
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

from analyse_fate import STANDARD, table
from survey_d_residues import D_TO_L

CLASSES = ["L_label_CA", "D_label_CA", "side_chain", "other"]


def cls(name: str, atom: str) -> str:
    if name in STANDARD:
        return "L_label_CA" if atom == "CA" else "side_chain"
    if name in D_TO_L:
        return "D_label_CA" if atom == "CA" else "side_chain"
    return "other"


def by_method(a, entries: dict, bad: Counter) -> dict:
    """Entries with at least one wrong-hand L-labelled C-alpha, by year, method and site."""
    n: dict[tuple, list[int]] = defaultdict(lambda: [0, 0, 0])
    site: dict[tuple, list[int]] = defaultdict(lambda: [0, 0])
    quarter: dict[str, list[int]] = defaultdict(lambda: [0, 0])
    for d in table(a.tables, "entry_details", a.snapshot):
        p = d["pdb_id"]
        if p not in entries:
            continue
        year, method = entries[p]["deposited"][:4], d["method"] if d["method"] in ("X-ray", "NMR", "EM") else "other"
        c = n[year, method]
        c[0] += 1
        c[1] += p in bad
        c[2] += bad[p]
        era = "2006-2009" if "2006" <= year <= "2009" else "2010-2013" if "2010" <= year <= "2013" else None
        if method == "X-ray" and era:
            for s in ("all", d["process_site"] or "not given"):
                site[s, era][0] += 1
                site[s, era][1] += p in bad
        if method == "X-ray" and "2008" <= year <= "2011":
            q = f"{year} Q{(int(entries[p]['deposited'][5:7]) + 2) // 3}"
            quarter[q][0] += 1
            quarter[q][1] += p in bad
    with (a.out / f"wrong_hand_by_year_method_{a.snapshot}.csv").open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["year", "method", "entries", "entries_with_wrong_hand_L_label_CA", "wrong_hand_L_label_CA"])
        w.writerows([*k, *v] for k, v in sorted(n.items()))
    step = {f"{s}, deposited {era}": {"entries": v[0], "with_wrong_hand": v[1], "percent": round(100 * v[1] / v[0], 3)}
            for (s, era), v in sorted(site.items())}
    return {**step, "by_quarter_of_deposition [entries, with_wrong_hand]": dict(sorted(quarter.items()))}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tables", type=Path, required=True)
    ap.add_argument("--snapshot", required=True)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    entries = {r["pdb_id"]: r for r in table(a.tables, "entries", a.snapshot) if r["status"] == "ok"}
    centres = {(r["pdb_id"], r["chain"], r["resnum"], r["icode"], r["resname"], r["atom"], r["problem"])
               for r in table(a.tables, "flags", a.snapshot)}
    by_year: dict[str, Counter] = defaultdict(Counter)
    in_entry: dict[tuple, set] = defaultdict(set)
    per_entry: Counter = Counter()
    for e in entries.values():
        y = by_year[e["deposited"][:4]]
        y["entries"] += 1
        y["residues"] += int(e["n_residues"])
    totals: Counter = Counter()
    for p, _, _, _, name, atom, problem in centres:
        k = f"{'wrong_hand' if problem == 'WRONG HAND' else 'planar'}_{cls(name, atom)}"
        y = entries[p]["deposited"][:4]
        by_year[y][k] += 1
        totals[k] += 1
        in_entry[y, k].add(p)
        if k == "wrong_hand_L_label_CA":
            per_entry[p] += 1
    kinds = [f"{h}_{c}" for h in ("wrong_hand", "planar") for c in CLASSES]
    if any(by_year):  # the 2014 reports give no deposition date
        with (a.out / f"flags_by_year_{a.snapshot}.csv").open("w", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(["year", "entries", "residues", *kinds, *(f"entries_{k}" for k in kinds)])
            for y in sorted(by_year):
                w.writerow([y, by_year[y]["entries"], by_year[y]["residues"], *(by_year[y][k] for k in kinds),
                            *(len(in_entry[y, k]) for k in kinds)])
    step = None
    if (a.tables / f"entry_details_{a.snapshot}.csv.gz").exists():
        step = by_method(a, entries, per_entry)
    n = sorted(per_entry.values(), reverse=True)
    summary = {
        "snapshot": a.snapshot, "reports": len(entries),
        "residues": sum(int(e["n_residues"]) for e in entries.values()),
        "centres": {k: totals[k] for k in kinds},
        "entries": {k: len(set().union(*(in_entry[y, k] for y in by_year))) for k in kinds},
        "wrong_hand_L_label_CA_top10_entries": per_entry.most_common(10),
        "wrong_hand_L_label_CA_share_in_top10_entries": round(sum(n[:10]) / max(1, sum(n)), 3),
        "wrong_hand_L_label_CA_entries_with_one": sum(x == 1 for x in n),
        "xray_entries_with_wrong_hand_L_label_CA": step,
    }
    (a.out / f"archive_summary_{a.snapshot}.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
