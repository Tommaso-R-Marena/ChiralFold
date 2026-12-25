#!/usr/bin/env python3
"""Trace the residue name of every D-labelled residue back to its first archived copy.

The survey (survey_d_residues.py) says what the archive holds now. This script asks what
the *original* file called the same atoms. For each entry released before the cut-off it
reads the oldest snapshot that holds the entry, finds the C-alpha at the same coordinates
(to 0.001 angstrom), and records the residue name there. Where the name differs it walks
every later snapshot to date the change.

Output columns: name_first (oldest copy), first_snapshot, name_now, changed_between, chirality.

Usage:
    python trace_labels.py
Standard library only.
"""
from __future__ import annotations

import argparse
import csv
import json
import subprocess
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from survey_d_residues import BUCKET, D_TO_L, fetch

SNAPSHOTS = ("20050106 20060103 20070102 20070731 20080107 20090316 20100104 20110103 20110707 "
             "20120102 20130101 20140102").split()
CUTOFF = "2012-01-01"
FIELDS = ["pdb_id", "deposited", "released", "chain", "resnum", "resname", "chirality", "signed_volume",
          "first_snapshot", "name_first", "chain_first", "resnum_first", "same_position", "changed_between"]


def legacy_file(snapshot: str, pdb_id: str) -> str | None:
    """Text of the legacy-format file in a snapshot (gzip or Unix compress), or None."""
    p = pdb_id.lower()
    for ext in ("gz", "Z"):
        raw = fetch(f"{BUCKET}/{snapshot}/pub/pdb/data/structures/divided/pdb/{p[1:3]}/pdb{p}.ent.{ext}")
        if raw:
            return subprocess.run(["gzip", "-dc"], input=raw, capture_output=True, check=True).stdout.decode("latin1")
    return None


def alpha_carbons(text: str) -> dict[tuple, tuple[str, str, str]]:
    """{(x, y, z): (residue name, chain, number)} for every C-alpha of the first model."""
    out: dict[tuple, tuple[str, str, str]] = {}
    for line in text.splitlines():
        if line.startswith("ENDMDL"):
            break
        if line[:6] in ("ATOM  ", "HETATM") and line[12:16].strip() == "CA":
            xyz = tuple(round(float(line[i : i + 8]), 3) for i in (30, 38, 46))
            out.setdefault(xyz, (line[17:20].strip(), line[21].strip(), line[22:27].strip()))
    return out


def trace(item: tuple[str, list[dict]]) -> list[dict]:
    pdb_id, rows = item
    copies: dict[str, dict | None] = {}

    def copy(s: str) -> dict | None:
        if s not in copies:
            t = legacy_file(s, pdb_id)
            copies[s] = alpha_carbons(t) if t else None
        return copies[s]

    # an entry is absent from snapshots taken before its release
    first = next((s for s in SNAPSHOTS if s >= rows[0]["released"].replace("-", "") and copy(s)), None)
    out = []
    for r in rows:
        rec = {k: r[k] for k in ("pdb_id", "deposited", "released", "chain", "resnum", "resname", "chirality", "signed_volume")}
        rec.update(dict.fromkeys(FIELDS[8:], ""))
        rec["first_snapshot"] = first or "none"
        if first and r["ca_xyz"]:
            xyz = tuple(round(float(q), 3) for q in r["ca_xyz"].split(","))
            hit = copy(first).get(xyz)
            rec["same_position"] = bool(hit)
            if hit:
                rec["name_first"], rec["chain_first"], rec["resnum_first"] = hit
                if hit[0] != r["resname"]:
                    prev = first
                    for s in SNAPSHOTS[SNAPSHOTS.index(first) + 1 :]:
                        h = (copy(s) or {}).get(xyz)
                        if h and h[0] == r["resname"]:
                            rec["changed_between"] = f"{prev}..{s}"
                            break
                        prev = s
        out.append(rec)
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", type=Path, default=Path(__file__).resolve().parents[2] / "results")
    a = ap.parse_args()
    by_entry: dict[str, list[dict]] = defaultdict(list)
    with (a.results / "d_residue_verification.csv").open() as f:
        for r in csv.DictReader(f):
            if r["released"] < CUTOFF:
                by_entry[r["pdb_id"]].append(r)
    with ThreadPoolExecutor(16) as ex:
        rows = [r for part in ex.map(trace, by_entry.items()) for r in part]
    with (a.results / "archive_chirality" / "d_label_history.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, FIELDS, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    found = [r for r in rows if r["name_first"]]
    changed = [r for r in found if r["name_first"] != r["resname"]]
    from_l = [r for r in changed if r["name_first"] == D_TO_L[r["resname"]]]
    summary = {
        "released_before": CUTOFF,
        "entries": len(by_entry), "residues": len(rows), "residues_matched_in_first_copy": len(found),
        "relabelled": len(changed), "relabelled_entries": len({r["pdb_id"] for r in changed}),
        "relabelled_from_parent_L_name": len(from_l),
        "relabelled_from_parent_L_name_entries": len({r["pdb_id"] for r in from_l}),
        "relabelled_calls": dict(Counter(r["chirality"] for r in changed)),
        "from_parent_L_name_calls": dict(Counter(r["chirality"] for r in from_l)),
        "change_windows": dict(Counter(r["changed_between"] or "undated" for r in changed)),
        "L_coordinates_relabelled": [
            {k: r[k] for k in ("pdb_id", "chain", "resnum", "name_first", "resname", "changed_between")}
            for r in changed if r["chirality"] == "L"],
        "L_coordinates_same_label_since_first_copy": sorted(
            {r["pdb_id"] for r in found if r["chirality"] == "L" and r["name_first"] == r["resname"]}),
    }
    (a.results / "archive_chirality" / "d_label_history_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
