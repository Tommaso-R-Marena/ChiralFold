#!/usr/bin/env python3
"""
Recompute the D-residue survey from the stored coordinates. Offline, numpy only.

This recomputes every signed volume from the N, CA, C and CB coordinates in
results/d_residue_verification.csv and compares the counts with the stored summary. It
checks the arithmetic, not the data collection: to rebuild the table from the PDB archive
itself, run benchmarks/archive_chirality/survey_d_residues.py (about a minute, network).

Usage:
    pip install numpy
    python benchmarks/reproduce_d_residue_errors.py
"""
from __future__ import annotations

import csv
import json
import re
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
CSV_PATH = ROOT / "results" / "d_residue_verification.csv"
SUMMARY_PATH = ROOT / "results" / "d_residue_verification_summary.json"
FLAT = 1.0  # cubic angstrom; below this the centre is too flat to call


def signed_volume(n, ca, c, cb) -> float:
    """V = (N-CA) . ((C-CA) x (CB-CA)). Positive is L, negative is D."""
    n, ca, c, cb = (np.asarray(x, dtype=float) for x in (n, ca, c, cb))
    return float(np.dot(n - ca, np.cross(c - ca, cb - ca)))


def main() -> int:
    for path in (CSV_PATH, SUMMARY_PATH):
        if not path.is_file():
            print(f"Missing {path}", file=sys.stderr)
            return 1
    expected = json.loads(SUMMARY_PATH.read_text())
    counts = {"D": 0, "L": 0, "planar": 0}
    entries: set[str] = set()
    seen: set[tuple] = set()
    problems: list[str] = []

    with CSV_PATH.open(newline="") as f:
        for row in csv.DictReader(f):
            key = (row["pdb_id"], row["chain"], row["resnum"], row["icode"], row["resname"])
            if key in seen:
                problems.append(f"listed twice: {key}")
            seen.add(key)
            if not re.fullmatch(r"[0-9][0-9A-Z]{3}", row["pdb_id"]):
                problems.append(f"not a PDB entry: {row['pdb_id']}")
            if row["has_all_atoms"] != "True":
                continue
            vol = signed_volume(*([float(x) for x in row[f"{a}_xyz"].split(",")] for a in ("n", "ca", "c", "cb")))
            hand = "planar" if abs(vol) < FLAT else "D" if vol < 0 else "L"
            counts[hand] += 1
            if hand != row["chirality"]:
                problems.append(f"stored hand differs: {key}")
            if hand == "L":
                entries.add(row["pdb_id"])

    n = sum(counts.values())
    print("ChiralFold: offline recomputation of the D-residue survey")
    print(f"Archive snapshot:              {expected['snapshot']}")
    print(f"Checkable residues recomputed: {n:,}")
    print(f"D label, L coordinates:        {counts['L']} in {len(entries)} structures ({100 * counts['L'] / n:.2f}%)")
    print(f"Too flat to call:              {counts['planar']}")
    ok = not problems and (n, counts["L"], counts["planar"], len(entries)) == (
        expected["checkable_residues"], expected["l_error"], expected["too_flat"], len(expected["errors_by_structure"]))
    if ok:
        print("PASS: recomputed counts match the stored summary.")
        return 0
    print("FAIL: counts do not match the stored summary.", *problems[:10], sep="\n  ", file=sys.stderr)
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
