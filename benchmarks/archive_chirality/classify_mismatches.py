#!/usr/bin/env python3
"""Turn the hand-curated origin table into results/error_classification.json.

results/archive_chirality/mismatch_origins.csv says, with evidence, whether the label or
the coordinates are wrong in each mismatch. This script checks that the table covers
exactly the residues the survey found, then counts them. Offline, standard library only.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

RESULTS = Path(__file__).resolve().parents[2] / "results"
MEANING = {
    "label wrong": "The molecule has the L residue; the coordinates are right and the D code is wrong",
    "coordinates wrong": "The molecule has the D residue; the label is right and the model is wrong",
    "unresolved": "The available evidence does not decide between label and coordinates",
}


def main() -> int:
    summary = json.loads((RESULTS / "d_residue_verification_summary.json").read_text())
    with (RESULTS / "archive_chirality" / "mismatch_origins.csv").open(newline="") as f:
        rows = list(csv.DictReader(f))
    curated = {(r["pdb_id"], x) for r in rows for x in r["residues"].split(";")}
    found = {(e["pdb_id"], f"{e['chain']}{e['resnum']}") for e in summary["errors"]}
    if curated != found:
        raise SystemExit(f"origin table and survey differ: {sorted(curated ^ found)}")

    def count(sel):
        return {"structures": len(sel), "errors": sum(int(r["n_residues"]) for r in sel)}

    out = {
        "total_mismatches": len(found),
        "total_structures": len(rows),
        "classification": {
            v: {**count([r for r in rows if r["verdict"] == v]),
                "pdbs": sorted(r["pdb_id"] for r in rows if r["verdict"] == v), "description": d}
            for v, d in MEANING.items()},
        "label_created_by_later_relabelling": {
            **count([r for r in rows if r["label_dates_from"] == "later relabelling"]),
            "pdbs": sorted(r["pdb_id"] for r in rows if r["label_dates_from"] == "later relabelling")},
        "source": "results/archive_chirality/mismatch_origins.csv",
    }
    (RESULTS / "error_classification.json").write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
