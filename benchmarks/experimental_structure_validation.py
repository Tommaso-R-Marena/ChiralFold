#!/usr/bin/env python3
"""
Cross-check every D-label/L-coordinate mismatch against two outside references.

For each mismatch in results/d_residue_verification.csv:
  1. the hand of C-alpha in the wwPDB Chemical Component Dictionary (CCD), taken from the
     dictionary's own coordinates, for the label used and for its L parent;
  2. the wwPDB validation report's flag at the same residue (already in the survey table).

A mismatch is confirmed when the coordinates have the hand of the L parent, the CCD entry
for the label has the opposite hand, and the wwPDB report says WRONG HAND. Any of the
three can fail. An earlier version read the hand from the InChI text with a rule that
returned "L" for D-amino acids too, so it could not fail; its 14/14 result meant nothing.

It does not say WHICH side is wrong, the label or the coordinates. That judgement, with
its evidence, is in results/archive_chirality/mismatch_origins.csv.

Also documents the PDB 5M2K benchmark exclusion (vancomycin, not a standard protein).

Outputs:
  results/experimental_validation_report.json
  results/experimental_validation_summary.csv
  results/5m2k_benchmark_exclusion.json

Needs numpy, gemmi and network access to files.rcsb.org and data.rcsb.org.
"""
from __future__ import annotations

import csv
import json
import sys
import time
import urllib.error
import urllib.request
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any, Dict

REPO = Path(__file__).resolve().parent.parent
RESULTS = REPO / "results"
RCSB = "https://data.rcsb.org/rest/v1/core"
sys.path.insert(0, str(Path(__file__).resolve().parent / "archive_chirality"))

from survey_d_residues import D_TO_L, call, signed_volume  # noqa: E402


def _get(url: str, retries: int = 3) -> Any:
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(url, timeout=20) as r:
                return json.loads(r.read().decode())
        except (urllib.error.URLError, TimeoutError):
            if attempt == retries - 1:
                raise
            time.sleep(1.5 * (attempt + 1))
    return None


def fetch_entry(pdb_id: str) -> Dict[str, Any]:
    return _get(f"{RCSB}/entry/{pdb_id.upper()}")


def ccd_hand(code: str) -> str:
    """Hand of C-alpha in the CCD's own coordinates: 'L', 'D' or 'planar'."""
    import gemmi

    with urllib.request.urlopen(f"https://files.rcsb.org/ligands/download/{code}.cif", timeout=30) as r:
        block = gemmi.cif.read_string(r.read().decode()).sole_block()
    for prefix in ("pdbx_model_Cartn_{}_ideal", "model_Cartn_{}"):  # a few entries lack ideal coordinates
        table = {r.str(0): list(r)[1:] for r in
                 block.find("_chem_comp_atom.", ["atom_id", *(prefix.format(c) for c in "xyz")])}
        atoms = [table.get(nm, ["?"]) for nm in ("N", "CA", "C", "CB")]
        if not any(v in (".", "?") for a in atoms for v in a):
            return call(signed_volume(*([float(v) for v in a] for a in atoms)))
    raise RuntimeError(f"CCD entry {code} has no coordinates for N, CA, C and CB")


def analyze_5m2k() -> Dict[str, Any]:
    """Document why 5M2K is excluded from the Ramachandran protein benchmark."""
    entry = fetch_entry("5M2K")
    title = entry.get("struct", {}).get("title", "")
    exptl = entry.get("exptl", [{}])[0]
    method = exptl.get("method", "")
    res = None
    for r in entry.get("refine", []) or []:
        if r.get("ls_d_res_high") is not None:
            res = float(r["ls_d_res_high"])
            break

    entity = _get(f"{RCSB}/polymer_entity/5M2K/1")
    seq = entity.get("entity_poly", {}).get("pdbx_seq_one_letter_code", "")
    nstd = entity.get("entity_poly", {}).get("rcsb_non_std_monomer_count", 0)
    desc = entity.get("rcsb_polymer_entity", {}).get("pdbx_description", "")

    return {
        "pdb_id": "5M2K",
        "title": title,
        "experimental_method": method,
        "resolution_angstrom": res,
        "molecule": desc or "vancomycin",
        "entity_sequence": seq,
        "non_standard_monomers": nstd,
        "standard_amino_acids_in_sequence": 1,
        "benchmark_exclusion_reason": (
            "Not a globular protein: 7-residue glycopeptide antibiotic (vancomycin–Zn²⁺) "
            "with 6/7 non-standard monomers; only ASN is a standard amino acid. "
            "Ramachandran calibration targets standard-protein backbones. "
            "wwPDB reports 100% Ramachandran outliers because the backbone geometry "
            "is cyclic/modified glycopeptide, not because ChiralFold disagrees on "
            "a meaningful protein benchmark point (ChiralFold = 0%)."
        ),
        "is_protein_benchmark_entry": False,
        "citation": "Zarkan et al., Sci Rep 7:4893 (2017); PMID 28687742",
        "rcsb_url": "https://www.rcsb.org/structure/5M2K",
    }


def main() -> int:
    exclusion = analyze_5m2k()
    (RESULTS / "5m2k_benchmark_exclusion.json").write_text(json.dumps(exclusion, indent=2))

    codes = sorted(set(D_TO_L) | set(D_TO_L.values()))
    with ThreadPoolExecutor(8) as ex:
        hand = dict(zip(codes, ex.map(ccd_hand, codes)))

    by_entry = defaultdict(list)
    with (RESULTS / "d_residue_verification.csv").open(newline="") as f:
        for r in csv.DictReader(f):
            if r["is_error"] == "True":
                by_entry[r["pdb_id"]].append(r)
    with (RESULTS / "archive_chirality" / "mismatch_origins.csv").open(newline="") as f:
        origin = {r["pdb_id"]: r for r in csv.DictReader(f)}

    with ThreadPoolExecutor(8) as ex:
        entries = dict(zip(by_entry, ex.map(fetch_entry, by_entry)))
    report = []
    for pdb_id, residues in sorted(by_entry.items()):
        checks = {
            "coordinates_have_hand_of_L_parent": all(r["chirality"] == hand[D_TO_L[r["resname"]]] for r in residues),
            "ccd_label_has_opposite_hand": all(hand[r["resname"]] not in (r["chirality"], "planar") for r in residues),
            "wwpdb_report_flags_wrong_hand": all(r["wwpdb_ca_flag"] == "WRONG HAND" for r in residues),
        }
        report.append({
            "pdb_id": pdb_id,
            "labels": sorted({r["resname"] for r in residues}),
            "n_error_residues": len(residues),
            "signed_volumes": [float(r["signed_volume"]) for r in residues],
            "experimental_method": residues[0]["method"],
            "resolution_angstrom": float(residues[0]["resolution"]) if residues[0]["resolution"] else None,
            "deposition_title": entries[pdb_id].get("struct", {}).get("title", ""),
            "confirmed": all(checks.values()),
            "checks": checks,
            "verdict": origin[pdb_id]["verdict"],
            "evidence": origin[pdb_id]["evidence"],
        })
    summary = {
        "n_structures": len(report),
        "n_confirmed": sum(r["confirmed"] for r in report),
        "ccd_hand_at_calpha": hand,
        "ccd_all_D_codes_are_D": all(hand[c] == "D" for c in D_TO_L),
        "ccd_all_L_codes_are_L": all(hand[c] == "L" for c in D_TO_L.values()),
        "methods": sorted({r["experimental_method"] for r in report}),
        "structures": report,
        "5m2k_exclusion": exclusion,
    }
    (RESULTS / "experimental_validation_report.json").write_text(json.dumps(summary, indent=2))
    with (RESULTS / "experimental_validation_summary.csv").open("w", newline="") as f:
        cols = ["pdb_id", "n_error_residues", "experimental_method", "resolution_angstrom", "confirmed", "verdict"]
        w = csv.DictWriter(f, cols, extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        w.writerows(report)
    print(f"CCD hand as expected: D codes {summary['ccd_all_D_codes_are_D']}, L codes {summary['ccd_all_L_codes_are_L']}")
    print(f"Confirmed: {summary['n_confirmed']}/{summary['n_structures']} structures")
    return 0 if summary["n_confirmed"] == summary["n_structures"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
