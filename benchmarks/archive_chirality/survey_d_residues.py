#!/usr/bin/env python3
"""Survey every D-amino-acid residue in one frozen copy of the PDB.

1. ``--universe``: ask the RCSB search index which experimental entries contain any
   of the 19 D-amino-acid component codes (polymer, ligand or branched entity).
2. Download the mmCIF file and the validation report of each entry from the dated
   archive snapshot, so that the result does not depend on later remediation.
3. For every residue compute the signed volume of N, C-alpha, C, C-beta in the first
   model, taking all four atoms from ONE alternate conformer (highest summed
   occupancy), and compare it with the flag in the official wwPDB report.

No ChiralFold code is imported. Needs numpy and gemmi.

Replaces independent_d_residue_verification.py, which scanned whatever ``*.pdb``
files were in ``results/`` (including ChiralFold's own mirror images), read the last
model of NMR entries and could mix atoms of different alternate conformers.

Outputs (in --results, default the repository's results/):
    d_residue_verification.csv            one row per residue
    d_residue_verification_summary.json   counts and the list of mismatches
    ccd_code_coverage_summary.csv         the same, per component code
    archive_chirality/d_residue_entries.json   entries returned by the search

Usage:
    python survey_d_residues.py
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import time
import urllib.error
import urllib.request
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

BUCKET = "https://pdbsnapshots.s3.us-west-2.amazonaws.com"
SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"
D_TO_L = {
    "DAL": "ALA", "DAR": "ARG", "DSG": "ASN", "DAS": "ASP", "DCY": "CYS", "DGN": "GLN", "DGL": "GLU",
    "DHI": "HIS", "DIL": "ILE", "DLE": "LEU", "DLY": "LYS", "MED": "MET", "DPN": "PHE", "DPR": "PRO",
    "DSN": "SER", "DTH": "THR", "DTR": "TRP", "DTY": "TYR", "DVA": "VAL",
}
ID_FIELDS = (
    "rcsb_polymer_entity_container_identifiers.chem_comp_monomers",
    "rcsb_nonpolymer_entity_container_identifiers.nonpolymer_comp_id",
    "rcsb_branched_entity_container_identifiers.chem_comp_monomers",
)
#: Below this |V| (cubic angstrom) the centre is too flat to call. Ideal is about 2.5.
PLANAR = 1.0
FIELDS = [
    "pdb_id", "deposited", "released", "method", "resolution", "chain", "resnum", "icode", "resname",
    "in_polymer", "altloc", "occupancy", "has_all_atoms", "signed_volume", "chirality", "is_error", "wwpdb_ca_flag",
    "n_xyz", "ca_xyz", "c_xyz", "cb_xyz",
]


def fetch(url: str, data: bytes | None = None, tries: int = 5) -> bytes | None:
    for k in range(tries):
        try:
            req = urllib.request.Request(url, data, {"Content-Type": "application/json"} if data else {})
            with urllib.request.urlopen(req, timeout=90) as r:
                return r.read()
        except urllib.error.HTTPError as e:
            if e.code in (403, 404):
                return None
        except OSError:
            pass
        time.sleep(1.5 * (k + 1))
    raise RuntimeError(f"could not fetch {url}")


def universe() -> dict[str, list[str]]:
    def one(q: tuple[str, str]) -> tuple[str, set[str]]:
        field, code = q
        body = {
            "query": {"type": "terminal", "service": "text",
                      "parameters": {"attribute": field, "operator": "exact_match", "value": code}},
            "return_type": "entry",
            "request_options": {"return_all_hits": True, "results_content_type": ["experimental"]},
        }
        raw = fetch(SEARCH, json.dumps(body).encode())
        return code, {h["identifier"] for h in json.loads(raw)["result_set"]} if raw else set()

    found: dict[str, set[str]] = defaultdict(set)
    with ThreadPoolExecutor(4) as ex:
        for code, ids in ex.map(one, [(f, c) for f in ID_FIELDS for c in D_TO_L]):
            found[code] |= ids
    return {c: sorted(found[c]) for c in D_TO_L}


def signed_volume(n, ca, c, cb) -> float:
    """(N-CA) . [(C-CA) x (CB-CA)]; positive for L, negative for D."""
    n, ca, c, cb = (np.asarray(x, float) for x in (n, ca, c, cb))
    return float(np.dot(n - ca, np.cross(c - ca, cb - ca)))


def call(v: float | None) -> str:
    if v is None:
        return "incomplete"
    return "planar" if abs(v) < PLANAR else ("D" if v < 0 else "L")


def one_conformer(residue) -> tuple[str, float, list | None]:
    """(altloc, summed occupancy, [N, CA, C, CB]) of the best complete conformer."""
    names = ("N", "CA", "C", "CB")
    labels = sorted({a.altloc for a in residue if a.name in names} - {"\0"}) or ["\0"]
    best: tuple[str, float, list | None] = ("", 0.0, None)
    for lab in labels:
        atoms = [next((a for a in residue if a.name == nm and a.altloc in (lab, "\0")), None) for nm in names]
        if all(atoms):
            occ = sum(a.occ for a in atoms)
            if best[2] is None or occ > best[1] + 1e-6:
                best = (lab.strip("\0"), occ, [a.pos.tolist() for a in atoms])
    return best


def read_entry(snapshot: str, pdb_id: str) -> tuple[str, list[dict]]:
    import gemmi

    p = pdb_id.lower()
    base = f"{BUCKET}/{snapshot}/pub/pdb"
    cif = fetch(f"{base}/data/structures/divided/mmCIF/{p[1:3]}/{p}.cif.gz")
    if cif is None:
        return "not in snapshot", []
    block = gemmi.cif.read_string(gzip.decompress(cif).decode()).sole_block()
    st = gemmi.make_structure_from_block(block)
    st.setup_entities()
    polymer = {r.str(0) for r in block.find("_pdbx_poly_seq_scheme.", ["mon_id"])}
    value = lambda tag: gemmi.cif.as_string(block.find_value(tag) or "?")  # noqa: E731
    released = min((r.str(0) for r in block.find("_pdbx_audit_revision_history.", ["revision_date"])), default="")
    meta = {
        "pdb_id": pdb_id,
        "deposited": value("_pdbx_database_status.recvd_initial_deposition_date"),
        "released": released,
        "method": next((r.str(0) for r in block.find("_exptl.", ["method"])), ""),
        "resolution": f"{st.resolution:.2f}" if st.resolution else "",
    }
    flags: dict[tuple, set[str]] = defaultdict(set)
    report = fetch(f"{base}/validation_reports/{p[1:3]}/{p}/{p}_validation.xml.gz")
    if report is not None:
        for g in ET.fromstring(gzip.decompress(report)).iter("ModelledSubgroup"):
            for c in g.findall("chiral-outlier"):
                if c.get("atom") == "CA":
                    key = (g.get("chain"), g.get("resnum").strip(), (g.get("icode") or "").strip(), g.get("resname"))
                    flags[key].add(c.get("problem"))
    rows = []
    for chain in st[0]:
        for r in chain:
            if r.name not in D_TO_L:
                continue
            alt, occ, xyz = one_conformer(r)
            v = signed_volume(*xyz) if xyz else None
            key = (chain.name, str(r.seqid.num), r.seqid.icode.strip(), r.name)
            row = dict(meta, chain=chain.name, resnum=r.seqid.num, icode=r.seqid.icode.strip(), resname=r.name,
                       in_polymer=r.name in polymer and r.entity_type == gemmi.EntityType.Polymer,
                       altloc=alt, occupancy=f"{occ / 4:.2f}" if xyz else "",
                       has_all_atoms=v is not None,
                       signed_volume="" if v is None else f"{v:.4f}", chirality=call(v), is_error=call(v) == "L",
                       wwpdb_ca_flag="no report" if report is None else "; ".join(sorted(flags.get(key, ()))))
            for nm, x in zip(("n", "ca", "c", "cb"), xyz or [None] * 4):
                row[f"{nm}_xyz"] = "" if x is None else ",".join(f"{q:.3f}" for q in x)
            rows.append(row)
    return "ok" if rows else "no modelled D-residue", rows


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--snapshot", default="20260101")
    ap.add_argument("--results", type=Path, default=Path(__file__).resolve().parents[2] / "results")
    ap.add_argument("--universe", action="store_true", help="refresh the list of entries from RCSB first")
    a = ap.parse_args()
    listing = a.results / "archive_chirality" / "d_residue_entries.json"
    listing.parent.mkdir(parents=True, exist_ok=True)
    if a.universe or not listing.exists():
        listing.write_text(json.dumps({"queried": time.strftime("%Y-%m-%d"), "by_code": universe()}, indent=1) + "\n")
    by_code = json.loads(listing.read_text())["by_code"]
    ids = sorted({i for v in by_code.values() for i in v})
    with ThreadPoolExecutor(16) as ex:
        res = list(ex.map(lambda i: read_entry(a.snapshot, i), ids))
    rows = [r for _, rr in res for r in rr]
    with (a.results / "d_residue_verification.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, FIELDS, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    status: dict[str, list[str]] = defaultdict(list)
    for i, (s, _) in zip(ids, res):
        status[s].append(i)

    calls = Counter(r["chirality"] for r in rows)
    checkable = len(rows) - calls["incomplete"]
    wrong = [r for r in rows if r["is_error"]]
    flagged = [r for r in rows if r["wwpdb_ca_flag"] not in ("", "no report")]
    with (a.results / "ccd_code_coverage_summary.csv").open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["ccd_code", "entries_listed", "entries_surveyed", "residues_checked", "n_errors",
                    "error_structures", "n_too_flat"])
        for code in D_TO_L:
            mine = [r for r in rows if r["resname"] == code and r["has_all_atoms"]]
            bad = [r for r in mine if r["is_error"]]
            w.writerow([code, len(by_code[code]), len({r["pdb_id"] for r in mine}), len(mine), len(bad),
                        ";".join(sorted({r["pdb_id"] for r in bad})), sum(r["chirality"] == "planar" for r in mine)])
    summary = {
        "description": "Hand of every D-amino-acid residue in one dated copy of the PDB",
        "method": "V = (N-CA) . [(C-CA) x (CB-CA)]; V < -1 D, V > 1 L, otherwise too flat to call",
        "code_used": "numpy and gemmi; no ChiralFold",
        "snapshot": a.snapshot,
        "entries_listed": len(ids),
        "entries_surveyed": len(status["ok"]),
        "entries_not_in_snapshot": len(status["not in snapshot"]),
        "entries_without_modelled_d_residue": status["no modelled D-residue"],
        "total_d_residues": len(rows),
        "checkable_residues": checkable,
        "incomplete_residues": calls["incomplete"],
        "d_correct": calls["D"],
        "l_error": len(wrong),
        "too_flat": calls["planar"],
        "error_rate_pct": round(100 * len(wrong) / checkable, 2),
        "wwpdb_flags_on_these_residues": dict(Counter(r["wwpdb_ca_flag"] for r in flagged)),
        "l_errors_flagged_by_wwpdb": sum(r["wwpdb_ca_flag"] == "WRONG HAND" for r in wrong),
        "errors": [{k: r[k] for k in ("pdb_id", "chain", "resnum", "resname")}
                   | {"signed_volume": float(r["signed_volume"])} for r in wrong],
        "errors_by_type": dict(Counter(r["resname"] for r in wrong).most_common()),
        "errors_by_structure": dict(Counter(r["pdb_id"] for r in wrong).most_common()),
    }
    (a.results / "d_residue_verification_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps({k: v for k, v in summary.items() if k != "errors"}, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
