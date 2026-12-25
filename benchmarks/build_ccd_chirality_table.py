#!/usr/bin/env python3
"""Build the table of expected C-alpha handedness for every peptide-linking CCD code.

Until v3.6.0 the auditor read the handedness a residue *should* have from the PDB
record type: ATOM meant L, HETATM meant D. Modified L residues (CSO, CME, KCX, ...)
are deposited as HETATM, so every one of them was reported as wrong. This script
replaces that guess with a measurement.

Two sources, both from RCSB:

1. ``chem_comp.type`` selects the alpha-peptide-linking components
   (search.rcsb.org). Beta- and gamma-peptides and PEPTIDE-LIKE components are
   left out: the C-alpha tetrahedron test does not apply to them.
2. The chemical component dictionary gives each component's idealised
   coordinates (files.rcsb.org/ligands). The expected sign of
   ``V = (N-CA) . [(C-CA) x (CB-CA)]`` is measured from those coordinates, so a
   component that is achiral at C-alpha (no C-beta, or two identical
   substituents, such as glycine or AIB) gets no expectation and is never
   reported as wrong.

Output: ``chiralfold/data/ccd_chirality.json`` (committed; the library needs no
network). Takes about a minute.
"""
from __future__ import annotations

import json
import sys
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from datetime import date
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parents[1] / "chiralfold" / "data" / "ccd_chirality.json"
SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"
LIGAND = "https://files.rcsb.org/ligands/download/{code}.cif"

#: Component types whose members have an L/D alpha-carbon worth checking.
ALPHA_TYPES = {
    "L-PEPTIDE LINKING": "L",
    "D-PEPTIDE LINKING": "D",
    "L-PEPTIDE NH3 AMINO TERMINUS": "L",
    "D-PEPTIDE NH3 AMINO TERMINUS": "D",
    "L-PEPTIDE COOH CARBOXY TERMINUS": "L",
    "D-PEPTIDE COOH CARBOXY TERMINUS": "D",
    "PEPTIDE LINKING": None,  # glycine and other components with no stated hand
}

#: |V| below which the idealised tetrahedron carries no usable sign.
PLANAR_EPS = 1.0


def get(url: str, data: bytes | None = None, tries: int = 3) -> bytes:
    req = urllib.request.Request(url, data=data, headers={"Accept": "*/*"} if data is None else
                                 {"Content-Type": "application/json"})
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(req, timeout=60) as fh:
                return fh.read()
        except (urllib.error.URLError, TimeoutError):
            if attempt == tries - 1:
                raise
    raise AssertionError


def codes_of_type(ctype: str) -> list[str]:
    query = {
        "query": {"type": "terminal", "service": "text_chem",
                  "parameters": {"attribute": "chem_comp.type", "operator": "exact_match", "value": ctype}},
        "return_type": "mol_definition",
        "request_options": {"paginate": {"start": 0, "rows": 10000}},
    }
    body = get(SEARCH, json.dumps(query).encode())
    return [r["identifier"] for r in json.loads(body).get("result_set", [])]


def ideal_backbone(cif: str) -> dict[str, np.ndarray]:
    """Read N, CA, C and CB from a component's idealised coordinates."""
    rows, header, in_loop = [], [], False
    for line in cif.splitlines():
        if line.startswith("_chem_comp_atom."):
            header.append(line.split(".", 1)[1].strip())
            in_loop = True
        elif in_loop:
            if line.startswith(("#", "loop_", "_")) or not line.strip():
                break
            rows.append(line)
    if not header:
        return {}
    want = {"atom_id", "pdbx_model_Cartn_x_ideal", "pdbx_model_Cartn_y_ideal", "pdbx_model_Cartn_z_ideal"}
    if not want <= set(header):
        want = {"atom_id", "model_Cartn_x", "model_Cartn_y", "model_Cartn_z"}
        if not want <= set(header):
            return {}
    name_i = header.index("atom_id")
    xyz_i = [header.index(c) for c in sorted(want - {"atom_id"})]
    out: dict[str, np.ndarray] = {}
    for row in rows:
        f = row.split()
        if len(f) <= max(xyz_i):
            continue
        name = f[name_i].strip('"')
        if name not in ("N", "CA", "C", "CB"):
            continue
        try:
            out[name] = np.array([float(f[i]) for i in xyz_i])
        except ValueError:
            return {}
    return out


def measured_hand(code: str) -> tuple[str, float | None]:
    """``(hand, V)`` from the component's idealised coordinates."""
    try:
        cif = get(LIGAND.format(code=code)).decode("utf-8", "replace")
    except urllib.error.HTTPError as exc:
        return f"not retrieved ({exc.code})", None
    xyz = ideal_backbone(cif)
    if not {"N", "CA", "C", "CB"} <= set(xyz):
        return "no C-alpha tetrahedron", None
    v = float(np.dot(xyz["N"] - xyz["CA"], np.cross(xyz["C"] - xyz["CA"], xyz["CB"] - xyz["CA"])))
    if abs(v) < PLANAR_EPS:
        return "flat", v
    return ("L" if v > 0 else "D"), v


def main() -> int:
    stated: dict[str, str | None] = {}
    with ThreadPoolExecutor(max_workers=7) as pool:
        for ctype, hand in zip(ALPHA_TYPES, pool.map(codes_of_type, ALPHA_TYPES)):
            for code in hand:
                stated.setdefault(code, ALPHA_TYPES[ctype])
    print(f"{len(stated)} alpha-peptide-linking components", file=sys.stderr)

    codes = sorted(stated)
    with ThreadPoolExecutor(max_workers=12) as pool:
        measured = dict(zip(codes, pool.map(measured_hand, codes)))

    # A component is given an expected hand only where its stated type and its own
    # idealised coordinates agree. The 49 that disagree are mostly beta-amino acids
    # typed as alpha-peptide linking, whose atom named CB lies in the backbone;
    # expecting either hand of them would report correct structures as wrong.
    table: dict[str, str] = {}
    disagree, unusable = [], []
    for code in codes:
        hand, v = measured[code]
        if hand not in ("L", "D"):
            unusable.append({"code": code, "reason": hand})
        elif stated[code] is None:
            unusable.append({"code": code, "reason": "chem_comp.type states no hand"})
        elif stated[code] != hand:
            disagree.append({"code": code, "chem_comp_type": stated[code], "ideal_coordinates": hand,
                             "signed_volume": round(v, 2)})
        else:
            table[code] = hand

    out = {
        "description": "Expected C-alpha handedness per PDB chemical component, "
                       "measured from the component's idealised coordinates.",
        "source": "RCSB: search.rcsb.org (chem_comp.type) and files.rcsb.org/ligands",
        "retrieved": date.today().isoformat(),
        "planar_eps_angstrom3": PLANAR_EPS,
        "counts": {"components": len(stated), "L": sum(v == "L" for v in table.values()),
                   "D": sum(v == "D" for v in table.values()), "no_expectation": len(unusable) + len(disagree)},
        "left_out_because_the_two_sources_disagree": sorted(disagree, key=lambda d: d["code"]),
        "no_expectation": sorted([u["code"] for u in unusable] + [d["code"] for d in disagree]),
        "hand": table,
    }
    OUT.write_text(json.dumps(out, indent=1, sort_keys=False) + "\n")
    print(json.dumps({k: out[k] for k in ("counts",)}, indent=1)[:2000])
    print(f"wrote {OUT} ({OUT.stat().st_size / 1024:.0f} kB)", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
