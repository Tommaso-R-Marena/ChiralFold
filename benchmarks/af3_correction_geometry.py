#!/usr/bin/env python3
"""What does the AF3 chirality correction do to the local backbone geometry?

``correct_af3_output`` inverts a wrong-handed residue by reflecting its C-alpha through
the plane of N, C and C-beta. The three bonds to C-alpha keep their lengths, but C-alpha
itself moves, so every angle and torsion that also involves a neighbouring residue
changes. This script measures by how much.

Test case: ubiquitin with natural L coordinates in which every sixth residue is given a
D label (what an AF3 violation looks like: D requested, L returned). Offline.

Output: results/af3_correction_geometry.json
"""
from __future__ import annotations

import json
import tempfile
from pathlib import Path

import numpy as np

from chiralfold.af3_correct import correct_af3_output, detect_chirality_violations

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "results" / "1UBQ_D_mirror.pdb"  # reflected back to L below
D_TO_L = dict(zip(
    "DAL DAR DSG DAS DCY DGN DGL DHI DIL DLE DLY MED DPN DPR DSN DTH DTR DTY DVA".split(),
    "ALA ARG ASN ASP CYS GLN GLU HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split()))


def atoms(path: Path) -> dict[tuple[int, str], np.ndarray]:
    out = {}
    for ln in path.read_text().splitlines():
        if ln.startswith(("ATOM", "HETATM")):
            out[int(ln[22:26]), ln[12:16].strip()] = np.array([float(ln[i : i + 8]) for i in (30, 38, 46)])
    return out


def angle(a, b, c) -> float:
    u, v = a - b, c - b
    return float(np.degrees(np.arccos(np.clip(u @ v / np.linalg.norm(u) / np.linalg.norm(v), -1, 1))))


def torsion(a, b, c, d) -> float:
    b1, b2, b3 = b - a, c - b, d - c
    n1, n2 = np.cross(b1, b2), np.cross(b2, b3)
    return float(np.degrees(np.arctan2(np.linalg.norm(b2) * b1 @ n2, n1 @ n2)))


def off_planar(w: float) -> float:
    return min(abs(w), 180 - abs(w))


def geometry(x: dict, i: int) -> dict[str, float]:
    return {
        "C(-1)-N-CA": angle(x[i - 1, "C"], x[i, "N"], x[i, "CA"]),
        "N-CA-C": angle(x[i, "N"], x[i, "CA"], x[i, "C"]),
        "CA-C-N(+1)": angle(x[i, "CA"], x[i, "C"], x[i + 1, "N"]),
        "CA-C-O": angle(x[i, "CA"], x[i, "C"], x[i, "O"]),
        "CA-CB-CG": next((angle(x[i, "CA"], x[i, "CB"], x[i, g]) for g in ("CG", "CG1", "OG", "OG1", "SG")
                          if (i, g) in x), float("nan")),
        "omega before residue": off_planar(torsion(x[i - 1, "CA"], x[i - 1, "C"], x[i, "N"], x[i, "CA"])),
        "omega after residue": off_planar(torsion(x[i, "CA"], x[i, "C"], x[i + 1, "N"], x[i + 1, "CA"])),
    }


def main() -> int:
    rows = [ln for ln in SOURCE.read_text().splitlines() if ln.startswith(("ATOM", "HETATM")) and ln[17:20] in D_TO_L
            or ln[17:20] == "GLY" and ln.startswith(("ATOM", "HETATM"))]
    numbers = sorted({int(ln[22:26]) for ln in rows})
    names = {int(ln[22:26]): ln[17:20] for ln in rows}
    chosen = [i for i in numbers[1:-1] if i % 6 == 0 and names[i] in D_TO_L and i - 1 in names and i + 1 in names]
    with tempfile.TemporaryDirectory() as tmp:
        src, dst = Path(tmp) / "in.pdb", Path(tmp) / "out.pdb"
        out = []
        for ln in rows:
            i = int(ln[22:26])
            name = ln[17:20] if i in chosen else D_TO_L.get(ln[17:20], ln[17:20])
            out.append(f"{ln[:17]}{name}{ln[20:30]}{-float(ln[30:38]):8.3f}{ln[38:]}")
        src.write_text("\n".join(out) + "\nEND\n")
        n_before = detect_chirality_violations(str(src))["n_violations"]
        correct_af3_output(str(src), str(dst))
        n_after = detect_chirality_violations(str(dst))["n_violations"]
        a, b = atoms(src), atoms(dst)
    shift = [float(np.linalg.norm(a[i, "CA"] - b[i, "CA"])) for i in chosen]
    before, after = [geometry(a, i) for i in chosen], [geometry(b, i) for i in chosen]
    table = {}
    for k in before[0]:
        p, q = np.array([r[k] for r in before]), np.array([r[k] for r in after])
        ok = ~(np.isnan(p) | np.isnan(q))
        table[k] = {"mean_before_deg": round(float(p[ok].mean()), 1), "mean_after_deg": round(float(q[ok].mean()), 1),
                    "mean_abs_change_deg": round(float(np.abs(p - q)[ok].mean()), 1),
                    "max_after_deg": round(float(q[ok].max()), 1)}
    res = {"structure": "1UBQ (L coordinates)", "residues_given_a_D_label": len(chosen),
           "violations_before": n_before, "violations_after": n_after,
           "ca_shift_angstrom": {"mean": round(float(np.mean(shift)), 2), "max": round(max(shift), 2)},
           "geometry": table,
           "note": "omega rows are deviations from planarity (0 or 180 degrees)."}
    (ROOT / "results" / "af3_correction_geometry.json").write_text(json.dumps(res, indent=2) + "\n")
    print(json.dumps(res, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
