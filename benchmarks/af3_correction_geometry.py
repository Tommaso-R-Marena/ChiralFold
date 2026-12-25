#!/usr/bin/env python3
"""What does the AF3 chirality correction do to the local geometry?

Two ways to invert a C-alpha, measured side by side on the same residues:

* **v3.6.0 and earlier** reflected C-alpha through the plane of N, C and C-beta. The
  three bonds to C-alpha keep their lengths, but C-alpha itself moves about 1 A, so
  every angle and torsion that also involves a neighbouring residue is distorted.
* **Now**: the backbone is left exactly as it is and the side chain moves instead.
  C-beta and H-alpha are reflected through the plane of N, C-alpha and C; the rest of
  the side chain follows under a proper rotation, and chi1 is turned to the setting
  that clashes least.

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


def reflect(point, p1, p2, p3):
    """Reflect *point* across the plane through three points."""
    normal = np.cross(p2 - p1, p3 - p1)
    normal = normal / np.linalg.norm(normal)
    return point - 2.0 * float((point - p1) @ normal) * normal


def as_v360(x: dict, chosen: list[int]) -> dict:
    """What releases up to v3.6.0 produced: C-alpha reflected, nothing else moved."""
    out = dict(x)
    for i in chosen:
        out[i, "CA"] = reflect(x[i, "CA"], x[i, "N"], x[i, "C"], x[i, "CB"])
    return out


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
        report = correct_af3_output(str(src), str(dst))
        n_after = detect_chirality_violations(str(dst))["n_violations"]
        a, b = atoms(src), atoms(dst)
    old = as_v360(a, chosen)

    def shifts(x: dict, names: tuple[str, ...]) -> dict[str, float]:
        d = [float(np.linalg.norm(a[i, nm] - x[i, nm]))
             for i in chosen for nm in names if (i, nm) in a and (i, nm) in x]
        return {"mean": round(float(np.mean(d)), 2), "max": round(max(d), 2)}

    side_chain = tuple(sorted({nm for (i, nm) in a if i in chosen
                               and nm not in ("N", "CA", "C", "O")}))
    runs = {"v3.6.0, reflecting C-alpha": [geometry(old, i) for i in chosen],
            "now, reflecting the side chain": [geometry(b, i) for i in chosen]}
    start = [geometry(a, i) for i in chosen]
    table = {}
    for k in start[0]:
        p = np.array([r[k] for r in start])
        row = {"mean_before_deg": round(float(np.nanmean(p)), 1)}
        for label, rows in runs.items():
            q = np.array([r[k] for r in rows])
            ok = ~(np.isnan(p) | np.isnan(q))
            row[f"mean_after_deg [{label}]"] = round(float(q[ok].mean()), 1)
            row[f"mean_abs_change_deg [{label}]"] = round(float(np.abs(p - q)[ok].mean()), 1)
        table[k] = row
    res = {"structure": "1UBQ (L coordinates)", "residues_given_a_D_label": len(chosen),
           "violations_before": n_before, "violations_after": n_after,
           "side_chains_moved": report["correction"]["side_chains_moved"],
           "shift_angstrom": {
               "C-alpha [v3.6.0, reflecting C-alpha]": shifts(old, ("CA",)),
               "C-alpha [now]": shifts(b, ("CA",)),
               "C-beta [now]": shifts(b, ("CB",)),
               "side chain [now]": shifts(b, side_chain)},
           "geometry": table,
           "note": "omega rows are deviations from planarity (0 or 180 degrees)."}
    (ROOT / "results" / "af3_correction_geometry.json").write_text(json.dumps(res, indent=2) + "\n")
    print(json.dumps(res, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
