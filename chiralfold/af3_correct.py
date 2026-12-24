"""
ChiralFold — AlphaFold 3 Chirality Correction Pipeline
========================================================

Detects and corrects chirality violations in AlphaFold 3 outputs.
AF3's diffusion architecture produces ~51% chirality violations on
D-peptides (Childs et al. 2025). This module fixes them.

Correction method:
  For each Cα with the wrong hand, the backbone stays exactly where it is and
  the side chain moves instead. Cβ and Hα are reflected across the plane
  through N, Cα and C: that plane holds three of the four substituents, so the
  reflection inverts the stereocentre while every bond length and both
  N-Cα-Cβ and C-Cα-Cβ angles keep the values they had. Atoms beyond Cβ follow
  as a rigid body under a proper rotation, so a second stereocentre inside the
  side chain (Ile Cβ, Thr Cβ) keeps its own hand. χ1 is then turned to the
  setting that clashes least with the rest of the structure.

  Up to v3.6.0 the correction reflected Cα instead, which moved it by about
  1 Å and left the neighbouring peptide angles distorted (on ubiquitin,
  C-N-Cα 121° → 147°). Nothing in the backbone moves now
  (benchmarks/af3_correction_geometry.py), but a side chain that is covalently
  linked to the rest of the structure (a disulfide, a modified-residue link)
  still needs refinement afterwards.

Reference:
  Childs, Zhou & Donald (2025). "AlphaFold 3 Fails to Predict D-peptide
  Chirality, Fold, and Binding Pose in Heterochiral Complexes."
  bioRxiv 2025.03.14.643307
"""

from __future__ import annotations

import os
from collections import defaultdict
from typing import Dict, List, Optional, Set, Tuple

import numpy as np
from scipy.spatial import cKDTree

from ._pdbio import read_lines_and_records
from .ccd_chirality import expected_hand

# Module-level: do NOT call warnings.filterwarnings globally — that suppresses
# warnings for all downstream user code.


# ─────────────────────────────────────────────────────────────────────────────
# Constants
# ─────────────────────────────────────────────────────────────────────────────

# Kept for callers that import them; the expected hand itself now comes from
# chiralfold.ccd_chirality, which covers every peptide-linking component.
# D-amino acid residue names (HETATM records in PDB)
D_RESNAMES: Set[str] = {
    "DAL", "DAR", "DSG", "DAS", "DCY", "DGL", "DGN",
    "DHI", "DIL", "DLE", "DLY", "MED", "DPN", "DPR",
    "DSN", "DTH", "DTR", "DTY", "DVA",
}

# Standard L-amino acid residue names (ATOM records)
L_RESNAMES: Set[str] = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLU", "GLN", "GLY",
    "HIS", "ILE", "LEU", "LYS", "MET", "PHE", "PRO", "SER",
    "THR", "TRP", "TYR", "VAL",
    "MSE", "SEP", "TPO", "PTR", "HSD", "HSE", "HSP",
    "HIE", "HID", "HIP", "CYX", "CYM",
}

GLYCINE_RESNAMES: Set[str] = {"GLY"}

# Signed-volume convention (matches auditor.py):
#   _signed_volume(ca, n, c, cb) = (n-ca) . ((c-ca) x (cb-ca))
#   positive -> L-chirality (S-configuration, standard amino acids)
#   negative -> D-chirality (R-configuration, mirror-image)
_SV_THRESHOLD = 0.0


# ─────────────────────────────────────────────────────────────────────────────
# PDB Parsing (lightweight, mirrors auditor.py style)
# ─────────────────────────────────────────────────────────────────────────────

class _Atom:
    """Lightweight representation of a parsed PDB atom record."""

    __slots__ = [
        "record", "serial", "name", "altloc", "resname",
        "chain", "resseq", "icode", "model",
        "x", "y", "z", "element",
        "line_idx",  # original line index for rewriting
    ]

    def __init__(
        self,
        record: str, serial: int, name: str, altloc: str,
        resname: str, chain: str, resseq: int, icode: str,
        x: float, y: float, z: float, element: str,
        line_idx: int = -1, model: int = 1,
    ):
        self.record   = record
        self.serial   = serial
        self.name     = name
        self.altloc   = altloc
        self.resname  = resname
        self.chain    = chain
        self.resseq   = resseq
        self.icode    = icode
        self.model    = model
        self.x        = x
        self.y        = y
        self.z        = z
        self.element  = element
        self.line_idx = line_idx

    @property
    def xyz(self) -> np.ndarray:
        return np.array([self.x, self.y, self.z])

    @xyz.setter
    def xyz(self, coords: np.ndarray) -> None:
        self.x, self.y, self.z = float(coords[0]), float(coords[1]), float(coords[2])


def _parse_pdb_full(pdb_path: str):
    """
    Parse ATOM and HETATM records from *pdb_path*.

    Reads **every** model: a multi-model file is corrected model by model, and
    each residue is keyed by its model number so stereocentres in models 2..n
    are neither skipped nor conflated with model 1. Alternate locations are
    resolved to one self-consistent conformation by
    :mod:`chiralfold._pdbio`.

    Returns:
        (lines, atoms) where lines is the raw list of all PDB lines,
        and atoms is a list of _Atom objects with line_idx set.
    """
    lines, records = read_lines_and_records(pdb_path, first_model_only=False)
    atoms = [
        _Atom(
            record=r.record, serial=r.serial, name=r.name, altloc=r.altloc,
            resname=r.resname, chain=r.chain, resseq=r.resseq, icode=r.icode,
            x=r.x, y=r.y, z=r.z, element=r.element,
            line_idx=r.line_idx, model=r.model,
        )
        for r in records
    ]
    return lines, atoms


def _group_by_residue(atoms: List[_Atom]) -> Dict[Tuple, List[_Atom]]:
    """Group atoms into residues keyed by (model, chain, resseq, icode, resname).

    The insertion code and model number are part of the key: keying on
    ``(chain, resseq)`` alone merged residues ``47`` and ``47A``, and merged the
    same residue across NMR models.
    """
    groups: Dict[Tuple, List[_Atom]] = defaultdict(list)
    for a in atoms:
        key = (a.model, a.chain, a.resseq, a.icode, a.resname)
        groups[key].append(a)
    return dict(sorted(groups.items(), key=lambda kv: kv[0][:4]))


# ─────────────────────────────────────────────────────────────────────────────
# Chirality geometry
# ─────────────────────────────────────────────────────────────────────────────

def _signed_volume(ca: np.ndarray, n: np.ndarray,
                   c: np.ndarray, cb: np.ndarray) -> float:
    """
    Compute the signed volume of the tetrahedron (Cα; N, C, Cβ).

    Sign convention (consistent with auditor.py):
      positive -> L-chirality (S-configuration)
      negative -> D-chirality (R-configuration)

    Uses the scalar triple product: (N-Cα) · ((C-Cα) × (Cβ-Cα))
    """
    v1 = n  - ca
    v2 = c  - ca
    v3 = cb - ca
    return float(np.dot(v1, np.cross(v2, v3)))


def _estimate_cb(ca: np.ndarray, n: np.ndarray, c: np.ndarray) -> np.ndarray:
    """
    Estimate an **L-configured** Cβ position from backbone atoms alone.

    Places a pseudo-Cβ 1.52 Å from Cα, off the N–Cα–C plane on the side an
    L-amino acid's Cβ would occupy.

    .. warning::
       Because the construction fixes the side of the plane, the signed volume
       computed with this pseudo-Cβ is **positive by construction** and carries
       no information about the deposited stereochemistry. It must therefore
       never be used to *classify* a residue — doing so labels every Cβ-less
       residue "L" and reports a false violation for every D-residue with an
       unmodelled side chain. :func:`detect_chirality_violations` instead uses
       Hα when Cβ is absent, and otherwise reports the residue as
       unassignable. This helper is kept for callers that want an idealised
       L-Cβ position (e.g. rebuilding).
    """
    v1 = n - ca
    v2 = c - ca
    v1 = v1 / (np.linalg.norm(v1) + 1e-10)
    v2 = v2 / (np.linalg.norm(v2) + 1e-10)
    # Bisector direction (points roughly toward where Cβ would be)
    bisector = v1 + v2
    norm_bisector = np.linalg.norm(bisector)
    if norm_bisector < 1e-10:
        bisector = np.cross(v1, v2)
    else:
        bisector = bisector / norm_bisector

    # Normal to backbone plane
    normal = np.cross(v1, v2)
    norm_n = np.linalg.norm(normal)
    if norm_n < 1e-10:
        normal = np.array([0.0, 0.0, 1.0])
    else:
        normal = normal / norm_n

    # Cβ direction: combine bisector and normal
    cb_dir = -bisector + normal
    cb_dir = cb_dir / (np.linalg.norm(cb_dir) + 1e-10)
    return ca + 1.52 * cb_dir


def _reflect_across_plane(point: np.ndarray,
                           p1: np.ndarray,
                           p2: np.ndarray,
                           p3: np.ndarray) -> np.ndarray:
    """
    Reflect *point* across the plane defined by three points p1, p2, p3.

    Algorithm:
      1. Compute plane normal from cross product of (p2-p1) and (p3-p1).
      2. Project the point onto the plane.
      3. Reflect: new_pos = point - 2 * d * normal
         where d is the signed distance from point to the plane.
    """
    v1 = p2 - p1
    v2 = p3 - p1
    normal = np.cross(v1, v2)
    norm_len = np.linalg.norm(normal)
    if norm_len < 1e-10:
        return point.copy()
    normal = normal / norm_len
    d = np.dot(point - p1, normal)
    return point - 2.0 * d * normal


# ─────────────────────────────────────────────────────────────────────────────
# Public API
# ─────────────────────────────────────────────────────────────────────────────

#: Hα names recognised as the fourth Cα substituent, in preference order.
_HA_NAMES: Tuple[str, ...] = ("HA", "HA2", "1HA", "2HA", "HA1")

#: |V| below which the Cα tetrahedron is treated as planar and its sign as
#: noise. Matches ``chiralfold.auditor.CHIRALITY_PLANAR_EPS``.
CHIRALITY_PLANAR_EPS = 0.05


def _residue_substituents(
    res_atoms: List["_Atom"],
) -> Tuple[Optional[Tuple["_Atom", "_Atom", "_Atom", "_Atom"]], float, str]:
    """Pick the four atoms defining a residue's Cα tetrahedron.

    Returns ``((ca, n, c, fourth), sign, basis)``. *sign* is ``+1`` when the
    fourth substituent is Cβ and ``-1`` when it is Hα, whose tetrahedron carries
    the opposite convention (Hα sits on the far side of the N/C/Cβ plane).
    *basis* is ``"cb"``, ``"ha"``, ``"missing_backbone"`` or
    ``"no_fourth_substituent"``.
    """
    atom_by_name = {a.name: a for a in res_atoms}
    ca_atom = atom_by_name.get("CA")
    n_atom = atom_by_name.get("N")
    c_atom = atom_by_name.get("C")
    if ca_atom is None or n_atom is None or c_atom is None:
        return None, 0.0, "missing_backbone"

    cb_atom = atom_by_name.get("CB")
    if cb_atom is not None:
        return (ca_atom, n_atom, c_atom, cb_atom), 1.0, "cb"

    ha_atom = next(
        (atom_by_name[nm] for nm in _HA_NAMES if nm in atom_by_name), None
    )
    if ha_atom is None:
        return None, 0.0, "no_fourth_substituent"
    return (ca_atom, n_atom, c_atom, ha_atom), -1.0, "ha"


def _residue_chirality(res_atoms: List["_Atom"]) -> Tuple[Optional[str], float, str]:
    """Classify one residue's Cα stereochemistry from its coordinates.

    Returns ``(found, signed_volume, basis)`` where *found* is ``"L"``, ``"D"``
    or ``None`` when the residue cannot be assigned, and *basis* is one of
    ``"cb"``, ``"ha"``, ``"missing_backbone"``, ``"no_fourth_substituent"`` or
    ``"planar"``.
    """
    quad, sign, basis = _residue_substituents(res_atoms)
    if quad is None:
        return None, 0.0, basis

    ca, n, c, fourth = quad
    sv = sign * _signed_volume(ca.xyz, n.xyz, c.xyz, fourth.xyz)
    if abs(sv) < CHIRALITY_PLANAR_EPS:
        return None, sv, "planar"
    return ("L" if sv > _SV_THRESHOLD else "D"), sv, basis


def _signed_volumes_batch(
    ca: np.ndarray, n: np.ndarray, c: np.ndarray, fourth: np.ndarray
) -> np.ndarray:
    """Row-wise ``(N−Cα)·[(C−Cα)×(X−Cα)]`` over ``(m, 3)`` arrays."""
    v1 = n - ca
    v2 = c - ca
    v3 = fourth - ca
    return np.einsum("ij,ij->i", v1, np.cross(v2, v3))


def _expected_chirality(resname: str) -> Optional[str]:
    """The hand this component should have, or ``None`` if it has none.

    Up to v3.6.0 an unrecognised name fell back to the record type: ``HETATM``
    meant D. Modified L residues (CSO, CME, KCX, ...) are deposited as
    ``HETATM``, so each was reported as an error. The expected hand now comes
    from the chemical component dictionary, and a component with no stated
    hand is left unchecked instead of assumed to be D.
    """
    return expected_hand(resname)


# ─────────────────────────────────────────────────────────────────────────────
# Inverting one stereocentre without moving the backbone
# ─────────────────────────────────────────────────────────────────────────────

#: Backbone heavy atoms. The correction never moves these.
_BACKBONE_HEAVY: Set[str] = {"N", "CA", "C", "O", "OXT", "OT1", "OT2"}

#: Amide and chain-terminal hydrogens, which belong to the backbone.
_BACKBONE_H: Set[str] = {"H", "HN", "H1", "H2", "H3", "HT1", "HT2", "HT3", "DN"}

#: Heavy-atom separation (Å) under which a contact counts as a clash while χ1
#: is chosen. Below the ~3.0 Å of a van der Waals contact between carbons.
CLASH_CUTOFF = 2.8

#: χ1 settings tried, in degrees, with 0 meaning the rigid rotation itself.
_CHI1_STEPS: Tuple[int, ...] = tuple(range(0, 360, 10))


def _rotation_about(axis: np.ndarray, angle: float) -> np.ndarray:
    """Rotation matrix for a right-handed turn of *angle* about a unit *axis*."""
    k = np.array([[0.0, -axis[2], axis[1]],
                  [axis[2], 0.0, -axis[0]],
                  [-axis[1], axis[0], 0.0]])
    return np.eye(3) + np.sin(angle) * k + (1.0 - np.cos(angle)) * (k @ k)


def _rotation_between(u: np.ndarray, v: np.ndarray) -> np.ndarray:
    """Proper rotation taking unit vector *u* onto unit vector *v*."""
    axis = np.cross(u, v)
    sin_a = float(np.linalg.norm(axis))
    cos_a = float(np.dot(u, v))
    if sin_a < 1e-9:
        if cos_a > 0.0:
            return np.eye(3)
        perp = np.cross(u, np.array([1.0, 0.0, 0.0]))
        if np.linalg.norm(perp) < 1e-9:
            perp = np.cross(u, np.array([0.0, 1.0, 0.0]))
        return _rotation_about(perp / np.linalg.norm(perp), np.pi)
    return _rotation_about(axis / sin_a, float(np.arctan2(sin_a, cos_a)))


def _is_hydrogen(atom: "_Atom") -> bool:
    element = atom.element.strip().upper()
    return element in ("H", "D") if element else atom.name[:1] in ("H", "D")


def _best_chi1(
    placed: Dict[int, np.ndarray],
    atoms: List["_Atom"],
    ca: np.ndarray,
    cb: np.ndarray,
    environment: Optional[Tuple["cKDTree", np.ndarray, int]],
) -> Dict[int, np.ndarray]:
    """Turn the side chain about Cα–Cβ to the setting that clashes least.

    χ1 is a free torsion, so this changes no bond length or bond angle. The
    rigid rotation that inverts the stereocentre can swing a long side chain
    into its surroundings; turning it costs nothing and often avoids that.
    """
    if environment is None or not atoms:
        return placed
    tree, residue_ids, this_residue = environment
    axis = cb - ca
    length = float(np.linalg.norm(axis))
    if length < 1e-6:
        return placed
    axis = axis / length
    heavy = [a for a in atoms if not _is_hydrogen(a)]
    if not heavy:
        return placed
    base = np.array([placed[a.line_idx] for a in heavy])

    best, best_score = placed, None
    for degrees in _CHI1_STEPS:
        turned = cb + (base - cb) @ _rotation_about(axis, np.radians(degrees)).T
        distance, index = tree.query(turned, k=min(8, tree.n))
        distance = np.atleast_2d(distance)
        index = np.atleast_2d(index)
        counts = (distance < CLASH_CUTOFF) & (residue_ids[index] != this_residue)
        score = float(np.sum(np.where(counts, CLASH_CUTOFF - distance, 0.0) ** 2))
        if best_score is None or score < best_score - 1e-9:
            best_score = score
            best = dict(placed)
            if degrees:
                moved = cb + (np.array([placed[a.line_idx] for a in atoms]) - cb) @ (
                    _rotation_about(axis, np.radians(degrees)).T
                )
                best.update({a.line_idx: xyz for a, xyz in zip(atoms, moved)})
        if best_score == 0.0:
            break
    return best


def _invert_stereocentre(
    res_atoms: List["_Atom"],
    environment: Optional[Tuple["cKDTree", np.ndarray, int]] = None,
) -> Tuple[Optional[Dict[int, np.ndarray]], bool]:
    """Coordinates that invert one residue's Cα, with the backbone left alone.

    Returns ``(moves, side_chain_moved)``, where *moves* maps a line index to
    its new position, or ``(None, False)`` when the residue cannot be inverted
    (no backbone, or neither Cβ nor Hα to move).
    """
    by_name = {a.name: a for a in res_atoms}
    ca_atom, n_atom, c_atom = by_name.get("CA"), by_name.get("N"), by_name.get("C")
    if ca_atom is None or n_atom is None or c_atom is None:
        return None, False
    ca, n_pos, c_pos = ca_atom.xyz, n_atom.xyz, c_atom.xyz

    def mirror(point: np.ndarray) -> np.ndarray:
        return _reflect_across_plane(point, n_pos, ca, c_pos)

    hydrogens = [by_name[nm] for nm in _HA_NAMES if nm in by_name]
    moves: Dict[int, np.ndarray] = {a.line_idx: mirror(a.xyz) for a in hydrogens}

    cb_atom = by_name.get("CB")
    if cb_atom is None:
        # Nothing but Hα was modelled, which is also all the detector measured.
        return (moves, False) if moves else (None, False)

    cb_new = mirror(cb_atom.xyz)
    moves[cb_atom.line_idx] = cb_new

    u, v = cb_atom.xyz - ca, cb_new - ca
    if min(np.linalg.norm(u), np.linalg.norm(v)) < 1e-6:
        return None, False
    rotation = _rotation_between(u / np.linalg.norm(u), v / np.linalg.norm(v))
    beyond = [
        a for a in res_atoms
        if a.name not in _BACKBONE_HEAVY and a.name not in _BACKBONE_H
        and a.name != "CB" and a.name not in _HA_NAMES and a.line_idx >= 0
    ]
    if beyond:
        placed = {a.line_idx: ca + rotation @ (a.xyz - ca) for a in beyond}
        moves.update(_best_chi1(placed, beyond, ca, cb_new, environment))
    return moves, True


def detect_chirality_violations(pdb_path: str) -> Dict:
    """
    Parse a PDB file and detect chirality violations at Cα stereocenters.

    For ATOM records (standard L-amino acids): expects L-chirality
    (positive signed volume). For HETATM records with D-residue names
    (DAL, DTR, etc.): expects D-chirality (negative signed volume).
    Glycine and proline are skipped.

    A residue is only classified when a fourth Cα substituent is present:
    Cβ if modelled, otherwise Hα (with the opposite sign convention). Residues
    with neither, and residues whose tetrahedron is degenerate
    (``|V| < CHIRALITY_PLANAR_EPS``), are reported as *unassignable* rather than
    forced into a class. Earlier releases substituted an idealised L-Cβ built
    from the backbone, which is positive by construction and therefore reported
    a false violation for every D-residue with an unmodelled side chain.

    Args:
        pdb_path: Path to the PDB file to analyse.

    Returns:
        dict with keys:
          - n_residues (int): Total residues parsed (all models).
          - n_models (int): Number of models present.
          - n_checked (int): Residues where chirality was evaluated.
          - n_unassignable (int): Residues skipped for lack of a fourth
            substituent or a degenerate tetrahedron.
          - n_no_expectation (int): Residues whose component has no expected
            hand, so nothing can be right or wrong about it.
          - n_violations (int): Residues with incorrect chirality.
          - pct_violations (float): Percentage of checked residues violated.
          - violations (list[dict]): Per-violation details with resnum,
            resname, chain, icode, model, expected_chirality,
            found_chirality, signed_volume, basis.
    """
    if not os.path.isfile(pdb_path):
        raise FileNotFoundError(f"PDB file not found: {pdb_path}")

    _, atoms = _parse_pdb_full(pdb_path)
    return _detect_from_atoms(atoms)


def _detect_from_atoms(atoms: List["_Atom"]) -> Dict:
    """Detection core shared by the public entry points (no file I/O).

    Signed volumes for every candidate residue are evaluated in one batched
    call: a per-residue ``np.cross``/``np.dot`` pair costs more in numpy
    dispatch than in arithmetic, and this is the inner loop of a PDB-wide scan.
    """
    residues = _group_by_residue(atoms)

    n_residues = len(residues)
    n_models = len({a.model for a in atoms}) if atoms else 0
    n_unassignable = 0
    n_no_expectation = 0

    # ── Gather the tetrahedron of every evaluable residue ─────────────────
    keys: List[Tuple] = []
    bases: List[str] = []
    signs: List[float] = []
    expectations: List[str] = []
    coords: List[Tuple] = []

    for key, res_atoms in residues.items():
        resname = key[4]
        # Skip glycine (achiral) and proline (ring complicates geometry)
        if resname in GLYCINE_RESNAMES or resname in {"PRO", "DPR"}:
            continue

        quad, sign, basis = _residue_substituents(res_atoms)
        if basis == "missing_backbone":
            continue  # Cannot evaluate without backbone atoms
        if quad is None:
            n_unassignable += 1
            continue

        expected = _expected_chirality(resname)
        if expected is None:
            # The component has no stated hand (an achiral Cα, or a code the
            # dictionary does not cover). Measuring it would be meaningless.
            n_no_expectation += 1
            continue

        ca, n_at, c_at, fourth = quad
        keys.append(key)
        bases.append(basis)
        signs.append(sign)
        expectations.append(expected)
        coords.append((
            (ca.x, ca.y, ca.z), (n_at.x, n_at.y, n_at.z),
            (c_at.x, c_at.y, c_at.z), (fourth.x, fourth.y, fourth.z),
        ))

    violations: List[Dict] = []
    n_checked = 0

    if coords:
        arr = np.asarray(coords, dtype=float)   # (m, 4, 3)
        sv = np.asarray(signs) * _signed_volumes_batch(
            arr[:, 0], arr[:, 1], arr[:, 2], arr[:, 3]
        )
        assignable = np.abs(sv) >= CHIRALITY_PLANAR_EPS
        n_unassignable += int((~assignable).sum())
        n_checked = int(assignable.sum())

        found_l = sv > _SV_THRESHOLD
        for i in np.flatnonzero(assignable):
            expected = expectations[i]
            found = "L" if found_l[i] else "D"
            if found == expected:
                continue
            model, chain, resseq, icode, resname = keys[i]
            violations.append({
                "resnum":             resseq,
                "resname":            resname,
                "chain":              chain,
                "icode":              icode,
                "model":              model,
                "expected_chirality": expected,
                "found_chirality":    found,
                "signed_volume":      float(sv[i]),
                "basis":              bases[i],
            })

    n_violations  = len(violations)
    pct_violations = (n_violations / n_checked * 100.0) if n_checked > 0 else 0.0

    return {
        "n_residues":    n_residues,
        "n_models":      n_models,
        "n_checked":     n_checked,
        "n_unassignable": n_unassignable,
        "n_no_expectation": n_no_expectation,
        "n_violations":  n_violations,
        "pct_violations": pct_violations,
        "violations":    violations,
    }


def _format_coord(v: float) -> str:
    """Format a coordinate for a PDB ATOM line (8.3f, 8 chars wide)."""
    return f"{v:8.3f}"


def _rewrite_atom_coords(line: str, x: float, y: float, z: float) -> str:
    """
    Rewrite the X, Y, Z fields of a PDB ATOM/HETATM line.

    PDB format: columns 31-38 = X, 39-46 = Y, 47-54 = Z (1-indexed).
    In 0-indexed Python: [30:38], [38:46], [46:54].
    """
    if len(line) < 54:
        return line
    new_line = (
        line[:30]
        + f"{x:8.3f}"
        + f"{y:8.3f}"
        + f"{z:8.3f}"
        + line[54:]
    )
    return new_line


def correct_chirality(pdb_path: str, output_path: str) -> Dict:
    """
    Correct chirality violations in a PDB file by reflecting offending Cα atoms.

    For each Cα with incorrect chirality:
      1. Identify its N, C, Cβ neighbours.
      2. Reflect Cβ and Hα across the plane through N, Cα and C. This inverts
         the stereocentre and leaves the backbone, every bond length and both
         N-Cα-Cβ and C-Cα-Cβ angles untouched.
      3. Move the rest of the side chain rigidly with Cβ, then turn χ1 to the
         setting that clashes least with the surroundings.
      4. Write all corrected coordinates to output_path.

    Args:
        pdb_path:    Path to the input PDB file (AF3 output).
        output_path: Path to write the corrected PDB file.

    Returns:
        dict with keys:
          - n_corrected (int): Number of stereocentres corrected.
          - n_skipped (int): Violations with too few atoms to invert.
          - side_chains_moved (int): Corrections that moved a side chain
            (the rest moved Hα alone).
          - violations_before (int): Violations detected before correction.
          - violations_after (int): Violations remaining after correction.
          - output_path (str): Path to the output file.
    """
    if not os.path.isfile(pdb_path):
        raise FileNotFoundError(f"PDB file not found: {pdb_path}")

    # Parse once, then detect from the in-memory atoms. Earlier releases parsed
    # the input up to four times per correction (detect, re-parse for lines,
    # verify, and again in correct_af3_output).
    lines, atoms = _parse_pdb_full(pdb_path)
    before_report = _detect_from_atoms(atoms)
    violations = before_report["violations"]

    if not violations:
        # No corrections needed — copy file as-is
        with open(output_path, "w") as fh:
            fh.writelines(lines)
        return {
            "n_corrected":       0,
            "n_skipped":         0,
            "side_chains_moved": 0,
            "violations_before": 0,
            "violations_after":  0,
            "output_path":       output_path,
        }

    residues = _group_by_residue(atoms)

    # Violation lookup keyed on the full residue identity. Keying on
    # (chain, resnum) alone made a violation at residue 47 also "correct"
    # residue 47A, and a violation in model 1 also flip models 2..n.
    viol_keys = {
        (v["model"], v["chain"], v["resnum"], v["icode"]) for v in violations
    }

    # Work on a mutable copy of lines
    new_lines = list(lines)
    n_corrected = 0
    n_skipped = 0
    side_chains_moved = 0

    # One KD-tree of heavy atoms per model, so χ1 can be chosen against the
    # real surroundings. Contacts within the residue being corrected are
    # ignored: the tree carries each atom's residue index for that.
    environments: Dict[int, Tuple[cKDTree, np.ndarray, Dict[Tuple, int]]] = {}
    for model in {a.model for a in atoms}:
        heavy = [a for a in atoms if a.model == model and not _is_hydrogen(a)]
        if not heavy:
            continue
        numbering: Dict[Tuple, int] = {}
        ids = np.fromiter(
            (numbering.setdefault((a.chain, a.resseq, a.icode), len(numbering))
             for a in heavy),
            dtype=int, count=len(heavy),
        )
        points = np.array([[a.x, a.y, a.z] for a in heavy])
        environments[model] = (cKDTree(points), ids, numbering)

    for (model, chain, resseq, icode, _resname), res_atoms in residues.items():
        if (model, chain, resseq, icode) not in viol_keys:
            continue

        environment = None
        if model in environments:
            tree, ids, numbering = environments[model]
            environment = (tree, ids, numbering.get((chain, resseq, icode), -1))

        moves, moved_side_chain = _invert_stereocentre(res_atoms, environment)
        if moves is None:
            n_skipped += 1
            continue

        for line_idx, xyz in moves.items():
            if line_idx >= 0:
                new_lines[line_idx] = _rewrite_atom_coords(
                    new_lines[line_idx], xyz[0], xyz[1], xyz[2]
                )
        n_corrected += 1
        side_chains_moved += int(moved_side_chain)

    # Write output
    out_dir = os.path.dirname(os.path.abspath(output_path))
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    with open(output_path, "w") as fh:
        fh.writelines(new_lines)

    # Verify corrections by re-reading what was actually written
    after_report = detect_chirality_violations(output_path)

    return {
        "n_corrected":       n_corrected,
        "n_skipped":         n_skipped,
        "side_chains_moved": side_chains_moved,
        "violations_before": before_report["n_violations"],
        "violations_after":  after_report["n_violations"],
        "output_path":       output_path,
    }


def correct_af3_output(pdb_path: str, output_path: Optional[str] = None) -> Dict:
    """
    Convenience wrapper: detect, correct, and verify AF3 chirality violations.

    Detects chirality violations in the AF3 PDB output, corrects them by
    reflecting offending Cα atoms, then re-detects to confirm the fix.

    Args:
        pdb_path:    Path to the AF3-generated PDB file.
        output_path: Where to write the corrected PDB. If None, derives a
                     path by inserting '_corrected' before the extension.

    Returns:
        dict with full report:
          - input_path (str)
          - output_path (str)
          - before (dict): detect_chirality_violations result before correction
          - correction (dict): correct_chirality result (n_corrected, etc.)
          - after (dict): detect_chirality_violations result after correction
          - success (bool): True if all violations were resolved
          - summary (str): Human-readable one-line summary
    """
    if not os.path.isfile(pdb_path):
        raise FileNotFoundError(f"PDB file not found: {pdb_path}")

    if output_path is None:
        base, ext = os.path.splitext(pdb_path)
        output_path = f"{base}_corrected{ext}"

    # Step 1: Detect (single parse, reused below)
    _, atoms = _parse_pdb_full(pdb_path)
    before = _detect_from_atoms(atoms)

    if before["n_violations"] == 0:
        # Nothing to do — just copy
        import shutil
        shutil.copy2(pdb_path, output_path)
        after = before
        correction = {
            "n_corrected":       0,
            "n_skipped":         0,
            "side_chains_moved": 0,
            "violations_before": 0,
            "violations_after":  0,
            "output_path":       output_path,
        }
    else:
        # Step 2: Correct (re-detects internally, then verifies from the file it
        # wrote — so the reported "after" numbers describe the output on disk)
        correction = correct_chirality(pdb_path, output_path)
        after = detect_chirality_violations(output_path)

    success = after["n_violations"] == 0

    summary = (
        f"Corrected {correction['n_corrected']} of "
        f"{before['n_violations']} violations "
        f"({before['pct_violations']:.1f}% → "
        f"{after['pct_violations']:.1f}%)"
    )

    return {
        "input_path":  pdb_path,
        "output_path": output_path,
        "before":      before,
        "correction":  correction,
        "after":       after,
        "success":     success,
        "summary":     summary,
    }


# ─────────────────────────────────────────────────────────────────────────────
# CLI / test block
# ─────────────────────────────────────────────────────────────────────────────

if __name__ == "__main__":
    import sys
    import tempfile
    import textwrap

    # ── Minimal synthetic PDB for self-test ──────────────────────────────────
    # A single alanine residue with an intentionally wrong (D) Cα geometry
    # encoded as an L-residue (ATOM ALA). The signed volume will be positive,
    # indicating a violation.
    SYNTHETIC_PDB = textwrap.dedent("""\
        ATOM      1  N   ALA A   1       1.201   0.847   0.000  1.00  0.00           N
        ATOM      2  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C
        ATOM      3  C   ALA A   1      -1.250   0.881   0.000  1.00  0.00           C
        ATOM      4  O   ALA A   1      -1.200   2.095   0.000  1.00  0.00           O
        ATOM      5  CB  ALA A   1       0.000  -0.500  -1.200  1.00  0.00           C
        END
    """)
    # CB is at -z: signed volume is negative -> D geometry, but residue is ALA (L)
    # -> should detect 1 violation

    # A correct L-Ala: CB at +z gives positive signed volume (L-chirality)
    CORRECT_PDB = textwrap.dedent("""\
        ATOM      1  N   ALA A   1       1.201   0.847   0.000  1.00  0.00           N
        ATOM      2  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C
        ATOM      3  C   ALA A   1      -1.250   0.881   0.000  1.00  0.00           C
        ATOM      4  O   ALA A   1      -1.200   2.095   0.000  1.00  0.00           O
        ATOM      5  CB  ALA A   1       0.000  -0.500   1.200  1.00  0.00           C
        END
    """)

    print("=" * 60)
    print("ChiralFold — AF3 Correction Self-Test")
    print("=" * 60)

    with tempfile.TemporaryDirectory() as tmpdir:
        # Test detect on correct L-ala
        correct_file = os.path.join(tmpdir, "correct.pdb")
        with open(correct_file, "w") as f:
            f.write(CORRECT_PDB)

        report = detect_chirality_violations(correct_file)
        print(f"\n[Correct L-Ala] n_violations = {report['n_violations']} "
              f"(expected 0)")

        # Test detect on intentionally wrong D-like Cα with L label
        wrong_file = os.path.join(tmpdir, "wrong.pdb")
        with open(wrong_file, "w") as f:
            f.write(SYNTHETIC_PDB)

        report2 = detect_chirality_violations(wrong_file)
        print(f"[Wrong L-Ala]   n_violations = {report2['n_violations']} "
              f"(expected 1 if geometry is inverted)")
        if report2["violations"]:
            v = report2["violations"][0]
            print(f"  Residue {v['resnum']} {v['resname']} chain {v['chain']}: "
                  f"expected {v['expected_chirality']}, "
                  f"found {v['found_chirality']}, "
                  f"SV = {v['signed_volume']:.4f}")

        # Test correction pipeline
        out_file = os.path.join(tmpdir, "corrected.pdb")
        full_report = correct_af3_output(wrong_file, out_file)
        print(f"\n[correct_af3_output] {full_report['summary']}")
        print(f"  Success: {full_report['success']}")

    # If a PDB path is passed as argument, run on it
    if len(sys.argv) > 1:
        pdb = sys.argv[1]
        out = sys.argv[2] if len(sys.argv) > 2 else None
        print(f"\nProcessing: {pdb}")
        result = correct_af3_output(pdb, out)
        print(result["summary"])
        for k, v in result["before"].items():
            if k != "violations":
                print(f"  Before {k}: {v}")
        for k, v in result["after"].items():
            if k != "violations":
                print(f"  After  {k}: {v}")
