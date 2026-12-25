"""Which hand each PDB chemical component should have at its C-alpha.

Until v3.6.0 both the auditor and the AF3 correction read the expected hand from
the record type: ``ATOM`` meant L, ``HETATM`` meant D. Modified L residues
(CSO, CME, KCX, MSE, ...) are deposited as ``HETATM``, so every one of them was
reported as a chirality error. On a 317-entry comparison against the wwPDB
validation reports that produced 79 false reports and no true ones.

The table here replaces that guess. It is built by
``benchmarks/build_ccd_chirality_table.py`` from two RCSB sources that have to
agree: the component's ``chem_comp.type`` (L- or D-peptide linking) and the hand
measured from the component's own idealised coordinates. A component gets no
expected hand when it is achiral at C-alpha (glycine, AIB), when its idealised
coordinates have no C-alpha tetrahedron, or when the two sources disagree. A
residue with no expected hand is reported as unchecked, never as wrong.

References:
    Westbrook et al. (2015) The chemical component dictionary. *Bioinformatics*
    31:1274-1278. doi:10.1093/bioinformatics/btu789
"""

from __future__ import annotations

import json
import os
from typing import Dict, Optional

__all__ = ["expected_hand", "hand_table", "TABLE_PATH"]

TABLE_PATH = os.path.join(os.path.dirname(__file__), "data", "ccd_chirality.json")

#: Fallback used only if the packaged table cannot be read: the standard
#: residue names, which is what ChiralFold knew before the table existed.
_FALLBACK: Dict[str, str] = {
    **{c: "D" for c in (
        "DAL", "DAR", "DSG", "DAS", "DCY", "DGL", "DGN", "DHI", "DIL", "DLE",
        "DLY", "MED", "DPN", "DPR", "DSN", "DTH", "DTR", "DTY", "DVA")},
    **{c: "L" for c in (
        "ALA", "ARG", "ASN", "ASP", "CYS", "GLU", "GLN", "HIS", "ILE", "LEU",
        "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
        "MSE", "SEP", "TPO", "PTR", "HSD", "HSE", "HSP", "HIE", "HID", "HIP",
        "CYX", "CYM")},
}

_TABLE: Optional[Dict[str, str]] = None


def hand_table() -> Dict[str, str]:
    """The component-to-hand table, read once and cached."""
    global _TABLE
    if _TABLE is None:
        try:
            with open(TABLE_PATH) as fh:
                loaded = json.load(fh)["hand"]
        except (OSError, ValueError, KeyError):
            loaded = dict(_FALLBACK)
        _TABLE = loaded
    return _TABLE


def expected_hand(resname: str) -> Optional[str]:
    """``"L"``, ``"D"``, or ``None`` when the component has no expected hand.

    ``None`` covers glycine and other components that are achiral at C-alpha,
    components whose idealised coordinates define no C-alpha tetrahedron, codes
    the dictionary does not list, and the few whose stated type and idealised
    coordinates disagree. Callers must not treat ``None`` as "L".
    """
    return hand_table().get(resname.strip().upper())
