"""
Tests for chiralfold.af3_correct — AlphaFold 3 chirality correction pipeline.

We use synthetic PDB fixtures with deliberate chirality inversions because AF3
weights are not publicly redistributable. The fixture builders are isolated in
``tests/fixtures/af3_correction/`` and documented in the directory README.

For each fixture we check three properties of the correction pipeline:
  1. violations are detected before correction;
  2. the corrected coordinates produce a geometrically valid Cα (CA-N, CA-C,
     and CA-Cβ bond lengths within tolerance of the input);
  3. no new violations are introduced (in particular at neighbouring residues).

The geometry tests below use the bundled ubiquitin fragment, which has real
coordinates and two residues (Ile, Thr) with a second stereocentre in the side
chain. They pin the properties the correction promises: the backbone does not
move at all, bond lengths and bond angles are unchanged, and the side chain
keeps its own internal geometry and its own hand.
"""

from __future__ import annotations

import shutil
import textwrap
from pathlib import Path

import numpy as np
import pytest

from chiralfold.af3_correct import (
    CLASH_CUTOFF,
    detect_chirality_violations,
    correct_af3_output,
    correct_chirality,
    _estimate_cb,
    _format_coord,
    _parse_pdb_full,
    _best_chi1,
    _reflect_across_plane,
    _rewrite_atom_coords,
    _signed_volume,
)

FRAGMENT = Path(__file__).resolve().parents[1] / "chiralfold" / "data" / "examples" / "toy_ubiquitin_fragment.pdb"

#: L residue names in the fragment and the D code for each.
_D_CODE = {"MET": "MED", "GLN": "DGN", "ILE": "DIL", "PHE": "DPN", "VAL": "DVA",
           "LYS": "DLY", "THR": "DTH", "LEU": "DLE"}

FIXTURE_DIR = Path(__file__).parent / "fixtures" / "af3_correction"
FIXTURE_DIR.mkdir(parents=True, exist_ok=True)


# --- Synthetic PDB builders (deterministic; deliberate chirality flips) ----

_L_ALA_INVERTED = textwrap.dedent("""\
    ATOM      1  N   ALA A   1       1.201   0.847   0.000  1.00  0.00           N
    ATOM      2  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C
    ATOM      3  C   ALA A   1      -1.250   0.881   0.000  1.00  0.00           C
    ATOM      4  O   ALA A   1      -1.200   2.095   0.000  1.00  0.00           O
    ATOM      5  CB  ALA A   1       0.000  -0.500  -1.200  1.00  0.00           C
    ATOM      6  HA  ALA A   1       0.100   0.100   1.000  1.00  0.00           H
    END
""")

_L_ALA_CORRECT = textwrap.dedent("""\
    ATOM      1  N   ALA A   1       1.201   0.847   0.000  1.00  0.00           N
    ATOM      2  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C
    ATOM      3  C   ALA A   1      -1.250   0.881   0.000  1.00  0.00           C
    ATOM      4  O   ALA A   1      -1.200   2.095   0.000  1.00  0.00           O
    ATOM      5  CB  ALA A   1       0.000  -0.500   1.200  1.00  0.00           C
    END
""")

# DAL HETATM with Cβ on the L (negative-z) side: signed volume should come out
# positive -> "L found" against "D expected" -> a chirality violation.
_D_ALA_INVERTED = textwrap.dedent("""\
    HETATM    1  N   DAL B   1       1.201   0.847   0.000  1.00  0.00           N
    HETATM    2  CA  DAL B   1       0.000   0.000   0.000  1.00  0.00           C
    HETATM    3  C   DAL B   1      -1.250   0.881   0.000  1.00  0.00           C
    HETATM    4  O   DAL B   1      -1.200   2.095   0.000  1.00  0.00           O
    HETATM    5  CB  DAL B   1       0.000  -0.500   1.200  1.00  0.00           C
    END
""")


@pytest.fixture(scope="module")
def fixtures(tmp_path_factory) -> dict:
    """Materialize synthetic PDBs into both the repo fixture dir (for ground-
    truth artifacts) and a tmp scratch dir (for output files)."""
    scratch = tmp_path_factory.mktemp("af3_corr_outputs")

    layout = {
        "l_ala_inverted":  _L_ALA_INVERTED,
        "l_ala_correct":   _L_ALA_CORRECT,
        "d_ala_inverted":  _D_ALA_INVERTED,
    }
    paths = {}
    for stem, content in layout.items():
        fixture_path = FIXTURE_DIR / f"synthetic_{stem}.pdb"
        fixture_path.write_text(content)
        paths[stem] = fixture_path

    return {"fixtures": paths, "scratch": scratch}


# ----- Detection ----------------------------------------------------------

def test_detects_l_ala_inverted(fixtures):
    report = detect_chirality_violations(str(fixtures["fixtures"]["l_ala_inverted"]))
    assert report["n_checked"] == 1
    assert report["n_violations"] == 1
    v = report["violations"][0]
    assert v["resname"] == "ALA"
    assert v["expected_chirality"] == "L"
    assert v["found_chirality"] == "D"


def test_detects_d_ala_inverted(fixtures):
    report = detect_chirality_violations(str(fixtures["fixtures"]["d_ala_inverted"]))
    assert report["n_checked"] == 1
    assert report["n_violations"] == 1
    v = report["violations"][0]
    assert v["resname"] == "DAL"
    assert v["expected_chirality"] == "D"
    assert v["found_chirality"] == "L"


def test_clean_l_ala_has_no_violations(fixtures):
    report = detect_chirality_violations(str(fixtures["fixtures"]["l_ala_correct"]))
    assert report["n_violations"] == 0


# ----- Correction --------------------------------------------------------

@pytest.mark.parametrize("stem", ["l_ala_inverted", "d_ala_inverted"])
def test_correction_resolves_violations(fixtures, stem):
    inp = fixtures["fixtures"][stem]
    out = fixtures["scratch"] / f"{stem}_corrected.pdb"
    result = correct_af3_output(str(inp), str(out))

    assert result["before"]["n_violations"] >= 1
    assert result["after"]["n_violations"] == 0
    assert result["success"] is True
    assert result["correction"]["n_corrected"] >= 1
    assert out.exists()


def test_corrected_geometry_preserves_bond_lengths(fixtures):
    inp = fixtures["fixtures"]["l_ala_inverted"]
    out = fixtures["scratch"] / "l_ala_inverted_geom.pdb"
    correct_af3_output(str(inp), str(out))

    coords_before = _read_atom_xyz(inp)
    coords_after = _read_atom_xyz(out)

    # The backbone is never moved; Cβ and Hα are.
    for name in ("N", "CA", "C", "O"):
        np.testing.assert_allclose(
            coords_after[name], coords_before[name], atol=1e-6,
            err_msg=f"backbone atom {name} should be unchanged after correction"
        )
    assert np.linalg.norm(coords_after["CB"] - coords_before["CB"]) > 1.0

    # Every bond to Cα keeps its length: the reflection is an isometry and it
    # holds N, Cα and C fixed.
    for partner in ("N", "C", "CB"):
        d_before = np.linalg.norm(coords_before["CA"] - coords_before[partner])
        d_after = np.linalg.norm(coords_after["CA"] - coords_after[partner])
        assert abs(d_before - d_after) < 1e-3, (
            f"CA-{partner} bond length changed: {d_before:.4f} -> {d_after:.4f}"
        )

    # Signed volume inverts, and keeps its magnitude.
    sv_before = _signed_volume(
        coords_before["CA"], coords_before["N"],
        coords_before["C"], coords_before["CB"],
    )
    sv_after = _signed_volume(
        coords_after["CA"], coords_after["N"],
        coords_after["C"], coords_after["CB"],
    )
    assert sv_before == pytest.approx(-sv_after, abs=1e-3), (
        f"Signed volume did not invert cleanly: {sv_before:.4f} -> {sv_after:.4f}"
    )


# ----- Geometry on a real fragment ---------------------------------------

def _fragment_with_d_labels(path, resnums):
    """The bundled ubiquitin fragment with *resnums* relabelled as D residues.

    The coordinates stay L, which is exactly what an AF3 chirality violation
    looks like: a D residue was asked for and an L one came back.
    """
    out = []
    for line in FRAGMENT.read_text().splitlines(keepends=True):
        if line.startswith("ATOM  ") and int(line[22:26]) in resnums:
            line = line[:17] + _D_CODE[line[17:20]] + line[20:]
        out.append(line)
    path.write_text("".join(out))
    return path


def _residue_xyz(path):
    """``{(resnum, atom name): xyz}`` for a small PDB."""
    coords = {}
    for line in Path(path).read_text().splitlines():
        if line.startswith(("ATOM  ", "HETATM")) and len(line) >= 54:
            coords[int(line[22:26]), line[12:16].strip()] = np.array(
                [float(line[30:38]), float(line[38:46]), float(line[46:54])]
            )
    return coords


def _angle(a, b, c):
    u, v = a - b, c - b
    cos = u @ v / (np.linalg.norm(u) * np.linalg.norm(v))
    return float(np.degrees(np.arccos(np.clip(cos, -1.0, 1.0))))


def test_correction_leaves_the_backbone_exactly_where_it_was(tmp_path):
    """Releases up to v3.6.0 reflected Cα, which bent the neighbouring angles.

    On this fragment that moved Cα by about 1 Å and drove C-N-Cα from 121° to
    147°. The correction now moves the side chain instead, so every backbone
    atom, bond angle and peptide bond is left exactly as deposited.
    """
    src = _fragment_with_d_labels(tmp_path / "d_labelled.pdb", {3, 5, 7})
    out = tmp_path / "corrected.pdb"
    result = correct_af3_output(str(src), str(out))

    assert result["before"]["n_violations"] == 3
    assert result["after"]["n_violations"] == 0
    assert result["correction"]["side_chains_moved"] == 3

    before, after = _residue_xyz(src), _residue_xyz(out)
    for (resnum, name), xyz in before.items():
        if name in ("N", "CA", "C", "O"):
            np.testing.assert_array_equal(
                after[resnum, name], xyz,
                err_msg=f"backbone atom {name} of residue {resnum} moved",
            )

    for i in (3, 5, 7):
        assert _angle(before[i - 1, "C"], before[i, "N"], before[i, "CA"]) == pytest.approx(
            _angle(after[i - 1, "C"], after[i, "N"], after[i, "CA"]), abs=1e-6
        )
        assert _angle(before[i, "CA"], before[i, "C"], before[i + 1, "N"]) == pytest.approx(
            _angle(after[i, "CA"], after[i, "C"], after[i + 1, "N"]), abs=1e-6
        )


def test_correction_keeps_the_side_chain_rigid_and_its_own_hand(tmp_path):
    """Isoleucine 3 has a second stereocentre at Cβ, which must not invert.

    Mirroring the whole side chain would invert it; the side chain is moved
    by a proper rotation instead, so every internal distance and the hand at Cβ
    survive.
    """
    src = _fragment_with_d_labels(tmp_path / "ile_d.pdb", {3})
    out = tmp_path / "ile_corrected.pdb"
    correct_af3_output(str(src), str(out))
    before, after = _residue_xyz(src), _residue_xyz(out)

    names = [n for (r, n) in before if r == 3 and n not in ("N", "CA", "C", "O")]
    assert set(names) >= {"CB", "CG1", "CG2", "CD1"}
    for a in names:
        for b in names:
            d_before = np.linalg.norm(before[3, a] - before[3, b])
            d_after = np.linalg.norm(after[3, a] - after[3, b])
            assert d_before == pytest.approx(d_after, abs=1e-3), f"{a}-{b} changed"

    def cb_hand(x):
        return _signed_volume(x[3, "CB"], x[3, "CA"], x[3, "CG1"], x[3, "CG2"])

    assert cb_hand(before) * cb_hand(after) > 0, "the Cβ stereocentre inverted"
    # 5e-3 Å³: a PDB line carries three decimals, and a triple product turns
    # that 5e-4 Å of rounding per coordinate into about 1e-3 Å³.
    assert cb_hand(before) == pytest.approx(cb_hand(after), abs=5e-3)


def test_chi1_turns_the_side_chain_away_from_a_clash():
    """χ1 is free, so a blocked rotation is turned until it is not blocked."""
    from scipy.spatial import cKDTree

    class _Stub:
        def __init__(self, name, xyz, line_idx):
            self.name, self.line_idx, self.element = name, line_idx, "C"
            self.xyz = np.asarray(xyz, dtype=float)

    ca, cb = np.array([0.0, 0.0, 0.0]), np.array([1.53, 0.0, 0.0])
    cg = np.array([2.1, 1.4, 0.0])           # χ1 = 0 position
    blocker = cg + np.array([0.0, 0.1, 0.1])  # 0.14 Å away: a hard clash
    environment = (cKDTree(np.array([blocker])), np.array([99]), 7)

    placed = {5: cg}
    chosen = _best_chi1(placed, [_Stub("CG", cg, 5)], ca, cb, environment)

    assert np.linalg.norm(chosen[5] - blocker) > CLASH_CUTOFF
    assert np.linalg.norm(chosen[5] - cb) == pytest.approx(np.linalg.norm(cg - cb), abs=1e-6)
    assert np.linalg.norm(chosen[5] - ca) == pytest.approx(np.linalg.norm(cg - ca), abs=1e-6)


# ----- Expected hand comes from the component dictionary ------------------

def test_modified_l_residue_on_a_hetatm_record_is_not_a_violation(tmp_path):
    """The false alarm that this fixes: CSO is an L residue stored as HETATM.

    Up to v3.6.0 the expected hand came from the record type, so every modified
    L residue was reported as a D residue with L coordinates.
    """
    pdb = tmp_path / "cso.pdb"
    pdb.write_text(_L_ALA_CORRECT.replace("ATOM  ", "HETATM").replace("ALA", "CSO"))

    report = detect_chirality_violations(str(pdb))

    assert report["n_checked"] == 1
    assert report["n_violations"] == 0


def test_component_with_no_hand_of_its_own_is_left_unchecked(tmp_path):
    """AIB has two methyls on Cα: neither hand is right or wrong."""
    pdb = tmp_path / "aib.pdb"
    pdb.write_text(_L_ALA_CORRECT.replace("ATOM  ", "HETATM").replace("ALA", "AIB"))

    report = detect_chirality_violations(str(pdb))

    assert report["n_checked"] == 0
    assert report["n_no_expectation"] == 1
    assert report["n_violations"] == 0


def test_correction_is_noop_on_clean_input(fixtures):
    inp = fixtures["fixtures"]["l_ala_correct"]
    out = fixtures["scratch"] / "clean_passthrough.pdb"
    result = correct_af3_output(str(inp), str(out))
    assert result["before"]["n_violations"] == 0
    assert result["after"]["n_violations"] == 0
    assert result["correction"]["n_corrected"] == 0


def test_parse_pdb_full_skips_water_altloc_duplicates_and_short_lines(tmp_path):
    pdb = tmp_path / "parse_edges.pdb"
    pdb.write_text(
        textwrap.dedent(
            """\
            ATOM      1  N   HOH A   1       0.000   0.000   0.000  1.00  0.00           O
            ATOM      2  CA AALA A   2       0.000   0.000   0.000  1.00  0.00           C
            ATOM      3  CA BALA A   2       1.000   0.000   0.000  1.00  0.00           C
            ATOM      4  CA AALA A   2       2.000   0.000   0.000  1.00  0.00           C
            ATOM  broken
            END
            """
        )
    )

    lines, atoms = _parse_pdb_full(str(pdb))

    assert len(lines) == 6
    assert len(atoms) == 1
    assert atoms[0].altloc == "A"
    assert atoms[0].line_idx == 1


def test_detect_skips_gly_pro_and_reports_unassignable_without_fourth_substituent(
    tmp_path,
):
    """Gly/Pro are skipped; a residue with no Cβ and no Hα is unassignable.

    Releases up to v3.5.1 substituted an idealised L-Cβ built from N/Cα/C for
    such residues. That construction always yields V > 0, so the residue was
    unconditionally classified "L" — a false violation for any D-residue whose
    side chain is not modelled, and a meaningless "correction" (reflecting Cα
    across an invented plane does not invert the real stereocentre).
    """
    pdb = tmp_path / "detect_edges.pdb"
    pdb.write_text(
        textwrap.dedent(
            """\
            ATOM      1  N   GLY A   1       1.201   0.847   0.000  1.00  0.00           N
            ATOM      2  CA  GLY A   1       0.000   0.000   0.000  1.00  0.00           C
            ATOM      3  C   GLY A   1      -1.250   0.881   0.000  1.00  0.00           C
            ATOM      4  N   PRO A   2       1.201   0.847   0.000  1.00  0.00           N
            ATOM      5  CA  PRO A   2       0.000   0.000   0.000  1.00  0.00           C
            ATOM      6  C   PRO A   2      -1.250   0.881   0.000  1.00  0.00           C
            ATOM      7  CA  ALA A   3       0.000   0.000   0.000  1.00  0.00           C
            HETATM    8  N   UNK B   1       1.201   0.847   0.000  1.00  0.00           N
            HETATM    9  CA  UNK B   1       0.000   0.000   0.000  1.00  0.00           C
            HETATM   10  C   UNK B   1      -1.250   0.881   0.000  1.00  0.00           C
            END
            """
        )
    )

    report = detect_chirality_violations(str(pdb))

    assert report["n_residues"] == 4
    # GLY skipped (achiral), PRO skipped (ring), ALA has no backbone N/C,
    # UNK has backbone but neither Cβ nor Hα → unassignable, not "L".
    assert report["n_checked"] == 0
    assert report["n_unassignable"] == 1
    assert report["n_violations"] == 0


def test_detect_uses_ha_when_cb_absent(tmp_path):
    """With Cβ missing but Hα present, handedness comes from the Hα tetrahedron.

    The same coordinates are written twice: once labelled ALA (L expected) and
    once labelled DAL (D expected). Exactly one of the two must be flagged,
    which pins the Hα sign convention.
    """
    body = (
        "ATOM      1  N   {rn} {ch}   1       1.201   0.847   0.000  1.00  0.00           N\n"
        "ATOM      2  CA  {rn} {ch}   1       0.000   0.000   0.000  1.00  0.00           C\n"
        "ATOM      3  C   {rn} {ch}   1      -1.250   0.881   0.000  1.00  0.00           C\n"
        "ATOM      4  HA  {rn} {ch}   1       0.000  -0.500  -1.090  1.00  0.00           H\n"
    )
    pdb = tmp_path / "ha_only.pdb"
    pdb.write_text(
        body.format(rn="ALA", ch="A") + body.format(rn="DAL", ch="B") + "END\n"
    )

    report = detect_chirality_violations(str(pdb))

    assert report["n_checked"] == 2
    assert report["n_unassignable"] == 0
    assert report["n_violations"] == 1
    assert {v["basis"] for v in report["violations"]} == {"ha"}


def test_detect_missing_file_and_correct_chirality_missing_file_raise(tmp_path):
    missing = tmp_path / "missing.pdb"
    with pytest.raises(FileNotFoundError):
        detect_chirality_violations(str(missing))
    with pytest.raises(FileNotFoundError):
        correct_chirality(str(missing), str(tmp_path / "out.pdb"))
    with pytest.raises(FileNotFoundError):
        correct_af3_output(str(missing), str(tmp_path / "out.pdb"))


def test_correct_chirality_noop_copies_clean_input(fixtures):
    inp = fixtures["fixtures"]["l_ala_correct"]
    out = fixtures["scratch"] / "direct_noop.pdb"

    result = correct_chirality(str(inp), str(out))

    assert result == {
        "n_corrected": 0,
        "n_skipped": 0,
        "side_chains_moved": 0,
        "violations_before": 0,
        "violations_after": 0,
        "output_path": str(out),
    }
    assert out.read_text() == Path(inp).read_text()


def test_correct_af3_output_derives_default_output_path(tmp_path, fixtures):
    inp = tmp_path / "clean_copy.pdb"
    shutil.copy2(fixtures["fixtures"]["l_ala_correct"], inp)

    result = correct_af3_output(str(inp))

    assert result["output_path"].endswith("_corrected.pdb")
    assert result["success"] is True
    assert Path(result["output_path"]).exists()


def test_af3_geometry_helpers_handle_edge_cases():
    line = "ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00  0.00           C\n"

    assert _format_coord(1.25) == "   1.250"
    assert _rewrite_atom_coords("short", 9.0, 8.0, 7.0) == "short"
    rewritten = _rewrite_atom_coords(line, -1.0, -2.0, -3.0)
    assert float(rewritten[30:38]) == -1.0
    assert float(rewritten[38:46]) == -2.0
    assert float(rewritten[46:54]) == -3.0

    point = np.array([1.0, 2.0, 3.0])
    reflected = _reflect_across_plane(
        point,
        np.array([0.0, 0.0, 0.0]),
        np.array([1.0, 0.0, 0.0]),
        np.array([2.0, 0.0, 0.0]),
    )
    np.testing.assert_allclose(reflected, point)

    cb = _estimate_cb(
        np.array([0.0, 0.0, 0.0]),
        np.array([1.0, 0.0, 0.0]),
        np.array([-1.0, 0.0, 0.0]),
    )
    assert cb.shape == (3,)


# ----- Helpers -----------------------------------------------------------

def _read_atom_xyz(path) -> dict:
    """Parse a tiny PDB and return a {atom_name: np.array([x, y, z])} map."""
    coords = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith(("ATOM  ", "HETATM")) and len(line) >= 54:
                name = line[12:16].strip()
                x = float(line[30:38])
                y = float(line[38:46])
                z = float(line[46:54])
                coords[name] = np.array([x, y, z])
    return coords
