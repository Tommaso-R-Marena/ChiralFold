"""Schema / smoke tests that Colab dashboards and notebooks stay publication-ready."""
from __future__ import annotations

import csv
import json
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


def _read_text(path: Path) -> str:
    """Read text as UTF-8 (Windows CI defaults to cp1252 without this)."""
    return path.read_text(encoding="utf-8")


def test_af3_benchmark_schema_matches_dashboard():
    """Dashboard cell 9 must use correction.violations_after (not s['after'])."""
    af3 = json.loads(_read_text(ROOT / "results/af3_resource_benchmark.json"))
    assert af3["aggregate_detection_recall_pct"] == 100.0
    for s in af3["systems"]:
        assert "before" in s and "n_violations" in s["before"]
        assert "correction" in s
        assert "violations_after" in s["correction"]
        assert "after" not in s  # guard against regressing to broken key


def test_survey_rows_are_unique_pdb_entries():
    """The first survey swept in ChiralFold's own mirror files and counted 3IWY twice."""
    with (ROOT / "results/d_residue_verification.csv").open(newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    assert not [r["pdb_id"] for r in rows if not re.fullmatch(r"[0-9][0-9A-Z]{3}", r["pdb_id"])]
    keys = [(r["pdb_id"], r["chain"], r["resnum"], r["icode"], r["resname"]) for r in rows]
    assert len(set(keys)) == len(keys)


def test_every_mismatch_has_an_origin_and_a_wwpdb_flag():
    survey = json.loads(_read_text(ROOT / "results/d_residue_verification_summary.json"))
    with (ROOT / "results/archive_chirality/mismatch_origins.csv").open(newline="", encoding="utf-8") as f:
        origins = list(csv.DictReader(f))
    found = {(e["pdb_id"], f"{e['chain']}{e['resnum']}") for e in survey["errors"]}
    assert {(r["pdb_id"], x) for r in origins for x in r["residues"].split(";")} == found
    assert survey["l_errors_flagged_by_wwpdb"] == survey["l_error"]


def test_colab_manifest_is_current():
    m = json.loads(_read_text(ROOT / "results/colab_integrated_manifest.json"))
    assert m["chiralfold_version"] == "3.6.0"
    assert "in progress" not in m["interpretation"]["aristotle_lean"].lower()
    survey = json.loads(_read_text(ROOT / "results/d_residue_verification_summary.json"))
    metrics = m["headline_metrics"]["d_residue_survey"]
    assert metrics["residues_checked"] == survey["checkable_residues"]
    assert metrics["errors"] == survey["l_error"]
    assert metrics["structures_with_errors"] == len(survey["errors_by_structure"])


def test_dashboard_notebook_has_fixed_af3_key():
    nb = json.loads(_read_text(ROOT / "demos/ChiralFold_Results_Dashboard.ipynb"))
    src = "\n".join("".join(c.get("source", [])) for c in nb["cells"])
    assert "violations_after" in src
    assert "s['after']['n_violations']" not in src
    assert "chiralfold==3.6.0" in src or "chiralfold==3.6.0" in src.replace(" ", "")
    assert "Formal verification in progress" not in src
    # Cell 4 must use d_survey (not undefined alias d)
    assert "d_survey['checkable_residues']" in src
    assert "d['checkable_residues']" not in src
    assert "colab_integrated_manifest.json" in src
    assert "experimental_validation_report.json" in src
    assert "af3_resource_benchmark.json" in src


def test_mmcif_colab_notebook_exists():
    path = ROOT / "demos/Reproduce_mmCIF_D_Residue_Survey.ipynb"
    assert path.is_file()
    nb = json.loads(_read_text(path))
    src = "\n".join("".join(c.get("source", [])) for c in nb["cells"])
    assert "survey_d_residues.py" in src
    assert "gemmi" in src


def test_demo_notebooks_prefer_pypi_install():
    demos = list((ROOT / "demos").glob("*.ipynb"))
    assert demos
    stale = []
    for p in demos:
        text = _read_text(p)
        if "PyPI package pending" in text:
            stale.append(p.name)
        if "cursor/aristotle-formal-proofs-9901" in text and "in progress" in text.lower():
            stale.append(p.name)
    assert not stale, f"Stale notebook text: {stale}"


@pytest.mark.parametrize(
    "rel",
    [
        "demos/ChiralFold_Results_Dashboard.ipynb",
        "demos/Reproduce_mmCIF_D_Residue_Survey.ipynb",
        "demos/Reproduce_PDB_D_Residue_Errors_5min.ipynb",
        "demos/Demo_Unusual_Cases_Clash_Safety.ipynb",
        "demos/D_Residue_Experimental_Validation.ipynb",
        "demos/ChiralFold_Quick_Demo.ipynb",
        "demos/ChiralFold_Toy_Dataset_Demo.ipynb",
        "demos/Expanded_Ramachandran_Benchmark.ipynb",
    ],
)
def test_demo_notebooks_are_valid_json(rel):
    nb = json.loads(_read_text(ROOT / rel))
    assert nb["nbformat"] == 4
    assert nb["cells"]
