"""Test the offline recomputation of the D-residue survey."""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def test_reproduce_d_residue_errors_script():
    proc = subprocess.run(
        [sys.executable, str(ROOT / "benchmarks" / "reproduce_d_residue_errors.py")],
        cwd=str(ROOT),
        capture_output=True,
        text=True,
        timeout=120,
    )
    assert proc.returncode == 0, proc.stdout + proc.stderr
    summary = json.loads((ROOT / "results/d_residue_verification_summary.json").read_text(encoding="utf-8"))
    assert "PASS" in proc.stdout
    assert f"{summary['checkable_residues']:,}" in proc.stdout
    assert f"{summary['l_error']} in {len(summary['errors_by_structure'])} structures" in proc.stdout
