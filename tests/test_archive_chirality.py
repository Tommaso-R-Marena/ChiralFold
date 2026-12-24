"""The archive tables, their summaries and the manuscript must agree (offline)."""
import csv
import gzip
import json
import re
import sys
from collections import Counter
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "results" / "archive_chirality"
TEX = ROOT / "paper" / "submission" / "bioinformatics" / "chiralfold_bioinformatics.tex"
sys.path.insert(0, str(ROOT / "benchmarks" / "archive_chirality"))


def rows(name):
    opener = gzip.open if name.endswith(".gz") else open
    with opener(DATA / name, "rt", newline="") as f:
        return list(csv.DictReader(f))


def load(name):
    return json.loads((DATA / name).read_text())


def tex(n):
    return f"{n:,}".replace(",", "{,}")


@pytest.mark.parametrize("name", sorted(p.stem for p in DATA.glob("fate_*.json")))
def test_fate_summary_matches_table(name):
    table, summary = rows(name + ".csv"), load(name + ".json")
    assert dict(Counter(r["outcome"] for r in table)) == summary["centre_outcomes"]
    assert len(table) == summary["centres"]
    assert len({r["pdb_id"] for r in table}) == summary["entries"]


def test_every_baseline_flag_has_a_fate():
    from analyse_fate import centres

    flagged = centres(rows("flags_20141203.csv.gz"), "WRONG HAND")
    summary = load("fate_20141203_20260101_wrong_hand.json")
    left_out = set(summary["reports_without_entry_left_out"])
    followed = {(r["pdb_id"], r["chain"], r["resnum"], r["icode"])
                for r in rows("fate_20141203_20260101_wrong_hand.csv")}
    assert followed == {k for k in flagged if k[0] not in left_out}


def test_archive_summary_recounts_from_flags():
    from analyse_fate import STANDARD, centres

    flagged = {k: n for k, n in centres(rows("flags_20260101.csv.gz"), "WRONG HAND").items() if n in STANDARD}
    summary = load("archive_summary_20260101.json")
    assert len(flagged) == summary["centres"]["wrong_hand_L_label_CA"]
    assert len({k[0] for k in flagged}) == summary["entries"]["wrong_hand_L_label_CA"]


def test_known_corrections():
    outcome = {r["pdb_id"]: r["outcome"] for r in rows("fate_20141203_20260101_wrong_hand.csv")}
    assert outcome["3ctm"] == "coordinates corrected"
    assert outcome["1jl0"] == "atom names corrected"
    assert outcome["1w7m"] == "label corrected"


def test_same_places_sees_exchanged_names():
    from analyse_fate import same_places

    n, ca, c, cb = [1.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]
    assert same_places([("SER", [[n, ca, c, cb]], ca)], [("SER", [[n, ca, cb, c]], ca)])
    assert not same_places([("SER", [[n, ca, c, cb]], ca)], [("SER", [[n, ca, c, [0.0, 0.0, -1.0]]], ca)])


def test_by_bonds_follows_the_next_residue():
    from atom_name_swaps import by_bonds

    n, ca, c, cb = [1.46, 0.0, 0.0], [0.0, 0.0, 0.0], [-0.5, 1.44, 0.0], [-0.5, -0.7, 1.2]
    next_n = [cb[0] - 1.0, cb[1] - 0.6, cb[2] + 0.6]  # bonded to the atom called CB
    names, moved = by_bonds([n, ca, c, cb], [], [next_n], [])
    assert names == "CB->C C->CB"
    assert moved == [n, ca, cb, c]
    assert by_bonds([n, ca, c, cb], [], [[c[0] - 1.3, c[1], c[2]]], [])[0] == ""


def test_manuscript_numbers_come_from_the_tables():
    text = re.sub(r"\s+", " ", TEX.read_text())
    fate = {b: load(f"fate_{b}_20260101_wrong_hand.json") for b in ("20141203", "20170101")}
    a, f14 = load("archive_summary_20260101.json"), fate["20141203"]
    out = Counter(f14["centre_outcomes"])
    assert f"Flagged centres & {f14['centres']} & {tex(fate['20170101']['centres'])}" in text
    assert f"still flagged & {out['still flagged']} & {tex(fate['20170101']['centre_outcomes']['still flagged'])}" in text
    fixed = sum(v for k, v in out.items() if k.endswith(" corrected"))
    assert fixed == 3 and f"{fixed} of {f14['centres']} centres had been corrected" in text
    n, e = a["centres"]["wrong_hand_L_label_CA"], a["entries"]["wrong_hand_L_label_CA"]
    assert f"{tex(n)} L residues in {e} entries" in text
    x = a["xray_entries_with_wrong_hand_L_label_CA"]
    for era in ("2006-2009", "2010-2013"):
        v = x[f"all, deposited {era}"]
        assert f"({v['with_wrong_hand']} of {tex(v['entries'])})" in text
