#!/usr/bin/env python3
"""How many wrong-hand L residues only have their atom names mixed up?

A C-alpha looks inverted if two of its neighbours carry each other's names. Bonds show
which name is right: the carbonyl C is bonded to N of the next residue (or, at a chain end, to
O), and N is bonded to C of the residue before. For every C-alpha of an L residue that the wwPDB reports
flag as WRONG HAND, this takes the conformer that most contradicts the label and asks
whether the bonds give the three neighbours other names, and whether the hand is right once
the names follow the bonds. Such a centre can be corrected by renaming, with no atom moved.

Also recorded: whether the residue is in a polymer, and how long that polymer is.

1JL0 Ser68 is the known case: wrong in the December 2014 copy, renamed in a revision of 2015.
It is measured on every run to show that the test can find one.

Usage: python atom_name_swaps.py --tables DIR --snapshot 20260101 --out DIR
"""
from __future__ import annotations

import argparse
import csv
import json
import math
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from analyse_fate import STANDARD, centres, conformers, hand, structure, table
from survey_d_residues import D_TO_L, signed_volume

BOND = 1.75  # angstrom; longer than any C-O, C-N or C-C bond in a peptide, shorter than any 1-3 distance
FIELDS = ["pdb_id", "chain", "resnum", "icode", "resname", "volume", "hand", "names_by_bonds", "volume_renamed",
          "fixed_by_renaming", "in_polymer", "polymer_length"]


def by_bonds(xyz: list, o: list, n_next: list, c_prev: list) -> tuple[str, list]:
    """Names (N, C, CB order) that the bonds give to the atoms now called N, C and CB."""
    place = {"N": xyz[0], "C": xyz[2], "CB": xyz[3]}

    def bonded(name: str, partners: list) -> bool:
        return any(math.dist(place[name], q) < BOND for q in partners)

    # the next residue decides first: in SER the names O and OG can be exchanged as well
    is_c = [k for k in place if bonded(k, n_next)] or [k for k in place if bonded(k, o)]
    is_n = [k for k in place if bonded(k, c_prev)]
    true = {k: k for k in place}
    if len(is_c) == 1 and is_c[0] != "C":
        k = is_c[0]
        true["C"], true[k] = k, "C"
    elif len(is_n) == 1 and is_n[0] != "N" and is_n != is_c:
        k = is_n[0]
        true["N"], true[k] = k, "N"
    # true[x] is the atom, by its present name, that should be called x
    text = " ".join(f"{true[x]}->{x}" for x in ("N", "C", "CB") if true[x] != x)
    return text, [place[true["N"]], xyz[1], place[true["C"]], place[true["CB"]]]


def one_entry(args) -> list[dict]:
    snapshot, pdb_id, keys = args
    st, _ = structure(snapshot, pdb_id)
    st.setup_entities()
    want, best = set(keys), {}
    for model in st:
        for chain in model:
            res = list(chain)
            for i, r in enumerate(res):
                key = (chain.name, str(r.seqid.num), r.seqid.icode.strip(), r.name)
                if key not in want:
                    continue
                xs = conformers(r)
                if not xs:
                    continue
                xyz = min(xs, key=lambda x: signed_volume(*x))
                v = signed_volume(*xyz)
                if key in best and v >= float(best[key]["volume"]):
                    continue
                o = [a.pos.tolist() for a in r if a.name in ("O", "OXT")]
                nxt = [a.pos.tolist() for a in res[i + 1] if a.name == "N"] if i + 1 < len(res) else []
                prv = [a.pos.tolist() for a in res[i - 1] if a.name == "C"] if i else []
                names, moved = by_bonds(xyz, o, nxt, prv)
                v2 = signed_volume(*moved)
                ent = st.get_entity(r.entity_id)
                poly = ent is not None and ent.entity_type.name == "Polymer"
                best[key] = {"pdb_id": pdb_id, "chain": key[0], "resnum": key[1], "icode": key[2], "resname": key[3],
                             "volume": f"{v:.2f}", "hand": hand(v), "names_by_bonds": names,
                             "volume_renamed": f"{v2:.2f}" if names else "",
                             "fixed_by_renaming": str(bool(names) and hand(v2) == "L"),
                             "in_polymer": str(poly), "polymer_length": len(ent.full_sequence) if poly else ""}
    empty = dict.fromkeys(FIELDS, "")
    return [best.get(k) or {**empty, "pdb_id": pdb_id, **dict(zip(("chain", "resnum", "icode", "resname"), k)),
                            "hand": "not measurable"} for k in sorted(want)]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tables", type=Path, required=True)
    ap.add_argument("--snapshot", required=True)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    per: dict[str, list] = defaultdict(list)
    for (p, ch, num, ic), name in centres(table(a.tables, "flags", a.snapshot), "WRONG HAND").items():
        if name in STANDARD and name not in D_TO_L:
            per[p].append((ch, num, ic, name))
    control = one_entry(("20141203", "1jl0", [("A", "68", "", "SER")]))[0]
    if control["fixed_by_renaming"] != "True":
        raise SystemExit("the known case was not recognised; do not trust this run")
    with ProcessPoolExecutor(6) as ex:
        rows = [r for part in ex.map(one_entry, [(a.snapshot, p, k) for p, k in sorted(per.items())]) for r in part]
    with (a.out / f"wrong_hand_atom_names_{a.snapshot}.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, FIELDS, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    fix = [r for r in rows if r["fixed_by_renaming"] == "True"]
    out = {"snapshot": a.snapshot, "centres": len(rows), "entries": len(per),
           "hand_by_our_test": dict(Counter(r["hand"] for r in rows).most_common()),
           "names_by_bonds": dict(Counter(r["names_by_bonds"] or "as given" for r in rows).most_common()),
           "fixed_by_renaming": len(fix), "entries_with_a_centre_fixed_by_renaming": len({r["pdb_id"] for r in fix}),
           "outside_polymers": sum(r["in_polymer"] == "False" for r in rows),
           "in_polymers_up_to_30_residues": sum(r["in_polymer"] == "True" and int(r["polymer_length"]) <= 30 for r in rows)}
    (a.out / f"wrong_hand_atom_names_{a.snapshot}.json").write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
