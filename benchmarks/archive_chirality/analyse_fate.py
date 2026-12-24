#!/usr/bin/env python3
"""What happened to C-alpha centres that the wwPDB flagged as having the wrong hand?

Reads the per-snapshot tables written by scan_reports.py and follows each flagged
centre from a baseline snapshot to the latest one.

Unit of analysis: one stereocentre = (entry, chain, residue number, insertion code,
C-alpha). Alternate conformers and NMR models of one residue count once. Only amino-acid
residues are followed, because the 2020 carbohydrate remediation renumbered sugars.

For every centre that is no longer flagged in an entry that still exists, the coordinate
files of both snapshots are read and the outcome is decided from the atoms:

  coordinates corrected   same residue name, hand now matches the label
  atom names corrected    the same, but no atom moved: the names of two atoms were exchanged
  label corrected         new residue name, and the coordinates agree with it
  report out of date      the hand was already right in the earlier copy
  still wrong             the hand still contradicts the label (moved chain or number, or
                          the flag was dropped without a fix)
  removed                 the residue, or an atom needed for the test, is no longer there
  not measurable          C-beta was missing in the earlier copy too, so the flag cannot be checked
  undecided               none of these can be told from the files

Volumes are the value that most contradicts the label over all models and all alternate
conformers, because one wrong conformer is enough for a flag. Centres that are still
flagged are also measured in the latest coordinates, so the count does not rest on the
flag alone.

Entries that were replaced by another one are followed into it (REPLACED_BY); if the
error is still flagged there the outcome is "carried over to the replacing entry".

A few reports outlived their entry. A baseline report without a coordinate file in the
same snapshot is left out.

Usage:
    python analyse_fate.py --tables DIR --baseline 20141203 --latest 20260101 --out DIR
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from survey_d_residues import BUCKET, D_TO_L, PLANAR, fetch, signed_volume

STANDARD = set(D_TO_L.values()) | {"MSE"}
# from the wwPDB list of obsolete entries (all three replaced on 10 December 2014)
REPLACED_BY = {"1bgl": "4v40", "1bgm": "4v40", "4ult": "4u50"}
FIELDS = ["pdb_id", "deposited", "chain", "resnum", "icode", "resname", "atom_problem", "outcome",
          "name_now", "volume_baseline", "volume_now", "revision_kind", "revision_provider"]


def table(d: Path, kind: str, snap: str) -> list[dict]:
    with gzip.open(d / f"{kind}_{snap}.csv.gz", "rt", newline="") as f:
        return list(csv.DictReader(f))


def centres(flags: list[dict], problem: str) -> dict[tuple, str]:
    """{(entry, chain, number, icode): residue name} for amino-acid C-alpha flags."""
    keep = STANDARD | set(D_TO_L)
    return {(r["pdb_id"], r["chain"], r["resnum"], r["icode"]): r["resname"]
            for r in flags if r["atom"] == "CA" and r["problem"] == problem and r["resname"] in keep}


def structure(snapshot: str, pdb_id: str):
    import gemmi

    raw = fetch(f"{BUCKET}/{snapshot}/pub/pdb/data/structures/divided/mmCIF/{pdb_id[1:3]}/{pdb_id}.cif.gz")
    if raw is None:
        return None, None
    block = gemmi.cif.read_string(gzip.decompress(raw).decode("utf-8", "replace")).sole_block()
    return gemmi.make_structure_from_block(block), block


def conformers(residue) -> list[list]:
    """[N, CA, C, CB] positions of every complete conformer of one residue."""
    names = ("N", "CA", "C", "CB")
    out = []
    for lab in sorted({a.altloc for a in residue if a.name in names} - {"\0"}) or ["\0"]:
        atoms = [next((a for alt in (lab, "\0") for a in residue if a.name == nm and a.altloc == alt), None) for nm in names]
        if all(atoms):
            out.append([a.pos.tolist() for a in atoms])
    return out


def residues(st) -> dict[tuple, list]:
    """{(chain, number, icode): [(name, conformers, C-alpha position), one per model]}."""
    out: dict[tuple, list] = defaultdict(list)
    for model in st:
        for chain in model:
            for r in chain:
                if r.name in STANDARD or r.name in D_TO_L or r.find_atom("CA", "*") is not None:
                    ca = r.find_atom("CA", "*")
                    out[(chain.name, str(r.seqid.num), r.seqid.icode.strip())].append(
                        (r.name, conformers(r), ca.pos.tolist() if ca else None))
    return out


def expected(name: str) -> str | None:
    return "D" if name in D_TO_L else "L" if name in STANDARD else None


def hand(v: float | None) -> str | None:
    return None if v is None else "planar" if abs(v) < PLANAR else "D" if v < 0 else "L"


def worst(name: str, copies: list) -> tuple[float | None, str | None]:
    """Volume that most contradicts the label over all models and conformers of one residue."""
    vols = [signed_volume(*xyz) for _, xs, _ in copies for xyz in xs]
    if not vols:
        return None, None
    v = max(vols) if expected(name) == "D" else min(vols)
    return v, hand(v)


def same_places(was: list, now: list) -> bool:
    """True if N, CA, C and CB of the two copies sit at the same four points in any order."""
    def points(copies):
        return {tuple(sorted(tuple(round(x, 2) for x in q) for q in xyz)) for _, xs, _ in copies for xyz in xs}
    return bool(points(was) & points(now))


def measure(args) -> dict[tuple, str]:
    """{centre: volume in the latest copy} for centres that are still flagged."""
    latest, pdb_id, keys = args
    st, _ = structure(latest, pdb_id)
    found = residues(st) if st else {}
    out = {}
    for chain, num, icode, name in keys:
        v, _ = worst(name, [c for c in found.get((chain, num, icode), []) if c[0] == name])
        out[pdb_id, chain, num, icode] = "" if v is None else f"{v:.2f}"
    return out


def decide(args) -> list[dict]:
    base, latest, pdb_id, keys = args
    st0, _ = structure(base, pdb_id)
    st1, block = structure(latest, pdb_id)
    kinds, providers = set(), set()
    if block is not None:
        for r in block.find("_pdbx_audit_revision_details.", ["provider", "type"]):
            if r.str(1) in ("Coordinate replacement", "Remediation", "Data updated") or "replacement" in r.str(1).lower():
                kinds.add(r.str(1))
                providers.add(r.str(0))
    out = []
    r0 = residues(st0) if st0 else {}
    r1 = residues(st1) if st1 else {}
    for chain, num, icode, name in keys:
        rec = {"outcome": "undecided", "name_now": "", "volume_baseline": "", "volume_now": "",
               "revision_kind": "; ".join(sorted(kinds)), "revision_provider": "; ".join(sorted(providers))}
        was = [c for c in r0.get((chain, num, icode), []) if c[0] == name]
        v0, _ = worst(name, was)
        rec["volume_baseline"] = "" if v0 is None else f"{v0:.2f}"
        now = r1.get((chain, num, icode), [])
        if was and was[0][2] and not any(c[0] == name for c in now):
            # renamed or renumbered: look for a residue whose C-alpha sits at the same place
            p = was[0][2]
            near = [c for cs in r1.values() for c in cs
                    if c[2] and sum((a - b) ** 2 for a, b in zip(c[2], p)) < 0.01]
            now = near or now
        if not now:
            rec["outcome"] = "removed" if st1 and v0 is not None else "undecided"
        else:
            nm = name if any(c[0] == name for c in now) else now[0][0]
            v1, h1 = worst(nm, [c for c in now if c[0] == nm])
            rec["name_now"], rec["volume_now"] = nm, "" if v1 is None else f"{v1:.2f}"
            want = expected(nm)
            if h1 is None:
                rec["outcome"] = "undecided" if nm != name else "not measurable" if v0 is None else "removed"
            elif want is None:
                rec["outcome"] = "label changed to a non-standard residue"
            elif h1 != want:
                rec["outcome"] = "still wrong"
            elif nm != name:
                rec["outcome"] = "label corrected"
            elif hand(v0) == want:
                rec["outcome"] = "report out of date"
            else:
                rec["outcome"] = "atom names corrected" if same_places(was, now) else "coordinates corrected"
        out.append({"pdb_id": pdb_id, "chain": chain, "resnum": num, "icode": icode, "resname": name, **rec})
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tables", type=Path, required=True)
    ap.add_argument("--baseline", required=True)
    ap.add_argument("--latest", required=True)
    ap.add_argument("--problem", default="WRONG HAND")
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    e0 = {r["pdb_id"]: r for r in table(a.tables, "entries", a.baseline)}
    e1 = {r["pdb_id"]: r for r in table(a.tables, "entries", a.latest)}

    def deposited(p: str) -> str:  # the 2014 reports do not give it
        return e0[p]["deposited"] or e1.get(p, {}).get("deposited", "")

    f0 = centres(table(a.tables, "flags", a.baseline), a.problem)
    f1_rows = table(a.tables, "flags", a.latest)
    f1 = centres(f1_rows, a.problem)
    rows, ask, check = [], defaultdict(list), defaultdict(list)
    alive: dict[str, bool] = {}
    left_over: set[str] = set()
    for (p, ch, num, ic), name in sorted(f0.items()):
        rec = dict.fromkeys(FIELDS, "")
        rec.update(pdb_id=p, deposited=deposited(p), chain=ch, resnum=num, icode=ic, resname=name,
                   atom_problem=a.problem)
        if p not in e1:
            if p not in alive:
                url = f"{BUCKET}/{a.baseline}/pub/pdb/data/structures/divided/mmCIF/{p[1:3]}/{p}.cif.gz"
                alive[p] = fetch(url) is not None
            if not alive[p]:
                left_over.add(p)
                continue
            carried = any(q == REPLACED_BY.get(p) and n == num and nm == name for (q, _, n, _), nm in f1.items())
            rec["outcome"] = "carried over to the replacing entry" if carried else "entry withdrawn"
        elif f1.get((p, ch, num, ic)) == name:
            rec.update(outcome="still flagged", name_now=name)
            check[p].append((ch, num, ic, name))
        else:
            ask[p].append((ch, num, ic, name))
            continue
        rows.append(rec)
    with ThreadPoolExecutor(12) as ex:
        for part in ex.map(decide, [(a.baseline, a.latest, p, k) for p, k in ask.items()]):
            rows += [{**dict.fromkeys(FIELDS, ""), "deposited": deposited(r["pdb_id"]),
                      "atom_problem": a.problem, **r} for r in part]
        volumes = {}
        for part in ex.map(measure, [(a.latest, p, k) for p, k in check.items()]):
            volumes.update(part)
    for r in rows:
        if r["outcome"] == "still flagged":
            r["volume_now"] = volumes[r["pdb_id"], r["chain"], r["resnum"], r["icode"]]
    rows.sort(key=lambda r: (r["pdb_id"], r["chain"], r["resnum"]))
    tag = f"{a.baseline}_{a.latest}_{a.problem.lower().replace(' ', '_')}"
    with (a.out / f"fate_{tag}.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, FIELDS, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    per_entry: dict[str, set] = defaultdict(set)
    for r in rows:
        per_entry[r["pdb_id"]].add(r["outcome"])
    bad = {"still flagged", "still wrong", "carried over to the replacing entry"}
    held = [r for r in rows if r["outcome"] == "still flagged"]
    measured = [(expected(r["resname"]), hand(float(r["volume_now"]))) for r in held if r["volume_now"]]
    summary = {
        "baseline": a.baseline, "latest": a.latest, "problem": a.problem,
        "centres": len(rows), "entries": len(per_entry),
        "reports_without_entry_left_out": sorted(left_over),
        "centre_outcomes": dict(Counter(r["outcome"] for r in rows).most_common()),
        "still_flagged_measured": len(measured),
        "still_flagged_wrong_hand_by_our_test": sum(h not in (e, "planar") for e, h in measured),
        "still_flagged_too_flat_by_our_test": sum(h == "planar" for _, h in measured),
        "entries_with_no_centre_fixed": sum(bool(o & bad) and not (o - bad) for o in per_entry.values()),
        "entries_with_some_centres_fixed": sum(bool(o & bad) and bool(o - bad) for o in per_entry.values()),
        "entries_with_nothing_left_wrong": sum(not (o & bad) and "entry withdrawn" not in o for o in per_entry.values()),
        "entries_withdrawn": sum("entry withdrawn" in o for o in per_entry.values()),
        "new_in_latest_among_baseline_entries": sum(k not in f0 for k in f1 if k[0] in e0),
    }
    (a.out / f"fate_{tag}.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
