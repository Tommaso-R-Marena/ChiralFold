#!/usr/bin/env python3
"""Scan every wwPDB validation report in one archive snapshot for chirality flags.

The wwPDB keeps dated snapshots of the whole archive in a public bucket
(https://pdbsnapshots.s3.us-west-2.amazonaws.com). Each validation report lists
the stereocentres that disagree with the Chemical Component Dictionary as
``<chiral-outlier atom=... problem="WRONG HAND"|"PLANAR"|...>`` elements.

Writes two tables:
  entries_<snapshot>.csv.gz   one row per report (id, deposition date, residues, flags)
  flags_<snapshot>.csv.gz     one row per flagged stereocentre

Usage:
    python scan_reports.py 20170101 --out DIR [--ids FILE] [--workers 4]

Streams about 4 GB for 2017 and 11 GB for 2026; nothing but the tables is kept.
Standard library only.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import re
import string
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path

BUCKET = "https://pdbsnapshots.s3.us-west-2.amazonaws.com"
FLAG_FIELDS = ["pdb_id", "model", "chain", "resnum", "icode", "resname", "altcode", "seq", "atom", "problem"]
ENTRY_FIELDS = ["pdb_id", "deposited", "n_residues", "n_flags", "status"]


def _get(url: str, tries: int = 5) -> bytes | None:
    """Body of ``url``; None when the object does not exist."""
    for k in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=60) as r:
                return r.read()
        except urllib.error.HTTPError as e:
            if e.code in (403, 404):
                return None
        except OSError:
            pass
        time.sleep(1.5 * (k + 1))
    raise RuntimeError(f"could not fetch {url}")


def report_ids(snapshot: str) -> list[str]:
    def one(first: str) -> list[str]:
        out, token = [], None
        while True:
            q = {"list-type": "2", "prefix": f"{snapshot}/pub/pdb/validation_reports/{first}"}
            if token:
                q["continuation-token"] = token
            page = (_get(f"{BUCKET}/?{urllib.parse.urlencode(q)}") or b"").decode()
            out += re.findall(r"/(\w+)_validation\.xml\.gz</Key>", page)
            m = re.search(r"<NextContinuationToken>([^<]+)", page)
            if not m:
                return out
            token = m[1]

    with ThreadPoolExecutor(12) as ex:
        return sorted({i for part in ex.map(one, string.digits + string.ascii_lowercase) for i in part})


def scan_one(snapshot: str, pdb_id: str) -> tuple[dict, list[dict]]:
    url = f"{BUCKET}/{snapshot}/pub/pdb/validation_reports/{pdb_id[1:3]}/{pdb_id}/{pdb_id}_validation.xml.gz"
    row = dict.fromkeys(ENTRY_FIELDS, "")
    row.update(pdb_id=pdb_id, n_flags=0)
    try:
        body = _get(url)
        if body is None:
            return {**row, "status": "absent"}, []
        xml = gzip.decompress(body)
        m = re.search(rb'PDB-deposition-date="([^"]*)"', xml)
        row.update(status="ok", deposited=m[1].decode() if m else "", n_residues=xml.count(b"<ModelledSubgroup "))
        flags = []
        if b"<chiral-outlier" in xml:
            for g in ET.fromstring(xml).iter("ModelledSubgroup"):
                for c in g.findall("chiral-outlier"):
                    f = {k: (g.get(k) or "").strip() for k in FLAG_FIELDS[1:8]}
                    flags.append({"pdb_id": pdb_id, **f, "atom": c.get("atom"), "problem": c.get("problem")})
        row["n_flags"] = len(flags)
        return row, flags
    except Exception as e:  # recorded, never silently dropped
        return {**row, "status": f"error: {type(e).__name__}"}, []


def _batch(args: tuple[str, list[str]]) -> list[tuple[dict, list[dict]]]:
    snapshot, ids = args
    with ThreadPoolExecutor(32) as ex:
        return list(ex.map(lambda i: scan_one(snapshot, i), ids))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("snapshot")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--ids", type=Path, help="only these ids, one per line")
    ap.add_argument("--workers", type=int, default=4)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    ids = a.ids.read_text().split() if a.ids else report_ids(a.snapshot)
    t0, n, nf, bad = time.time(), 0, 0, 0
    with gzip.open(a.out / f"entries_{a.snapshot}.csv.gz", "wt", newline="") as fe, gzip.open(
        a.out / f"flags_{a.snapshot}.csv.gz", "wt", newline=""
    ) as ff, ProcessPoolExecutor(a.workers) as ex:
        we, wf = csv.DictWriter(fe, ENTRY_FIELDS), csv.DictWriter(ff, FLAG_FIELDS)
        we.writeheader()
        wf.writeheader()
        batches = [(a.snapshot, ids[i : i + 200]) for i in range(0, len(ids), 200)]
        for res in ex.map(_batch, batches):
            for row, flags in res:
                we.writerow(row)
                wf.writerows(flags)
                n += 1
                nf += len(flags)
                bad += row["status"].startswith("error")
            if n % 10000 < 200:
                print(f"{a.snapshot}: {n}/{len(ids)} reports, {nf} flags, {bad} errors, {time.time() - t0:.0f}s", flush=True)
    print(f"{a.snapshot}: done, {n} reports, {nf} flags, {bad} errors, {time.time() - t0:.0f}s")
    return 1 if bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
