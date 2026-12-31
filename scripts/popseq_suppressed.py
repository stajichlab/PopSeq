#!/usr/bin/env python3
"""Expand the suppression rules into one row per suppressed assembly.

    uv run python scripts/popseq_suppressed.py \\
        [--rules catalog/labels/suppressed_sources.csv] [--assemblies catalog/kingdom/fungi_assemblies.csv.gz] \\
        [--out catalog/labels/suppressed_assemblies.csv.gz]

A rule matches an assembly when the assembly's `field` (asm_submitter, study_accession or assembly_accession, from
fungi_assemblies.csv.gz) equals `value` exactly (case-sensitive; assembly_accession is compared with its version).
An assembly matched by several rules gets one row, with every rule_id ';'-joined. Consumers (GmG index builds,
MATPredict) drop every assembly in the output; this is a decision about trust in a source, separate from NCBI's own
atypical flag (`is_atypical` in fungi_assemblies.csv.gz). Standard library only.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import io
import os
import sys

FIELDS = {"asm_submitter", "study_accession", "assembly_accession"}
OUT_COLS = ["assembly_accession", "rule_ids", "reasons", "asm_submitter", "study_accession", "organism_name"]


def read_rules(path: str) -> list[dict]:
    with open(path, newline="") as fh:
        rules = list(csv.DictReader(fh))
    for r in rules:
        if r["field"] not in FIELDS:
            raise SystemExit(f"{path}: rule {r['rule_id']}: field {r['field']!r} is not one of {sorted(FIELDS)}")
        if not r["value"].strip():
            raise SystemExit(f"{path}: rule {r['rule_id']}: empty value")
    ids = [r["rule_id"] for r in rules]
    if len(ids) != len(set(ids)):
        raise SystemExit(f"{path}: duplicate rule_id")
    return rules


def expand(rules: list[dict], assemblies: list[dict]) -> tuple[list[dict], dict[str, int]]:
    """Rows of suppressed assemblies, and the number of assemblies each rule matched (0 means a dead rule)."""
    hits = {r["rule_id"]: 0 for r in rules}
    out = []
    for a in assemblies:
        matched = [r for r in rules if a.get(r["field"], "") == r["value"]]
        if not matched:
            continue
        for r in matched:
            hits[r["rule_id"]] += 1
        out.append({"assembly_accession": a["assembly_accession"],
                    "rule_ids": ";".join(r["rule_id"] for r in matched),
                    "reasons": " | ".join(dict.fromkeys(r["reason"] for r in matched)),
                    "asm_submitter": a.get("asm_submitter", ""), "study_accession": a.get("study_accession", ""),
                    "organism_name": a.get("organism_name", "")})
    return sorted(out, key=lambda x: x["assembly_accession"]), hits


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--rules", default="catalog/labels/suppressed_sources.csv")
    ap.add_argument("--assemblies", default="catalog/kingdom/fungi_assemblies.csv.gz")
    ap.add_argument("--out", default="catalog/labels/suppressed_assemblies.csv.gz")
    a = ap.parse_args(argv)
    with gzip.open(a.assemblies, "rt", newline="") as fh:
        assemblies = list(csv.DictReader(fh))
    rows, hits = expand(read_rules(a.rules), assemblies)
    tmp = a.out + ".tmp"
    with open(tmp, "wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", filename="", mtime=0) as gz:
        fh = io.TextIOWrapper(gz, newline="")
        w = csv.DictWriter(fh, OUT_COLS, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
        fh.flush()
        fh.detach()
    os.replace(tmp, a.out)
    print(f"{a.out}: {len(rows)} suppressed assemblies; per rule: {hits}")
    dead = [k for k, v in hits.items() if v == 0]
    if dead:
        print(f"warning: rules matching no assembly: {dead}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
