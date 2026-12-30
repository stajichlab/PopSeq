#!/usr/bin/env python3
"""Set the curator columns of assembly labels (specification 009): curated_species and curated_note.

    uv run python scripts/popseq_labels_curate.py --input curations.tsv

The input (CSV or TSV) has columns assembly_accession, source_id, curated_species, curated_note. Each row must
name an existing (assembly_accession, source_id) row of catalog/labels/assembly_labels.csv.gz and give a note (the
evidence); nothing is written when one does not. Only the two curator columns change; an empty curated_species
clears a curation. run_labels.csv.gz gets the same curated_species on every run row of that assembly and source.
Prints what changed. Standard library only.
"""
from __future__ import annotations

import argparse
import os
import sys

import popseq_labels_import as li

COLS = ("assembly_accession", "source_id", "curated_species", "curated_note")


def apply(labels: list[dict], runs: list[dict], edits: list[dict]) -> tuple[list[str], list[str]]:
    """Change `labels` and `runs` in place; return (changes, errors). Nothing is changed when there are errors."""
    errors = []
    by_key = {(r["assembly_accession"], r["source_id"]): r for r in labels}
    seen = set()
    for i, e in enumerate(edits, 2):
        missing = [c for c in COLS if c not in e]
        if missing:
            errors.append(f"line {i}: missing columns {missing}")
            continue
        k = (e["assembly_accession"], e["source_id"])
        if k not in by_key:
            errors.append(f"line {i}: no label row for {k}")
        if k in seen:
            errors.append(f"line {i}: {k} given twice")
        if e["curated_species"] and not e["curated_note"].strip():
            errors.append(f"line {i}: {k} has no curated_note (the evidence)")
        seen.add(k)
    if errors:
        return [], errors
    changes = []
    for e in edits:
        r = by_key[(e["assembly_accession"], e["source_id"])]
        new = {"curated_species": e["curated_species"], "curated_note": e["curated_note"] if e["curated_species"] else ""}
        if any(r.get(c, "") != v for c, v in new.items()):
            changes.append(f"{e['assembly_accession']} ({e['source_id']}): {r['ncbi_species']!r} -> "
                           f"{new['curated_species'] or '(cleared)'!r}")
            r.update(new)
    cur = {(r["assembly_accession"], r["source_id"]): r["curated_species"] for r in labels}
    for r in runs:
        r["curated_species"] = cur.get((r["assembly_accession"], r["source_id"]), r.get("curated_species", ""))
    return changes, []


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--input", required=True, help="assembly_accession, source_id, curated_species, curated_note")
    ap.add_argument("--labels-dir", default="catalog/labels")
    a = ap.parse_args(argv)
    lab_path = os.path.join(a.labels_dir, "assembly_labels.csv.gz")
    run_path = os.path.join(a.labels_dir, "run_labels.csv.gz")
    labels = li.read_table(lab_path)
    runs = li.read_table(run_path) if os.path.exists(run_path) else []
    changes, errors = apply(labels, runs, li.read_table(a.input))
    if errors:
        print("\n".join(errors), file=sys.stderr)
        return 1
    li.write_gz(lab_path, labels, li.LABEL_COLS)
    if os.path.exists(run_path):
        li.write_gz(run_path, runs, li.RUN_COLS)
    print("\n".join(changes))
    print(f"{len(changes)} assembly labels changed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
