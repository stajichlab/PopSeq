"""Specification 009: scripts/popseq_labels_curate.py sets only the curator columns. No network."""
from __future__ import annotations

import csv
import gzip
import os
import sys

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, "scripts"))

import popseq_labels_curate as lc
import popseq_labels_import as li

SRC = "fusariumid_gmg_f1_2026-06-23"


def _labels():
    base = {c: "" for c in li.LABEL_COLS}
    return [dict(base, assembly_accession="GCA_1.1", source_id=SRC, ncbi_species="Fusarium oxysporum",
                 label_species="Fusarium commune", sample_accession="S1"),
            dict(base, assembly_accession="GCA_2.1", source_id=SRC, ncbi_species="Fusarium oxysporum",
                 label_species="Fusarium oxysporum", sample_accession="S2")]


def _runs():
    base = {c: "" for c in li.RUN_COLS}
    return [dict(base, run_accession="SRR1", assembly_accession="GCA_1.1", source_id=SRC),
            dict(base, run_accession="SRR2", assembly_accession="GCA_2.1", source_id=SRC)]


def _edit(acc="GCA_1.1", sp="Fusarium commune", note="ANI to FNSC 0.994", src=SRC):
    return {"assembly_accession": acc, "source_id": src, "curated_species": sp, "curated_note": note}


def test_sets_only_the_curator_columns_and_the_run_view():
    labels, runs = _labels(), _runs()
    before = [dict(r) for r in labels]
    changes, errors = lc.apply(labels, runs, [_edit()])
    assert not errors and len(changes) == 1
    assert labels[0]["curated_species"] == "Fusarium commune" and labels[0]["curated_note"] == "ANI to FNSC 0.994"
    for c in li.LABEL_COLS:
        if c not in li.CURATED:
            assert labels[0][c] == before[0][c]
    assert labels[1] == before[1]
    assert runs[0]["curated_species"] == "Fusarium commune" and runs[1]["curated_species"] == ""


def test_unknown_row_missing_note_or_duplicate_changes_nothing():
    for edits in ([_edit(acc="GCA_9.1")], [_edit(note=" ")], [_edit(), _edit()], [_edit(src="other")]):
        labels, runs = _labels(), _runs()
        changes, errors = lc.apply(labels, runs, edits)
        assert errors and not changes
        assert labels == _labels() and runs == _runs()


def test_empty_species_clears_a_curation():
    labels, runs = _labels(), _runs()
    lc.apply(labels, runs, [_edit()])
    changes, errors = lc.apply(labels, runs, [_edit(sp="", note="")])
    assert not errors and changes
    assert labels[0]["curated_species"] == "" and labels[0]["curated_note"] == "" and runs[0]["curated_species"] == ""


def test_main_round_trip(tmp_path):
    d = tmp_path / "labels"
    d.mkdir()
    li.write_gz(str(d / "assembly_labels.csv.gz"), _labels(), li.LABEL_COLS)
    li.write_gz(str(d / "run_labels.csv.gz"), _runs(), li.RUN_COLS)
    inp = tmp_path / "cur.tsv"
    with open(inp, "w", newline="") as fh:
        w = csv.DictWriter(fh, lc.COLS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerow(_edit())
    assert lc.main(["--input", str(inp), "--labels-dir", str(d)]) == 0
    with gzip.open(d / "assembly_labels.csv.gz", "rt", newline="") as fh:
        rows = list(csv.DictReader(fh))
    assert list(rows[0]) == li.LABEL_COLS and rows[0]["curated_species"] == "Fusarium commune"
    bad = tmp_path / "bad.tsv"
    bad.write_text("assembly_accession\tsource_id\tcurated_species\tcurated_note\nGCA_9.1\tx\ty\tz\n")
    assert lc.main(["--input", str(bad), "--labels-dir", str(d)]) == 1
