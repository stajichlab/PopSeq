"""Suppression rules (scripts/popseq_suppressed.py) and NCBI's atypical flag (scripts/popseq_assemblies.py atypical /
build --atypical). No network: the Datasets API is replaced by a fake."""
from __future__ import annotations

import csv
import gzip
import os
import sys

import pytest

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, "scripts"))

import popseq_assemblies as asm  # noqa: E402
import popseq_suppressed as sup  # noqa: E402

RULES = [
    {"rule_id": "sub", "field": "asm_submitter", "value": "Bad Centre", "reason": "mislabelled", "evidence": "", "decided_by": "owner", "date": "2026-12-31"},
    {"rule_id": "proj", "field": "study_accession", "value": "PRJEB1", "reason": "duplicates", "evidence": "", "decided_by": "owner", "date": "2026-12-31"},
    {"rule_id": "one", "field": "assembly_accession", "value": "GCA_000000009.1", "reason": "swap", "evidence": "", "decided_by": "owner", "date": "2026-12-31"},
    {"rule_id": "dead", "field": "study_accession", "value": "PRJNA0", "reason": "none", "evidence": "", "decided_by": "owner", "date": "2026-12-31"},
]
ASM = [
    {"assembly_accession": "GCA_000000001.1", "asm_submitter": "Bad Centre", "study_accession": "PRJEB1", "organism_name": "A b"},
    {"assembly_accession": "GCA_000000002.1", "asm_submitter": "Bad Centre", "study_accession": "PRJEB2", "organism_name": "C d"},
    {"assembly_accession": "GCA_000000003.1", "asm_submitter": "Good Lab", "study_accession": "PRJEB3", "organism_name": "E f"},
    {"assembly_accession": "GCA_000000009.1", "asm_submitter": "Good Lab", "study_accession": "PRJEB3", "organism_name": "G h"},
    {"assembly_accession": "GCA_000000009.2", "asm_submitter": "Good Lab", "study_accession": "PRJEB3", "organism_name": "G h"},
    {"assembly_accession": "GCA_000000004.1", "asm_submitter": "bad centre", "study_accession": "PRJEB4", "organism_name": "I j"},
]


def test_expand_rules():
    rows, hits = sup.expand(RULES, ASM)
    got = {r["assembly_accession"]: r["rule_ids"] for r in rows}
    assert got == {"GCA_000000001.1": "sub;proj", "GCA_000000002.1": "sub", "GCA_000000009.1": "one"}
    assert hits == {"sub": 2, "proj": 1, "one": 1, "dead": 0}       # exact, versioned and case-sensitive matches
    assert rows[0]["reasons"] == "mislabelled | duplicates"


def test_read_rules_rejects_bad_field(tmp_path):
    p = tmp_path / "r.csv"
    p.write_text("rule_id,field,value,reason,evidence,decided_by,date\nx,organism_name,A b,r,e,o,d\n")
    with pytest.raises(SystemExit):
        sup.read_rules(str(p))


def test_committed_rules_parse():
    rules = sup.read_rules(os.path.join(HERE, "catalog", "labels", "suppressed_sources.csv"))
    assert {r["rule_id"] for r in rules} >= {"ibdc_submitter", "ibdc_prjeb88900", "ibdc_prjeb123122"}


def test_atypical_of_and_fetch_batches():
    calls = []

    def fake_post(url, body):
        calls.append((list(body["accessions"]), body.get("page_token")))
        reps = []
        for a in body["accessions"]:
            if a == "GCA_2":
                reps.append({"accession": a, "assembly_info": {"atypical": {"is_atypical": True, "warnings": ["genome length too small", "contaminated"]}}})
            elif a != "GCA_gone":
                reps.append({"accession": a, "assembly_info": {}})
        # first batch comes in two pages
        if body["accessions"][0] == "GCA_1" and not body.get("page_token"):
            return {"reports": reps[:1], "next_page_token": "p2"}
        if body.get("page_token") == "p2":
            return {"reports": reps[1:]}
        return {"reports": reps}

    rows = asm.fetch_atypical(["GCA_1", "GCA_2", "GCA_3", "GCA_gone"], batch=2, post=fake_post)
    assert [c[1] for c in calls] == [None, "p2", None]
    got = {r["assembly_accession"]: (r["is_atypical"], r["atypical_warnings"]) for r in rows}
    assert got == {"GCA_1": ("false", ""), "GCA_2": ("true", "genome length too small;contaminated"), "GCA_3": ("false", "")}


def test_build_adds_atypical_columns(tmp_path):
    gb = [{"assembly_accession": "GCA_1", "species_taxid": "5", "biosample": "na", "bioproject": "na"},
          {"assembly_accession": "GCA_2", "species_taxid": "5"}, {"assembly_accession": "GCA_3", "species_taxid": "5"}]
    at = {"GCA_1": {"is_atypical": "true", "atypical_warnings": "contaminated"}, "GCA_2": {"is_atypical": "false", "atypical_warnings": ""}}
    rows = {r["assembly_accession"]: r for r in asm.build(gb, [], {"5": "X y"}, at)}
    assert (rows["GCA_1"]["is_atypical"], rows["GCA_1"]["atypical_warnings"]) == ("true", "contaminated")
    assert rows["GCA_2"]["is_atypical"] == "false"
    assert rows["GCA_3"]["is_atypical"] == ""                       # not queried: empty, not false
    assert set(asm.OUT_COLS) >= {"is_atypical", "atypical_warnings"}
    # round trip through the cache file
    p = str(tmp_path / "a.csv.gz")
    asm.write_csv(p, [{"assembly_accession": "GCA_1", "is_atypical": "true", "atypical_warnings": "x"}], asm.ATYPICAL_COLS)
    assert asm.read_atypical(p)["GCA_1"]["atypical_warnings"] == "x"


def test_add_atypical_in_place():
    rows = [{"assembly_accession": "GCA_1"}, {"assembly_accession": "GCA_2", "is_atypical": "true", "atypical_warnings": "old"}]
    out = asm.add_atypical(rows, {"GCA_1": {"is_atypical": "true", "atypical_warnings": "contaminated"}})
    assert (out[0]["is_atypical"], out[0]["atypical_warnings"]) == ("true", "contaminated")
    assert (out[1]["is_atypical"], out[1]["atypical_warnings"]) == ("", "")      # not reported: cleared, not kept stale
