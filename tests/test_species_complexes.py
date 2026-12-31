"""catalog/labels/species_complexes.csv and its builder (scripts/popseq_species_complexes.py). No network.

The fixture uses invented FusariumID headers; the last tests check the committed table itself."""
from __future__ import annotations

import csv
import os
import sys
import zipfile

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, "scripts"))

import popseq_species_complexes as sc

HEADERS = [
    "1|CBS 1|MN1|Fusarium oxysporum, <em>F. oxysporum</em> species complex (FOSC), ex-type of X|tef1 (n1)",
    "2|CBS 2|MN2|Fusarium nirenbergiae, <em>F. oxysporum</em> species complex (FOSC)|tef1 (n1)",
    "3|CBS 3|MN3|Fusarium graminearum, <em>F. sambucinum</em> species complex (FSAMSC) including "
    "<em>F. graminearum</em> species complex (FGSC)|tef1 (n1)",
    "4|CBS 4|MN4|Fusarium poae, <em>F. sambucinum</em> species complex (FSAMSC) including "
    "<em>F. graminearum</em> species complex (FGSC)|tef1 (n1)",
    "5|CBS 5|MN5|Neocosmospora falciformis, Neocosmospora (previously the <em>F. solani</em> species complex)|tef1 (n1)",
    "6|CBS 6|MN6|Neocosmospora floridana, Neocosmospora (previously the <em>F. solani</em> species complex)|tef1 (n1)",
    "7|CBS 7|MN7|Fusarium oldname (now synonym of Fusarium nirenbergiae), <em>F. oxysporum</em> species complex (FOSC)|rpb2 (n1)",
    "8|CBS 8|MN8|Atractium stilbaster, Atractium|tef1 (n1)",
    "10|CBS 10|MN10|Albonectria decemcellularis, Albonectria (previously the <em>F. decemcellulare</em> species complex)|tef1 (n1)",
    "9|CBS 9|MN9|Fusarium vague, not assigned|tef1 (n1)",
]


def _fasta(path):
    with open(path, "w") as fh:
        for h in HEADERS:
            fh.write(f">{h}\nACGT\n")


def _fgsc(path):
    with open(path, "w") as fh:
        fh.write("species,source_id\nFusarium graminearum,test_fgsc\nFusarium asiaticum,test_fgsc\n")


def _run(tmp_path, src):
    fgsc, out = tmp_path / "fgsc.csv", tmp_path / "out.csv"
    _fgsc(fgsc)
    assert sc.main([str(src), "--release", "2026-01-01", "--fgsc", str(fgsc), "--out", str(out)]) == 0
    with open(out, newline="") as fh:
        rows = list(csv.DictReader(fh))
    assert list(rows[0]) == sc.COLUMNS
    return {r["species"]: r for r in rows}


def test_fasta_builds_complexes_fgsc_and_synonyms(tmp_path):
    fa = tmp_path / "db.fas"
    _fasta(fa)
    t = _run(tmp_path, fa)
    assert t["Fusarium oxysporum"]["complex_code"] == "FOSC" and t["Fusarium oxysporum"]["collapse"] == "1"
    assert t["Fusarium nirenbergiae"]["collapse"] == "1"
    # FGSC from the published list, nested in FSAMSC; F. poae stays FSAMSC
    g = t["Fusarium graminearum"]
    assert (g["complex_code"], g["parent_code"], g["name_source"], g["source_id"]) == \
        ("FGSC", "FSAMSC", "published_list", "test_fgsc")
    assert t["Fusarium asiaticum"]["complex_code"] == "FGSC"  # listed, even though FusariumID has no record of it
    assert t["Fusarium poae"]["complex_code"] == "FSAMSC" and t["Fusarium poae"]["collapse"] == "0"
    # Neocosmospora -> FSSC, with Fusarium names in both endings
    assert t["Neocosmospora falciformis"]["complex_code"] == "FSSC"
    for alias, src in [("Fusarium falciforme", "falciformis"), ("Fusarium falciformis", "falciformis"),
                       ("Fusarium floridanum", "floridana"), ("Fusarium floridana", "floridana")]:
        assert t[alias]["complex_code"] == "FSSC"
        assert t[alias]["name_source"] == "synonym_rule" and src in t[alias]["source_id"]
    # other genera split from Fusarium get Fusarium names too
    assert t["Fusarium decemcellulare"]["complex_code"] == "Albonectria"
    assert t["Fusarium decemcellulare"]["name_source"] == "synonym_rule"
    # synonyms resolved, genus-only groups and unassigned names dropped
    assert "Fusarium oldname" not in t
    assert "Atractium stilbaster" not in t and "Fusarium vague" not in t
    assert t["Fusarium oxysporum"]["source_id"] == "fusariumid_2026-01-01"


def test_zip_and_records_tsv_give_the_same_table(tmp_path):
    fa = tmp_path / "db.fas"
    _fasta(fa)
    z = tmp_path / "sequencesindatabase01012026.zip"
    with zipfile.ZipFile(z, "w") as zf:
        zf.write(fa, "db.fas")
    rec = tmp_path / "records.tsv"
    with open(rec, "w") as fh:
        fh.write("seq_id\tspecies\tcomplex\n")
        for h in HEADERS:
            r = sc.parse_header(h)
            fh.write(f"x\t{r['species']}\t{r['complex']}\n")
    a = _run(tmp_path, fa)
    assert _run(tmp_path, z) == a
    assert _run(tmp_path, rec) == a


def test_neuter_forms():
    assert sc.neuter_forms("falciformis") == ["falciformis", "falciforme"]
    assert sc.neuter_forms("floridana") == ["floridana", "floridanum"]
    assert sc.neuter_forms("solani") == ["solani"]


def test_alias_given_by_two_species_is_dropped():
    recs = [{"species": "Neocosmospora alba", "complex": "Neocosmospora (previously the F. solani species complex)"},
            {"species": "Neocosmospora album", "complex": "Neocosmospora (previously the F. solani species complex)"}]
    t = {r["species"]: r for r in sc.build(recs, [], {"FOSC"}, "fid", "fgsc")}
    assert "Fusarium alba" in t  # only Neocosmospora alba gives it
    assert "Fusarium album" not in t  # both species give it: ambiguous


def _committed():
    with open(os.path.join(HERE, "catalog", "labels", "species_complexes.csv"), newline="") as fh:
        return list(csv.DictReader(fh))


def test_committed_table_is_consistent():
    rows = _committed()
    names = [r["species"] for r in rows]
    assert len(names) == len(set(names))
    with open(os.path.join(HERE, "catalog", "labels", "complex_sources.csv"), newline="") as fh:
        sources = {r["source_id"] for r in csv.DictReader(fh)}
    for r in rows:
        assert r["source_id"].split(" ")[0] in sources, r
        assert r["collapse"] == ("1" if r["complex_code"] == "FOSC" else "0"), r
    with open(os.path.join(HERE, "catalog", "labels", "fgsc_species.csv"), newline="") as fh:
        fgsc = {r["species"] for r in csv.DictReader(fh)}
    assert fgsc == {r["species"] for r in rows if r["complex_code"] == "FGSC"}
    assert len(fgsc) == 15


def test_committed_table_names_the_290_gaps():
    """GmG #290: two GmG calls (F. floridanum, F. falciforme) were not in the table under those names."""
    t = {r["species"]: r for r in _committed()}
    assert t["Fusarium floridanum"]["complex_code"] == "FSSC"
    assert t["Fusarium falciforme"]["complex_code"] == "FSSC"
    assert t["Fusarium poae"]["complex_code"] == "FSAMSC"
    # GmG #294 coverage check: Fusarium names of species FusariumID files under other genera
    assert t["Fusarium albosuccineum"]["complex_code"] == "Albonectria"
    assert t["Fusarium dimerum"]["complex_code"] == "Bisifusarium"
    assert t["Fusarium albidum"]["complex_code"] == "Luteonectria"


def test_merge_published_adds_replaces_and_keeps_others():
    rows = [{"species": "Fusarium x", "complex": "C", "complex_code": "FSSC", "parent_code": "", "collapse": 0,
             "name_source": "fusariumid", "source_id": "fid"},
            {"species": "Rhizopus oldname", "complex": "R", "complex_code": "RAC", "parent_code": "", "collapse": 0,
             "name_source": "published_list", "source_id": "pub1"},
            {"species": "Fusarium g", "complex": "G", "complex_code": "FGSC", "parent_code": "FSAMSC", "collapse": 0,
             "name_source": "published_list", "source_id": "aoki"}]
    pub = [{"species": "Rhizopus arrhizus", "complex": "Rhizopus arrhizus complex", "complex_code": "RAC",
            "parent_code": "", "collapse": "0", "source_id": "pub1"}]
    t = {r["species"]: r for r in sc.merge_published(rows, pub)}
    assert "Rhizopus oldname" not in t           # an earlier row of the same published source, now gone from the file
    assert t["Rhizopus arrhizus"]["name_source"] == "published_list" and t["Rhizopus arrhizus"]["collapse"] == 0
    assert "Fusarium x" in t and "Fusarium g" in t  # other sources untouched (FGSC is published_list too)


def test_committed_table_has_the_rhizopus_arrhizus_complex():
    """GmG #290: R. delemar and R. arrhizus are hard to tell apart (Dolatabadi et al. 2014: var. delemar)."""
    t = {r["species"]: r for r in _committed()}
    for sp in ("Rhizopus arrhizus", "Rhizopus delemar", "Rhizopus oryzae"):
        assert t[sp]["complex_code"] == "RAC" and t[sp]["collapse"] == "0"
    assert t["Fusarium solani"]["complex_code"] == t["Fusarium falciforme"]["complex_code"] == "FSSC"
