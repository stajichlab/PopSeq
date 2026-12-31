#!/usr/bin/env python3
"""Write catalog/index.json: the one file another tool reads first.

A consumer should not have to know this repository's layout. It reads the index,
learns the schema version, where every table is, what each column means, and what
the catalog currently holds. Everything else follows from that.

    uv run python scripts/popseq_index.py
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import json
import os
from datetime import date

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, "catalog", "index.json")
SCHEMA_VERSION = "1.4.0"
SNAPSHOT = "2026-11-06"  # the full snapshot; kept a single date for existing readers
SNAPSHOTS = [
    {"date": "2026-11-06", "file": "cache/fungi_runs_ena_2026-11-06.tsv.gz",
     "platforms": ["ILLUMINA"], "kind": "full"},
    {"date": "2026-11-09", "file": "cache/fungi_runs_ena_bgi_2026-11-09.tsv.gz",
     "platforms": ["BGISEQ", "DNBSEQ"], "kind": "supplement",
     "made_by": "scripts/popseq_snapshot.py"},
]
REPO = "https://github.com/stajichlab/PopSeq"
SHARED_PATH = "/bigdata/stajichlab/shared/projects/Fungi/PopSeq"

TABLES = {
    "runs": dict(
        path="catalog/runs/fungi_all_runs.csv.gz",
        grain="one row per sequencing run",
        key="run_accession",
        built_by="scripts/popseq_runs_table.py"),
    "species_summary": dict(
        path="catalog/kingdom/fungi_species_summary.csv.gz",
        grain="one row per species taxid",
        key="species_taxid",
        built_by="scripts/popseq_species_summary.py"),
    "species_layout": dict(
        path="catalog/species_layout.csv.gz",
        grain="one row per species: paired versus single-end-only isolates",
        key="species_taxid",
        built_by="scripts/popseq_species_layout.py"),
    "biosamples": dict(
        path="catalog/kingdom/fungi_biosamples.csv.gz",
        grain="one row per BioSample, 783 sparse attribute columns",
        key="sample_accession",
        built_by="scripts/popseq_biosamples.py"),
    "taxonomy_species_map": dict(
        path="catalog/taxonomy_species_map.csv.gz",
        grain="one row per fungal taxid, with its species-rank ancestor",
        key="taxid",
        built_by="scripts/popseq_taxonomy.py"),
    "genome_sizes": dict(
        path="catalog/genome_sizes.csv",
        grain="one row per species with a resolved NCBI reference assembly",
        key="species_taxid",
        built_by="scripts/popseq_genome_sizes.py"),
    "summary_by_year": dict(path="catalog/summary/by_year.csv.gz",
                            grain="species x year", key="species_taxid,year",
                            built_by="scripts/popseq_summarize.py"),
    "summary_clonality": dict(path="catalog/summary/clonality.csv.gz",
                              grain="one row per species", key="species_taxid",
                              built_by="scripts/popseq_summarize.py"),
    "summary_coverage": dict(path="catalog/summary/coverage.csv.gz",
                             grain="one row per species with a genome size",
                             key="species_taxid",
                             built_by="scripts/popseq_summarize.py"),
    "summary_geography": dict(path="catalog/summary/geography.csv.gz",
                              grain="species x country", key="species_taxid,country",
                              built_by="scripts/popseq_summarize.py"),
    "summary_host_source": dict(path="catalog/summary/host_source.csv.gz",
                                grain="species x field x value",
                                key="species_taxid,field,value",
                                built_by="scripts/popseq_summarize.py"),
    "unplaced_runs": dict(path="catalog/summary/unplaced_runs.csv.gz",
                          grain="one row per run with an empty species_taxid: tax_id above "
                                "species rank, several taxids, or none in the taxonomy map "
                                "(issue #22). Every such run of the run table is here",
                          key="run_accession",
                          built_by="scripts/popseq_unplaced.py"),
    "vocab_country_aliases": dict(path="catalog/vocab/country_aliases.csv",
                                  grain="one row per curated country spelling",
                                  key="alias", built_by="curated by hand"),
    "vocab_host_taxa": dict(path="catalog/vocab/host_taxa.csv.gz",
                            grain="one row per distinct normalised host string",
                            key="host_key", built_by="scripts/popseq_vocab.py hosts"),
    "vocab_host_overrides": dict(path="catalog/vocab/host_overrides.csv",
                                 grain="one row per curated host string",
                                 key="host_key", built_by="curated by hand"),
    "ena_only_runs": dict(path="catalog/kingdom/fungi_byspecies.ena_only_runs.csv.gz",
                          grain="runs present at ENA and absent from the filtered "
                                "NCBI query", key="run_accession",
                          built_by="scripts/popseq_reconcile.py"),
    "ncbi_only_runs": dict(path="catalog/kingdom/fungi_byspecies.ncbi_only_runs.csv.gz",
                           grain="runs present at NCBI and absent from ENA",
                           key="run_accession",
                           built_by="scripts/popseq_reconcile.py"),
    "assemblies": dict(path="catalog/kingdom/fungi_assemblies.csv.gz",
                       grain="one row per fungal GenBank assembly (GCA) in NCBI's current "
                             "assembly summary",
                       key="assembly_accession",
                       built_by="scripts/popseq_assemblies.py build; is_atypical / atypical_warnings by add-atypical",
                       snapshot="cache/ncbi_assembly_summary_fungi_{genbank,refseq}_2026-11-09.txt.gz; "
                                "cache/ncbi_atypical_fungi_2026-12-31.csv.gz"),
    "assembly_labels": dict(path="catalog/labels/assembly_labels.csv.gz",
                            grain="one row per assembly and label source (spec 009)",
                            key="assembly_accession,source_id",
                            built_by="scripts/popseq_labels_import.py"),
    "run_labels": dict(path="catalog/labels/run_labels.csv.gz",
                       grain="assembly labels carried to the runs of the same BioSample",
                       key="run_accession,source_id",
                       built_by="scripts/popseq_labels_import.py"),
    "label_sources": dict(path="catalog/labels/sources.csv",
                          grain="one row per label source: authority, release, method, rule",
                          key="source_id",
                          built_by="scripts/popseq_labels_import.py"),
    "species_complexes": dict(path="catalog/labels/species_complexes.csv",
                              grain="one row per species name: the species complex it belongs to, and whether a "
                                    "consumer reports the complex instead of the species (collapse)",
                              key="species",
                              built_by="scripts/popseq_species_complexes.py"),
    "complex_sources": dict(path="catalog/labels/complex_sources.csv",
                            grain="one row per source of species_complexes.csv rows: authority, release, reference",
                            key="source_id",
                            built_by="hand-edited; cited by species_complexes.csv source_id"),
    "suppressed_sources": dict(path="catalog/labels/suppressed_sources.csv",
                               grain="one row per owner-decided rule: a submitter, BioProject or assembly whose "
                                     "assemblies consumers must not use (spec 009)",
                               key="rule_id",
                               built_by="hand-edited by the owner"),
    "suppressed_assemblies": dict(path="catalog/labels/suppressed_assemblies.csv.gz",
                                  grain="one row per assembly matched by a suppression rule",
                                  key="assembly_accession",
                                  built_by="scripts/popseq_suppressed.py"),
    "run_curation": dict(path="catalog/labels/run_curation.csv",
                         grain="one row per run whose species a curator corrected by hand, for runs whose "
                               "BioSample has no assembly to carry an assembly-level curated_species (spec 009)",
                         key="run_accession",
                         built_by="hand-edited by the curator; never rewritten by an import"),
    "qc_sources": dict(path="catalog/qc/sources.csv",
                       grain="one row per run-QC source: tool, method, detection limit, and the "
                             "status words that make runs and panel skip a run by default "
                             "(exclude_statuses; spec 008). The findings themselves are one "
                             "catalog/qc/<species_taxid>.<Genus_species>.qc.csv.gz file per species",
                       key="source_id",
                       built_by="scripts/popseq_qc_import.py"),
}

COLUMNS = {
    "species_taxid": "NCBI species-rank taxid. The join key. Never join on a name: "
                     "NCBI labels the same taxon with more than one name.",
    "species_name": "The name of species_taxid in the NCBI taxonomy, not the name "
                    "the submitter deposited.",
    "scientific_name": "The name the submitter deposited. May be a synonym, a "
                       "strain-level name, or a rank above species.",
    "exclusion": "'' or mutant, evolution, cross, not_wgs. A LABEL from the study "
                 "and sample titles. Nothing is deleted. Filter it yourself.",
    "est_depth_x": "base_count divided by the NCBI reference assembly size for the "
                   "species. An estimate from metadata, not a measurement on reads. "
                   "Blank when no reference size resolved.",
    "ncbi_status": "in_ncbi, ena_only, or not_checked. Only the 113 species with "
                   "100 or more isolates were reconciled against NCBI.",
    "fastq_ftp": "';'-joined ENA FTP paths, no scheme. Prepend https://.",
    "fastq_aspera": "';'-joined Aspera paths for the ENA fasp endpoint.",
    "effective_species": "The species name to use for a run: the curator's (curated_species), "
                         "else the authority's label (label_species), else the NCBI name "
                         "(spec 009), after a run-level correction in catalog/labels/run_curation.csv. "
                         "Added to runs and panel answers in 1.2.0.",
    "qc_status": "';'-joined check:status findings of run QC for the run (spec 008), for "
                 "example species_match:mismatch; ':stale' is appended when the finding was "
                 "made for another filed name than the run's effective_species now. Runs whose "
                 "finding the source lists in exclude_statuses are skipped by runs and panel "
                 "unless --include-flagged / include_flagged. Added in 1.2.0.",
    "country": "Exactly as the submitter wrote it. Free text. Use country_iso to group.",
    "country_iso": "ISO 3166-1 alpha-2 (XK for Kosovo). Blank unless country_status "
                   "is ok. Parsed from country by popseq/normalise.py (issue #23).",
    "country_status": "ok, absent (field empty), missing (an explicit INSDC missing "
                      "term such as 'not collected'), region (ocean, continent), "
                      "historical (e.g. Yugoslavia), conflicting (multi-sample run "
                      "whose samples disagree), unresolved (add it to "
                      "catalog/vocab/country_aliases.csv).",
    "host": "Raw host from the BioSample: first non-empty of host, host_plant, "
            "specific hosts, host_common_name.",
    "host_taxid": "NCBI taxid of host. Blank unless host_status is ok or "
                  "same_as_organism. Resolved via catalog/vocab/host_taxa.csv.gz.",
    "host_status": "ok, absent, missing, not_a_host (a lab or environment term such "
                   "as 'soil' or 'culture'), same_as_organism (the host field names "
                   "the sequenced organism itself), ambiguous, conflicting, "
                   "unresolved.",
    "library_layout": "PAIRED or SINGLE as the submitter labelled it. Metadata only: "
                      "wrong for 2,274 catalog runs. Use ena_layout.",
    "ena_layout": "PAIRED when ENA serves _1 and _2 files, SINGLE when it serves one "
                  "file, blank when none. Decides pairing and the --layout filter "
                  "(spec 001). NCBI may still hold a PAIRED run unpaired; the fetcher "
                  "checks that (spec 002).",
    "read_count": "Read pairs for SRR/DRR runs but reads for most ERR runs. Not a "
                  "verification target (spec 002).",
    "label_species": "Species named by a curated authority (catalog/labels/sources.csv), "
                     "not by the submitter. ';'-joined when the authority cannot choose "
                     "between species (label_status tie). Blank when it makes no call.",
    "label_complex": "The species complex all names in label_species share, from the "
                     "authority. Blank when they differ or when there is no label.",
    "label_status": "confident (one species), tie (several, ';'-joined) or no_call.",
    "label_agreement": "same, tie_includes_ncbi, differs, ncbi_unnamed (the NCBI name is "
                       "sp./cf. or blank) or no_call, against ncbi_species.",
    "ncbi_species": "The NCBI taxonomy name of the assembly's species_taxid, or the "
                    "deposited organism name when the taxid is not in the taxonomy map.",
    "curated_species": "A curator's species for this assembly. Ours, entered by hand, "
                       "never overwritten by an import. When set it wins over label_species.",
    "placement": "unplaced_runs only. Why the run has no species_taxid: above_species, "
                 "multiple_taxids (a ';'-joined tax_id), not_in_taxonomy_map, "
                 "unresolved_in_map, no_taxid, or species_in_map (the run table is older "
                 "than the map). Added in 1.3.0.",
    "resolved_rank": "unplaced_runs only. The rank tax_id resolved to (genus, section, "
                     "subphylum, kingdom, ...) or unresolved. These runs are listed, not "
                     "rolled up to an ancestor (issue #22). Added in 1.3.0.",
    "sample_accession": "BioSample. In the raw ENA export this field is sometimes "
                        "';'-joined for multi-sample runs (issue #3).",
}

CAVEATS = [
    "Every count is a floor. ENA holds runs with an empty tax_id that no taxonomy "
    "query reaches, so the true per-species totals are higher (issue #2).",
    "A run count is not a strain count and an isolate count is not an "
    "independent-sample count. 52 of the 113 largest species take half or more of "
    "their isolates from one study. Read catalog/summary/clonality.csv.gz before "
    "treating a species as a population.",
    "est_depth_x comes from metadata, not from the reads.",
    "Only 113 species were reconciled against NCBI. For every other species "
    "ncbi_status is not_checked, which is not the same as absent.",
    "Nothing here has been downloaded or verified. These are archive records.",
    "Runs whose tax_id gives no species (filed as a genus, a section or 'Fungi', with "
    "several taxids, or with a taxid outside the fungal taxonomy map) are in no species "
    "row and no species query. They are listed in catalog/summary/unplaced_runs.csv.gz "
    "(`popseq unplaced`; issue #22).",
    "Scope: the run table holds only ENA runs with library_strategy=WGS and "
    "library_source=GENOMIC, on instrument_platform ILLUMINA (snapshot 2026-11-06) or "
    "BGISEQ/DNBSEQ (supplement 2026-11-09; scripts/popseq_snapshot.py). A --strategy "
    "filter for anything else returns nothing because those runs were never harvested, "
    "not because none exist (issue #24). The --platform filter defaults to ILLUMINA; "
    "pass BGISEQ, DNBSEQ or '' to see the others.",
]


def sha(path, n=1 << 20):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while (b := fh.read(n)):
            h.update(b)
    return h.hexdigest()


def main():
    rows = []
    p = os.path.join(HERE, "catalog", "kingdom", "fungi_species_summary.csv.gz")
    with gzip.open(p, "rt", newline="") as fh:
        if not fh.readline().startswith("#"):
            fh.seek(0)
        rows = list(csv.DictReader(fh))

    tables = {}
    for name, meta in TABLES.items():
        full = os.path.join(HERE, meta["path"])
        if not os.path.exists(full):
            continue
        with (gzip.open(full, "rt", newline="") if full.endswith(".gz")
              else open(full, newline="")) as fh:
            first = fh.readline()
            if first.startswith("#"):
                first = fh.readline()
            cols = next(csv.reader([first]))
        tables[name] = {**meta, "columns": cols,
                        "bytes": os.path.getsize(full), "sha256": sha(full)}

    index = {
        "popseq_schema": SCHEMA_VERSION,
        "generated": date.today().isoformat(),
        "archive_snapshot": SNAPSHOT,
        "archive_snapshots": SNAPSHOTS,
        "scope": "public whole-genome Illumina, BGISEQ and DNBSEQ sequencing runs of "
                 "fungal isolates, as ENA and NCBI describe them",
        "repository": REPO,
        "shared_filesystem_path": SHARED_PATH,
        "query_interface": {
            "command": "uv run popseq",
            "python": "import popseq; popseq.panel(taxid=746128, n=100)",
            "mcp": "uv run --extra mcp python -m popseq.mcp_server (stdio)",
            "static_json": "catalog/api/index.json and catalog/api/<taxid>.json, "
                           "fetchable over raw.githubusercontent.com with no clone",
            "legacy_command": "uv run python scripts/popseq_query.py (shim)",
            "verbs": {
                "species": "list species with counts; the discovery entry point",
                "runs": "all runs of one species, filtered",
                "panel": "select N strains, one per isolate, spread across studies",
                "describe": "everything known about one species, as JSON",
                "unplaced": "runs with no species taxid, which the other verbs cannot reach",
            },
            "exit_codes": {"0": "ok", "2": "species not found or ambiguous",
                           "3": "filters left nothing"},
            "stable": "Verb names, flag names and the JSON key names are the "
                      "contract. Table paths and columns may change underneath.",
        },
        "totals": {
            "runs": sum(int(r["runs"]) for r in rows),
            "isolates": sum(int(r["isolates"]) for r in rows),
            "species_taxids": len(rows),
            "species_with_100_isolates": sum(1 for r in rows
                                             if int(r["isolates"]) >= 100),
            "estimated_tb_one_run_per_isolate":
                round(sum(float(r["est_download_tb"]) for r in rows), 1),
        },
        "tables": tables,
        "column_notes": COLUMNS,
        "caveats": CAVEATS,
    }
    with open(OUT, "w") as fh:
        json.dump(index, fh, indent=2)
        fh.write("\n")
    print(f"wrote {OUT}: {len(tables)} tables, "
          f"{index['totals']['runs']:,} runs")


if __name__ == "__main__":
    main()
