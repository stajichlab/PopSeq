# 009 — Curated species labels for genome assemblies

Status: **draft**

## Why

NCBI species names lag the taxonomy that the expert databases use. For the 2,111 fusarioid assemblies in BFD, in-silico
barcoding against FusariumID (https://www.fusarium.org/page/ID, download of 2026-06-23) gives a label for 2,059, and
1,040 of them name a different species than NCBI (`catalog/labels/assembly_labels.csv.gz`, `label_agreement`). Most
are *Fusarium oxysporum* assemblies that FusariumID places in one of the species of the *F. oxysporum* species complex
(FOSC). Every consumer that groups by the NCBI name inherits the old name. Issue #33 proposed this layer; the owner
agreed on 2026-11-09:

- PopSeq holds assembly-level metadata, because an assembly is easier to match than a run.
- FusariumID is an acceptable authority for the fusarioid genera. It is refreshed 2-3 times a year.
- Other genera can follow from other authorities, for example NCBI RefSeq ITS, LSU and SSU for *Aspergillus*.

The layer sits **beside** the NCBI taxonomy and never replaces it. `species_taxid` and `ncbi_species` stay as NCBI has
them; the authority's view is in `label_*` columns, and a curator's view in `curated_*` columns.

## Files

```
catalog/kingdom/fungi_assemblies.csv.gz   one row per fungal GenBank assembly (NCBI assembly summary)
catalog/labels/sources.csv                one row per label source (the registry)
catalog/labels/assembly_labels.csv.gz     one row per assembly and source
catalog/labels/run_labels.csv.gz          the labels carried to runs of the same BioSample
catalog/labels/suppressed_sources.csv     owner-decided rules: sources whose assemblies consumers must not use
catalog/labels/suppressed_assemblies.csv.gz  those rules expanded to one row per assembly
```

### `fungi_assemblies.csv.gz`

Built by `scripts/popseq_assemblies.py build` from a dated snapshot of NCBI's `assembly_summary.txt` for the fungi
group, GenBank and RefSeq (`popseq_assemblies.py fetch` writes
`cache/ncbi_assembly_summary_fungi_{genbank,refseq}_<date>.txt.gz` and a `.query.txt` with URL, bytes and sha256).
One row per GCA accession; a RefSeq copy adds `refseq_accession` and `refseq_category`. NCBI's `na` becomes an empty
field. `species_name` is the NCBI taxonomy name of `species_taxid` from `catalog/taxonomy_species_map.csv.gz`, empty
when the map does not hold it. A suppressed assembly is not in NCBI's current summary and so not in the table.

Snapshot 2026-11-09: 26,826 assemblies, 26,819 with a BioSample, 669 with a RefSeq copy.

Columns `is_atypical` (`true` / `false`; empty when NCBI did not report the assembly) and `atypical_warnings`
(`;`-joined) carry NCBI's atypical flag, which `assembly_summary.txt` lacks: the Datasets genome report field
`assembly_info.atypical` (`is_atypical`, `warnings`), the flag behind `datasets download genome --exclude-atypical`.
`popseq_assemblies.py atypical` fetches it (Datasets API v2, batches of 1,000) into
`cache/ncbi_atypical_fungi_<date>.csv.gz`; `build --atypical` or `add-atypical` writes it into the table.
Fetch of 2026-12-31: 26,819 of 26,826 reported, 838 atypical. Its warnings use the wording of `excluded_from_refseq`,
but not every exclusion reason is atypical (`derived from metagenome` and `genus undefined` are not).

### `suppressed_sources.csv` and `suppressed_assemblies.csv.gz`

Rules for sources the owner decided not to trust (GmG#303): `rule_id, field, value, reason, evidence, decided_by, date`.
`field` is `asm_submitter`, `study_accession` or `assembly_accession` (with version); a rule matches an assembly of
`fungi_assemblies.csv.gz` whose field equals `value` exactly. `scripts/popseq_suppressed.py` expands the rules to
`suppressed_assemblies.csv.gz` (`assembly_accession, rule_ids, reasons, asm_submitter, study_accession,
organism_name`); rerun it whenever the assembly table or the rules change. Consumers drop every listed assembly (GmG
index builds through its reference gate). First rules (2026-12-31): the Indian Biological Data Centre and its
BioProjects PRJEB88900 and PRJEB123122, 80 assemblies: identical genomes deposited twice under names of different
genera. Two single deposits filed under the wrong genus (GCA_062012681.1, GCA_061350615.1) follow at assembly level.

### `sources.csv`

| column | meaning |
|---|---|
| `source_id` | stable id of one import, for example `fusariumid_gmg_f1_2026-06-23` (authority, producer, authority release) |
| `authority` | the curated reference the label comes from (FusariumID, ...) |
| `authority_release` | the release or download date of the authority's data |
| `project`, `tool` | who produced the calls, and with what |
| `method` | one line on how the call is made |
| `call_rule` | the rule that turns the evidence into a label (written by the importer) |
| `reference` | where the method and its validation are documented |
| `date` | when the rows were imported |
| `refresh` | how often the source is to be refreshed |
| `assemblies`, `runs` | rows of this source in `assembly_labels` and `run_labels` (written by the importer) |
| `notes` | what a reader needs, for example where the labels are weak |

### `assembly_labels.csv.gz`

| column | meaning |
|---|---|
| `assembly_accession` | GCA accession (a producer's GCF is resolved to its GCA) |
| `sample_accession`, `tax_id`, `species_taxid` | from `fungi_assemblies.csv.gz`; empty when the assembly is not in it |
| `ncbi_species` | NCBI taxonomy name of `species_taxid` (else the deposited organism name) |
| `source_id` | a row of `sources.csv` |
| `label_species` | the authority's species; `;`-joined for a tie; empty for no call |
| `label_complex` | the complex all names of `label_species` share; empty when they differ |
| `label_status` | `confident`, `tie` or `no_call` |
| `label_agreement` | `same`, `tie_includes_ncbi`, `differs`, `ncbi_unnamed` (NCBI name is sp./cf.) or `no_call` |
| `nearest_species` | the nearest authority species even when beyond the call rule (evidence, not a label) |
| `distance`, `differences`, `aligned_bp`, `margin`, `runner_up`, `loci` | the evidence, in the producer's units |
| `curated_species`, `curated_note` | **curator only; never overwritten by an import** |

### `run_labels.csv.gz`

`run_accession`, `sample_accession`, `assembly_accession`, `source_id`, `ncbi_species`, `label_species`,
`label_complex`, `label_status`, `label_agreement`, `curated_species`. A run gets a row when its BioSample (any
value of a `;`-joined `sample_accession`) is the BioSample of a labelled assembly. It is rebuilt from every source at
each import, so it always matches `assembly_labels.csv.gz`.

## Rules

1. **A label never replaces the NCBI fields.** Consumers choose: `curated_species`, else `label_species`, else the
   NCBI species.
2. **A source replaces only its own rows.** Importing `source_id` X removes the earlier rows of X; rows of other
   sources are untouched. Two authorities that label the same assembly give two rows.
3. **`curated_*` columns survive every import,** carried over by `(assembly_accession, source_id)`. A curator sets
   them with `scripts/popseq_labels_curate.py --input FILE` (columns `assembly_accession, source_id, curated_species,
   curated_note`): it changes only those two columns, refuses a row that is not in the table or has no note, and
   carries `curated_species` to `run_labels.csv.gz`. Every `curated_note` names its evidence and the issue that
   decided it.
4. **Ties stay explicit.** A tie keeps every name. When the tied species share a complex, `label_complex` names it,
   so a consumer can fall back to the complex.
5. **An unresolved assembly is kept,** with empty NCBI fields, never dropped.
6. **Evidence stays with the label.** The distance, margin and runner-up let a reader judge a call without
   re-running the producer.

## Sources

| source | authority | assemblies | calls | refresh |
|---|---|---|---|---|
| `fusariumid_gmg_f1_2026-06-23` | FusariumID download 2026-06-23 | 2,111 BFD fusarioid | 1,916 confident, 143 tie, 52 no call | 2-3 times a year |

**FusariumID by in-silico barcoding (GmG bench F1).** The FusariumID loci (tef1, rpb1, rpb2, CaM, tub2) are found
in each assembly by megablast. Distance is (mismatches + gap openings) / aligned length over the concatenated loci to
the nearest FusariumID strain. A label is given within distance 0.01. The method and its checks are in
`github.com/stajichlab/GmG` `bench/F1_fusariumid/README.md`. Known weakness: FOSC species are 99.6-99.99% genome ANI
apart and 86% of FOSC strains are within 2 tef1 differences of another FOSC species, so a FOSC label is reliable at the
complex level and weaker at species level (same source). The complexes come from
`catalog/labels/species_complexes.csv` (section "Species complexes" below), made from the same FusariumID download.

### Refreshing FusariumID (2-3 times a year)

1. Download the FusariumID sequence set (https://www.fusarium.org/page/ID).
2. Rebuild the complex table: `uv run python scripts/popseq_species_complexes.py sequencesindatabase<DATE>.zip
   --release <YYYY-MM-DD>`, and add a `complex_sources.csv` row for the new release. In GmG, rerun bench F1's genome
   barcoding (`bench/F1_fusariumid/run_bridge.sbatch`, then `genome_resolution.py`).
3. Import under a new `source_id` with the new release date. Keep the old source until a curator has compared the
   two, then remove it by importing an empty table under the old id, or by deleting its rows in a reviewed commit.

UNMEASURED: how many labels change between FusariumID releases.

## Species complexes

`catalog/labels/species_complexes.csv` maps a species name to its species complex. PopSeq owns it; GmG reads it
(GmG `gmg run --species-complexes`, GmG issue #294) and `scripts/popseq_labels_import.py` uses it for `label_complex`.
It is built by `scripts/popseq_species_complexes.py`.

| column | meaning |
|---|---|
| `species` | the species name, as FusariumID, NCBI or the published list writes it |
| `complex` | the complex name, e.g. `Fusarium oxysporum species complex (FOSC)`; a genus FusariumID lists as a group keeps the genus, e.g. `Neocosmospora (formerly Fusarium solani species complex)` |
| `complex_code` | the abbreviation (`FOSC`, `FGSC`, ...); `FSSC` for Neocosmospora; the genus for other genus groups |
| `parent_code` | the enclosing complex: `FSAMSC` for the FGSC, else empty |
| `collapse` | 1 when a consumer reports the complex instead of the species. Only FOSC: its species are 99.6-99.99% genome ANI apart (GmG `bench/F1_fusariumid/README.md`) |
| `name_source` | `fusariumid`, `published_list` (FGSC) or `synonym_rule` (a Fusarium name for a Neocosmospora species) |
| `source_id` | a row of `catalog/labels/complex_sources.csv` (for `synonym_rule`, followed by the Neocosmospora name) |

Rules:

1. **FusariumID is the authority** for every complex except the FGSC (owner decision, GmG #294).
2. **The FGSC comes from a published list.** FusariumID files the FGSC inside the F. sambucinum species complex
   (FSAMSC) and its records do not say which species are FGSC. `catalog/labels/fgsc_species.csv` lists the 15 named
   FGSC species of Aoki et al. 2012 (JSM Mycotoxins 62:91-102), which follows Sarver et al. 2011. The 16th FGSC
   species of that paper is an informal *Fusarium* sp. (NRRL 34461) and has no name to match. Species described after
   2012 are not covered.
3. **Synonyms by rule.** Each species FusariumID files under a genus split from Fusarium (Neocosmospora, Albonectria,
   Bisifusarium, Cyanonectria, Luteonectria, Rectifusarium and others) also gets a Fusarium name: the epithet as it
   is, and with a neuter ending (-a to -um, -is to -e). Two of GmG's calls (*F. falciforme*, *F. floridanum*) were missed without the
   ending change (GmG #290). The rule is not checked against a nomenclature database; a name already held by a
   FusariumID species, or given by two species, is not added.

Names the table misses: 2026-12-29, GmG's reference index (release 2026.10.5) held about 25 species names in the
table's genera that the table does not name, for example *F. virguliforme*, *F. tucumaniae*, *F. brasiliense* and
*F. vanettenii*; FusariumID's download has no record under those names. GmG
`scripts/release_checks/complex_ani_check.py --index-meta` lists them. Adding them needs a curator.


Complexes outside *Fusarium* come from `catalog/labels/published_complexes.csv` (columns `species, complex, complex_code,
parent_code, collapse, source_id`; each source_id has a row in `complex_sources.csv`), merged last by the builder with
`name_source` `published_list`. First (2026-12-31): the *Rhizopus arrhizus* complex (RAC: *R. arrhizus*, *R. delemar*, *R. oryzae*;
Dolatabadi et al. 2014), annotation only.
## Next authorities

- **NCBI RefSeq Targeted Loci (ITS, LSU, SSU)** for genera with no expert database, *Aspergillus* first (owner,
  issue #33). ITS rarely separates *Aspergillus* species, so the expected grain is section or series, not species.
  UNMEASURED: the resolution of each locus per genus; measure it before importing any label.

## Changes

- 2026-11-09: first draft, with the assembly table and the FusariumID labels from GmG bench F1 as the first source.
- 2026-12-31: additive: `is_atypical` and `atypical_warnings` in `fungi_assemblies.csv.gz`; `suppressed_sources.csv`
  and `suppressed_assemblies.csv.gz` (GmG#303).

## Run-level curation (added 2026-11-19)

`curated_species` above is keyed by assembly and reaches a run only through a shared BioSample, so a run whose BioSample has no assembly
could not be corrected (found with SRR34066269, filed *Cryptococcus neoformans*, reads of *C. deneoformans*, PopSeq #52). `catalog/labels/run_curation.csv` holds
such corrections by hand: `run_accession, curated_species, curated_note, curator, date`. It is curator-only and **no import rewrites it**
(`popseq_labels_import.py` rebuilds `run_labels.csv.gz` from the assembly labels and does not touch this file). `popseq.effective_species`
takes a run's `run_curation` name first, then the assembly-level `curated_species`, then `label_species`, then the NCBI name. A correction here
makes a run-QC finding made for the old filed name stale (spec 008 rule 5). Every row's `curated_note` names its evidence.

