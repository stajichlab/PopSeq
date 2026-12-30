# catalog/labels — curated species labels (specification 009)

Species names for genome assemblies from a curated authority, beside the NCBI names. Nothing here replaces an NCBI
field. Read `specifications/009-curated-species-labels.md` for the columns and rules.

| file | grain |
|---|---|
| `sources.csv` | one row per label source: authority, release, method, call rule, refresh |
| `assembly_labels.csv.gz` | one row per assembly and source |
| `run_labels.csv.gz` | the same labels on every run whose BioSample is the assembly's |
| `species_complexes.csv` | one row per species name: its species complex, and whether a consumer reports the complex instead of the species (`collapse`) |
| `complex_sources.csv` | one row per source of `species_complexes.csv`: FusariumID release, the published FGSC list, the synonym rule |
| `fgsc_species.csv` | the published FGSC species list (input to `scripts/popseq_species_complexes.py`) |

Which name to use: `curated_species` when set, else `label_species`, else the NCBI species. A tie (`label_status`
`tie`) keeps every name, `;`-joined; `label_complex` names the complex they share.

`species_complexes.csv` is built by `scripts/popseq_species_complexes.py` from a FusariumID download and
`fgsc_species.csv`; spec 009, section "Species complexes", has the columns and rules. GmG reads it for its complex
calls (GmG issue #294).

`curated_species` and `curated_note` are for the curator and are never overwritten by an import. Everything else is
rewritten by `scripts/popseq_labels_import.py`.
