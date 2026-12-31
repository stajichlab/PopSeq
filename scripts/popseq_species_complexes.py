#!/usr/bin/env python3
"""Build catalog/labels/species_complexes.csv: species name -> species complex, for consumers (GmG) that report a
complex next to, or instead of, a species name.

Sources (catalog/labels/complex_sources.csv has one row each):
    fusariumid      the FusariumID sequence download (https://www.fusarium.org/page/ID): every species and the group
                    FusariumID files it under. A species filed under several groups keeps the group of most records.
    fgsc_published  catalog/labels/fgsc_species.csv: the F. graminearum species complex (FGSC). FusariumID files the
                    FGSC inside the F. sambucinum species complex (FSAMSC) and its records do not say which species are
                    FGSC, so FGSC membership comes from a published list. Those rows get complex FGSC, parent FSAMSC.
    synonym_rule    a Fusarium name for each species FusariumID files under a genus split from Fusarium (Neocosmospora,
                    Albonectria, Bisifusarium, Cyanonectria, Luteonectria, Rectifusarium, ...), because NCBI files many
                    of them under Fusarium. The epithet as it is, and with the Latin ending of a neuter genus
                    (-a -> -um, -is -> -e), e.g. Neocosmospora falciformis -> Fusarium falciformis and Fusarium
                    falciforme. Only names no FusariumID species already holds, and only when one species gives that
                    name.

    published       catalog/labels/published_complexes.csv: complexes outside Fusarium from a published source, one row per
                    name with its own source_id in complex_sources.csv (first: the Rhizopus arrhizus complex,
                    Dolatabadi et al. 2014). Merged last; a published row replaces a row of the same species.

collapse = 1 for the complexes in --collapse (default FOSC): their species are not separable from a genome sketch
(GmG bench F1 and GmG issue #294), so a consumer reports the complex instead of the species.

Input: the FusariumID download (`sequencesindatabase<DATE>.zip` or the FASTA inside it), or a records.tsv written by
GmG bench/F1_fusariumid/parse_fusariumid.py (columns species, complex, ...). Only the FASTA headers are read; the data
is parsed, never executed.

usage: popseq_species_complexes.py INPUT --release YYYY-MM-DD [--fgsc catalog/labels/fgsc_species.csv]
                                   [--published catalog/labels/published_complexes.csv]
                                   [--out catalog/labels/species_complexes.csv] [--collapse FOSC]
       popseq_species_complexes.py --published-only   (re-merge published_complexes.csv into the existing --out,
                                                        without the FusariumID download)
"""
from __future__ import annotations

import argparse
import collections
import csv
import html
import io
import os
import re
import sys
import zipfile

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
COLUMNS = ["species", "complex", "complex_code", "parent_code", "collapse", "name_source", "source_id"]
ABBR = re.compile(r"\(([A-Z][A-Za-z]*SC)\b")
JUNK = ("not assigned", "Art.", "Arts ")
TAG = re.compile(r"<[^>]+>")
AS_NAME = re.compile(r"\s*\(as '[^']*'\)")
SYNONYM = re.compile(r"now synonym of ([A-Z][a-z]+ [a-z-]+)")
FGSC_NAME = "Fusarium graminearum species complex (FGSC)"


def normalize_species(name: str) -> str:
    """`X (now synonym of Y)` -> Y; informal `sp.` taxa keep the whole name; otherwise the binomial."""
    name = " ".join(name.split())
    m = SYNONYM.search(name)
    if m:
        return m.group(1)
    w = AS_NAME.sub("", name).split()
    if len(w) >= 2 and w[1] == "sp.":
        return " ".join(w)
    return " ".join(w[:2])


def parse_header(h: str) -> dict | None:
    """`seq_id | strain | accession | species, complex, ... | locus (nN)` -> {species, complex}; None if malformed."""
    parts = h.split("|")
    if len(parts) < 5:
        return None
    fields = [html.unescape(TAG.sub("", f)).strip() for f in "|".join(parts[3:-1]).split(",")]
    return {"species": normalize_species(fields[0]), "complex": fields[1] if len(fields) > 1 else ""}


def read_records(path: str) -> list[dict]:
    """Rows with `species` and `complex` from a records.tsv, a FusariumID FASTA, or the zip holding the FASTA."""
    if path.endswith(".tsv"):
        with open(path, newline="") as fh:
            return list(csv.DictReader(fh, delimiter="\t"))
    if path.endswith(".zip"):
        with zipfile.ZipFile(path) as z:
            names = [n for n in z.namelist() if n.endswith((".fas", ".fasta"))]
            if not names:
                raise SystemExit(f"no .fas or .fasta file inside {path}")
            text = io.TextIOWrapper(z.open(names[0]), encoding="utf-8", errors="replace")
            lines = list(text)
    else:
        with open(path, encoding="utf-8", errors="replace") as fh:
            lines = list(fh)
    return [r for r in (parse_header(l[1:].rstrip("\r\n")) for l in lines if l.startswith(">")) if r]


def clean_complex(raw: str) -> tuple[str | None, str]:
    """`F. oxysporum species complex (FOSC)` -> (`Fusarium oxysporum species complex (FOSC)`, `FOSC`).
    Genera FusariumID lists as a group keep the genus; Neocosmospora gets code FSSC (formerly the F. solani complex);
    other genus groups use the genus as their code."""
    raw = raw.strip()
    if not raw or any(j in raw for j in JUNK):
        return None, ""
    head = re.sub(r"^F\. ", "Fusarium ", raw.split(" (")[0].strip())
    m = ABBR.search(raw)
    abbr = m.group(1) if m else ""
    if "species complex" in head and abbr:
        return f"{head} ({abbr})", abbr
    prev = re.search(r"previously (?:the |part of the )?F\. ([a-z-]+) species complex", raw)
    if prev and " " not in head:
        code = "FSSC" if prev.group(1) == "solani" else head
        return f"{head} (formerly Fusarium {prev.group(1)} species complex)", code
    return head, abbr or head


def neuter_forms(epithet: str) -> list[str]:
    """The epithet as it is, then with a neuter ending (Fusarium is neuter, Neocosmospora feminine)."""
    out = [epithet]
    if epithet.endswith("is"):
        out.append(epithet[:-2] + "e")
    elif epithet.endswith("a"):
        out.append(epithet[:-1] + "um")
    return out


def build(records: list[dict], fgsc: list[str], collapse: set[str], fid_source: str, fgsc_source: str) -> list[dict]:
    votes: dict[str, collections.Counter] = collections.defaultdict(collections.Counter)
    for r in records:
        name, code = clean_complex(r["complex"])
        sp = r["species"]
        # a group that is only the species' own genus says nothing beyond the genus call
        if name and name != sp.split()[0] and len(sp.split()) >= 2:
            votes[sp][(name, code)] += 1
    table: dict[str, dict] = {}
    for sp, c in votes.items():
        (name, code), _ = c.most_common(1)[0]
        table[sp] = {"species": sp, "complex": name, "complex_code": code, "parent_code": "",
                     "name_source": "fusariumid", "source_id": fid_source}
    for sp in fgsc:
        prev = table.get(sp)
        if prev and prev["complex_code"] not in ("FSAMSC", "FGSC"):
            print(f"warning: FGSC species {sp} is filed under {prev['complex_code']} in FusariumID; "
                  "the published list wins", file=sys.stderr)
        table[sp] = {"species": sp, "complex": FGSC_NAME, "complex_code": "FGSC", "parent_code": "FSAMSC",
                     "name_source": "published_list", "source_id": fgsc_source}
    aliases: dict[str, list[str]] = collections.defaultdict(list)
    for sp in table:
        g, ep = sp.split()[0], sp.split()[1]
        if g != "Fusarium" and ep != "sp." and table[sp]["name_source"] == "fusariumid":
            for form in neuter_forms(ep):
                aliases[f"Fusarium {form}"].append(sp)
    for alias, srcs in aliases.items():
        if alias in table or len(set(srcs)) != 1:
            continue
        table[alias] = {**table[srcs[0]], "species": alias, "name_source": "synonym_rule",
                        "source_id": f"synonym_rule ({srcs[0]})"}
    rows = sorted(table.values(), key=lambda r: r["species"])
    for r in rows:
        r["collapse"] = int(r["complex_code"] in collapse)
    return rows


def merge_published(rows: list[dict], published: list[dict]) -> list[dict]:
    """Replace or add the published rows (name_source published_list); rows of an earlier merge whose source_id is no
    longer in the published file are left alone only if they did not come from that file (published rows are keyed by
    source_id, so an earlier published row that was removed from the file is removed from the table)."""
    pub_sources = {r["source_id"] for r in published}
    keep = {r["species"]: r for r in rows
            if not (r.get("name_source") == "published_list" and r["source_id"] in pub_sources)}
    for p in published:
        keep[p["species"]] = {"species": p["species"], "complex": p["complex"], "complex_code": p["complex_code"],
                              "parent_code": p.get("parent_code", ""), "collapse": int(p.get("collapse") or 0),
                              "name_source": "published_list", "source_id": p["source_id"]}
    return sorted(keep.values(), key=lambda r: r["species"])


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("input", nargs="?", help="FusariumID zip or FASTA, or a parsed records.tsv")
    ap.add_argument("--release", help="FusariumID download date, YYYY-MM-DD")
    ap.add_argument("--published", default=os.path.join(HERE, "catalog", "labels", "published_complexes.csv"))
    ap.add_argument("--published-only", action="store_true", help="re-merge the published rows into the existing --out")
    ap.add_argument("--fgsc", default=os.path.join(HERE, "catalog", "labels", "fgsc_species.csv"))
    ap.add_argument("--out", default=os.path.join(HERE, "catalog", "labels", "species_complexes.csv"))
    ap.add_argument("--collapse", default="FOSC", help="comma-separated complex codes whose species are not named")
    a = ap.parse_args(argv)
    with open(a.published, newline="") as fh:
        published = list(csv.DictReader(fh))
    if a.published_only:
        with open(a.out, newline="") as fh:
            rows = merge_published(list(csv.DictReader(fh)), published)
        _write(a.out, rows)
        print(f"{len(rows)} names, {len(published)} published rows merged -> {a.out}", file=sys.stderr)
        return 0
    if not a.input or not a.release:
        ap.error("INPUT and --release are required unless --published-only")
    with open(a.fgsc, newline="") as fh:
        fgsc_rows = list(csv.DictReader(fh))
    fgsc_sources = {r["source_id"] for r in fgsc_rows}
    if len(fgsc_sources) != 1:
        raise SystemExit(f"{a.fgsc}: expected one source_id, found {sorted(fgsc_sources)}")
    rows = build(read_records(a.input), [r["species"] for r in fgsc_rows], set(a.collapse.split(",")),
                 f"fusariumid_{a.release}", fgsc_sources.pop())
    rows = merge_published(rows, published)
    _write(a.out, rows)
    by = collections.Counter(r["name_source"] for r in rows)
    print(f"{len(rows)} names ({dict(by)}), {sum(r['collapse'] for r in rows)} collapsed -> {a.out}", file=sys.stderr)
    return 0


def _write(path: str, rows: list[dict]) -> None:
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS, lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    sys.exit(main())
