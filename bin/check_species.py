#!/usr/bin/env python3
"""
Check one sample's species-ID result (sylph profile TSV) against the taxa the
sample is expected to be, and report the observed top hit.

What a sample *should* be comes from the samplesheet; this check exists to
catch sample swaps, contamination and mislabelled samples - not to decide what
the sample is.

Expected taxa (NCBI taxids), in order of precedence:
  1. the sample's own `expected_taxid` (--expected-taxid), source `sample`;
  2. otherwise every taxid listed for the sample's `project_id` in the
     --project-expected-taxids CSV (project_id,expected_taxid; one-to-many),
     source `project`;
  3. otherwise none: `not_checked`.

A hit is "within" an expected taxid if that taxid is the hit's `taxid`, its
`species_taxid`, or any of its ancestors (the manifest's `lineage_taxids`,
`;`-separated). So a family-level taxid such as 543 (Enterobacteriaceae)
accepts E. coli and K. pneumoniae, and a strain-level one (511145, E. coli
K-12) still matches its own genome. lookup_taxa.py fills in `lineage_taxids`
from NCBI's taxonomy; without it only exact matches are possible. An expected
taxid's merged taxids count as the same taxon. sylph's output carries no
taxonomy, so the manifest is required whenever there are expected taxa.

Verdicts:
  match        - the hits within an expected taxid have at least
                 --sylph-min-expected-pct of the reads that all of the hits
                 have
  mixed        - they have less, but the top hit is one of them: the right
                 species, with too much of something else (not used for `metagenomic`)
  mismatch     - they have less, and the top hit isn't one of them
  unresolved   - not a match, and the top hit's accession (for `metagenomic`: no matching hit,
                 and at least one hit's accession) isn't in the manifest, so
                 there's no taxonomy to compare against
  no_hit       - sylph reported nothing above its own thresholds
  not_checked  - no expected taxa; the top hit is still reported

Hits are ranked by sylph's Sequence_abundance (share of reads), which, unlike
Taxonomic_abundance, doesn't favour tiny genomes when several databases (e.g.
bacterial and viral) are profiled together. With sylph's --estimate-unknown
(on in this pipeline) Sequence_abundance is a share of ALL reads, so the hits
can sum to less than 100%; `sylph_classified_pct` is that sum. The verdict goes by
the share of that sum (sylph_expected_pct), as kraken2's does by the classified reads.

Optionally the sample's kraken2 reports (one per kraken2 database, from
--kraken2-report) are checked against the same expected taxa. A kraken2 report
lists every taxon's NCBI taxid with the reads in its whole branch ("clade"), so
an expected taxid at any rank is a direct lookup - no manifest needed. Per
report, with E = clade reads of the expected taxa (nested ones counted once),
as estimated by Bracken where it can be (see below), else as kraken2 counted:
  not_checked    - no expected taxa
  no_hit         - no reads classified
  low_classified - fewer than --kraken2-min-classified-pct of all reads were
                   classified, so a match/mismatch call isn't made
  match          - E is at least --kraken2-min-expected-pct of the CLASSIFIED
                   reads, and > 0
  mixed          - otherwise, if the most abundant species is an expected one (within
                   an expected taxon, or the species of an expected strain). Without
                   Bracken this can also be a pure sample, whose reads kraken2 could
                   only place at the genus or above (not used for `metagenomic`)
  mismatch       - otherwise
With several databases the best verdict wins (match > mixed > mismatch > low_classified
> no_hit > not_checked): a viral sample is expected to be unclassified in a
bacterial database. The kraken2 values reported come from the database that
decided it. Expected taxids must exist in the database's taxonomy (its build
date): a taxid NCBI introduced later - or a species since renamed - isn't there.

kraken2 leaves reads that several species share at the genus or above, so its own
count for a species can be far too low. Where there is a Bracken report
(--bracken-report) for the same database, E comes from that instead. Not when an
expected taxid is below species, where Bracken stops, or when Bracken had too few
reads to estimate from. bracken_expected_pct is NA in those cases and the verdict
used kraken2_expected_pct. The classified share is always kraken2's.

The minimums come from the QC rules (see bin/qc_rules.py), and depend on the sample.
Without one, any amount is enough. They are reported too (sylph_min_expected_pct,
kraken2_min_expected_pct, kraken2_min_classified_pct; NA if there isn't one), so a
verdict can be explained later.

The sample's own verdict is the one of the tool that --species-id-method names,
in species_verdict, with that tool's top species and its share of ALL reads
(species_top_name, species_top_pct), so both mean the same whichever tool it was:
  sylph    sylph's verdict and top species
  kraken2  kraken2's verdict; the top species is Bracken's where there is a Bracken
           report, else kraken2's. NA without a kraken2 report.
  none     not_checked; the top species is sylph's
There is no falling back to the other tool.

Species groups (--species-groups): taxa that sylph (and kraken2) cannot reliably
tell apart - E. coli and Shigella being the usual example, genomically one
species - are listed together (group_name, taxid, and treated_as_taxid_for_qc,
the species whose rules speccheck and BUSCO use for all of the group). A member
stands for everything within it, by NCBI's taxonomy (--taxa, from lookup_taxa.py).
Within one sample:
  - hits in the same group are POOLED into one: their abundances are summed and
    the pool competes with the other hits as one species. The reported species
    (accession, species_name, ani) is the pool's best hit; abundances are the
    pool's. A 50.8% Shigella flexneri + 49.2% E. coli split is one 100% pool,
    not a mixed sample;
  - a pool matches an expected taxid if any of its hits does, or if the expected
    taxid is itself in the pool's group (expected E. coli, found Shigella:
    match);
  - kraken2's expected taxa are widened the same way.
The group of the top species (by the tool that decides) and its canonical species
name are reported, and the size of sylph's pool. Only list taxa you are happy to
treat as interchangeable here: a group also means a swap between its members is
not caught.
--pooled-profile-out writes the sylph profile with each pool as ONE row (the
best hit's row, abundances summed, Contig_name naming the canonical species), for
speccheck: its Sylph criteria require exactly one genome and a species name.

Prints a header line (OUTPUT_FIELDS, the column names and their order) and one
tab-separated row. What each column means is in docs/output.md; every consumer
reads the columns by name.
"""

import argparse
import csv
import os
import re
import sys

NA = "NA"

# The output's columns, in order. The file has this header, and every consumer
# reads it by name, so adding a column at the end (or anywhere) breaks nobody.
OUTPUT_FIELDS = [
    "sample",
    "platform",
    "sylph_verdict",
    "expected_taxids",
    "sylph_top_accession",
    "sylph_top_species_taxid",
    "sylph_top_species_name",
    "sylph_top_adjusted_ani_pct",
    "sylph_top_taxonomic_abundance_pct",
    "sylph_n_hits",
    "expected_taxids_source",
    "sylph_matched_taxid",
    "sylph_top_sequence_abundance_pct",
    "sylph_dbs",
    "sylph_classified_pct",
    "kraken2_verdict",
    "kraken2_matched_taxid",
    "kraken2_expected_pct",
    "kraken2_classified_pct",
    "kraken2_top_taxon",
    "kraken2_top_pct",
    "kraken2_dbs",
    "kraken2_best_db",
    "bracken_expected_pct",
    "bracken_top_species",
    "bracken_top_pct",
    "species_group",
    "species_group_canonical_name",
    "species_group_n_hits",
    "species_id_method",
    "species_verdict",
    "species_top_name",
    "species_top_pct",
    "species_top_canonical_name",
    "species_top_taxid",
    "species_top_canonical_taxid",
    "expected_taxa_names",
    "kraken2_min_expected_pct",
    "kraken2_min_classified_pct",
    "sylph_expected_pct",
    "sylph_min_expected_pct",
]


def load_manifest(path):
    if not path:
        return {}
    with open(path) as fh:
        return {row["accession"]: row for row in csv.DictReader(fh)}


ASSEMBLY_ACCESSION = re.compile(r"GC[AF]_\d+\.\d+")


def accession_from_path(path):
    """Genome file name -> NCBI assembly accession. Handles plain names
    (GCF_000005845.2.fasta) as well as NCBI/GTDB-style ones
    (GCF_011064845.1_genomic.fna.gz, GCF_000005845.2_ASM584v2_genomic.fna.gz).
    Falls back to the extension-stripped file name if there's no accession in it."""
    name = os.path.basename(path)
    match = ASSEMBLY_ACCESSION.search(name)
    if match:
        return match.group(0)
    for suffix in (".gz", ".fasta", ".fna", ".fa"):
        name = name.removesuffix(suffix)
    return name


class Taxa:
    """What NCBI's taxonomy says about the expected taxa and the groups' members: the
    table that lookup_taxa.py makes. Taxa that aren't in it only stand for themselves."""

    def __init__(self, path=None):
        self.rows = {}
        if path:
            with open(path) as fh:
                self.rows = {row["taxid"]: row for row in csv.DictReader(fh, delimiter="\t")}

    def ids(self, taxid):
        """All of a taxon's taxids: databases may still have one that was merged into another."""
        row = self.rows.get(taxid)
        if not row:
            return {taxid}
        return {taxid, row["current_taxid"]} | {t for t in row["merged_taxids"].split(";") if t != NA}

    def within(self, taxid):
        """The taxids of a taxon and its ancestors."""
        row = self.rows.get(taxid)
        return self.ids(taxid) | (set(row["lineage_taxids"].split(";")) if row else set())

    def name(self, taxid):
        """Its name, or else its taxid"""
        name = self.rows.get(taxid, {}).get("name", NA)
        return taxid if name == NA else name


def load_groups(path, taxa):
    """--species-groups CSV -> [{name, members, species_name, species_taxid}]. members are
    taxids, and the species is treated_as_taxid_for_qc. lookup_taxa.py checks the file."""
    if not path:
        return []
    groups = {}
    with open(path) as fh:
        for row in csv.DictReader(fh):
            name = row["group_name"].strip()
            group = groups.setdefault(name, {"name": name, "members": set(), "species_name": taxa.name(row["treated_as_taxid_for_qc"].strip()), "species_taxid": row["treated_as_taxid_for_qc"].strip()})
            group["members"] |= taxa.ids(row["taxid"].strip())
    return list(groups.values())


def group_for(taxa, groups):
    """The first group any of the taxa belongs to, else None."""
    return next((g for g in groups if g["members"] & taxa), None)


def load_hits(path, manifest, groups=()):
    with open(path) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    hits = []
    for row in rows:
        accession = accession_from_path(row["Genome_file"])
        entry = manifest.get(accession, {})
        hits.append(
            {
                "accession": accession,
                "species_taxid": entry.get("species_taxid", NA),
                "taxid": entry.get("taxid", NA),
                "species_name": entry.get("species_name", NA),
                "organism": entry.get("organism", NA),
                "lineage": {t for t in (entry.get("lineage_taxids") or "").split(";") if t},
                "adjusted_ani": row["Adjusted_ANI"],
                "taxonomic_abundance": float(row["Taxonomic_abundance"]),
                "sequence_abundance": float(row["Sequence_abundance"]),
                "row": row,
            }
        )
        hits[-1]["group"] = group_for(hit_taxa(hits[-1]), groups)
    # Rank by sequence abundance (the share of reads), not taxonomic abundance
    # (genome copies, which weights by genome size): with viral and bacterial
    # databases together, a tiny viral genome with a few reads can out-rank a
    # bacterium holding most of the reads on taxonomic abundance.
    hits.sort(key=lambda h: (h["sequence_abundance"], h["taxonomic_abundance"]), reverse=True)
    return hits


def is_resolved(hit):
    return hit["species_taxid"] != NA or hit["taxid"] != NA


def hit_taxa(hit):
    """The hit's taxid, species taxid and every ancestor taxid."""
    return {t for t in (hit["taxid"], hit["species_taxid"]) if t != NA} | hit["lineage"]


def matched_taxid(hit, expected, taxa):
    """The first expected taxid the hit is within, or None."""
    found = hit_taxa(hit)
    return next((t for t in expected if taxa.ids(t) & found), None)


def pool_hits(hits):
    """Rank the hits as species: hits in the same group become one entry, with
    their abundances summed (`hits` are already ranked by abundance, so an
    entry's first hit is its best). Ungrouped hits are an entry each."""
    entries, by_group = [], {}
    for h in hits:
        g = h["group"]
        if g and g["name"] in by_group:
            by_group[g["name"]]["hits"].append(h)
            continue
        entry = {"group": g, "hits": [h]}
        entries.append(entry)
        if g:
            by_group[g["name"]] = entry
    for e in entries:
        e["top"] = e["hits"][0]
        e["sequence_abundance"] = sum(h["sequence_abundance"] for h in e["hits"])
        e["taxonomic_abundance"] = sum(h["taxonomic_abundance"] for h in e["hits"])
    entries.sort(key=lambda e: (e["sequence_abundance"], e["taxonomic_abundance"]), reverse=True)
    return entries


def entry_matched_taxid(entry, expected, taxa):
    """The expected taxid the entry is within: any of its hits is, or an expected
    taxid is in the entry's group. None if neither."""
    for h in entry["hits"]:
        m = matched_taxid(h, expected, taxa)
        if m:
            return m
    group = entry["group"]
    if group:
        return next((t for t in expected if taxa.within(t) & group["members"]), None)
    return None


def expand_expected(expected, groups, taxa):
    """The expected taxa's taxids, plus every member of any group one of them is in
    (for kraken2, whose clade counts are per taxon)."""
    wide = list(expected)
    for t in expected:
        for more in [taxa.ids(t)] + [g["members"] for g in groups if g["members"] & taxa.within(t)]:
            wide += sorted(more - set(wide))
    return wide


def sylph_expected_pct(entries, expected, taxa):
    """The expected taxa's share of the reads that sylph assigned to any genome, in
    percent. None if there are no expected taxa, or no hits."""
    total = sum(e["sequence_abundance"] for e in entries)
    if not expected or not total:
        return None
    return 100.0 * sum(e["sequence_abundance"] for e in entries if entry_matched_taxid(e, expected, taxa)) / total


def verdict_for(entries, expected, sample_type, min_expected, taxa):
    """(verdict, matched expected taxid or None), from the pooled entries."""
    if not entries:
        return "no_hit", None
    if not expected:
        return "not_checked", None
    enough = (sylph_expected_pct(entries, expected, taxa) or 0) >= (min_expected or 0)
    if sample_type == "metagenomic":
        for e in entries:
            m = entry_matched_taxid(e, expected, taxa)
            if m:
                return ("match", m) if enough else ("mismatch", None)
        return ("unresolved" if any(not is_resolved(e["top"]) for e in entries) else "mismatch"), None
    top = entries[0]
    # The most abundant entry that is within an expected taxon
    m = next((m for m in (entry_matched_taxid(e, expected, taxa) for e in entries) if m), None)
    if m and enough:
        return "match", m
    if not is_resolved(top["top"]):
        return "unresolved", None
    return ("mixed", m) if entry_matched_taxid(top, expected, taxa) else ("mismatch", None)


def write_pooled_profile(path, header, entries):
    """The sylph profile with each pool as one row: the best hit's row, with the
    pool's abundances and a Contig_name with the species that its group is treated as. Ungrouped hits are unchanged."""
    import io
    out = io.StringIO()
    writer = csv.DictWriter(out, fieldnames=header, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    for e in entries:
        row = dict(e["top"]["row"])
        group = e["group"]
        if group:
            names = sorted({h["species_name"] for h in e["hits"] if h["species_name"] != NA} | {group["species_name"]})
            first = (row.get("Contig_name") or "").split(" ")[0]
            row["Contig_name"] = f"{first} {group['species_name']} [{group['name']} pooled: {'; '.join(names)}]".strip()
        if len(e["hits"]) > 1:
            row["Sequence_abundance"] = f"{min(100.0, round(e['sequence_abundance'], 6)):.6g}"
            row["Taxonomic_abundance"] = f"{min(100.0, round(e['taxonomic_abundance'], 6)):.6g}"
        writer.writerow(row)
    with open(path, "w") as fh:
        fh.write(out.getvalue())


def load_project_taxids(path, project_id):
    """Expected taxids listed for project_id (project_id,expected_taxid CSV)."""
    if not path or not project_id:
        return []
    taxids = []
    with open(path) as fh:
        for row in csv.DictReader(fh):
            if row.get("project_id", "").strip() == project_id:
                taxid = row.get("expected_taxid", "").strip()
                if taxid and taxid not in taxids:
                    taxids.append(taxid)
    return taxids


KRAKEN2_REPORT_SUFFIX = ".kraken2.report.txt"
BRACKEN_REPORT_SUFFIX = ".bracken.report.txt"
# best first, for choosing among several databases' verdicts
KRAKEN2_VERDICT_ORDER = ["match", "mixed", "mismatch", "low_classified", "no_hit", "not_checked"]


def parse_kraken2_report(path):
    """A kraken2 report -> {total, classified, entries}. Entries are in report
    order: taxid, rank, name, clade (reads in the taxon's whole branch) and
    parent (index of the enclosing taxon, from the name indentation).
    Columns, from the right: rank code, taxid, indented name."""
    entries, stack, unclassified = [], [], 0
    with open(path) as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 6:
                continue
            clade, rank, taxid, raw = int(parts[1]), parts[-3], parts[-2], parts[-1]
            if taxid == "0":
                unclassified = clade
                continue
            depth = (len(raw) - len(raw.lstrip(" "))) // 2
            while stack and stack[-1][0] >= depth:
                stack.pop()
            entries.append({"taxid": taxid, "rank": rank, "name": raw.strip(), "clade": clade, "parent": stack[-1][1] if stack else None})
            stack.append((depth, len(entries) - 1))
    root = next((e for e in entries if e["taxid"] == "1"), None)
    classified = root["clade"] if root else 0
    return {"total": classified + unclassified, "classified": classified, "entries": entries}


def expected_clade_reads(report, expected):
    """(reads in the expected taxa's branches, expected taxid with the most
    reads). Where one expected taxid is inside another's branch it's counted once."""
    entries = report["entries"]
    present = {e["taxid"]: i for i, e in enumerate(entries) if e["taxid"] in expected}
    reads, best = 0, None
    for taxid, i in present.items():
        parent, nested = entries[i]["parent"], False
        while parent is not None:
            if entries[parent]["taxid"] in present:
                nested = True
                break
            parent = entries[parent]["parent"]
        if not nested:
            reads += entries[i]["clade"]
        if best is None or entries[i]["clade"] > entries[present[best]]["clade"]:
            best = taxid
    return reads, best


def bracken_can_count(kraken2_report, expected):
    """Whether Bracken's report covers all the expected taxa: it stops at species,
    so not one below that which kraken2 found, unless its species is expected too."""
    entries = kraken2_report["entries"]
    for e in entries:
        if e["taxid"] in expected and re.fullmatch(r"S\d+", e["rank"]):
            parent = e["parent"]
            while parent is not None and not (entries[parent]["taxid"] in expected and not re.fullmatch(r"S\d+", entries[parent]["rank"])):
                parent = entries[parent]["parent"]
            if parent is None:
                return False
    return True


def top_pool(report, groups):
    """The most abundant species in a kraken2 or Bracken report, with species in the
    same group pooled as for sylph: its group (or None), entries, and all of the taxids
    that they're within, including their own. None if there are no species."""
    pools = {}
    for entry in report["entries"]:
        if entry["rank"] != "S" or not entry["clade"]:
            continue
        taxa, parent = {entry["taxid"]}, entry["parent"]
        while parent is not None:
            taxa.add(report["entries"][parent]["taxid"])
            parent = report["entries"][parent]["parent"]
        group = group_for(taxa, groups)
        pool = pools.setdefault(group["name"] if group else ("species", entry["taxid"]), {"group": group, "entries": [], "taxa": set()})
        pool["entries"].append(entry)
        pool["taxa"] |= taxa
    if not pools:
        return None
    return max(pools.values(), key=lambda p: sum(e["clade"] for e in p["entries"]))


def top_is_expected(report, expected, groups):
    """Whether the most abundant species is within an expected taxon, or is the species
    of an expected strain."""
    pool = top_pool(report, groups)
    if not pool:
        return False
    if pool["taxa"] & set(expected):
        return True
    species = {e["taxid"] for e in pool["entries"]}
    for entry in report["entries"]:
        parent = entry["parent"] if entry["taxid"] in expected else None
        while parent is not None:
            if report["entries"][parent]["taxid"] in species:
                return True
            parent = report["entries"][parent]["parent"]
    return False


def top_species(report, total, groups):
    """The most abundant species in a kraken2 or Bracken report (see top_pool): (name of
    the pool's best species, the pool's share of `total` reads in percent, its group or
    None, its taxid). None if there are no species."""
    top = top_pool(report, groups)
    if not top:
        return None
    best = max(top["entries"], key=lambda e: e["clade"])
    return best["name"], 100.0 * sum(e["clade"] for e in top["entries"]) / total, top["group"], best["taxid"]


def evaluate_kraken2(report, bracken, expected, sample_type, min_expected=None, min_classified=None, groups=()):
    """The verdict on one database's result. bracken: Bracken's report for it, or
    None; the expected taxa's share is taken from there if it can be."""
    total, classified = report["total"], report["classified"]
    classified_pct = 100.0 * classified / total if total else 0.0
    species = [e for e in report["entries"] if e["rank"] == "S"]
    top = max(species, key=lambda e: e["clade"]) if species else None
    result = {
        "classified_pct": classified_pct,
        "expected_pct": None,
        "matched": None,
        "top_taxon": top["name"] if top else NA,
        "top_pct": 100.0 * top["clade"] / classified if top and classified else None,
        "bracken_expected_pct": None,
        "bracken_top_species": NA,
        "bracken_top_pct": None,
        "top_species": top_species(report, total, groups),
    }
    bracken_species = [e for e in bracken["entries"] if e["rank"] == "S"] if bracken else []
    if bracken_species:
        result["top_species"] = top_species(bracken, total, groups)
        bracken_top = max(bracken_species, key=lambda e: e["clade"])
        result["bracken_top_species"] = bracken_top["name"]
        result["bracken_top_pct"] = 100.0 * bracken_top["clade"] / bracken["classified"]
    if not expected:
        result["verdict"] = "not_checked"
        return result
    if not classified:
        result["verdict"] = "no_hit"
        return result
    reads, best = expected_clade_reads(report, expected)
    expected_pct, counted = 100.0 * reads / classified, report
    result["expected_pct"] = expected_pct
    if bracken_species and bracken_can_count(report, expected):
        reads, best = expected_clade_reads(bracken, expected)
        expected_pct, counted = 100.0 * reads / bracken["classified"], bracken
        result["bracken_expected_pct"] = expected_pct
    result["verdict_pct"] = expected_pct
    result["matched"] = best if reads else None
    if classified_pct < (min_classified or 0):
        result["verdict"] = "low_classified"
    elif reads and expected_pct >= (min_expected or 0):
        result["verdict"] = "match"
    elif sample_type == "metagenomic":
        result["verdict"] = "mismatch"
    else:
        result["verdict"] = "mixed" if top_is_expected(counted, expected, groups) else "mismatch"
    return result


def kraken2_db_name(path, sample):
    """Database name from <sample>.<database>.kraken2.report.txt."""
    name = os.path.basename(path).removesuffix(KRAKEN2_REPORT_SUFFIX)
    return name.removeprefix(sample + ".")


def check_kraken2(paths, bracken_paths, sample, expected, sample_type, min_expected=None, min_classified=None, groups=()):
    """Evaluate each database's report; the best verdict decides the values reported.
    Returns the kraken2_* and bracken_* output fields (NA when there are no reports),
    and the top species (see top_species; None if there isn't one)."""
    if not paths:
        return [NA] * 11, None
    bracken_reports = {os.path.basename(p): p for p in bracken_paths}
    results = []
    for path in paths:
        db = kraken2_db_name(path, sample)
        bracken_path = bracken_reports.get(f"{sample}.{db}{BRACKEN_REPORT_SUFFIX}")
        bracken = parse_kraken2_report(bracken_path) if bracken_path else None
        r = evaluate_kraken2(parse_kraken2_report(path), bracken, expected, sample_type, min_expected, min_classified, groups)
        r["db"] = db
        results.append(r)
    best = min(results, key=lambda r: (KRAKEN2_VERDICT_ORDER.index(r["verdict"]), -(r.get("verdict_pct") or 0), -r["classified_pct"]))

    def fmt(value):
        return NA if value is None else f"{value:.4g}"

    return [
        best["verdict"],
        best["matched"] or NA,
        fmt(best["expected_pct"]),
        fmt(best["classified_pct"]),
        best["top_taxon"],
        fmt(best["top_pct"]),
        ";".join(r["db"] for r in results),
        best["db"],
        fmt(best["bracken_expected_pct"]),
        best["bracken_top_species"],
        fmt(best["bracken_top_pct"]),
    ], best["top_species"]


def minimum(value):
    return NA if value is None else f"{value:g}"


def kraken2_minimums(args):
    """The minimums that kraken2's verdict was subject to, for the output (NA if none were)."""
    if not args.kraken2_report:
        return [NA, NA]
    return [minimum(args.kraken2_min_expected_pct), minimum(args.kraken2_min_classified_pct)]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--platform", required=True)
    ap.add_argument("--sample-type", required=True)
    ap.add_argument("--species-id-method", choices=["sylph", "kraken2", "none"], default="sylph", help="the tool whose verdict is the sample's species_verdict")
    ap.add_argument("--expected-taxid", default="", help="the sample's own expected taxid (samplesheet); takes precedence over the project's")
    ap.add_argument("--project-id", default="", help="the sample's project_id")
    ap.add_argument("--sylph-dbs", default="", help="names of the sylph databases the sample was profiled against (recorded in the output)")
    ap.add_argument("--project-expected-taxids", default=None, help="CSV of project_id,expected_taxid (one-to-many)")
    ap.add_argument("--kraken2-report", action="append", default=[], help="a kraken2 report for this sample (repeat for several databases): <sample>.<database>.kraken2.report.txt")
    ap.add_argument("--bracken-report", action="append", default=[], help="a Bracken report for this sample (repeat for several databases): <sample>.<database>.bracken.report.txt")
    ap.add_argument("--sylph-min-expected-pct", type=float, help="match needs at least this %% of the reads that sylph identified in the expected taxa (default: any)")
    ap.add_argument("--kraken2-min-expected-pct", type=float, help="match needs at least this %% of the classified reads in the expected taxa (default: any)")
    ap.add_argument("--kraken2-min-classified-pct", type=float, help="below this %% of all reads classified, no match/mixed/mismatch call is made (low_classified; default: always make one)")
    ap.add_argument("--manifest", default=None, help="species_db manifest.csv (accession -> taxid/species_taxid/species_name); required with --expected-taxid")
    ap.add_argument("--species-groups", default=None, help="CSV of group_name,taxid,taxon_name,treated_as_taxid_for_qc: taxa to pool and treat as one species (E. coli / Shigella)")
    ap.add_argument("--taxa", default=None, help="what the NCBI taxonomy says about the expected taxa and the groups' members, from lookup_taxa.py")
    ap.add_argument("--pooled-profile-out", default=None, help="write the sylph profile with each pool of hits as one row (for speccheck)")
    ap.add_argument("profile", help="sylph profile TSV for this sample")
    args = ap.parse_args()

    sample_taxid = args.expected_taxid.strip()
    if sample_taxid:
        expected, source = [sample_taxid], "sample"
    else:
        expected = load_project_taxids(args.project_expected_taxids, args.project_id.strip())
        source = "project" if expected else NA
    bad = [t for t in expected if not t.isdigit()]
    if bad:
        ap.error(f"expected taxids must be NCBI taxids (digits only), got {bad!r}")
    if expected and not args.manifest:
        ap.error("--manifest is required when there are expected taxids: sylph's output has no taxonomy to compare against")

    if args.species_groups and not args.taxa:
        ap.error("--taxa is required with --species-groups")
    taxa = Taxa(args.taxa)
    groups = load_groups(args.species_groups, taxa)
    manifest = load_manifest(args.manifest)
    hits = load_hits(args.profile, manifest, groups)
    entries = pool_hits(hits)
    verdict, matched = verdict_for(entries, expected, args.sample_type, args.sylph_min_expected_pct, taxa)

    if args.pooled_profile_out:
        with open(args.profile) as fh:
            header = csv.DictReader(fh, delimiter="\t").fieldnames or []
        write_pooled_profile(args.pooled_profile_out, header, entries)

    top_entry = entries[0] if entries else None
    top = top_entry["top"] if top_entry else None

    kraken2_fields, kraken2_top = check_kraken2(
        args.kraken2_report, args.bracken_report, args.sample, expand_expected(expected, groups, taxa), args.sample_type,
        args.kraken2_min_expected_pct, args.kraken2_min_classified_pct, groups,
    )
    if args.species_id_method == "kraken2":
        species_verdict, species_top = kraken2_fields[0], kraken2_top
    else:
        species_verdict = "not_checked" if args.species_id_method == "none" else verdict
        species_top = (top["species_name"], top_entry["sequence_abundance"], top_entry["group"], top["species_taxid"]) if top else None
    top_name, top_pct, group, top_taxid = species_top or (NA, None, None, NA)

    expected_pct = sylph_expected_pct(entries, expected, taxa)
    fields = [
        args.sample,
        args.platform,
        verdict,
        ";".join(expected) or NA,
        top["accession"] if top else NA,
        top["species_taxid"] if top else NA,
        top["species_name"] if top else NA,
        top["adjusted_ani"] if top else NA,
        f"{top_entry['taxonomic_abundance']:.4g}" if top else NA,
        str(len(hits)),
        source,
        matched or NA,
        f"{top_entry['sequence_abundance']:.4g}" if top else NA,
        args.sylph_dbs or NA,
        f"{sum(h['sequence_abundance'] for h in hits):.4g}",
    ] + kraken2_fields + [
        group["name"] if group else NA,
        group["species_name"] if group else NA,
        str(len(top_entry["hits"])) if top_entry else "0",
        args.species_id_method,
        species_verdict,
        top_name,
        NA if top_pct is None else f"{top_pct:.4g}",
        group["species_name"] if group else NA,
        top_taxid,
        group["species_taxid"] if group else NA,
        ";".join(taxa.name(t) for t in expected) or NA,
    ] + kraken2_minimums(args) + [
        NA if expected_pct is None else f"{expected_pct:.4g}",
        minimum(args.sylph_min_expected_pct),
    ]
    if len(fields) != len(OUTPUT_FIELDS):
        sys.exit(f"internal error: {len(fields)} values for {len(OUTPUT_FIELDS)} output columns")
    print("\t".join(OUTPUT_FIELDS))
    print("\t".join(fields))


if __name__ == "__main__":
    sys.exit(main())
