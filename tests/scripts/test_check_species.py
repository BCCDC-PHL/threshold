"""Tests for bin/check_species.py: which tool decides the sample's verdict.
Run with: python3 -m unittest discover tests/scripts"""

import csv
import io
import os
import subprocess
import sys
import tempfile
import unittest

REPO = os.path.join(os.path.dirname(__file__), "..", "..")
SCRIPT = os.path.join(REPO, "bin", "check_species.py")
LOOKUP = os.path.join(REPO, "bin", "lookup_taxa.py")
GROUPS = os.path.join(REPO, "assets", "species_groups.csv")
SYLPH_HEADER = "Sample_file\tGenome_file\tTaxonomic_abundance\tSequence_abundance\tAdjusted_ANI\tContig_name\n"
SYLPH_AVIUM = SYLPH_HEADER + "s\tGCF_000000001.1.fasta\t100\t88.5\t99.1\tNC_1\n"
MANIFEST = "accession,taxid,species_taxid,species_name,lineage_taxids\nGCF_000000001.1,1764,1764,Mycobacterium avium,2;1762;1763\n"


def report(unclassified, *taxa):
    """A kraken2-style report. taxa: (depth, clade reads, rank, taxid, name)."""
    total = unclassified + taxa[0][1]
    rows = [(0, unclassified, "U", 0, "unclassified"), *taxa]
    return "".join(f"{100 * n / total:.2f}\t{n}\t0\t{rank}\t{taxid}\t{'  ' * depth}{name}\n" for depth, n, rank, taxid, name in rows)


KRAKEN2 = report(200, (0, 800, "R", 1, "root"), (1, 780, "F", 1762, "Mycobacteriaceae"), (2, 500, "S", 1764, "Mycobacterium avium"),
                 (1, 20, "S", 43675, "Rothia mucilaginosa"))
BRACKEN = report(200, (0, 800, "R", 1, "root"), (1, 780, "F", 1762, "Mycobacteriaceae"), (2, 780, "S", 1764, "Mycobacterium avium"),
                 (1, 20, "S", 43675, "Rothia mucilaginosa"))

RESULT = ("species_id_method", "species_verdict", "species_top_name", "species_top_pct")


def default_minimums(sample_type):
    """The options for the pipeline's default QC rules"""
    command = [os.path.join(REPO, "bin", "qc_rules.py"), "species-check", "--platform", "illumina", "--sample-type", sample_type, os.path.join(REPO, "assets", "qc_rules.csv")]
    return subprocess.run([sys.executable, *command], capture_output=True, text=True, check=True).stdout.split()


class TestSpeciesIdMethod(unittest.TestCase):
    def check(self, method, sylph=SYLPH_HEADER, kraken2=KRAKEN2, bracken=None, expected="1762", groups=False, columns=RESULT, sample_type="amplicon_targeted", extra_manifest="", options=(), taxonomy=True):
        with tempfile.TemporaryDirectory() as d:
            def write(name, text):
                path = os.path.join(d, name)
                with open(path, "w") as f:
                    f.write(text)
                return path
            command = [sys.executable, SCRIPT, "--sample", "S1", "--platform", "illumina", "--sample-type", sample_type,
                       "--manifest", write("manifest.csv", MANIFEST + extra_manifest), *default_minimums(sample_type), *options]
            if method:
                command += ["--species-id-method", method]
            if expected:
                command += ["--expected-taxid", expected]
            if kraken2:
                command += ["--kraken2-report", write("S1.db.kraken2.report.txt", kraken2)]
            if bracken:
                command += ["--bracken-report", write("S1.db.bracken.report.txt", bracken)]
            if groups:
                command += ["--species-groups", GROUPS]
            if taxonomy:
                taxa = os.path.join(d, "taxa.tsv")
                subprocess.run([sys.executable, LOOKUP, "--taxdump", os.path.join(REPO, "tests", "data", "taxdump"), "--species-groups", GROUPS, "--taxa-out", taxa,
                                "--expected-taxids", *([expected] if expected else [])], check=True)
                command += ["--taxa", taxa]
            out = subprocess.run(command + [write("profile.tsv", sylph)], capture_output=True, text=True, check=True).stdout
        row = next(csv.DictReader(io.StringIO(out), delimiter="\t"))
        return tuple(row[c] for c in columns)

    def test_kraken2_decides_when_sylph_finds_nothing(self):
        self.assertEqual(self.check("kraken2"), ("kraken2", "match", "Mycobacterium avium", "50"))

    def test_kraken2_top_species_is_brackens_and_a_share_of_all_reads(self):
        self.assertEqual(self.check("kraken2", bracken=BRACKEN), ("kraken2", "match", "Mycobacterium avium", "78"))

    def test_sylph_is_the_default_and_does_not_fall_back(self):
        self.assertEqual(self.check(None), ("sylph", "no_hit", "NA", "NA"))
        self.assertEqual(self.check("sylph", sylph=SYLPH_AVIUM), ("sylph", "match", "Mycobacterium avium", "88.5"))

    def test_kraken2_does_not_fall_back(self):
        self.assertEqual(self.check("kraken2", sylph=SYLPH_AVIUM, kraken2=None), ("kraken2", "NA", "NA", "NA"))

    def test_kraken2_mismatch_is_reported_though_sylph_matches(self):
        kraken2 = report(0, (0, 100, "R", 1, "root"), (1, 100, "S", 57704, "Tsukamurella tyrosinosolvens"))
        self.assertEqual(self.check("kraken2", sylph=SYLPH_AVIUM, kraken2=kraken2), ("kraken2", "mismatch", "Tsukamurella tyrosinosolvens", "100"))

    def test_nothing_classified(self):
        kraken2 = "100.00\t10\t10\tU\t0\tunclassified\n"
        self.assertEqual(self.check("kraken2", kraken2=kraken2), ("kraken2", "no_hit", "NA", "NA"))

    def test_expected_taxa_names(self):
        def names(**kwargs):
            return self.check("kraken2", columns=("expected_taxa_names",), **kwargs)[0]
        self.assertEqual(names(), "Mycobacteriaceae")
        self.assertEqual(names(expected="624"), "Shigella sonnei")
        self.assertEqual(names(expected="9606", taxonomy=False), "9606")
        self.assertEqual(names(expected=None), "NA")

    def test_minimums_that_applied_are_reported(self):
        columns = ("kraken2_min_expected_pct", "kraken2_min_classified_pct")
        self.assertEqual(self.check("sylph", columns=columns), ("70", "50"))
        self.assertEqual(self.check("sylph", columns=columns, sample_type="metagenomic"), ("1", "NA"))
        self.assertEqual(self.check("sylph", columns=columns, kraken2=None), ("NA", "NA"))

    def test_mixed_is_the_expected_species_with_too_much_else(self):
        manifest = "GCF_000000002.1,43675,43675,Rothia mucilaginosa,2\n"
        def sylph(avium, rothia, **kwargs):
            profile = SYLPH_HEADER + f"s\tGCF_000000001.1.fasta\t50\t{avium}\t99.1\tNC_1\ns\tGCF_000000002.1.fasta\t50\t{rothia}\t99.1\tNC_2\n"
            return self.check("sylph", sylph=profile, extra_manifest=manifest, columns=("species_verdict", "sylph_expected_pct"), **kwargs)
        self.assertEqual(sylph(35, 15), ("match", "70"))        # of the identified reads, not of all of them
        self.assertEqual(sylph(60, 40), ("mixed", "60"))
        self.assertEqual(sylph(40, 60), ("mismatch", "40"))
        self.assertEqual(sylph(40, 60, sample_type="metagenomic"), ("match", "40"))
        self.assertEqual(sylph(60, 40, options=["--sylph-min-expected-pct", "50"]), ("match", "60"))

        def kraken2(avium, rothia, expected="1762"):
            text = report(0, (0, avium + rothia, "R", 1, "root"), (1, avium, "F", 1762, "Mycobacteriaceae"), (2, avium, "S", 1764, "Mycobacterium avium"),
                          (3, avium // 2, "S1", 1770, "Mycobacterium avium subsp. paratuberculosis"), (1, rothia, "S", 43675, "Rothia mucilaginosa"))
            return self.check("kraken2", kraken2=text, expected=expected, columns=("species_verdict", "kraken2_expected_pct"), taxonomy=False)
        self.assertEqual(kraken2(70, 30), ("match", "70"))
        self.assertEqual(kraken2(60, 40), ("mixed", "60"))
        self.assertEqual(kraken2(40, 60), ("mismatch", "40"))
        self.assertEqual(kraken2(60, 40, expected="1770"), ("mixed", "30"))   # the species of an expected strain

    def test_none_gives_no_verdict(self):
        self.assertEqual(self.check("none", sylph=SYLPH_AVIUM), ("none", "not_checked", "Mycobacterium avium", "88.5"))

    def test_kraken2_species_in_a_group_are_pooled(self):
        kraken2 = report(0, (0, 100, "R", 1, "root"), (1, 40, "S", 573, "Klebsiella pneumoniae"), (1, 35, "S", 562, "Escherichia coli"),
                         (1, 25, "G", 620, "Shigella"), (2, 25, "S", 1813821, "Shigella sp. X"))
        self.assertEqual(self.check("kraken2", kraken2=kraken2, expected="562", groups=True)[2:], ("Escherichia coli", "60"))

    def test_everything_within_a_group_is_in_it(self):
        columns = ("species_verdict", "species_top_name", "species_group", "species_top_canonical_name", "species_top_canonical_taxid", "species_top_taxid")
        group = ("E. coli / Shigella", "Escherichia coli", "562")
        manifest = "GCF_000000003.1,623,623,Shigella flexneri,2;543;620;623\nGCF_000000004.1,573,573,Klebsiella pneumoniae,2;543;570;573\n"
        flexneri = SYLPH_HEADER + "s\tGCF_000000003.1.fasta\t100\t90\t99.1\tNC_3\n"
        klebsiella = SYLPH_HEADER + "s\tGCF_000000004.1.fasta\t100\t90\t99.1\tNC_4\n"
        kraken2 = report(0, (0, 100, "R", 1, "root"), (1, 100, "G", 620, "Shigella"), (2, 100, "S", 624, "Shigella sonnei"))
        # a genus, species of either genus, a strain, and a taxid that was merged into E. coli
        for expected in ("620", "624", "562", "83334", "662101"):
            with self.subTest(expected=expected):
                sylph = {"sylph": flexneri, "extra_manifest": manifest, "expected": expected, "groups": True, "columns": columns, "kraken2": kraken2}
                self.assertEqual(self.check("sylph", **sylph), ("match", "Shigella flexneri", *group, "623"))
                self.assertEqual(self.check("sylph", **{**sylph, "sylph": klebsiella}), ("mismatch", "Klebsiella pneumoniae", "NA", "NA", "NA", "573"))
                # the group is the top species' by the tool that decides
                self.assertEqual(self.check("kraken2", **{**sylph, "sylph": klebsiella}), ("match", "Shigella sonnei", *group, "624"))


if __name__ == "__main__":
    unittest.main()
