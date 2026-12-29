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


class TestSpeciesIdMethod(unittest.TestCase):
    def check(self, method, sylph=SYLPH_HEADER, kraken2=KRAKEN2, bracken=None, expected="1762", groups=False, columns=RESULT):
        with tempfile.TemporaryDirectory() as d:
            def write(name, text):
                path = os.path.join(d, name)
                with open(path, "w") as f:
                    f.write(text)
                return path
            command = [sys.executable, SCRIPT, "--sample", "S1", "--platform", "illumina", "--sample-type", "amplicon_targeted",
                       "--manifest", write("manifest.csv", MANIFEST)]
            if method:
                command += ["--species-id-method", method]
            if expected:
                command += ["--expected-taxid", expected]
            if kraken2:
                command += ["--kraken2-report", write("S1.db.kraken2.report.txt", kraken2)]
            if bracken:
                command += ["--bracken-report", write("S1.db.bracken.report.txt", bracken)]
            if groups:
                command += ["--species-groups", os.path.join(REPO, "assets", "species_groups.csv")]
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
        self.assertEqual(names(expected="1764", kraken2=None), "Mycobacterium avium")   # from the manifest
        self.assertEqual(names(expected="9606"), "9606")                                # not in either
        self.assertEqual(names(expected=None), "NA")

    def test_none_gives_no_verdict(self):
        self.assertEqual(self.check("none", sylph=SYLPH_AVIUM), ("none", "not_checked", "Mycobacterium avium", "88.5"))

    def test_kraken2_species_in_a_group_are_pooled(self):
        kraken2 = report(0, (0, 100, "R", 1, "root"), (1, 40, "S", 573, "Klebsiella pneumoniae"), (1, 35, "S", 562, "Escherichia coli"),
                         (1, 25, "G", 620, "Shigella"), (2, 25, "S", 1813821, "Shigella sp. X"))
        self.assertEqual(self.check("kraken2", kraken2=kraken2, expected="562", groups=True)[2:], ("Escherichia coli", "60"))


if __name__ == "__main__":
    unittest.main()
