"""Tests for bin/lookup_taxa.py, with the part of NCBI's taxonomy in tests/data/taxdump.
Run with: python3 -m unittest discover tests/scripts"""

import csv
import os
import subprocess
import sys
import tempfile
import unittest

REPO = os.path.join(os.path.dirname(__file__), "..", "..")
SCRIPT = os.path.join(REPO, "bin", "lookup_taxa.py")
TAXDUMP = os.path.join(REPO, "tests", "data", "taxdump")
GROUPS_HEADER = "group_name,taxid,taxon_name,treated_as_taxid_for_qc\n"


class TestLookupTaxa(unittest.TestCase):
    def lookup(self, *taxids, groups=None, manifest=None, rules=None, criteria=None, taxdump=TAXDUMP):
        """(taxa by taxid, manifest rows), or the error message"""
        with tempfile.TemporaryDirectory() as d:
            def path(name, text=None):
                if text is not None:
                    with open(os.path.join(d, name), "w") as f:
                        f.write(text)
                return os.path.join(d, name)
            command = [sys.executable, SCRIPT, "--taxdump", taxdump, "--taxa-out", path("taxa.tsv")]
            if taxids:
                command += ["--expected-taxids", *taxids]
            if groups is not None:
                command += ["--species-groups", path("groups.csv", groups)]
            if rules:
                command += ["--qc-rules", path("rules.csv", "species_taxid,metric,fail_below\n" + rules)]
            if criteria:
                command += ["--criteria", path("criteria.csv", criteria)]
            if manifest:
                command += ["--manifest", path("manifest.csv", manifest), "--manifest-out", path("out.csv")]
            run = subprocess.run(command, capture_output=True, text=True)
            if run.returncode:
                return run.stderr
            with open(path("taxa.tsv")) as f:
                taxa = {row["taxid"]: row for row in csv.DictReader(f, delimiter="\t")}
            rows = []
            if manifest:
                with open(path("out.csv")) as f:
                    rows = list(csv.DictReader(f))
            return taxa, rows

    def test_name_rank_and_lineage(self):
        taxa, _ = self.lookup("624", "543")
        self.assertEqual((taxa["624"]["name"], taxa["624"]["rank"]), ("Shigella sonnei", "species"))
        self.assertEqual(taxa["624"]["lineage_taxids"].split(";")[-3:], ["543", "620", "624"])
        self.assertEqual(taxa["543"]["name"], "Enterobacteriaceae")

    def test_a_merged_taxid(self):
        taxa, _ = self.lookup("662101")
        self.assertEqual((taxa["662101"]["current_taxid"], taxa["662101"]["name"]), ("562", "Escherichia coli"))
        self.assertIn("662101", taxa["662101"]["merged_taxids"].split(";"))

    def test_a_taxid_that_does_not_exist(self):
        error = self.lookup("562", "999999999")
        self.assertIn("999999999 (an expected taxid", error)
        self.assertNotIn("562 (", error)
        self.assertIn("999999998 (in the species group X)", self.lookup(groups=GROUPS_HEADER + "X,999999998,,562\n"))

    def test_the_default_groups_file(self):
        with open(os.path.join(REPO, "assets", "species_groups.csv")) as f:
            text = f.read()
        taxa, _ = self.lookup(groups=text)
        # taxon_name is for people to read, so it should be right
        self.assertEqual({row["taxid"]: row["taxon_name"] for row in csv.DictReader(text.splitlines())}, {taxid: row["name"] for taxid, row in taxa.items()})
        self.assertEqual({taxa[row["treated_as_taxid_for_qc"]]["name"] for row in csv.DictReader(text.splitlines())}, {"Escherichia coli"})

    def test_problems_with_the_groups_file(self):
        self.assertIn("columns should be group_name,taxid,taxon_name,treated_as_taxid_for_qc", self.lookup(groups="group,taxid,species_name\nX,562,Escherichia coli\n"))
        self.assertIn("line 3 of the species groups file has a different", self.lookup(groups=GROUPS_HEADER + "X,562,,562\nX,620,,623\n"))
        self.assertIn("line 2 of the species groups file needs", self.lookup(groups=GROUPS_HEADER + "X,562,,\n"))
        self.assertIn("line 2 of the species groups file needs", self.lookup(groups=GROUPS_HEADER + "X,562,,Escherichia coli\n"))
        self.assertIn("has to be a species, but 620 (Shigella) is a genus", self.lookup(groups=GROUPS_HEADER + "X,562,,620\nX,620,,620\n"))
        self.assertEqual(self.lookup(groups=GROUPS_HEADER), ({}, []))     # turns grouping off

    def test_the_manifest_gets_lineages(self):
        _, rows = self.lookup(manifest="accession,taxid,species_taxid\nA,662101,562\nB,999999999,620\nC,NA,NA\n")
        self.assertEqual([row["lineage_taxids"].split(";")[-1] for row in rows], ["562", "620", ""])
        _, rows = self.lookup(manifest="accession,taxid,species_taxid,lineage_taxids\nA,562,562,1;2\nB,999999999,999999999,3;4\n")
        self.assertEqual([row["lineage_taxids"].split(";")[-1] for row in rows], ["562", "4"])   # replaced, except where it's unknown

    def test_species_in_the_qc_rules(self):
        groups = GROUPS_HEADER + "X,562,,562\nX,620,,562\n"
        self.assertEqual(set(self.lookup(rules="562,assembly_n50_bp,1\n,assembly_gc_pct,1\n", groups=groups)[0]), {"562", "620"})
        self.assertIn("999999999 (in the QC rules)", self.lookup(rules="999999999,assembly_n50_bp,1\n"))
        self.assertIn("species_taxid in the QC rules has to be a species, but 561 (Escherichia) is a genus", self.lookup(rules="561,assembly_n50_bp,1\n"))
        self.assertIn("623 (Shigella flexneri) is in the species group X, so use 562", self.lookup(rules="623,assembly_n50_bp,1\n", groups=groups))

    def test_criteria_for_species_that_are_not_in_the_taxonomy_are_left_out(self):
        taxa, _ = self.lookup(criteria="species_taxid,species\nall,all\n28901,x\n999999999,y\n")
        self.assertEqual(set(taxa), {"28901"})

    def test_files_missing(self):
        self.assertIn("nodes.dmp, names.dmp, merged.dmp not found", self.lookup("562", taxdump=os.path.join(REPO, "assets")))


if __name__ == "__main__":
    unittest.main()
