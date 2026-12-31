"""Tests for bin/build_speccheck_criteria.py."""

import importlib.util
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
DEFAULT = REPO / "assets" / "speccheck_criteria.csv"

spec = importlib.util.spec_from_file_location("build_speccheck_criteria", REPO / "bin" / "build_speccheck_criteria.py")
build = importlib.util.module_from_spec(spec)
spec.loader.exec_module(build)


def row(species, assembly_type, value, software="Quast", field="N50", operator=">=", severity="fail"):
    values = [species, assembly_type, software, field, operator, value, severity, "test", ""]
    return dict(zip(build.HEADER, values))


def short(rows):
    return sorted((r["species"], r["assembly_type"], r["value"]) for r in rows)


class TestMerge(unittest.TestCase):
    base = [row("all", "all", "2000"), row("E. coli", "short", "20000"), row("E. coli", "short", "23000", severity="warn")]

    def merged(self, *overrides, base=None):
        return short(build.merge(base or self.base, list(overrides))[0])

    def test_a_row_for_all_replaces_a_species_own_rows(self):
        self.assertEqual(self.merged(row("all", "all", "5000")), [("all", "all", "5000")])

    def test_except_for_species_that_the_overrides_have_a_row_for(self):
        self.assertEqual(
            self.merged(row("all", "all", "5000"), row("E. coli", "all", "9000")),
            [("E. coli", "all", "9000"), ("all", "all", "5000")],
        )

    def test_a_row_for_a_species_leaves_the_others(self):
        base = self.base + [row("S. enterica", "short", "30000")]
        self.assertEqual(
            self.merged(row("E. coli", "short", "9000"), base=base),
            [("E. coli", "short", "9000"), ("S. enterica", "short", "30000"), ("all", "all", "2000")],
        )

    def test_a_row_for_one_assembly_type_leaves_the_other(self):
        self.assertEqual(
            self.merged(row("all", "short", "5000")),
            [("all", "long", "2000"), ("all", "short", "5000")],
        )
        self.assertEqual(
            self.merged(row("all", "long", "5000")),
            [("E. coli", "short", "20000"), ("E. coli", "short", "23000"), ("all", "long", "5000"), ("all", "short", "2000")],
        )

    def test_other_metrics_are_left(self):
        base = self.base + [row("E. coli", "all", "50", field="GC (%)")]
        self.assertIn(("E. coli", "all", "50"), self.merged(row("all", "all", "5000"), base=base))

    def test_drop(self):
        self.assertEqual(self.merged(row("all", "all", "", operator="drop")), [])
        with self.assertRaises(SystemExit):
            self.merged(row("all", "all", "", field="N5", operator="drop"))


class TestTaxids(unittest.TestCase):
    species = build.read_species(build.DEFAULT_SPECIES)

    def test_a_renamed_species(self):
        (out,) = build.add_taxids([row("Clostridium difficile", "short", "1")], self.species)
        self.assertEqual((out["species_taxid"], out["species"]), ("1496", "Clostridioides difficile"))

    def test_all(self):
        self.assertEqual(build.add_taxids([row("all", "all", "1")], self.species)[0]["species_taxid"], "all")

    def test_one_without_a_taxid_is_left_out(self):
        self.assertEqual(build.add_taxids([row("Legionella fraseri", "short", "1")], self.species), [])

    def test_one_that_is_not_listed(self):
        with self.assertRaises(SystemExit):
            build.add_taxids([row("Newgenus newspecies", "short", "1")], self.species)

    def test_the_list(self):
        taxids = [r["species_taxid"] for r in self.species.values() if r["species_taxid"]]
        self.assertEqual(len(taxids), len(set(taxids)))   # two sets of cutoffs would both apply
        self.assertTrue(all(r["species_taxid"].isdigit() or r["note"] for r in self.species.values()))


class TestDefaultCriteria(unittest.TestCase):
    rows = build.read_rows(DEFAULT)

    def test_only_quast_checks_what_checkm2_measures_too(self):
        fields = {(r["software"], r["field"]) for r in self.rows}
        for field in ["# contigs", "N50 (scaffolds)", "Genome size (bp)", "GC"]:
            self.assertNotIn(("Checkm", field), fields)
        for field in ["# contigs (>= 0 bp)", "N50", "Total length (>= 0 bp)", "GC (%)"]:
            self.assertIn(("Quast", field), fields)

    def test_what_has_a_qc_rule_is_not_here_too(self):
        fields = {(r["software"], r["field"]) for r in self.rows}
        for metric in [("Sylph", "top_sequence_abundance_percent"), ("Fastp", "after_filtering_q30_rate"), ("Busco", "Complete"), ("Busco", "Missing")]:
            self.assertNotIn(metric, fields)


if __name__ == "__main__":
    unittest.main()
