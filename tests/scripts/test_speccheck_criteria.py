"""Tests for bin/build_speccheck_criteria.py and bin/select_speccheck_criteria.py."""

import csv
import importlib.util
import io
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
SELECT = REPO / "bin" / "select_speccheck_criteria.py"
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


class TestSelect(unittest.TestCase):
    def select(self, assembly_type, rows):
        with tempfile.NamedTemporaryFile("w", suffix=".csv") as f:
            f.write(build.render(rows))
            f.flush()
            out = subprocess.run([sys.executable, SELECT, "--assembly-type", assembly_type, f.name], check=True, capture_output=True, text=True)
        return short(csv.DictReader(io.StringIO(out.stdout)))

    def test_only_rows_for_the_assembly_type(self):
        rows = [row("all", "all", "1"), row("all", "short", "2"), row("E. coli", "long", "3")]
        self.assertEqual(self.select("short", rows), [("all", "all", "1"), ("all", "short", "2")])
        self.assertEqual(self.select("long", rows), [("E. coli", "long", "3"), ("all", "all", "1")])


class TestDefaultCriteria(unittest.TestCase):
    rows = build.read_rows(DEFAULT)

    def test_only_quast_checks_what_checkm2_measures_too(self):
        fields = {(r["software"], r["field"]) for r in self.rows}
        for field in ["# contigs", "N50 (scaffolds)", "Genome size (bp)", "GC"]:
            self.assertNotIn(("Checkm", field), fields)
        for field in ["# contigs (>= 0 bp)", "N50", "Total length (>= 0 bp)", "GC (%)"]:
            self.assertIn(("Quast", field), fields)

    def test_species_reads_only_gives_a_warning(self):
        self.assertEqual({r["severity"] for r in self.rows if r["field"] == "top_sequence_abundance_percent"}, {"warn"})


if __name__ == "__main__":
    unittest.main()
