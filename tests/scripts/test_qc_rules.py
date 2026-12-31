"""Tests for bin/qc_rules.py: which cutoffs apply to a sample.
Run with: python3 -m unittest discover tests/scripts"""

import csv
import importlib.util
import io
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
SCRIPT = REPO / "bin" / "qc_rules.py"
DEFAULTS = REPO / "assets" / "qc_rules.csv"
CRITERIA = REPO / "assets" / "speccheck_criteria.csv"

spec = importlib.util.spec_from_file_location("qc_rules", SCRIPT)
qc_rules = importlib.util.module_from_spec(spec)
spec.loader.exec_module(qc_rules)
HEADER = ",".join(qc_rules.COLUMNS) + "\n"


class QcRules(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.own = Path(tmp.name) / "own.csv"

    def run_script(self, command, own="", *options, **sample):
        self.own.write_text(HEADER + own)
        sample = {"platform": "illumina", "sample_type": "isolate"} | sample
        args = [f"--{name.replace('_', '-')}={value}" for name, value in sample.items()]
        return subprocess.run([sys.executable, SCRIPT, command, *args, *options, DEFAULTS, self.own], capture_output=True, text=True)

    def species_check(self, own="", **sample):
        result = self.run_script("species-check", own, **sample)
        self.assertEqual(result.returncode, 0, result.stderr)
        options = result.stdout.split()
        return dict(zip(options[::2], options[1::2]))

    def speccheck(self, field, own="", species="Escherichia coli", species_taxid="562", options=(), **sample):
        """The cutoffs that speccheck is given for a field"""
        result = self.run_script("speccheck", own, "--criteria", CRITERIA, *options, species=species, species_taxid=species_taxid, **sample)
        self.assertEqual(result.returncode, 0, result.stderr)
        rows = csv.DictReader(io.StringIO(result.stdout))
        return sorted((r["operator"], r["value"], r["severity"]) for r in rows if r["field"] == field and r["species"] in ("all", species))


class SpeciesCheck(QcRules):
    def test_defaults(self):
        usual = {"--sylph-min-expected-pct": "70", "--kraken2-min-expected-pct": "70", "--kraken2-min-classified-pct": "50"}
        self.assertEqual(self.species_check(), usual)
        self.assertEqual(self.species_check(sample_type="amplicon_targeted"), usual)
        self.assertEqual(self.species_check(sample_type="metagenomic"), {"--kraken2-min-expected-pct": "1"})

    def test_the_most_specific_rule_is_used(self):
        def cutoff(own, **sample):
            return self.species_check(own, **sample).get("--sylph-min-expected-pct")

        rules = ",,,,,sylph_expected_pct,,60,,,\n,,,isolate,,sylph_expected_pct,,65,,,\n,,positive,,,sylph_expected_pct,,90,,,\np1,,,,,sylph_expected_pct,,80,,,\n"
        for rows in (rules, "".join(reversed(rules.splitlines(keepends=True)))):
            self.assertEqual(cutoff(rows, sample_type="unknown"), "60")  # replaces the default
            self.assertEqual(cutoff(rows), "65")
            self.assertEqual(cutoff(rows, control="positive"), "90")
            self.assertEqual(cutoff(rows, control="positive", project_id="p1"), "80")
            self.assertEqual(cutoff(rows, project_id="p2"), "65")
            # The default for metagenomic samples is still more specific than a rule for all samples
            self.assertIsNone(cutoff(rows, sample_type="metagenomic"))

    def test_without_cutoffs_there_is_no_minimum(self):
        self.assertNotIn("--kraken2-min-classified-pct", self.species_check("p1,,,,,kraken2_classified_pct,,,,,\n", project_id="p1"))


class Speccheck(QcRules):
    def test_published_cutoffs_without_a_rule(self):
        self.assertEqual(self.speccheck("N50"), [(">=", "2000", "fail"), (">=", "20000", "fail"), (">=", "23000", "warn")])
        # The published ones for the species are for short reads
        self.assertEqual(self.speccheck("N50", platform="nanopore"), [(">=", "2000", "fail")])

    def test_defaults(self):
        self.assertEqual(self.speccheck("after_filtering_q30_rate"), [(">=", "0.7", "fail"), (">=", "0.8", "warn")])
        self.assertEqual(self.speccheck("Missing"), [("<=", "2", "warn"), ("<=", "5", "fail")])

    def test_a_rule_replaces_all_of_the_published_ones(self):
        own = "p1,,,,,assembly_n50_bp,,15000,,,lab\n"
        self.assertEqual(self.speccheck("N50", own, project_id="p1"), [(">=", "15000", "fail")])
        self.assertEqual(self.speccheck("N50", own, project_id="p2"), self.speccheck("N50"))

    def test_a_rule_for_a_species(self):
        own = "p1,,,,,assembly_n50_bp,,15000,,,\np1,562,,,,assembly_n50_bp,,9000,,,\n"
        self.assertEqual(self.speccheck("N50", own, project_id="p1"), [(">=", "9000", "fail")])
        self.assertEqual(self.speccheck("N50", own, project_id="p1", species="Salmonella enterica", species_taxid="28901"), [(">=", "15000", "fail")])

    def test_the_taxid_decides_whatever_the_species_is_called(self):
        c_difficile = [(">=", "10000", "fail"), (">=", "16000", "warn"), (">=", "2000", "fail")]
        for name in ("Clostridioides difficile", "Clostridium difficile", "Something else"):
            self.assertEqual(self.speccheck("N50", species=name, species_taxid="1496"), c_difficile)
        # Not known, or without cutoffs of its own
        for taxid in ("", "NA", "43675"):
            self.assertEqual(self.speccheck("N50", species="Clostridioides difficile", species_taxid=taxid), [(">=", "2000", "fail")])

    def test_only_the_samples_species_and_the_general_ones_are_given_to_speccheck(self):
        result = self.run_script("speccheck", "", "--criteria", CRITERIA, species="X y", species_taxid="1496")
        rows = list(csv.DictReader(io.StringIO(result.stdout)))
        self.assertEqual({r["species"] for r in rows}, {"all", "X y"})
        self.assertNotIn("species_taxid", rows[0])

    def test_a_taxid_that_was_merged(self):
        taxa = self.own.with_name("taxa.tsv")
        taxa.write_text("taxid\tcurrent_taxid\tname\trank\tlineage_taxids\tmerged_taxids\n562\t562\tE\tspecies\t562\t662101;469598\n469598\t562\tE\tspecies\t562\t662101;469598\n")
        options = ("--taxa", taxa)
        self.assertEqual(self.speccheck("N50", species_taxid="662101", options=options), self.speccheck("N50"))
        self.assertEqual(self.speccheck("N50", ",469598,,,,assembly_n50_bp,,9000,,,\n", options=options), [(">=", "9000", "fail")])

    def test_a_rule_without_cutoffs_turns_the_check_off(self):
        self.assertEqual(self.speccheck("GC (%)", ",,,,,assembly_gc_pct,,,,,\n"), [])

    def test_depth_is_for_the_type_of_reads(self):
        own = ",,,,illumina,alignment_mean_depth_x,60,30,,,\n,,,,nanopore,alignment_mean_depth_x,,20,,,\n"
        for platform, software, cutoffs in (("illumina", "DepthParser.short", {"60", "30"}), ("nanopore", "DepthParser.long", {"20"})):
            result = self.run_script("speccheck", own, "--criteria", CRITERIA, species="Escherichia coli", species_taxid="562", platform=platform)
            rows = [r for r in csv.DictReader(io.StringIO(result.stdout)) if r["software"].startswith("DepthParser")]
            self.assertEqual({r["value"] for r in rows}, cutoffs)
            self.assertEqual({(r["software"], r["source"]) for r in rows}, {(software, "qc_rules")})


class SampleQc(QcRules):
    def check(self, bases, own="", **sample):
        self.own.write_text(HEADER + own)
        files = [qc_rules.read_rules(path) for path in (DEFAULTS, self.own)]
        return qc_rules.sample_qc({"trimmed_bases": bases}, qc_rules.rules_for({"control": "negative"} | sample, files))

    def test_defaults(self):
        self.assertEqual(self.check("0"), ("PASS", "trimmed_bases 0 <= 100000"))
        self.assertEqual(self.check("100000")[0], "PASS")
        self.assertEqual(self.check("100001"), ("WARN", "trimmed_bases 100001 > 100000"))
        self.assertEqual(self.check("7760000"), ("FAIL", "trimmed_bases 7760000 > 1000000"))

    def test_a_projects_own_limits(self):
        own = "p1,,negative,,,trimmed_bases,,,,50000,lab\n"
        self.assertEqual(self.check("60000", own, project_id="p1"), ("FAIL", "trimmed_bases 60000 > 50000"))
        self.assertEqual(self.check("60000", own, project_id="p2")[0], "PASS")

    def test_nothing_measured_is_not_a_pass(self):
        self.assertEqual(self.check("NA"), (None, None))

    def test_only_for_negative_controls(self):
        self.assertEqual(self.check("7760000", control="positive"), (None, None))

    def test_without_cutoffs_it_is_turned_off(self):
        self.assertEqual(self.check("7760000", "p1,,negative,,,trimmed_bases,,,,,\n", project_id="p1"), (None, None))


class Files(QcRules):
    def test_mistakes(self):
        self.assertIn("can't be a rule for 'n50'", self.run_script("species-check", ",,,,,n50,,1,,,\n").stderr)
        self.own.write_text("project_id,metric,fail_bellow\n")
        result = subprocess.run([sys.executable, SCRIPT, "species-check", "--platform", "illumina", self.own], capture_output=True, text=True)
        self.assertIn("the columns should be", result.stderr)
        self.assertEqual(result.returncode, 1)

    def test_the_old_species_column(self):
        self.own.write_text("species,metric,fail_below\nEscherichia coli,assembly_n50_bp,1\n")
        result = subprocess.run([sys.executable, SCRIPT, "species-check", "--platform", "illumina", self.own], capture_output=True, text=True)
        self.assertIn("the species column is now species_taxid", result.stderr)
        self.assertEqual(result.returncode, 1)

    def test_columns_can_be_left_out(self):
        self.own.write_text("fail_below,metric\n60,sylph_expected_pct\n")
        result = subprocess.run([sys.executable, SCRIPT, "species-check", "--platform", "illumina", self.own], capture_output=True, text=True)
        self.assertEqual(result.stdout.split(), ["--sylph-min-expected-pct", "60"], result.stderr)

    def test_the_schema_has_the_same_columns_and_metrics(self):
        properties = json.loads((REPO / "assets" / "schema_qc_rules.json").read_text())["items"]["properties"]
        self.assertEqual(list(properties), qc_rules.COLUMNS)
        self.assertEqual(properties["metric"]["enum"], [*qc_rules.SPECIES_CHECK_METRICS, *qc_rules.SPECCHECK_METRICS, *qc_rules.SAMPLE_QC_METRICS])

    def test_every_metric_that_has_published_cutoffs_is_one_that_can_have_a_rule(self):
        with open(CRITERIA) as f:
            published = {(r["software"], r["field"]) for r in csv.DictReader(f) if r["operator"] != "regex" and r["software"] != "Ariba"}
        self.assertEqual(published - {metric[:2] for metric in qc_rules.SPECCHECK_METRICS.values()}, set())


if __name__ == "__main__":
    unittest.main()
