"""
Tests of scripts/make_samplesheet.py on made-up run directories. Run from the
repository root:
  python3 -m unittest discover -s tests/scripts
"""

import csv
import os
import shutil
import subprocess
import sys
import tempfile
import unittest

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SCRIPT = os.path.join(REPO, "scripts", "make_samplesheet.py")
NEXTSEQ, I100 = "220602_VH00123_12_AAAAAAAAA", "20250602_SH01234_0012_ASC2140000-SC3"
GRIDION = "20261015_1336_X2_FBG78506_b2f5b6a3"
ONT_SHEET = "sample_sheet_FBG78506_20261015_1336_b2f5b6a3.csv"
TYPES = "flu_production,amplicon_tiling\ncpo_production,isolate\nother,skip\n"


class RunDirectory(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.tmp)

    def write(self, path, text=""):
        path = os.path.join(self.tmp, path)
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, "w") as fh:
            fh.write(text)

    def illumina(self, analysis, sheet, fastq_dir, samples, files):
        """samples: (Sample_ID, ProjectName); files: FASTQ names without _001.fastq.gz."""
        lines = ["[Header],,", "RunName,x,", "[BCLConvert_Data],,", "Lane,Sample_ID,Index"]
        lines += [f"1,{s},ACGT" for s, _ in samples] + ["", "[Cloud_Data],,", "Sample_ID,ProjectName,LibraryName"]
        lines += [f"{s},{p}," for s, p in samples if p is not None] + ["[Analysis_Settings]", "Workflow,x"]
        self.write(f"{analysis}/{sheet}", "\r\n".join(lines))
        for name in files:
            self.write(f"{analysis}/{fastq_dir}/{name}_001.fastq.gz")

    def make(self, run, *options, types=TYPES):
        self.write("types.csv", "project_id,sample_type\n" + types)
        call = [sys.executable, SCRIPT, os.path.join(self.tmp, run), "--sample-types", os.path.join(self.tmp, "types.csv")]
        result = subprocess.run(call + list(options), capture_output=True, text=True)
        rows = list(csv.DictReader(result.stdout.splitlines()))
        for row in rows:
            for column in ("fastq_1", "fastq_2"):
                self.assertTrue(not row[column] or os.path.isfile(row[column]))
                row[column] = os.path.basename(row[column])
        return result, rows


class Illumina(RunDirectory):
    def test_nextseq(self):
        samples = [("A1", "flu_production"), ("B_1", "cpo_production"), ("C1", "other"), ("D1", "cpo_production")]
        files = [f"{s}_{lane}_{r}" for s in ("A1_S1", "B-1_S2") for lane in ("L001", "L002") for r in ("R1", "R2")]
        self.illumina(f"{NEXTSEQ}/Analysis/1", "Data/SampleSheet.csv", "Data/fastq", samples, files + ["C1_S3_R1", "Undetermined_S0_R1"])
        result, rows = self.make(NEXTSEQ, "--tags", "dev")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual([r["sample"] for r in rows], ["A1", "A1", "B_1", "B_1"])  # one row per lane; C1 is skipped
        self.assertEqual(rows[1], {
            "sample": "A1", "fastq_1": "A1_S1_L002_R1_001.fastq.gz", "fastq_2": "A1_S1_L002_R2_001.fastq.gz", "platform": "illumina",
            "sample_type": "amplicon_tiling", "project_id": "flu_production", "tags": f"dev:{NEXTSEQ}",
            "control": "", "expected_taxid": "",
        })  # fmt: skip
        self.assertIn("NOT in the samplesheet: D1", result.stderr)

    def test_i100_uses_the_latest_analysis(self):
        for n, project in ((9, "flu_production"), (10, "cpo_production")):
            self.illumina(f"{I100}/Analysis/{n}", "inputs/SampleSheet.csv", "Data/BCLConvert/fastq", [("A1", project)], ["A1_S1_R1", "A1_S1_R2"])
        self.write(f"{I100}/SampleSheet.csv", "not this one")
        result, rows = self.make(I100)
        self.assertEqual([(r["sample"], r["project_id"]) for r in rows], [("A1", "cpo_production")], result.stderr)

    def test_similar_names_are_not_confused(self):
        files = ["A1_S1_R1", "A1-2_S2_R1", "A10_S3_R1", "X9_S4_R1"]
        samples = [("A1", "cpo_production"), ("A1-2", "cpo_production"), ("A10", "cpo_production")]
        self.illumina(f"{NEXTSEQ}/Analysis/1", "Data/SampleSheet.csv", "Data/fastq", samples, files)
        result, rows = self.make(NEXTSEQ)
        self.assertEqual([(r["sample"], r["fastq_1"][:-16]) for r in rows], [("A1", "A1_S1"), ("A1-2", "A1-2_S2"), ("A10", "A10_S3")])
        self.assertIn("not on the SampleSheet: X9", result.stderr)

    def test_unlisted_projects_stop_it(self):
        samples = [("A1", "new_project"), ("B1", None)]
        self.illumina(f"{NEXTSEQ}/Analysis/1", "Data/SampleSheet.csv", "Data/fastq", samples, ["A1_S1_R1", "B1_S2_R1"])
        result, rows = self.make(NEXTSEQ)
        self.assertEqual((result.returncode, rows), (1, []))
        self.assertIn("new_project: 1 sample", result.stderr)
        self.assertIn("(no project): 1 sample", result.stderr)

    def test_default_sample_type(self):
        samples = [("A1", "new_project"), ("B1", None), ("C1", "cpo_production"), ("D1", "other")]
        files = ["A1_S1_R1", "B1_S2_R1", "C1_S3_R1", "D1_S4_R1"]
        self.illumina(f"{NEXTSEQ}/Analysis/1", "Data/SampleSheet.csv", "Data/fastq", samples, files)
        result, rows = self.make(NEXTSEQ, "--default-sample-type", "unknown")
        found = {r["sample"]: (r["project_id"], r["sample_type"]) for r in rows}
        self.assertEqual(found, {"A1": ("new_project", "unknown"), "B1": ("", "unknown"), "C1": ("cpo_production", "isolate")}, result.stderr)
        self.assertIn("treated as unknown: (no project) (1), new_project (1)", result.stderr)

    def test_project_ids_with_other_characters(self):
        samples = [("A1", "my project"), ("B1", "../x"), ("C1", "cpo production"), ("D1", "50% / \u00e9"), ("E1", "..")]
        self.illumina(f"{NEXTSEQ}/Analysis/1", "Data/SampleSheet.csv", "Data/fastq", samples, [f"{s}_S1_R1" for s, _ in samples])
        # The sample types file can have either ID
        result, rows = self.make(NEXTSEQ, "--default-sample-type", "unknown", types="my project,isolate\ncpo-production,metagenomic\n")
        self.assertEqual({r["sample"]: (r["project_id"], r["sample_type"]) for r in rows}, {
            "A1": ("my-project", "isolate"), "B1": ("x", "unknown"), "C1": ("cpo-production", "metagenomic"), "D1": ("50", "unknown"), "E1": ("", "unknown"),
        }, result.stderr)  # fmt: skip
        self.assertIn("warning: project 'my project' is changed to 'my-project'", result.stderr)

    def test_project_translations(self):
        samples = [("A1", "1234"), ("B1", "flu_production"), ("C1", "99")]
        self.illumina(f"{NEXTSEQ}/Analysis/1", "Data/SampleSheet.csv", "Data/fastq", samples, ["A1_S1_R1", "B1_S2_R1", "C1_S3_R1"])
        self.write("old.csv", "note,translated_project_id,owner,samplesheet_project_id\nx,cpo_production,y,1234\n,other,,99\n,,,55\n")
        result, rows = self.make(NEXTSEQ, "--project-translations", os.path.join(self.tmp, "old.csv"))
        found = [(r["sample"], r["project_id"], r["sample_type"]) for r in rows]
        self.assertEqual(found, [("A1", "cpo_production", "isolate"), ("B1", "flu_production", "amplicon_tiling")], result.stderr)
        self.assertIn("project 1234 -> cpo_production: 1 sample", result.stderr)

    def test_conflicting_translations(self):
        self.illumina(f"{NEXTSEQ}/Analysis/1", "Data/SampleSheet.csv", "Data/fastq", [("A1", "1234")], ["A1_S1_R1"])
        self.write("old.csv", "samplesheet_project_id,translated_project_id\n1234,cpo_production\n1234,flu_production\n")
        result, _ = self.make(NEXTSEQ, "--project-translations", os.path.join(self.tmp, "old.csv"))
        self.assertIn("has two translations", result.stderr)
        self.assertEqual(result.returncode, 1)

    def test_output_is_not_replaced_without_force(self):
        self.illumina(f"{NEXTSEQ}/Analysis/1", "Data/SampleSheet.csv", "Data/fastq", [("A1", "cpo_production")], ["A1_S1_R1"])
        out = os.path.join(self.tmp, "out.csv")
        self.assertEqual(self.make(NEXTSEQ, "-o", out)[0].returncode, 0)
        self.assertEqual(self.make(NEXTSEQ, "-o", out)[0].returncode, 1)
        self.assertEqual(self.make(NEXTSEQ, "-o", out, "--force")[0].returncode, 0)


class Nanopore(RunDirectory):
    def sheet(self, rows, name=ONT_SHEET):
        self.write(f"{GRIDION}/{name}", "flow_cell_id,kit,barcode,alias,type\n" + "".join(f"F,K,{r}\n" for r in rows))

    def test_fastq_pass(self):
        self.sheet([
            "barcode01,S1_cpo_production,test_sample", "barcode02,S2_flu_production,test_sample",
            "barcode03,NTC_cpo_production,negative_control", "barcode04,NTC_flu_production,negative_control",
        ])  # fmt: skip
        self.sheet(["x"], name=ONT_SHEET.replace(".csv", "_part_01.csv"))
        for path in ("S1_cpo_production/a_0", "S1_cpo_production/a_1", "barcode02/b_0", "barcode03/c_0", "barcode04/d_0", "barcode09/e_0", "unclassified/f_0"):
            self.write(f"{GRIDION}/fastq_pass/{path}.fastq.gz")
        result, rows = self.make(GRIDION)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual([(r["sample"], r["project_id"], r["sample_type"], r["fastq_1"], r["tags"]) for r in rows], [
            ("S1", "cpo_production", "isolate", "a_0.fastq.gz", GRIDION),
            ("S1", "cpo_production", "isolate", "a_1.fastq.gz", GRIDION),
            ("S2", "flu_production", "amplicon_tiling", "b_0.fastq.gz", GRIDION),
            ("NTC_cpo_production", "cpo_production", "isolate", "c_0.fastq.gz", f"negative_control:{GRIDION}"),
            ("NTC_flu_production", "flu_production", "amplicon_tiling", "d_0.fastq.gz", f"negative_control:{GRIDION}"),
        ])  # fmt: skip
        self.assertEqual({(r["platform"], r["fastq_2"]) for r in rows}, {("nanopore", "")})
        self.assertEqual([r["control"] for r in rows], ["", "", "", "negative", "negative"])
        self.assertIn("not on the SampleSheet: barcode09", result.stderr)

    def test_combined_files_once_complete(self):
        self.sheet(["barcode01,S1_cpo_production,test_sample"])
        self.write(f"{GRIDION}/fastq_pass/barcode01/a_0.fastq.gz")
        self.write(f"{GRIDION}/fastq_pass_combined/S1_barcode01_RL.fastq.gz")
        self.assertEqual([r["fastq_1"] for r in self.make(GRIDION)[1]], ["a_0.fastq.gz"])
        self.write(f"{GRIDION}/combine_fastq_complete.json", "{}")
        self.assertEqual([r["fastq_1"] for r in self.make(GRIDION)[1]], ["S1_barcode01_RL.fastq.gz"])

    def test_alias_without_project(self):
        self.sheet(["barcode01,NOPROJECT,test_sample"])
        self.write(f"{GRIDION}/fastq_pass/barcode01/a_0.fastq.gz")
        self.assertIn("(no project)", self.make(GRIDION)[0].stderr)
        self.assertEqual(self.make(GRIDION, types=",isolate\n")[1][0]["project_id"], "")

    def test_the_same_name_with_and_without_a_project(self):
        self.sheet(["barcode01,NTC,test_sample", "barcode02,NTC_cpo_production,test_sample"])
        for barcode in ("barcode01", "barcode02"):
            self.write(f"{GRIDION}/fastq_pass/{barcode}/a_0.fastq.gz")
        rows = self.make(GRIDION, "--default-sample-type", "unknown")[1]
        self.assertEqual([(r["sample"], r["sample_type"]) for r in rows], [("NTC", "unknown"), ("NTC_cpo_production", "isolate")])


class Controls(RunDirectory):
    PATTERNS = ["cpo_production,NTC-\\d+,negative,", "cpo_production,NEG.*,negative,", "cpo_production,ATCC.*,positive,562", "flu_production,POS,positive,"]

    def make_with(self, patterns, names, *options, header="project_id,pattern,control,expected_taxid"):
        """names: of samples, all in cpo_production unless they're a (name, project) pair."""
        samples = [n if isinstance(n, tuple) else (n, "cpo_production") for n in names]
        files = sorted({f"{name}_S1_{read}" for name, _ in samples for read in ("R1", "R2")})
        self.illumina(f"{NEXTSEQ}/Analysis/1", "Data/SampleSheet.csv", "Data/fastq", samples, files)
        self.write("controls.csv", "\n".join([header, *patterns, ""]))
        result, rows = self.make(NEXTSEQ, "--control-patterns", os.path.join(self.tmp, "controls.csv"), *options)
        return result, {r["sample"]: (r["control"], r["expected_taxid"]) for r in rows}

    def test_several_patterns_for_a_project(self):
        result, found = self.make_with(self.PATTERNS, ["A1", "NTC-1", "NEG-x", "ATCC25922", ("POS", "flu_production")])
        self.assertEqual(found, {"A1": ("", ""), "NTC-1": ("negative", ""), "NEG-x": ("negative", ""), "ATCC25922": ("positive", "562"), "POS": ("positive", "")}, result.stderr)
        self.assertIn("negative controls: NTC-1, NEG-x", result.stderr)

    def test_the_whole_id_has_to_match(self):
        self.assertEqual(self.make_with(self.PATTERNS, ["NTC-1b", "SNEG-1"])[1], {"NTC-1b": ("", ""), "SNEG-1": ("", "")})

    def test_only_the_projects_own_patterns(self):
        result, found = self.make_with(self.PATTERNS, ["POS", ("NTC-1", "flu_production")])
        self.assertEqual(found, {"POS": ("", ""), "NTC-1": ("", "")})
        self.assertIn("cpo_production: has control patterns, but none of its samples match", result.stderr)

    def test_the_original_id_and_the_translated_project(self):
        # A nanopore run, because an Illumina sample can only be in one project
        self.write("controls.csv", "project_id,pattern,control\ncpo_production,NTC-\\d+,negative\nflu_production,NTC-\\d+,negative\n")
        self.write("translations.csv", "samplesheet_project_id,translated_project_id\n1234,cpo_production\n")
        self.write(f"{GRIDION}/{ONT_SHEET}", "barcode,alias,type\nbarcode01,NTC-1_1234,test_sample\nbarcode02,NTC-1_flu_production,test_sample\n")
        for barcode in ("barcode01", "barcode02"):
            self.write(f"{GRIDION}/fastq_pass/{barcode}/a_0.fastq.gz")
        controls, translations = (os.path.join(self.tmp, name) for name in ("controls.csv", "translations.csv"))
        result, rows = self.make(GRIDION, "--control-patterns", controls, "--project-translations", translations)
        self.assertEqual({r["sample"]: r["control"] for r in rows}, {"NTC-1_cpo_production": "negative", "NTC-1_flu_production": "negative"}, result.stderr)

    def test_a_pattern_is_used_over_the_nanopore_type(self):
        self.write("controls.csv", "project_id,pattern,control\ncpo_production,C1,positive\n")
        self.write(f"{GRIDION}/{ONT_SHEET}", "barcode,alias,type\nbarcode01,C1_cpo_production,negative_control\n")
        self.write(f"{GRIDION}/fastq_pass/barcode01/a_0.fastq.gz")
        result, rows = self.make(GRIDION, "--control-patterns", os.path.join(self.tmp, "controls.csv"))
        self.assertEqual([r["control"] for r in rows], ["positive"])
        self.assertIn("warning: C1 is a negative control on the run's sample sheet", result.stderr)

    def test_mistakes_stop_it(self):
        for patterns, message in [
            (["cpo_production,N.*,negative,", "cpo_production,NTC-1,positive,"], "matches several control patterns that disagree"),
            (["cpo_production,N.*,positive,562", "cpo_production,NTC-1,positive,1280"], "matches several control patterns that disagree"),
            (["cpo_production,NTC-(,negative,"], "isn't a valid regular expression"),
            (["cpo_production,NTC-1{1,2},negative,"], "put double quotes around it"),
            (["cpo_production,NTC-1,blank,"], "control must be one of positive, negative"),
            (["cpo_production,NTC-1,negative,562"], "a negative control can't have an expected_taxid"),
            (["cpo_production,NTC-1,positive,E. coli"], "must be an NCBI taxid"),
            (["cpo_production,,negative,"], "no pattern"),
        ]:
            with self.subTest(message=message, patterns=patterns):
                result, found = self.make_with(patterns, ["NTC-1"])
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(message, result.stderr)
                self.assertEqual(found, {})
        self.assertEqual(self.make_with(['cpo_production,"NTC-1{1,2}",negative,'], ["NTC-11"])[1], {"NTC-11": ("negative", "")})


class Inputs(RunDirectory):
    def test_not_a_run(self):
        os.makedirs(os.path.join(self.tmp, "x"))
        self.assertIn("doesn't look like", self.make("x")[0].stderr)

    def test_bad_sample_type(self):
        os.makedirs(os.path.join(self.tmp, "x"))
        self.assertIn("must be one of", self.make("x", types="p,wgs\n")[0].stderr)


if __name__ == "__main__":
    unittest.main()
