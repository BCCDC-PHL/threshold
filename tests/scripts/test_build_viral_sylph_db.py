"""
Offline tests of scripts/build_viral_sylph_db.py, with small stand-ins for
NCBI's `datasets` and for sylph. Run from the repository root:
  python3 -m unittest discover -s tests/scripts
"""

import csv
import gzip
import json
import os
import random
import shutil
import subprocess
import sys
import tempfile
import unittest

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SCRIPT = os.path.join(REPO, "scripts", "build_viral_sylph_db.py")
sys.path.insert(0, os.path.join(REPO, "scripts"))
import build_viral_sylph_db as vdb  # noqa: E402

FLU, HCV = "2955291", "3052230"
COLUMNS = [
    "assembly_accession", "taxid", "species_taxid", "organism_name", "infraspecific_name", "assembly_level",
    "seq_rel_date", "asm_name", "gbrs_paired_asm", "genome_size",
]  # fmt: skip

FAKE_DATASETS = """
import hashlib, os, sys, zipfile
if "--version" in sys.argv:
    sys.exit(print("datasets version: 1.2.3"))
get = lambda flag: sys.argv[sys.argv.index(flag) + 1]
with zipfile.ZipFile(get("--filename"), "w") as z:
    sums = ""
    for a in open(get("--inputfile")).read().split():
        path = os.path.join(os.environ["FAKE_NCBI"], a + ".fna")
        if os.path.exists(path):
            data, name = open(path, "rb").read(), f"ncbi_dataset/data/{a}/{a}_asm_genomic.fna"
            z.writestr(name, data)
            sums += f"{hashlib.md5(data).hexdigest()}  {name}\\n"
    z.writestr("md5sum.txt", sums)
"""

# A "database" is its genome list; a sample hits a genome whose accession starts like its own.
FAKE_SYLPH = """
import os, sys
if "-V" in sys.argv:
    sys.exit(print("sylph 1.0.0"))
get = lambda flag: sys.argv[sys.argv.index(flag) + 1]
if sys.argv[1] == "sketch":
    open(get("-o") + ".syldb", "w").write(open(get("--gl")).read())
else:
    db = next(a for a in sys.argv if a.endswith(".syldb"))
    prefix = os.path.basename(get("-1"))[:5]
    hits = [l for l in open(db).read().split() if os.path.basename(l).startswith(prefix)][:1]
    with open(get("-o"), "w") as out:
        out.write("Genome_file\\tSequence_abundance\\tAdjusted_ANI\\n")
        out.writelines(f"{h}\\t100\\t99\\n" for h in hits)
"""


def record(accession, species, organism, strain="na", paired="na", size=13000, level="Complete Genome"):
    values = [accession, species, species, organism, strain, level, "2026-01-01", "asm", paired, str(size)]
    return dict(zip(COLUMNS, values))


def write_summary(path, rows):
    with gzip.open(path, "wt") as fh:
        fh.write("##  a comment\n#" + "\t".join(COLUMNS) + "\n")
        fh.writelines("\t".join(r[c] for c in COLUMNS) + "\n" for r in rows)


def mutate(rng, sequence, rate):
    return "".join(rng.choice("ACGT") if rng.random() < rate else base for base in sequence)


def config(**changes):
    with open(os.path.join(REPO, "scripts", "viral_sylph_db.json")) as fh:
        return dict(json.load(fh), **changes)


class PickCandidates(unittest.TestCase):
    def pick(self, rows, **changes):
        return {c["accession"]: c for c in vdb.pick_candidates(rows, config(**changes), {"GCA_1.1"})}

    def test_strain_names_in_either_column(self):
        # Since about 2018 the strain is only in infraspecific_name, without a subtype.
        picked = self.pick([
            record("GCA_2.1", FLU, "Influenza A virus (A/Perth/16/2009(H3N2))"),
            record("GCA_3.1", FLU, "Influenza A virus", "strain=A/cattle/TX/26-1-original/2026"),
        ])  # fmt: skip
        self.assertEqual((picked["GCA_2.1"]["year"], picked["GCA_2.1"]["subtype"]), ("2009", "H3N2"))
        self.assertEqual((picked["GCA_3.1"]["year"], picked["GCA_3.1"]["subtype"]), ("2026", ""))
        self.assertEqual(picked["GCA_3.1"]["strain"], "A/cattle/TX/26-1-original/2026")

    def test_what_is_left_out(self):
        flu = "strain=A/X/1/2026"
        rows = [
            record("GCA_1.1", FLU, "in RefSeq", flu),
            record("GCA_2.1", FLU, "incomplete", flu, level="Contig"),
            record("GCA_3.1", FLU, "one segment", flu, size=1700),
            record("GCA_4.1", FLU, "too old", "strain=A/X/1/1999"),
            record("GCA_5.1", FLU, "excluded", flu),
            record("GCA_6.1", "1", "another virus", flu),
            record("GCA_7.1", HCV, "HCV needs no year", size=9400),
        ]
        self.assertEqual(set(self.pick(rows, exclude=[{"accession": "GCA_5.1", "why": "bad"}])), {"GCA_7.1"})

    def test_limits_and_order(self):
        named = [record(f"GCA_1{i:02}.1", FLU, f"x (A/X/{i}/2010(H1N1))") for i in range(20)]
        unnamed = [record(f"GCA_2{i:03}.1", FLU, "x", f"strain=A/X/{i}/2026") for i in range(300)]
        picked = self.pick(named + unnamed)
        self.assertEqual(sum(a.startswith("GCA_1") for a in picked), 5)
        self.assertEqual(sum(a.startswith("GCA_2") for a in picked), 200)
        self.assertEqual(set(picked), set(self.pick(unnamed[::-1] + named[::-1])))


class NearCopies(unittest.TestCase):
    def test_statuses(self):
        rng = random.Random(4)
        base = "".join(rng.choices("ACGT", k=9000))
        genomes = {
            "GCF_1.1": base,
            "GCA_2.1": mutate(rng, base, 0.005),  # close to RefSeq
            "GCA_3.1": mutate(rng, base, 0.10),
            "GCA_4.1": base[:4000] + "N" * 5000,
        }
        genomes["GCA_5.1"] = genomes["GCA_3.1"].translate(vdb.COMPLEMENT)[::-1]  # same, other strand
        with tempfile.TemporaryDirectory() as tmp:
            sketches = {}
            for a, sequence in genomes.items():
                path = os.path.join(tmp, a)
                with open(path, "w") as fh:
                    fh.write(f">x\n{sequence}\n")
                sketches[a] = vdb.sketch_genome(path)
        candidates = [{"accession": a} for a in genomes if a.startswith("GCA")]
        vdb.drop_near_copies(candidates, sketches, ["GCF_1.1"], config())
        got = {c["accession"]: (c["status"], c["closest_kept"]) for c in candidates}
        self.assertEqual(got["GCA_2.1"], ("near_copy", "GCF_1.1"))
        self.assertEqual(got["GCA_5.1"][0], "kept")  # the newest accession of the pair
        self.assertEqual(got["GCA_3.1"], ("near_copy", "GCA_5.1"))
        self.assertEqual(got["GCA_4.1"][0], "ambiguous_bases")


class EndToEnd(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.tmp)
        rng = random.Random(9)
        ncbi = self.path("ncbi")
        os.makedirs(ncbi)
        os.makedirs(self.path("inputs"))
        os.makedirs(self.path("taxdump"))
        for name, code in (("datasets", FAKE_DATASETS), ("sylph", FAKE_SYLPH)):
            with open(self.path(name + ".py"), "w") as fh:
                fh.write(code)
        refseq = [record("GCF_9.1", "77", "Some virus", paired="GCA_9.1", size=9000)]
        self.genbank = [record(f"GCA_1{i}.1", FLU, "Influenza A virus", f"strain=A/X/{i}/2026") for i in range(4)]
        self.genbank += [record("GCA_9.1", "77", "Some virus"), record("GCA_19.1", FLU, "gone", "strain=A/X/9/2026")]
        for a in ["GCF_9.1"] + [f"GCA_1{i}.1" for i in range(4)]:
            with open(os.path.join(ncbi, a + ".fna"), "w") as fh:
                fh.write(f">{a} x\n{''.join(rng.choices('ACGT', k=9000))}\n")
        write_summary(self.path("inputs/refseq.assembly_summary.txt.gz"), refseq)
        write_summary(self.path("inputs/genbank.assembly_summary.txt.gz"), self.genbank)
        for name, text in {
            "names.dmp": f"{FLU}\t|\tAlphainfluenzavirus influenzae\t|\t\t|\tscientific name\t|\n",
            "taxidlineage.dmp": f"{FLU}\t|\t10239 11320 \t|\n77\t|\t10239 \t|\n",
            "merged.dmp": "1\t|\t2\t|\n",
        }.items():
            with open(self.path("taxdump/" + name), "w") as fh:
                fh.write(text)
        flu_only = config(name="t", supplements=[dict(config()["supplements"][0])])
        with open(self.path("config.json"), "w") as fh:
            json.dump(flu_only, fh)

    def path(self, name):
        return os.path.join(self.tmp, name)

    def run_script(self, command, *options, tools=True):
        call = [sys.executable, SCRIPT, command, *options]
        if tools:
            call += ["--cache", self.path("cache"), "--threads", "2"]
            call += ["--sylph", f"{sys.executable} {self.path('sylph.py')}"]
            call += ["--datasets", f"{sys.executable} {self.path('datasets.py')}"]
        return subprocess.run(call, capture_output=True, text=True, env=dict(os.environ, FAKE_NCBI=self.path("ncbi")))

    def build(self, date, *options):
        return self.run_script(
            "build", "--config", self.path("config.json"), "--inputs", self.path("inputs"), "--taxdump",
            self.path("taxdump"), "--out", self.path("rel"), "--held-out", "1", "--date", date, *options,
        )  # fmt: skip

    def test_build_rebuild_and_update(self):
        result = self.build("2026-01-01")
        self.assertEqual(result.returncode, 0, result.stderr)
        old = self.path("rel/t-2026-01-01-c100")
        with open(old + "/build.json") as fh:
            built = json.load(fh)
        self.assertEqual(built["genomes"], {"refseq": 1, "influenza_a": 4, "total": 5, "with_lineage": 5})
        self.assertEqual(built["candidates"], {"influenza_a.kept": 4, "influenza_a.unavailable": 1})
        self.assertEqual(built["validation"]["influenza_a"]["found"], 1)
        self.assertEqual(built["validation"]["influenza_a"]["found_refseq_only"], 0)
        with open(old + "/t-2026-01-01-c100.manifest.csv") as fh:
            manifest = {r["accession"]: r for r in csv.DictReader(fh)}
        self.assertEqual(manifest["GCA_10.1"]["species_name"], "Alphainfluenzavirus influenzae")
        self.assertEqual(manifest["GCA_10.1"]["lineage_taxids"], "10239;11320")

        # The two small record files are enough to make the same database again.
        os.makedirs(self.path("record"))
        for name in ("build.json", "genomes.tsv.gz"):
            shutil.copy(os.path.join(old, name), self.path("record"))
        shutil.rmtree(self.path("cache"))
        result = self.run_script("rebuild", self.path("record"), "--out", self.path("again"))
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(result.stderr.count("identical to the release"), 2)

        # A sequence that changed is caught.
        with open(self.path("cache/genomes/GCA_10.1.fna"), "a") as fh:
            fh.write("ACGT\n")
        result = self.run_script("rebuild", self.path("record"), "--out", self.path("again"))
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("GCA_10.1", result.stderr)
        shutil.rmtree(self.path("cache"))

        # An update without one strain says so.
        write_summary(self.path("inputs/genbank.assembly_summary.txt.gz"), self.genbank[1:])
        result = self.build("2026-02-02", "--previous", old)
        self.assertEqual(result.returncode, 0, result.stderr)
        changes = vdb.read_table(self.path("rel/t-2026-02-02-c100/changes.tsv"))
        self.assertEqual([(c["change"], c["accession"], c["reason"]) for c in changes], [("removed", "GCA_10.1", "not selected")])

    def test_failed_validation_is_an_error(self):
        # Hold out the only strain: nothing is left to find it with.
        write_summary(self.path("inputs/genbank.assembly_summary.txt.gz"), self.genbank[:1])
        result = self.build("2026-01-01")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("validation failed for influenza_a", result.stderr)


if __name__ == "__main__":
    unittest.main()
