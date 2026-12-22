#!/usr/bin/env python3
"""
Build the viral sylph database, keeping a full record of what went into it.

The database is every RefSeq viral genome plus extra GenBank strains of the
viruses RefSeq covers too thinly (sylph only reports genomes at about 95%
identity or closer). What to add, and why, is in the config
(viral_sylph_db.json); this script holds no choices of its own.

Commands:
  build    make a new release from NCBI's current data (or, with --inputs, from
           an earlier release's archived assembly lists)
  rebuild  make an existing release's database again from its genomes.tsv, and
           check every sequence and the database against the recorded checksums
  compare  list the genomes added and removed between two releases

A release is a directory <name>-<date>-c<c>/ holding:
  <release>.syldb         the database
  <release>.manifest.csv  its --species_id_manifest rows
  genomes.tsv.gz          every genome in it: source, taxonomy, sequence checksum
  candidates.tsv.gz       every extra strain considered: kept, or why not
  validation.tsv          the held-out strains' results (see below)
  changes.tsv             differences from --previous, if given
  build.json              date, config, tool versions, git commit, input and
                          output checksums, counts, validation summary
  inputs/                 the assembly lists the genomes were chosen from

Validation: some recent strains are held out, the database is built again
without them by the same rules, and reads simulated from them are profiled.
The same reads against RefSeq alone show what the extra strains add. A build
below a supplement's `min_validation_hit_pct` exits with an error.

Genomes are cached by accession in --cache, so an update downloads only new ones.
Needs NCBI's `datasets` and sylph; sylph can be a container command:
  --sylph "apptainer exec -B /scratch sylph.img sylph"
Use the sylph version the pipeline uses.

Usage:
  build_viral_sylph_db.py build --cache cache/ --out releases/ [--previous releases/OLD]
  build_viral_sylph_db.py rebuild releases/RELEASE --cache cache/ --out rebuilt/
  build_viral_sylph_db.py compare releases/OLD releases/NEW
"""

import argparse
import collections
import concurrent.futures
import csv
import datetime
import gzip
import hashlib
import io
import json
import multiprocessing
import os
import random
import re
import shlex
import shutil
import subprocess
import sys
import tarfile
import tempfile
import urllib.request
import zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from add_lineage_to_manifest import LINEAGE_FIELD, add_lineages, load_merged, load_scientific_names  # noqa: E402

ACCESSION = re.compile(r"GC[AF]_\d+\.\d+")
K = 31  # for comparing strains with each other; the database's own k is in the config
MASK = (1 << (2 * K)) - 1
CODE = {"A": 0, "C": 1, "G": 2, "T": 3}
COMPLEMENT = str.maketrans("ACGTN", "TGCAN")
MANIFEST_FIELDS = ["accession", "organism", "strain", "taxid", "species_taxid", "species_name", LINEAGE_FIELD]
GENOME_FIELDS = MANIFEST_FIELDS + ["source", "release_date", "assembly_name", "genome_size", "sequence_sha256"]
CANDIDATE_FIELDS = ["accession", "source", "strain", "year", "subtype", "status", "closest_kept", "identity_pct"]
CHANGE_FIELDS = ["change", "accession", "source", "strain", "organism", "reason"]
VALIDATION_FIELDS = [
    "accession", "source", "strain", "database", "found", "top_accession", "top_ani_pct", "top_sequence_abundance_pct", "n_hits",
]  # fmt: skip
READ_PAIRS = 3000


def log(message):
    print(message, file=sys.stderr, flush=True)


# ---------------------------------------------------------------- files


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def write_table(path, fields, rows, delimiter="\t"):
    """Rows of dicts to a TSV/CSV; .gz is written without a timestamp, so equal content is an equal file."""
    text = io.StringIO()
    writer = csv.DictWriter(text, fields, delimiter=delimiter, lineterminator="\n", extrasaction="ignore", restval="")
    writer.writeheader()
    writer.writerows(rows)
    data = text.getvalue().encode()
    with open(path, "wb") as fh:
        fh.write(gzip.compress(data, mtime=0) if path.endswith(".gz") else data)


def read_table(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def download(url, path):
    log(f"downloading {url}")
    with urllib.request.urlopen(url, timeout=120) as response, open(path + ".part", "wb") as fh:
        shutil.copyfileobj(response, fh)
        expected = response.headers.get("Content-Length")
        modified = response.headers.get("Last-Modified", "")
    if expected and int(expected) != os.path.getsize(path + ".part"):
        sys.exit(f"error: {url}: incomplete download")
    os.replace(path + ".part", path)
    return modified


def read_summary(path, species=None):
    """An NCBI assembly summary's rows as dicts, optionally only some species taxids."""
    with gzip.open(path, "rt") as fh:
        header = None
        for line in fh:
            if line.startswith("#assembly_accession"):
                header = line.lstrip("#").rstrip("\n").split("\t")
            elif not line.startswith("#"):
                if header is None:
                    sys.exit(f"error: {path}: not an NCBI assembly summary")
                row = dict(zip(header, line.rstrip("\n").split("\t")))
                if species is None or row["species_taxid"] in species:
                    yield row


def archive_summary(source, target, species=None):
    """Gzip a summary into the release, keeping only `species` (GenBank's full list is 150 MB)."""
    column = None
    with open(source, encoding="utf-8") as fh, open(target, "wb") as raw:
        with gzip.GzipFile(fileobj=raw, mode="wb", mtime=0, filename="") as out:
            for line in fh:
                if line.startswith("#assembly_accession"):
                    column = line.rstrip("\n").split("\t").index("species_taxid")
                if line.startswith("#") or species is None or line.split("\t")[column] in species:
                    out.write(line.encode())


# ---------------------------------------------------------------- choosing strains


def rank(accession):
    """A fixed pseudo-random order, so the same assembly list always gives the same choice."""
    return hashlib.sha256(accession.encode()).hexdigest()


def strain_of(row):
    """The strain name: older records have it in organism_name, newer ones in infraspecific_name."""
    strain = row["infraspecific_name"].strip()
    if strain in ("", "na"):
        inner = re.search(r"\((.+)\)\s*$", row["organism_name"])
        return inner.group(1) if inner else "NA"
    return strain.removeprefix("strain=")


def pick_candidates(rows, config, in_refseq):
    """The extra strains each supplement's rules select, as candidate rows."""
    by_species = {s["species_taxid"]: s for s in config["supplements"]}
    excluded = {e["accession"] for e in config["exclude"]}
    groups = collections.defaultdict(list)
    for row in rows:
        supplement = by_species.get(row["species_taxid"])
        accession = row["assembly_accession"]
        if not supplement or accession in in_refseq or accession in excluded:
            continue
        low, high = supplement["genome_size"]
        if row["assembly_level"] != "Complete Genome" or not low <= int(row["genome_size"]) <= high:
            continue
        name = f"{row['organism_name']} {row['infraspecific_name']}"
        year = re.search(r"/((?:19|20)\d\d)(?:\(|\)|\s|$)", name)
        subtype = re.search(r"\((H\d+N\d+)\)", name)
        candidate = {
            "accession": accession,
            "source": supplement["name"],
            "strain": strain_of(row),
            "year": year.group(1) if year else "",
            "subtype": subtype.group(1) if subtype else "",
            "summary": row,
        }
        if "since_year" in supplement:
            if not year or int(year.group(1)) < supplement["since_year"]:
                continue
            groups[(supplement["name"], candidate["year"], candidate["subtype"])].append(candidate)
        else:
            groups[(supplement["name"], "", "")].append(candidate)
    limits = {s["name"]: s for s in config["supplements"]}
    picked = []
    for (name, _, subtype), members in sorted(groups.items()):
        members.sort(key=lambda c: rank(c["accession"]))
        if "since_year" in limits[name]:
            members = members[: limits[name]["per_year_and_subtype" if subtype else "per_year_without_subtype"]]
        picked += members
    return picked


def read_fasta(path):
    with open(path) as fh:
        return [r.partition("\n")[2].replace("\n", "").upper() for r in fh.read().split(">")[1:]]


def sketch_genome(path):
    """(sampled canonical k-mers, % ambiguous bases) of a genome."""
    found = set()
    total = ambiguous = 0
    for seq in read_fasta(path):
        forward = reverse = run = 0
        total += len(seq)
        for base in seq:
            code = CODE.get(base)
            if code is None:
                ambiguous += 1
                run = 0
                continue
            forward = ((forward << 2) | code) & MASK
            reverse = (reverse >> 2) | ((3 - code) << (2 * K - 2))
            run += 1
            if run >= K:
                kmer = min(forward, reverse)
                if (kmer * 0x9E3779B97F4A7C15 & 0xFFFFFFFFFFFFFFFF) >> 61 == 0:  # 1 in 8
                    found.add(kmer)
    return found, 100 * ambiguous / max(total, 1)


def drop_near_copies(candidates, sketches, refseq, config):
    """Set each candidate's status: kept, or near_copy of a RefSeq genome or an
    already-kept candidate. Near-copies would split a sample's reads between
    them. Newest accessions go first, so current strains are the ones kept."""
    index = collections.defaultdict(list)  # k-mer -> kept genomes having it

    def keep(accession):
        for kmer in sketches[accession][0]:
            index[kmer].append(accession)

    for accession in refseq:
        keep(accession)
    for c in sorted(candidates, key=lambda c: c["accession"], reverse=True):
        found, ambiguous = sketches[c["accession"]]
        c.update(closest_kept="", identity_pct="")
        if ambiguous > config["max_ambiguous_pct"] or not found:
            c["status"] = "ambiguous_bases"
            continue
        shared = collections.Counter()
        for kmer in found:
            shared.update(index.get(kmer, ()))
        if shared:
            closest = min(shared, key=lambda a: (-shared[a], a))
            identity = 100 * (shared[closest] / len(found)) ** (1 / K)
            c.update(closest_kept=closest, identity_pct=f"{identity:.2f}")
            if identity >= config["near_copy_identity"]:
                c["status"] = "near_copy"
                continue
        c["status"] = "kept"
        keep(c["accession"])


# ---------------------------------------------------------------- genomes


def genome_path(cache, accession):
    return os.path.join(cache, "genomes", f"{accession}.fna")


def sequence_sha256(path):
    """Checksum of the sequences alone: NCBI sometimes rewords FASTA headers."""
    return hashlib.sha256("\n".join(read_fasta(path)).encode()).hexdigest()


def fetch_batch(datasets, accessions, cache):
    """Download one batch into the cache, checking NCBI's md5s. Whatever it lacks is retried or reported later."""
    with tempfile.TemporaryDirectory(dir=cache) as tmp:
        listing, archive = os.path.join(tmp, "accessions.txt"), os.path.join(tmp, "genomes.zip")
        with open(listing, "w") as fh:
            fh.write("\n".join(accessions) + "\n")
        command = shlex.split(datasets) + ["download", "genome", "accession", "--inputfile", listing]
        command += ["--include", "genome", "--no-progressbar", "--filename", archive]
        result = subprocess.run(command, capture_output=True, text=True)
        if result.returncode or not zipfile.is_zipfile(archive):
            log(f"  a batch of {len(accessions)} failed: {result.stderr.strip()[-200:]}")
            return
        with zipfile.ZipFile(archive) as z:
            md5s = dict(reversed(line.split(None, 1)) for line in z.read("md5sum.txt").decode().splitlines() if line)
            for name in z.namelist():
                match = re.search(r"/(GC[AF]_\d+\.\d+)/[^/]+\.fna$", name)
                if not match:
                    continue
                data = z.read(name)
                if hashlib.md5(data).hexdigest() != md5s.get(name):
                    log(f"  {name}: checksum mismatch")
                    continue
                path = genome_path(cache, match.group(1))
                with open(path + ".part", "wb") as fh:
                    fh.write(data)
                os.replace(path + ".part", path)


def fetch_genomes(accessions, args):
    """Make sure the genomes are cached; returns the accessions NCBI wouldn't give."""
    os.makedirs(os.path.join(args.cache, "genomes"), exist_ok=True)

    def missing():
        return [a for a in accessions if not os.path.exists(genome_path(args.cache, a))]

    for _ in range(3):
        todo = missing()
        if not todo:
            break
        log(f"downloading {len(todo)} genomes ({len(accessions) - len(todo)} already cached)")
        batches = [todo[i : i + 1000] for i in range(0, len(todo), 1000)]
        with concurrent.futures.ThreadPoolExecutor(4) as pool:
            list(pool.map(lambda batch: fetch_batch(args.datasets, batch, args.cache), batches))
    return missing()


def get_taxdump(args, url):
    """The taxonomy dump's directory: --taxdump, else today's, downloaded into the cache."""
    if args.taxdump:
        return args.taxdump
    target = os.path.join(args.cache, f"new_taxdump-{datetime.date.today()}")
    if not os.path.isdir(target):
        archive = target + ".tar.gz"
        download(url, archive)
        os.makedirs(target + ".part", exist_ok=True)
        with tarfile.open(archive) as tar:
            for name in ("names.dmp", "taxidlineage.dmp", "merged.dmp"):
                with tar.extractfile(name) as source, open(os.path.join(target + ".part", name), "wb") as out:
                    shutil.copyfileobj(source, out)
        os.remove(archive)
        os.replace(target + ".part", target)
    return target


# ---------------------------------------------------------------- sylph


def version(command, pattern=r"\d+\.\d+\.\d+"):
    try:
        result = subprocess.run(command, capture_output=True, text=True)
    except OSError as error:
        sys.exit(f"error: can't run {command[0]}: {error.strerror}")
    found = re.search(pattern, result.stdout)
    if result.returncode or not found:
        sys.exit(f"error: `{shlex.join(command)}` failed: {result.stderr.strip()[-300:]}")
    return found.group(0)


def sketch_database(accessions, target, args, config):
    """One thread and paths relative to the cache: anything else changes the file's bytes."""
    with tempfile.TemporaryDirectory(dir=args.cache) as tmp:
        with open(os.path.join(tmp, "genomes.txt"), "w") as fh:
            fh.writelines(f"genomes/{a}.fna\n" for a in accessions)
        here = os.path.basename(tmp)
        command = shlex.split(args.sylph) + ["sketch", "-t", "1", "-k", str(config["sylph"]["k"])]
        command += ["-c", str(config["sylph"]["c"]), "--gl", f"{here}/genomes.txt", "-o", f"{here}/db"]
        result = subprocess.run(command, cwd=args.cache, capture_output=True, text=True)
        if result.returncode or not os.path.exists(os.path.join(tmp, "db.syldb")):
            sys.exit(f"error: sylph sketch failed: {result.stderr.strip()[-500:]}")
        shutil.move(os.path.join(tmp, "db.syldb"), target)


def simulate_reads(genome, prefix):
    """Paired 150 bp reads with 0.4% errors, from a fixed seed."""
    rng = random.Random(1)
    segments = [s for s in (re.sub("[^ACGT]", "N", s) for s in read_fasta(genome)) if len(s) > 420]
    lengths = [len(s) for s in segments]
    with open(prefix + "_1.fq", "w") as first, open(prefix + "_2.fq", "w") as second:
        for i in range(READ_PAIRS):
            segment = rng.choices(segments, lengths)[0]
            size = rng.randint(200, 400)
            start = rng.randrange(len(segment) - size)
            fragment = segment[start : start + size]
            mate = fragment.translate(COMPLEMENT)[::-1]
            if rng.random() < 0.5:
                fragment, mate = mate, fragment
            for out, read in ((first, fragment[:150]), (second, mate[:150])):
                read = "".join(rng.choice("ACGT") if rng.random() < 0.004 else base for base in read)
                out.write(f"@r{i}\n{read}\n+\n{'I' * len(read)}\n")


def validate(candidates, sketches, refseq, refseq_relatives, species, args, config):
    """Profile reads from held-out strains; returns (rows, summary by supplement)."""
    held_out = []
    for supplement in config["supplements"]:
        pool = [c for c in candidates if c["source"] == supplement["name"] and c["status"] != "ambiguous_bases"]
        if "since_year" in supplement and pool:
            newest = max(int(c["year"]) for c in pool)
            pool = [c for c in pool if int(c["year"]) > newest - 3]
        held_out += sorted(pool, key=lambda c: rank("held out " + c["accession"]))[: args.held_out]
    names = {c["accession"] for c in held_out}
    log(f"validating with {len(names)} held-out strains")
    rest = [dict(c) for c in candidates if c["accession"] not in names]
    drop_near_copies(rest, sketches, refseq_relatives, config)
    kept = sorted(c["accession"] for c in rest if c["status"] == "kept")
    rows = []
    with tempfile.TemporaryDirectory(dir=args.cache) as tmp:
        here = os.path.basename(tmp)
        databases = {"refseq_only": refseq, "with_supplements": refseq + kept}
        for name, accessions in databases.items():
            sketch_database(accessions, os.path.join(tmp, f"{name}.syldb"), args, config)

        with multiprocessing.Pool(args.threads) as pool:
            jobs = [(genome_path(args.cache, a), os.path.join(tmp, a)) for a in sorted(names)]
            pool.starmap(simulate_reads, jobs)

        def profile(job):
            candidate, name = job
            a = candidate["accession"]
            out = f"{here}/{a}.{name}.tsv"
            command = shlex.split(args.sylph) + ["profile", "-t", "1", "--estimate-unknown", f"{here}/{name}.syldb"]
            command += ["-1", f"{here}/{a}_1.fq", "-2", f"{here}/{a}_2.fq", "-o", out]
            result = subprocess.run(command, cwd=args.cache, capture_output=True, text=True)
            if result.returncode:
                sys.exit(f"error: sylph profile failed: {result.stderr.strip()[-500:]}")
            hits = read_table(os.path.join(args.cache, out))
            row = dict(candidate, database=name, found="no_hit", n_hits=len(hits))
            if hits:
                top = max(hits, key=lambda h: float(h["Sequence_abundance"]))
                row["top_accession"] = ACCESSION.search(top["Genome_file"]).group(0)
                row["found"] = "yes" if species[row["top_accession"]] == species[a] else "wrong_species"
                row["top_ani_pct"], row["top_sequence_abundance_pct"] = top["Adjusted_ANI"], top["Sequence_abundance"]
            return row

        with concurrent.futures.ThreadPoolExecutor(args.threads) as pool:
            rows = list(pool.map(profile, [(c, name) for c in held_out for name in databases]))
    summary = {}
    for supplement in config["supplements"]:
        mine = [r for r in rows if r["source"] == supplement["name"]]
        n = len(mine) // 2
        found = {d: sum(r["found"] == "yes" for r in mine if r["database"] == d) for d in databases}
        wrong = sum(r["found"] == "wrong_species" for r in mine if r["database"] == "with_supplements")
        minimum = supplement.get("min_validation_hit_pct")
        passed = minimum is None or (n > 0 and 100 * found["with_supplements"] / n >= minimum)
        summary[supplement["name"]] = {
            "held_out": n, "found": found["with_supplements"], "found_refseq_only": found["refseq_only"],
            "wrong_species": wrong, "min_hit_pct": minimum, "passed": passed and not wrong,
        }  # fmt: skip
    return rows, summary


# ---------------------------------------------------------------- commands


def git_state():
    def git(*command):
        return subprocess.run(["git", "-C", HERE, *command], capture_output=True, text=True).stdout.strip()

    return {
        "commit": git("rev-parse", "HEAD") or None,
        "uncommitted_changes": bool(git("status", "--porcelain", "--", HERE)),
        "script_sha256": sha256(os.path.abspath(__file__)),
    }


def changes(old, new):
    """Genomes added and removed between two releases, with the reason where the newer one records it."""
    before = {r["accession"]: r for r in read_table(os.path.join(old, "genomes.tsv.gz"))}
    after = {r["accession"]: r for r in read_table(os.path.join(new, "genomes.tsv.gz"))}
    considered = {r["accession"]: r for r in read_table(os.path.join(new, "candidates.tsv.gz"))}
    rows = []
    for accession in sorted(after.keys() - before.keys()):
        rows.append(dict(after[accession], change="added"))
    for accession in sorted(before.keys() - after.keys()):
        row = dict(before[accession], change="removed")
        c = considered.get(accession)
        if c:
            row["reason"] = c["status"] + (f" of {c['closest_kept']}" if c["status"] == "near_copy" else "")
        else:
            row["reason"] = "no longer in RefSeq" if row["source"] == "refseq" else "not selected"
        rows.append(row)
    return rows, collections.Counter((r["change"], r["source"]) for r in rows), len(before), len(after)


def show_changes(counts, before, after):
    log(f"{before} -> {after} genomes")
    for (change, source), n in sorted(counts.items()):
        log(f"  {change:8} {source:12} {n}")


def build(args):
    with open(args.config) as fh:
        config = json.load(fh)
    tools = {"sylph": version(shlex.split(args.sylph) + ["-V"]), "datasets": version(shlex.split(args.datasets) + ["--version"])}
    tools.update(sylph_command=args.sylph, python=sys.version.split()[0])
    date = args.date or str(datetime.date.today())
    release = f"{config['name']}-{date}-c{config['sylph']['c']}"
    final = os.path.join(args.out, release)
    if os.path.exists(final):
        sys.exit(f"error: {final} already exists")
    os.makedirs(args.cache, exist_ok=True)
    work = final + ".incomplete"
    shutil.rmtree(work, ignore_errors=True)
    os.makedirs(os.path.join(work, "inputs"))

    # 1. The assembly lists.
    wanted_species = {s["species_taxid"] for s in config["supplements"]}
    listed = {e["accession"] for e in config["include"]}
    sources = {}
    for name in ("refseq", "genbank"):
        archived = os.path.join(work, "inputs", f"{name}.assembly_summary.txt.gz")
        if args.inputs:
            shutil.copyfile(os.path.join(args.inputs, os.path.basename(archived)), archived)
            sources[name] = {"copied_from": os.path.abspath(args.inputs)}
        else:
            raw = os.path.join(args.cache, f"{name}.assembly_summary.txt")
            url = config["sources"][name]
            sources[name] = {"url": url, "last_modified": download(url, raw), "sha256": sha256(raw)}
            # Accessions in `include` can be of any species, so then keep GenBank's whole list.
            archive_summary(raw, archived, wanted_species if name == "genbank" and not listed else None)
        sources[name]["archived_sha256"] = sha256(archived)
    summaries = {r["assembly_accession"]: r for r in read_summary(os.path.join(work, "inputs", "refseq.assembly_summary.txt.gz"))}
    excluded = {e["accession"] for e in config["exclude"]}
    refseq = sorted(a for a in summaries if a not in excluded)
    in_refseq = set(summaries) | {r["gbrs_paired_asm"] for r in summaries.values()}
    genbank = list(read_summary(os.path.join(work, "inputs", "genbank.assembly_summary.txt.gz")))

    # 2. The extra strains.
    candidates = pick_candidates(genbank, config, in_refseq)
    summaries.update((c["accession"], c["summary"]) for c in candidates)
    if listed:
        summaries.update((r["assembly_accession"], r) for r in genbank if r["assembly_accession"] in listed)
    if listed - summaries.keys():
        sys.exit(f"error: config `include`: not in NCBI's viral lists: {', '.join(sorted(listed - summaries.keys()))}")
    log(f"{len(refseq)} RefSeq genomes, {len(candidates)} candidate extra strains")
    include = sorted(listed - set(refseq))
    unavailable = set(fetch_genomes(refseq + [c["accession"] for c in candidates] + include, args))
    lost = [a for a in refseq + include if a in unavailable]
    if len(lost) > 0.005 * len(refseq) or unavailable & listed:
        sys.exit(f"error: {len(lost)} required genomes couldn't be downloaded (e.g. {', '.join(lost[:5])}); run again to retry")
    refseq = [a for a in refseq if a not in unavailable]

    species = {a: r["species_taxid"] for a, r in summaries.items()}
    relatives = [a for a in refseq if species[a] in wanted_species] + include
    usable = [c for c in candidates if c["accession"] not in unavailable]
    for c in candidates:
        c["status"] = "unavailable"
    log("comparing strains")
    to_sketch = relatives + [c["accession"] for c in usable]
    with multiprocessing.Pool(args.threads) as pool:
        paths = [genome_path(args.cache, a) for a in to_sketch]
        sketches = dict(zip(to_sketch, pool.map(sketch_genome, paths, chunksize=20)))
    drop_near_copies(usable, sketches, relatives, config)

    # 3. The database and its records.
    source = {a: "refseq" for a in refseq}
    source.update({a: "include" for a in include})
    source.update({c["accession"]: c["source"] for c in usable if c["status"] == "kept" and c["accession"] not in source})
    accessions = sorted(source)
    log(f"sketching {len(accessions)} genomes")
    database = os.path.join(work, f"{release}.syldb")
    sketch_database(accessions, database, args, config)

    taxdump = get_taxdump(args, config["sources"]["taxdump"])
    merged = load_merged(taxdump)
    with multiprocessing.Pool(args.threads) as pool:
        checksums = pool.map(sequence_sha256, [genome_path(args.cache, a) for a in accessions], chunksize=100)
    genomes = []
    for a, checksum in zip(accessions, checksums):
        s = summaries[a]
        genomes.append({
            "accession": a, "organism": s["organism_name"], "strain": strain_of(s), "taxid": s["taxid"],
            "species_taxid": s["species_taxid"], "source": source[a], "release_date": s["seq_rel_date"],
            "assembly_name": s["asm_name"], "genome_size": s["genome_size"], "sequence_sha256": checksum,
        })  # fmt: skip
    names = load_scientific_names(taxdump, {merged.get(g["species_taxid"], g["species_taxid"]) for g in genomes})
    for g in genomes:
        g["species_name"] = names.get(merged.get(g["species_taxid"], g["species_taxid"]), "NA")
    with_lineage = add_lineages(genomes, taxdump)
    write_table(os.path.join(work, "genomes.tsv.gz"), GENOME_FIELDS, genomes)
    write_table(os.path.join(work, "candidates.tsv.gz"), CANDIDATE_FIELDS, sorted(candidates, key=lambda c: c["accession"]))
    write_table(os.path.join(work, f"{release}.manifest.csv"), MANIFEST_FIELDS, genomes, delimiter=",")

    # 4. Does it work, and what changed?
    rows, validation = validate(usable, sketches, refseq + include, relatives, species, args, config)
    write_table(os.path.join(work, "validation.tsv"), VALIDATION_FIELDS, rows)
    previous = None
    if args.previous:
        rows, counts, before, after = changes(args.previous, work)
        write_table(os.path.join(work, "changes.tsv"), CHANGE_FIELDS, rows)
        show_changes(counts, before, after)
        previous = os.path.basename(os.path.normpath(args.previous))
    record = {
        "release": release,
        "built": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
        "previous": previous,
        "code": git_state(),
        "tools": tools,
        "sources": dict(sources, taxdump={f: sha256(os.path.join(taxdump, f)) for f in ("names.dmp", "taxidlineage.dmp", "merged.dmp")}),
        "genomes": dict(collections.Counter(source.values()), total=len(accessions), with_lineage=with_lineage),
        "candidates": dict(sorted(collections.Counter(f"{c['source']}.{c['status']}" for c in candidates).items())),
        "refseq_unavailable": lost,
        "validation": validation,
        "config": config,
        "sha256": {f: sha256(os.path.join(work, f)) for f in sorted(os.listdir(work)) if f != "inputs"},
    }
    with open(os.path.join(work, "build.json"), "w") as fh:
        json.dump(record, fh, indent=2)
        fh.write("\n")
    os.replace(work, final)
    for name, v in validation.items():
        log(f"  {name:12} found {v['found']}/{v['held_out']} held-out strains (RefSeq alone: {v['found_refseq_only']}), {v['wrong_species']} wrong")
    log(f"wrote {final}")
    failed = [name for name, v in validation.items() if not v["passed"]]
    if failed:
        sys.exit(f"error: validation failed for {', '.join(failed)}: don't use this release before looking into it")


def rebuild(args):
    with open(os.path.join(args.release, "build.json")) as fh:
        record = json.load(fh)
    genomes = read_table(os.path.join(args.release, "genomes.tsv.gz"))
    release, config = record["release"], record["config"]
    sylph = version(shlex.split(args.sylph) + ["-V"])
    if sylph != record["tools"]["sylph"]:
        log(f"warning: this is sylph {sylph}; the release was built with {record['tools']['sylph']}")
    accessions = [g["accession"] for g in genomes]
    os.makedirs(args.cache, exist_ok=True)
    unavailable = fetch_genomes(accessions, args)
    if unavailable:
        sys.exit(f"error: NCBI no longer provides {len(unavailable)} genomes: {', '.join(unavailable[:10])}")
    with multiprocessing.Pool(args.threads) as pool:
        checksums = pool.map(sequence_sha256, [genome_path(args.cache, a) for a in accessions], chunksize=100)
    different = [g["accession"] for g, c in zip(genomes, checksums) if c != g["sequence_sha256"]]
    if different:
        sys.exit(f"error: {len(different)} sequences differ from the release's: {', '.join(different[:10])}")
    log(f"all {len(accessions)} sequences match the release")
    os.makedirs(args.out, exist_ok=True)
    failed = []
    for name in (f"{release}.syldb", f"{release}.manifest.csv"):
        path = os.path.join(args.out, name)
        if name.endswith(".syldb"):
            sketch_database(accessions, path, args, config)
        else:
            write_table(path, MANIFEST_FIELDS, genomes, delimiter=",")
        same = sha256(path) == record["sha256"][name]
        log(f"{name}: {'identical to the release' if same else 'DIFFERENT from the release'}")
        if not same:
            failed.append(name)
    if failed:
        sys.exit("error: the genomes are the same but the files differ: a different sylph version, or reworded FASTA headers")


def compare(args):
    rows, counts, before, after = changes(args.old, args.new)
    show_changes(counts, before, after)
    writer = csv.DictWriter(sys.stdout, CHANGE_FIELDS, delimiter="\t", lineterminator="\n", extrasaction="ignore", restval="")
    writer.writeheader()
    writer.writerows(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = ap.add_subparsers(dest="command", required=True)
    tools = argparse.ArgumentParser(add_help=False)
    tools.add_argument("--cache", required=True, help="directory for downloaded genomes, reused between builds (about 1 GB)")
    tools.add_argument("--out", required=True, help="directory to write to")
    tools.add_argument("--sylph", default="sylph", help="sylph command (default: %(default)s)")
    tools.add_argument("--datasets", default="datasets", help="NCBI datasets command (default: %(default)s)")
    tools.add_argument("--threads", type=int, default=4)
    p = commands.add_parser("build", parents=[tools], help="make a new release")
    p.add_argument("--config", default=os.path.join(HERE, "viral_sylph_db.json"), help="(default: %(default)s)")
    p.add_argument("--previous", help="the release this one replaces, to list the changes")
    p.add_argument("--inputs", help="choose from an earlier release's inputs/ instead of NCBI's current lists")
    p.add_argument("--taxdump", help="unpacked NCBI new_taxdump directory (default: download today's)")
    p.add_argument("--held-out", type=int, default=30, help="validation strains per supplement (default: %(default)s)")
    p.add_argument("--date", help="date in the release's name (default: today)")
    p.set_defaults(run=build)
    p = commands.add_parser("rebuild", parents=[tools], help="make an existing release again and check it")
    p.add_argument("release", help="release directory (only build.json and genomes.tsv.gz are needed)")
    p.set_defaults(run=rebuild)
    p = commands.add_parser("compare", help="list the genomes that differ between two releases")
    p.add_argument("old")
    p.add_argument("new")
    p.set_defaults(run=compare)
    args = ap.parse_args()
    args.run(args)


if __name__ == "__main__":
    main()
