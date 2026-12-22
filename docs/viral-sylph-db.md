# BCCDC-PHL/threshold: Building the viral sylph database

`scripts/build_viral_sylph_db.py` builds the viral sylph database and records what went into it, so that a release can be explained, rebuilt and updated.

## What's in it

- Every RefSeq viral genome.
- Extra GenBank strains of the viruses RefSeq covers too thinly. sylph only reports genomes at about 95% identity or closer, and RefSeq often has a few old strains of fast-changing viruses: influenza B is only B/Lee/1940.

[`scripts/viral_sylph_db.json`](../scripts/viral_sylph_db.json) holds every choice: which viruses get extra strains and why, how many per year, and how alike two strains can be before one is dropped as a near-copy. Change what the database contains by changing that file in a pull request, not with command-line options.

- To add a virus, add an entry to `supplements`. Those with `since_year` take a sample of strains per year (the year must end the strain name, as it does for influenza); those without take every complete genome.
- To add or keep out single genomes, use `include` and `exclude`, with a reason: `{ "accession": "GCA_...", "why": "..." }`.

## Making a release

It needs Python 3, NCBI's [`datasets`](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/command-line-tools/download-and-install/) and sylph. Use the sylph version the pipeline uses; it can be a container command.

```bash
python3 scripts/build_viral_sylph_db.py build \
    --cache viral_cache/ \
    --out viral_releases/ \
    --previous viral_releases/viral-refseq-flu-hcv-2026-12-22-c100 \
    --sylph "apptainer exec -B $PWD docker://community.wave.seqera.io/library/sylph:1.0.0--b822039f65b5f44e sylph" \
    --threads 8
```

Leave out `--previous` if there is no earlier release. Genomes stay in `--cache`, so the next update only downloads new ones; it is safe to delete.

Each release is a new directory, never overwritten:

| File                     | What it's for                                                                                        |
| ------------------------ | ---------------------------------------------------------------------------------------------------- |
| `<release>.syldb`        | The database, for `--sylph_db` or `--project_sylph_dbs`                                              |
| `<release>.manifest.csv` | Its rows for `--species_id_manifest`; combine with others using `scripts/merge_species_manifests.py` |
| `genomes.tsv.gz`         | Every genome in the database: where it came from, its taxonomy, and a checksum of its sequence       |
| `candidates.tsv.gz`      | Every extra strain considered: kept, or why not (for a near-copy, of which genome)                   |
| `validation.tsv`         | How each held-out strain did                                                                         |
| `changes.tsv`            | Genomes added and removed since `--previous`                                                         |
| `build.json`             | Date, config, tool versions, git commit, checksums, counts and validation summary                    |
| `inputs/`                | The NCBI assembly lists the genomes were chosen from                                                 |

## Validation

Every build tests itself. It sets aside 30 strains per supplemented virus (influenza: from the last three years), builds the database again without them by the same rules, and profiles reads simulated from them. The same reads against RefSeq alone show what the extra strains add.

If fewer strains than the config's `min_validation_hit_pct` are found, or any gets the wrong species, the build ends with an error and the release shouldn't be used. HCV has no minimum: many strains are too different from every genome in GenBank for sylph to report, so **no hit does not rule out HCV**.

The reads are simulated from single, complete genomes. The test shows that a strain is within reach of the database, not how the pipeline does on low-depth or mixed samples.

## Keeping a record

Commit `build.json` and `genomes.tsv.gz` of every release in use to [`scripts/viral_sylph_db_releases/`](../scripts/viral_sylph_db_releases)`<release>/`. Those two small files are enough to make the database again if every other copy is lost:

```bash
python3 scripts/build_viral_sylph_db.py rebuild \
    scripts/viral_sylph_db_releases/viral-refseq-flu-hcv-2026-12-22-c100 \
    --cache viral_cache/ --out rebuilt/ --sylph "apptainer exec -B $PWD docker://community.wave.seqera.io/library/sylph:1.0.0--b822039f65b5f44e sylph"
```

It downloads those exact genomes, checks each sequence, and says whether the database is identical to the release, byte for byte. It can only fail if NCBI withdraws a genome completely, so keep the `.syldb` itself somewhere backed up as well.

To see what differs between two releases: `build_viral_sylph_db.py compare OLD NEW`. To repeat the choice of strains from a release's own assembly lists, for example to try a config change on its own: `build --inputs OLD/inputs`.

## When to update

Once a year, before the influenza season, is a reasonable default. Update sooner if influenza samples start getting `no_hit`, or `sylph_top_adjusted_ani_pct` drifts down towards 95.
