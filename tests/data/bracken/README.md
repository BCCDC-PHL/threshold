# Bracken test data

Made-up taxonomy of two genera and three species, _Alphus major_ (taxid 11), _Alphus minor_ (12) and _Betus solus_ (21), each with a random 20 kb genome. The two _Alphus_ genomes share 80% of their sequence, so kraken2 can place most of their reads only at the genus.

- `S1.mini.kraken2.report.txt`: the kraken2 report of 2000 simulated 150 bp read pairs, 60% _A. major_, 10% _A. minor_, 20% _B. solus_ and 10% random. kraken2 alone gives _A. major_ 21.5% of the reads.
- `pure.mini.kraken2.report.txt`: the same for _A. major_ alone. kraken2 gives it 38% at species.
- `strain.mini.kraken2.report.txt`: `pure` edited by hand so that a strain (taxid 111) has 700 of the species' 757 read pairs.
- `*.bracken.report.txt`: `bin/run_bracken.py` on those reports (`strain`: a copy of `pure`).
- `few.mini.kraken2.report.txt`: the same with only 2 classified pairs.
- `distributions/`: the database's k-mer distributions, made with `kmer2read_distr` and `generate_kmer_distribution.py` (the last steps of `bracken-build`).
- `clean.fastp.json`: the part of a fastp report that is used, for reads of 148 bp on average.
