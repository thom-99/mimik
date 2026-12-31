# Rule for RNA mode, written on 31 December 2026 before any simulated RNA read was compared with a real one

Runs: 29 public runs of 29 studies, drawn by chance ([rna.json](../records/rna.json)). 17 teach, 12 test. The library file (fragment lengths, letters at the ends, GC,
place along the transcript, lumps) is learned from the teaching runs alone and then frozen. Nothing is changed after the test runs were compared, except
faults that make a result invalid, which are named.

For every test run: Salmon tells the expression of the real run. Mimik writes as many pairs from it, with the same read length and strandedness, by the model
of the same machine. Real and simulated reads go through the same steps.

**Measures**, each a distance between two sets of reads (0 = equal):
1. fragment length: mean absolute difference of the quantiles (5 to 95%), in bases, over the median of the real run
2. letters at read starts: mean absolute difference of the share of each letter over the first 15 cycles, both mates, in points
3. place along the transcript: mean absolute difference of the share of fragments in 20 equal parts, over the main transcripts
4. evenness: median over transcripts of the variation (CV) of depth, absolute log ratio
5. GC of fragments: mean absolute difference of the quantiles, in points
6. expression: how far Salmon's TPM from simulated reads lies from the table that went in (Spearman and share of transcripts off by a factor of 2)

**Pass** for measures 1 to 5: Mimik lies closer to the test run than another real run does (the median distance to the other test runs of the same species), in
at least two thirds of the test runs. The usual library cannot match one run's own habits, so nothing closer is asked.

**Correctness**, all needed: every origin in the names is right, both routes give the same reads, counts in the table equal the reads in the files,
count per transcript follows TPM times what it offers, strand as asked, same reads at any number of threads, `mimik dna` unchanged byte for byte.

**Expression** (6) has no real counterpart: it is reported, and must be at least as good for Mimik as the same Salmon on Polyester reads, if there is time.

**Reads themselves:** the error rate of simulated reads on transcripts lies as near to the real run as on DNA (within the spread of DNA test runs).
A classifier is reported and does not decide, as it has no earlier RNA result to be held against.

## First round

Distances from the run, smaller is closer. "Other" is the median distance to the other real test runs of the same species.

| Run | Length: Mimik | other | Letters: Mimik | other | Place: Mimik | other | Evenness: Mimik | other | GC: Mimik | other |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| SRR27034618 | 0.032 | 0.137 | 2.189 | 2.344 | 0.352 | 0.441 | 0.235 | 0.066 | 1.317 | 1.867 |
| SRR36866401 | 0.445 | 0.392 | 1.623 | 1.995 | 0.539 | 0.633 | 0.156 | 0.018 | 0.658 | 1.702 |
| SRR30727214 | 0.131 | 0.290 | 1.508 | 1.835 | 0.319 | 0.476 | 0.109 | 0.086 | 0.876 | 1.229 |
| SRR32995021 | 0.200 | 0.288 | 1.451 | 1.578 | 0.695 | 0.840 | 0.092 | 0.017 | 0.807 | 1.222 |
| SRR35427299 | 0.114 | 0.194 | 1.351 | 2.310 | 0.237 | 0.291 | 0.154 | 0.044 | 0.480 | 1.370 |
| SRR39470483 | 0.095 | 0.230 | 1.113 | 1.906 | 0.423 | 0.441 | 0.257 | 0.083 | 0.296 | 1.388 |
| SRR36261818 | 0.146 | 0.239 | 1.363 | 1.415 | 1.301 | 1.303 | 0.924 | 1.018 | 0.698 | 1.569 |
| DRR901180 | 0.096 | 0.201 | 1.741 | 1.713 | 0.204 | 0.551 | 0.097 | 0.031 | 0.296 | 1.207 |
| SRR37487432 | 0.191 | 0.179 | 2.626 | 3.592 | 0.305 | 0.390 | 0.224 | 0.052 | 0.436 | 1.388 |
| SRR36876266 | 0.290 | 0.279 | 2.595 | 2.310 | 2.679 | 2.672 | 0.397 | 0.543 | 2.316 | 5.317 |
| SRR25951509 | 0.573 | 0.647 | 1.520 | 2.127 | 0.563 | 0.779 | 0.058 | 0.133 | 0.224 | 0.956 |
| SRR30541652 | 0.369 | 0.436 | 1.339 | 1.835 | 0.159 | 0.500 | 0.018 | 0.061 | 0.368 | 0.956 |

| Measure | Mimik closer in | Needed | |
|---|---:|---:|---|
| 1. Fragment length | 9 of 12 | 8 | passed |
| 2. Letters at read starts | 10 of 12 | 8 | passed |
| 3. Place along the transcript | 11 of 12 | 8 | passed |
| 4. Evenness | 4 of 12 | 8 | **failed** |
| 5. GC of fragments | 12 of 12 | 8 | passed |

Mimik covered transcripts too unevenly, by about 15%. Named faults of the test script: one run has reads of 151 bases and its model writes at most 150, so 150 were taken. For
SRR36876266 only 32% of the reads are of human RNA, but it stayed in the test, as the draw was fixed.

## Second round, written on 31 December 2026 at 23:27 before its runs were fetched

The first test failed in evenness (4 of 12, needed 8) and passed in the other four measures. The cause was found on runs that were already used: the lumps were
set by the mean unevenness over transcripts, which a few extreme transcripts decide in real runs. The typical real transcript is about half as uneven.

- The measure of what is left is now the **median over transcripts**, and the lumps are set by it.
- The 12 runs of the first test have served as a test and now teach as well.
- **12 new runs** test, the next ones in the order that was drawn before any read was seen (6 human, 6 mouse. For mouse on NextSeq 2000 none was left. SRR36985191 was passed over before it was fetched, as its project teaches already).
- **Primer errors were added** while the new runs were being fetched, before any of them was compared. In real runs the first six bases of a read are often wrong,
  as the primers of the library stick to RNA where they do not quite fit. In the median of 28 teaching runs 3.7% of the first bases were wrong at the 3' end
  of the fragment and 0.6% at the other end, falling to 0.2% and 0.06% at the sixth. They are measured apart from the five measures of the rule.
- One run of the first test no longer serves: SRR36876266 does not teach, as two thirds of its reads are not human, with bacterial ribosomal RNA among the most
  frequent. So 28 runs teach.
- Measures, rule and correctness checks stay as they are. Both rounds are reported, and there is no third one.
