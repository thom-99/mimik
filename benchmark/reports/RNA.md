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

### Result

| Run | Length: Mimik | other | Letters: Mimik | other | Place: Mimik | other | Evenness: Mimik | other | GC: Mimik | other |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| SRR34554387 | 1.090 | 0.612 | 4.337 | 6.686 | 0.681 | 0.693 | 0.949 | 1.044 | 6.927 | 8.509 |
| SRR34016256 | 0.423 | 0.311 | 6.184 | 7.117 | 0.279 | 0.401 | 0.101 | 0.224 | 0.431 | 1.447 |
| SRR36864245 | 0.089 | 0.178 | 1.516 | 3.252 | 0.815 | 1.225 | 0.147 | 0.092 | 0.850 | 2.248 |
| SRR36737814 | 0.098 | 0.167 | 1.813 | 2.747 | 1.130 | 1.325 | 0.084 | 0.069 | 0.564 | 0.956 |
| SRR30787386 | 0.611 | 0.744 | 1.852 | 2.540 | 0.295 | 0.645 | 0.121 | 0.051 | 0.648 | 0.825 |
| SRR34720482 | 0.123 | 0.273 | 2.005 | 3.745 | 0.633 | 0.745 | 0.091 | 0.198 | 0.753 | 2.197 |
| SRR38588068 | 0.134 | 0.368 | 1.169 | 2.898 | 0.535 | 0.413 | 0.093 | 0.203 | 0.190 | 1.626 |
| SRR34761023 | 0.148 | 0.230 | 2.025 | 2.900 | 0.448 | 0.716 | 0.009 | 0.150 | 0.493 | 1.133 |
| SRR38403939 | 0.446 | 0.564 | 1.333 | 3.054 | 0.465 | 0.674 | 0.086 | 0.085 | 0.165 | 0.956 |
| SRR34713387 | 0.115 | 0.234 | 7.142 | 7.140 | 0.793 | 1.221 | 0.384 | 0.340 | 1.005 | 1.560 |
| SRR24911581 | 0.331 | 0.208 | 1.529 | 3.745 | 0.173 | 0.541 | 0.103 | 0.110 | 0.228 | 1.626 |
| SRR29154940 | 0.497 | 0.314 | 1.729 | 3.519 | 0.535 | 0.567 | 0.030 | 0.203 | 0.710 | 2.311 |

| Measure | Mimik closer in | Needed | | First round |
|---|---:|---:|---|---:|
| 1. Fragment length | 8 of 12 | 8 | passed, without a run to spare | 9 |
| 2. Letters at read starts | 11 of 12 | 8 | passed | 10 |
| 3. Place along the transcript | 11 of 12 | 8 | passed | 11 |
| 4. Evenness | 7 of 12 | 8 | **failed** by one run (SRR38403939: 0.086 against 0.085) | 4 |
| 5. GC of fragments | 12 of 12 | 8 | passed | 12 |

The fault of the first round is gone: there Mimik was too uneven in 9 of 12 runs, now it is above the real run in 4 and below it in 8, mostly by about 10%. What is
left is the difference between real libraries, which an average one cannot follow. The real runs of this round also differ more from each other than those of the
first (0.174 against 0.064 in the median), which makes the measure easier. So the second result is better, but not by as much as the count alone suggests.

### Errors and a classifier

On up to 1,500 busy transcripts, at places that the real run covers at least 8 times and where it agrees with the reference. "Other real run" is the median distance to
the other 11 runs, as a log ratio. The classifier sees qualities, errors and how they hang together, but not the letters. "Right" is how often it picks the real one of two pairs of reads, 50% would be guessing.

| Run | Wrong letters per Mb, real | Mimik | Distance: Mimik | other real run | Classifier right |
|---|---:|---:|---:|---:|---:|
| SRR34554387 | 5,078 | 2,386 | 0.76 | 1.18 | 96% |
| SRR34016256 | 6,442 | 2,365 | 1.00 | 1.42 | 98% |
| SRR36864245 | 1,558 | 2,070 | 0.28 | 0.35 | 66% |
| SRR36737814 | 1,491 | 1,910 | 0.25 | 0.32 | 78% |
| SRR30787386 | 1,954 | 2,174 | 0.11 | 0.30 | 81% |
| SRR34720482 | 1,893 | 1,749 | 0.08 | 0.32 | 89% |
| SRR38588068 | 2,204 | 1,415 | 0.44 | 0.42 | 84% |
| SRR34761023 | 1,083 | 1,250 | 0.14 | 0.56 | 69% |
| SRR38403939 | 1,442 | 1,957 | 0.31 | 0.30 | 77% |
| SRR34713387 | 2,616 | 1,958 | 0.29 | 0.60 | over 99% |
| SRR24911581 | 1,243 | 1,684 | 0.30 | 0.42 | 70% |
| SRR29154940 | 1,064 | 1,571 | 0.39 | 0.58 | 87% |

- **The error rate passes.** In the median Mimik is 0.30 away and another real run 0.42, so 0.71 times as far. On DNA it was 0.77 (0.48 to 1.22) for NovaSeq 6000.
- **Wrong letters at read starts** now look as in real runs. At the 3' end of the fragment 5.5% of the first bases are wrong in the median real run and 4.0% in Mimik, at the sixth
  base 0.36% and 0.33%. At the other end it is 0.5% and 0.9%.
- **The classifier recognises Mimik's reads 83% of the time in the median.** That is about as often as it tells two real runs apart. This was measured afterwards, for the nine pairs of
  test runs that share machine and read length: 80% to over 99%, 86% in the median. For 6 of the 10 runs in these pairs Mimik is harder to tell from the run than another real run is, for 4 it is easier
  (SRR34016256, SRR34713387, SRR38588068, SRR29154940). It does not decide, as the rule says.
- **Mimik lacks the letters that some kits add.** In SRR34016256 most fragments carry one more T at either end. In SRR34713387 the first three bases at one end
  are wrong in three of four fragments, as often as letters drawn by chance would be. The classifier knows these two at once.
- **Short insertions and deletions** are too rare. Real runs have 167 inserted and 146 deleted bases per Mb in the median, Mimik 71 and 68. Part of them may be
  true differences between the sample and the reference, which the check cannot always tell apart.

## Other simulators

Done after the second test, on the same 12 runs, with the program of that test. (It was made 9% faster afterwards. All 12 runs, and 4 other ways of use, give the same files byte for byte.) Each simulator got the same expression, as many pairs, and went through the same steps.

- **Mimik** saw nothing of the run but its machine, read length and strandedness.
- **[Polyester](https://github.com/alyssafrazee/polyester)** got the fragment lengths of the run itself. It was tried as it comes, where every place of a transcript is equally likely, and with its
  option for uneven coverage (`bias = "rnaf"`). Its reads are 100 bases long and have no qualities.
- **[RSEM](https://github.com/deweylab/RSEM) 1.3.1** learned from 500,000 pairs of the very run it was then compared with, lengths, errors, qualities and expression. It was tried as it comes, and with
  `--estimate-rspd`, which learns the place along the transcript too. Its simulator stops with an error on SRR29154940, so it has 11 runs.
  The packaged one (Bioconda) writes reads of N only, so the same version was built from its source.

So both had help from the run, and Mimik had none. Median distance to the run, and in brackets how often that is closer than another real run (the median of their distances is in the last line):

| | Fragment length | Letters at starts | Place | Evenness | GC |
|---|---:|---:|---:|---:|---:|
| **Mimik** | 0.240 (8 of 12) | **1.83** (11) | 0.535 (11) | **0.097** (7) | 0.61 (12) |
| Polyester, as it comes | **0.016** (12 of 12) | 4.40 (2) | 0.435 (12) | 0.284 (2) | 0.97 (11) |
| Polyester, `rnaf` | **0.016** (12 of 12) | 4.42 (2) | 1.335 (0) | 0.125 (7) | 1.08 (10) |
| RSEM, as it comes | 0.032 (11 of 11) | 3.89 (5) | **0.428** (10) | 0.283 (3) | 0.81 (11) |
| RSEM, `--estimate-rspd` | 0.034 (11 of 11) | 3.91 (5) | 0.713 (5) | 0.119 (7) | **0.37** (11) |
| *Another real run* | 0.292 | 3.39 | 0.683 | 0.174 | 1.59 |

- **Mimik is best in the letters at read starts,** which the other two do not imitate, and in evenness, there only just.
- **The others are best in fragment length,** as they were given those of the run. In place and GC, settings of theirs are a little closer as well.
- **No setting of the others is good at both place and evenness.** With every place equally likely the coverage is much too even. With uneven coverage switched on, the place along the transcript gets worse.
  Mimik is closer than another real run in 11 and 7 of 12 there.

**The reads themselves.** Same check as above, on the 11 runs that RSEM could do. Polyester has no qualities, so it was left out.

| | Distance in wrong letters | Times as many as real | Classifier right |
|---|---:|---:|---:|
| **Mimik** | 0.29 | 1.1 | 81% |
| RSEM | 0.83 | 2.3 | 99% |

Mimik is harder to recognise in all 11 runs, and its error rate is closer in 10. SRR34016256 is the exception. RSEM writes no insertions or deletions.

**Is the expression found again?** Salmon read the simulated pairs, and its TPM were held against those that went in. "Off" is the share of transcripts or genes that are wrong by more than a factor of 2.

| | Transcripts: Spearman | off | Genes: Spearman | off |
|---|---:|---:|---:|---:|
| Mimik | 0.921 | 11.7% | 0.958 | 3.7% |
| Polyester, as it comes | 0.911 | 7.9% | 0.968 | 2.5% |
| Polyester, `rnaf` | 0.823 | 15.4% | 0.962 | 3.0% |
| RSEM, as it comes | 0.958 | 3.2% | 0.979 | 1.2% |
| RSEM, `--estimate-rspd` | 0.938 | 6.5% | 0.976 | 1.7% |

**This part of the rule is not met in full.** It asks that the expression is found again at least as well from Mimik's reads as from those of Polyester. For transcripts that holds against `rnaf`
in both numbers, and against Polyester as it comes only in Spearman. For genes it does not hold, by about one point in a hundred. Part of the reason is that even coverage makes
the work of Salmon easier: both simulators do worse once their uneven coverage is switched on. The other part is a limit of Mimik: short transcripts get too few
reads, which shifts all others where a run has many of them (SRR34554387, mostly small RNA).

## Changes of 1 January 2027, after both tests

The 12 runs of the second round serve here as well. They taught nothing, but they are no longer a fresh test.

### Short transcripts

Salmon and Kallisto expect more reads from transcripts that are hardly longer than a fragment than RSEM does. Mimik followed the rule of RSEM for every table. Now it follows the tool that made the
table. Reads of transcripts by length, as a multiple of the real run, summed over the 12 runs:

| | up to 150 | 150 to 200 | 200 to 300 | 300 to 500 | 500 to 1000 | longer |
|---|---:|---:|---:|---:|---:|---:|
| Before | 0.03 | 0.10 | 0.39 | 0.83 | 1.01 | 1.03 |
| Now | 0.70 | 0.73 | 0.50 | 0.88 | 1.00 | 1.03 |
| Now, told the mean fragment length of the run | 0.95 | 1.30 | 0.73 | 1.01 | 1.03 | 1.01 |

### Fragment length

`--fragment-length` stretches the usual lengths to a mean. Told the mean of each run, the median distance falls from 0.258 to 0.060, where another real run is 0.339 away. It is closer than
another real run in all 12 runs, and in 6 without the option. This is no test of realism, as Mimik is told something of the run.

### Is the expression found again? Three programs

On four runs (SRR34016256, SRR24911581, SRR36737814, SRR34761023), Salmon and Kallisto read 500,000 pairs of each simulator, and RSEM 200,000. Share of genes that are wrong by more than a factor of 2, mean of the four runs:

| Read by | Mimik before | With the new rule for short ones | And with steps (now) | Polyester, as it comes | RSEM, as it comes |
|---|---:|---:|---:|---:|---:|
| Salmon | 4.8% | 4.6% | 4.8% | 3.9% | 2.2% |
| Kallisto | 5.2% | 4.9% | 4.8% | 4.1% | 2.3% |
| RSEM | 5.5% | 5.5% | 5.6% | 3.9% | 2.8% |
| Salmon, single transcripts | 13.9% | 13.7% | 16.7% | 12.1% | 8.2% |
| Kallisto, single transcripts | 13.8% | 14.0% | 16.9% | 11.6% | 7.6% |
| RSEM, single transcripts | 13.9% | 13.7% | 17.6% | 12.0% | 9.4% |
| Salmon, genes up to 300 bases only | 71% | 19% | 5% | 36% | 47% |
| Kallisto, genes up to 300 bases only | 72% | 35% | 19% | 51% | 70% |

- **Over all genes Mimik stays behind the others.** Their coverage is smoother than that of real runs (see halves below), and smooth coverage is easier to read.
- **Steps make single transcripts harder to tell apart,** by 3 to 4 points, and leave genes as they were. Transcripts of one gene often differ only at their ends, and there the steps are. How often the tools are wrong on real runs cannot be measured this way, as nobody knows the truth there.
- **Short genes are found again better than before.** But there are only 31 of them in the four runs together (14 for RSEM's reads), so the last two rows say little about the others. An earlier version of this page said 31 in each run, which was wrong.
- RSEM as a reader was given tables in its own rule, which Mimik followed before as well.

### Time

The reasons to refuse a fragment are now tried from quick to slow, and large ones are capped together. That takes 39 tries for each fragment instead of 123. On one thread, 60,000 pairs take 13.6 s instead of 16.6 s, and the same number of DNA pairs 11.3 s.

A million pairs with 6 threads, laptop on mains and otherwise idle, two turns each: 31 and 34 seconds now, 41 and 40 with the program of the second round, and 27 for as many DNA pairs. With one thread it is 129 seconds. One and six threads write the same files.

### RNA that starts late or ends early

In the 12 runs of the second round, 17% of transcripts have two halves whose numbers of fragments differ by more than a factor of 2 (of those with 100 fragments or more and 1,000 bases or more). In Mimik it was 7%, in Polyester and RSEM 2%. The typical transcript was already right. What was missing are
the few with a clear step, where most of the RNA begins behind the annotated start or stops before the annotated end. The same transcripts have it in different laboratories (correlation 0.56), so it belongs to the gene more than to the library.

The step of each transcript with 200 fragments or more was measured in the 28 teaching runs: where it lies, and what share of the molecules reaches beyond it. 37% of transcripts have one at the start that fewer than 35% of the molecules pass, and 31% one at the end. Each transcript in Mimik borrows the steps of a real one of
similar length. What steps do to the average course is taken out of that, and the lumps were set again, as part of them had been steps. On six teaching runs, 18.4% of Mimik's transcripts now have uneven halves, and 18.5% of the real ones.

On the 12 runs of the second round, no longer a fresh test, the program now does this:

| Closer than another real run in | Length | Letters | Place | Evenness | GC | Halves |
|---|---:|---:|---:|---:|---:|---:|
| Before | 8 of 12 | 11 | 11 | 7 | 12 | 6 |
| Now | 8 of 12 | 12 | 10 | 8 | 12 | 5 |

The median share of transcripts with uneven halves is 17% in these runs, and 18% in Mimik, where it was 7%. Still Mimik is closer than another real run in only 5 of 12. Real runs go from 7 to 54%, and Mimik always writes a usual library, 15 to 23% except in one run with 11 such transcripts.

## Third round, written on 1 January 2027 at 19:05 before its runs were fetched

The second round was meant to be the last. But since then Mimik has changed in what the test measures: short transcripts, true starts and ends, and lumps. So it needs runs that nobody has looked at.

- **12 new runs** (SRR34402175, SRR30239391, SRR39413633, SRR30796469, SRR38880494, SRR36677920, SRR40253476, SRR37895913, SRR38561058, SRR34656809, SRR39781890, SRR36873091): for each machine and species the first ones in the order drawn on 31 December that were never fetched. 6 are human and 6 mouse. For mouse on NextSeq 2000 none was left, and SRR36985191 was passed over again, as its project teaches.
- **The program** is that of commit `9ff6bea`, which was frozen for the test of bacteria. Nothing is changed after these runs were compared.
- **Measures 1 to 5 and the rule** are the same: closer to the run than another real run is, in at least 8 of 12.
- **A sixth measure, by the same rule:** halves, the share of transcripts whose two halves differ by more than a factor of 2, on the transcripts that both have.

### Result

| Measure | Mimik closer in | | Median distance of Mimik | Of another real run |
|---|---:|---|---:|---:|
| 1. Fragment length | 7 of 12 | **failed by one** | 0.226 | 0.219 |
| 2. Letters at read starts | 12 of 12 | passed | 1.75 | 2.60 |
| 3. Place along the transcript | 8 of 12 | passed | 0.445 | 0.727 |
| 4. Evenness | 6 of 12 | **failed by two** | 0.057 | 0.051 |
| 5. GC of fragments | 11 of 12 | passed | 0.696 | 1.381 |
| 6. Halves | 8 of 12 | passed | | |

| Run | length: Mimik | other | letters: Mimik | other | place: Mimik | other | evenness: Mimik | other | GC: Mimik | other | halves: Mimik | other |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| SRR34402175 | 0.060 | 0.174 | 1.543 | 2.603 | 0.441 | 0.599 | 0.050 | 0.051 | 1.143 | 1.785 | 3.6 | 4.1 |
| SRR30239391 | 0.321 | 0.274 | 1.839 | 2.980 | 0.142 | 0.499 | 0.016 | 0.051 | 0.323 | 1.242 | 10.6 | 9.2 |
| SRR39413633 | 0.151 | 0.258 | 2.169 | 2.986 | 0.448 | 0.506 | 0.017 | 0.019 | 0.751 | 2.077 | 1.7 | 3.1 |
| SRR30796469 | 0.082 | 0.226 | 1.377 | 2.539 | 0.768 | 1.279 | 0.060 | 0.047 | 1.287 | 3.168 | 9.2 | 9.3 |
| SRR38880494 | 0.071 | 0.241 | 1.761 | 2.772 | 1.679 | 1.395 | 0.174 | 0.065 | 1.111 | 0.825 | 34.9 | 24.7 |
| SRR36677920 | 0.088 | 0.159 | 2.323 | 2.916 | 0.277 | 0.785 | 0.116 | 0.058 | 0.623 | 1.067 | 0.1 | 10.7 |
| SRR40253476 | 0.291 | 0.213 | 1.741 | 2.479 | 1.647 | 1.620 | 0.188 | 0.198 | 0.969 | 1.521 | 32.2 | 35.7 |
| SRR37895913 | 0.271 | 0.197 | 1.762 | 2.603 | 0.357 | 0.669 | 0.045 | 0.023 | 0.406 | 1.603 | 7.0 | 5.3 |
| SRR38561058 | 0.208 | 0.181 | 0.947 | 2.081 | 0.530 | 0.476 | 0.042 | 0.052 | 0.414 | 0.825 | 9.7 | 10.7 |
| SRR34656809 | 0.627 | 0.778 | 1.409 | 2.533 | 0.275 | 0.825 | 0.077 | 0.019 | 0.273 | 0.876 | 4.9 | 14.3 |
| SRR39781890 | 0.244 | 0.191 | 1.142 | 2.246 | 0.897 | 0.785 | 0.054 | 0.058 | 0.641 | 0.670 | 17.9 | 16.4 |
| SRR36873091 | 0.323 | 0.441 | 6.232 | 6.543 | 0.290 | 0.506 | 0.074 | 0.052 | 0.941 | 2.567 | 3.2 | 5.3 |

**Four measures passed and two failed.** In fragment length and evenness, Mimik is about as far from a run as another real run is, not closer. These runs are also more alike in evenness than those of the second round were (0.051 apart, there 0.174).
Halves passed: in the median 16% of Mimik's transcripts have them uneven, and 17% of the real ones. But Mimik always stays between 14 and 20%, while three of these runs have 33 to 50%.

For information, the program from before steps and the new lumps (commit `9fbafdb`) on the same 12 runs:

| Closer than another real run in | Length | Letters | Place | Evenness | GC | Halves |
|---|---:|---:|---:|---:|---:|---:|
| Before | 7 of 12 | 12 | 8 | 4 | 11 | 4 |
| Now | 7 of 12 | 12 | 8 | 6 | 11 | 8 |

So the change brought Mimik closer in the two measures it was made for, and cost nothing in the others. In the median, 6.5% of transcripts had uneven halves before.

Nothing was changed after this test.
