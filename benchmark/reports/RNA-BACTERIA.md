# RNA of bacteria

## Rule, written on 1 January 2027 at 18:49, before any of the 12 test runs was looked at

**Runs.** From all bacterial paired RNA-Seq runs of machines that Mimik has a model for, 24 were drawn by chance: one for each study, laboratory and species
([rna-bacteria.json](../records/rna-bacteria.json)). 12 teach and 12 test. Of each run a million pairs from its middle were fetched. Runs count as bacterial RNA-Seq by what their
authors wrote. Left out were those whose description names small RNA, capture, single cells, several species at once, or another method than plain RNA-Seq.

**What is frozen.** The bacterial library (fragment lengths, end letters, GC, place, lumps, steps), the chance that neighbouring genes share an RNA, and how far RNA reaches
beyond its genes, all from the teaching runs alone. Wrong letters near primers are those learned from human and mouse runs.

The program is that of commit `9ff6bea`, frozen at 18:59, when five of the test runs were on the disk, unread.

**Steps.** Adapters off (fastp), pairs onto the genome (minimap2), expression of genes by Salmon on the genes of the annotation. Mimik gets the genome, the annotation of NCBI, this expression,
the read length, the strandedness and the model of the same machine, and nothing else of the run. Its pairs go through the same steps. Ribosomal, transfer and other stable RNA is left out on both sides.

**Measures**, each a distance from the real run (0 = equal). The first five are those of [RNA.md](RNA.md), from fragments within one gene:

1. fragment length
2. letters at read starts
3. place along the gene
4. evenness of depth
5. GC of fragments, as the difference to the GC of the gene, as species differ
6. halves: share of genes whose two halves differ by more than a factor of 2 in fragments
7. genes: share of fragments within one gene, over the edge of a gene, and on two genes or more, half the sum of the differences, in points

**Pass** for each measure: Mimik lies closer to the run than another real run does (the median distance to the other 11 test runs), in at least 8 of 12 runs. All seven are reported, together with the same
numbers for Mimik without `--bacteria`. Nothing is changed after the test runs were compared, except faults that make a result invalid, which are named.

## Result of the first round

| Measure | Mimik closer in | | Without `--bacteria` |
|---|---:|---|---:|
| 1. Fragment length | 8 of 12 | passed | 8 |
| 2. Letters at read starts | 12 of 12 | passed | 12 |
| 3. Place along the gene | 9 of 12 | passed | 4 |
| 4. Evenness | 5 of 12 | **failed** | 11 |
| 5. GC of fragments | 11 of 12 | passed | 11 |
| 6. Halves | 4 of 12 | **failed** | 9 |
| 7. One gene, an edge, or several | 11 of 12 | passed | 1 |

Smaller is closer. "Other" is the median distance to the other 11 test runs.

| Run | length: Mimik | other | letters: Mimik | other | place: Mimik | other | evenness: Mimik | other | GC: Mimik | other | halves: Mimik | other | genes: Mimik | other |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| SRR26103130 | 0.25 | 0.369 | 3.29 | 5.9 | 0.813 | 0.833 | 0.0231 | 0.221 | 0.41 | 0.654 | 1.92 | 17.5 | 26 | 17.6 |
| SRR23869311 | 0.0662 | 0.146 | 3.71 | 4.59 | 0.348 | 0.497 | 0.227 | 0.128 | 0.0848 | 0.296 | 15.4 | 10.1 | 2.49 | 7.69 |
| SRR27146347 | 0.191 | 0.296 | 1.95 | 6.37 | 0.522 | 0.442 | 0.0235 | 0.238 | 0.163 | 0.372 | 9.43 | 13.4 | 2.88 | 9.26 |
| SRR19308056 | 0.0768 | 0.215 | 1.78 | 4.43 | 0.51 | 0.5 | 0.194 | 0.128 | 0.173 | 0.446 | 7.8 | 6.42 | 2.14 | 7.69 |
| SRR32632118 | 0.0834 | 0.204 | 2.01 | 3.45 | 0.156 | 0.442 | 0.282 | 0.2 | 0.0913 | 0.34 | 16.2 | 9.24 | 9.48 | 10.3 |
| SRR32153960 | 0.246 | 0.183 | 2.62 | 4.76 | 0.362 | 0.389 | 0.0099 | 0.213 | 0.216 | 0.26 | 6.28 | 10.4 | 6.22 | 7.05 |
| SRR39468923 | 0.224 | 0.186 | 1.91 | 6.69 | 0.488 | 0.556 | 0.341 | 0.176 | 0.329 | 0.315 | 8.11 | 7.78 | 4.07 | 7.19 |
| SRR39971087 | 0.145 | 0.232 | 4.23 | 4.59 | 0.939 | 0.94 | 0.118 | 0.137 | 0.0632 | 0.354 | 7.59 | 21.6 | 3.17 | 9.47 |
| SRR31914310 | 0.325 | 0.283 | 1.7 | 4.6 | 0.346 | 0.31 | 0.332 | 0.16 | 0.431 | 0.53 | 26.9 | 7.93 | 6.77 | 10 |
| SRR28537867 | 0.0966 | 0.172 | 1.69 | 5.95 | 0.379 | 0.596 | 0.233 | 0.128 | 0.174 | 0.519 | 16.9 | 6.12 | 2.58 | 8.24 |
| SRR24888056 | 0.106 | 0.193 | 2 | 3.85 | 0.388 | 0.401 | 0.0481 | 0.196 | 0.371 | 0.4 | 8.74 | 7.93 | 12.5 | 12.7 |
| SRR35107180 | 0.3 | 0.239 | 2.29 | 3.83 | 0.287 | 0.404 | 0.375 | 0.222 | 0.31 | 0.552 | 22.8 | 12 | 3.48 | 8.32 |

**Five measures passed and two failed.** Both are about how evenly genes are covered, and in both Mimik is too uneven: its evenness is 0.56 in the median (0 = perfectly even), and that of the 12 runs 0.47.
26% of its genes have halves that differ by more than a factor of 2, and 15% of the real ones. Mimik did learn this from its teaching runs, which have 0.62 and 27%. Bacterial libraries differ a lot in this, from 0.39 to
1.19, and by chance the uneven ones were among those that teach. Twelve runs were too few to tell what is usual.

Operons themselves passed. Without them, no fragment reaches from one gene into the next, while in real runs about one in four goes over the edge of a gene or lies on several.

## Second round, written on 1 January 2027 at 19:25 before its runs were fetched

- **All 24 runs teach now.** The usual library takes the median of the runs for lumps. In the first round the steps came from the genes of all runs together, so the extreme runs counted most, as the share of genes with a step goes from 4 to 77%. Now they come from the half of the runs in which more genes have one: Mimik puts one step on an RNA, and if that carries several genes, it shows in one of them at most. This was settled on the teaching runs. On 12 of them, 22% of Mimik's genes have a step at the start and 18% one at the end, and 25% and 21% of the genes in the median real run.
- **12 new runs test**, the next ones of the same draw, with the same conditions: again one for each study, laboratory and species, none of which occurred before. They are marked `test` in [rna-bacteria.json](../records/rna-bacteria.json).
- **Measures, steps and the rule stay as they are.** Both rounds are reported.
- The program is that of commit `e26aafd`, frozen before the first of these runs was opened.
