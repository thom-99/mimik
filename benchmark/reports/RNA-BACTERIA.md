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

### Result

| Measure | Mimik closer in | | Without `--bacteria` |
|---|---:|---|---:|
| 1. Fragment length | 12 of 12 | passed | 8 |
| 2. Letters at read starts | 11 of 12 | passed | 11 |
| 3. Place along the gene | 11 of 12 | passed | 10 |
| 4. Evenness | 9 of 12 | passed | 7 |
| 5. GC of fragments | 12 of 12 | passed | 11 |
| 6. Halves | 6 of 12 | **failed** | 10 |
| 7. One gene, an edge, or several | 12 of 12 | passed | 0 |

| Run | length: Mimik | other | letters: Mimik | other | place: Mimik | other | evenness: Mimik | other | GC: Mimik | other | halves: Mimik | other | genes: Mimik | other |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| SRR29317100 | 0.254 | 0.382 | 1.68 | 3.15 | 0.358 | 0.5 | 0.0451 | 0.193 | 0.292 | 0.522 | 13 | 8.65 | 10.1 | 13 |
| SRR26226387 | 0.177 | 0.292 | 1.94 | 4.36 | 0.351 | 0.405 | 0.0214 | 0.172 | 0.243 | 0.526 | 10.1 | 7.05 | 5.83 | 5.91 |
| SRR35695218 | 0.0262 | 0.226 | 2.91 | 4.59 | 0.463 | 0.515 | 0.371 | 0.315 | 0.438 | 0.518 | 12.6 | 16.7 | 5.33 | 6.98 |
| SRR37421551 | 0.173 | 0.29 | 10.4 | 11.9 | 0.173 | 0.431 | 0.115 | 0.154 | 0.199 | 0.5 | 7.1 | 6.83 | 2.39 | 11.3 |
| SRR36203407 | 0.362 | 0.364 | 2.65 | 3.71 | 0.633 | 0.599 | 0.0262 | 0.177 | 0.533 | 0.663 | 9.96 | 6.25 | 2.18 | 9.41 |
| SRR40511258 | 0.308 | 0.311 | 3.02 | 10.7 | 0.643 | 0.707 | 0.372 | 0.394 | 0.678 | 1.09 | 22 | 34.3 | 6.53 | 7.26 |
| SRR30101352 | 0.318 | 0.333 | 3.13 | 3.72 | 0.65 | 0.708 | 0.0463 | 0.19 | 0.435 | 0.624 | 0.909 | 9.24 | 0.348 | 15.4 |
| SRR32506075 | 0.047 | 0.235 | 3.58 | 5 | 0.514 | 0.585 | 0.169 | 0.234 | 0.542 | 0.558 | 12.3 | 8.44 | 5.27 | 9.31 |
| SRR31020707 | 0.224 | 0.234 | 5.4 | 4.64 | 0.602 | 0.65 | 0.265 | 0.334 | 0.228 | 0.558 | 14.8 | 10.2 | 4.79 | 7.31 |
| SRR28048059 | 0.351 | 0.487 | 2.52 | 4 | 0.313 | 0.496 | 0.227 | 0.216 | 0.429 | 0.478 | 2.68 | 7.66 | 2.68 | 8.27 |
| SRR24490220 | 0.175 | 0.235 | 2.46 | 5.27 | 0.403 | 0.496 | 0.224 | 0.19 | 0.176 | 0.458 | 4.29 | 11.5 | 5.26 | 8.01 |
| SRR40098103 | 0.0919 | 0.228 | 2.46 | 4.29 | 0.282 | 0.457 | 0.105 | 0.124 | 0.432 | 0.559 | 5.83 | 9.21 | 3.97 | 8.01 |

**Six measures passed and one failed.** In the median, 21% of Mimik's genes have halves that differ by more than a factor of 2, and 18% of the real ones. But real runs go from 8 to 51%, while Mimik writes a usual library each time, with 19 to 27%. So it is right
for the typical run and wrong for the smooth and the very uneven ones. Without `--bacteria`, where the lumps and steps are those of human and mouse, this measure passes in 10 of 12 (18% in the median). The operons then fail in all 12.

This is the last round. Nothing was changed after it.
