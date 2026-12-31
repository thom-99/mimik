# Is uneven depth why Illumina reads are too easy for variant callers?

State: 31 December 2026. In [TRAPS.md](TRAPS.md) bcftools missed 1.4 to 2.4 times as many planted differences with real reads as with Mimik's, and uneven depth was the suspect. Nothing in Mimik was changed for this check.

## Method

The same 40 open validation runs, all microbes, and the same planted differences, at about 10 reads deep, copies removed, one draw of the real reads. Mimik's fragments are chosen from a set 40 deep, so that their number, lengths or places become those of the real run, one after the other. In `exact`, the real reads stay at their places and get the letters of the genome, so they hold no error at all.

**Rule, written before the results.** Yes, if `exact` closes at least half of the gap in missed letters between `even` and real reads, and the 95% interval of the change of the distance lies below 0. No, if it closes less than a quarter. Otherwise open. The rule first named `places`. A trial on one run showed that Mimik's nearest fragment lies 94 letters off, so `exact` was added and took its place before any other run was seen. A fault in `exact` (reads ran past the end of short fragments, and the caller ignored them) was mended on that same run.

## Result

| Reads | missed letters | missed insertions and deletions |
|---|---|---|
| Mimik as compared in TRAPS.md | 0.92% | 1.19% |
| `even`: Mimik with as many fragments as the real run | 1.23% | 1.53% |
| + fragment lengths of the real run | 1.25% | 1.51% |
| + its depth by GC | 1.37% | 1.68% |
| or its depth in windows of 10,000 letters | 1.54% | 1.94% |
| `places`: nearest fragment to each real one | 1.62% | 1.85% |
| `exact`: real places, no errors | 1.74% | 1.92% |
| real | 1.80% | 2.04% |

1. **Errors hardly matter.** Real reads without any error miss nearly as much as they do with their errors (0.06 points less, 0.02 to 0.10). Of the missed places nearly all have three reads or fewer.
2. **A third of the old gap was unfair.** Real runs had fewer fragments left after copies were removed. With equal numbers the gap is 0.57 points (0.13 to 1.02) and no longer 0.88.
3. **The rest is depth.** `exact` closes 89% of it, and over all 40 runs the distance falls by 0.69 points (0.28 to 1.09).
4. **By the rule: yes for `novaseq-6000`** (78%, -0.43, -0.83 to -0.04). Open for `novaseq-x`, `nextseq-2000` and `nextseq-2000-q40`: 90 to 102% closed, but intervals of 4 to 8 runs reach beyond 0. `novaseq-x-q9` has no gap left (1.11% and 1.12%).
5. **Few runs carry it.** 29 of 40 runs lie within 0.5 points of `even`, none is easier than that, and 6 runs make 89% of the gap. Without them it is 0.08 points. Their depth is uneven for several reasons: GC in one, long stretches in another, sharp dips in others.

So Mimik is about right for a usual run and too easy next to an unusually uneven one. More uneven depth for every simulation would make the usual run worse.

## The human test

NovaSeq 6000, HG003, the two halves of real reads of [FINAL.md](FINAL.md), 15 deep. Copies are taken out on both sides. `now` is Mimik 0.2.2, two seeds. In `exact` the real reads stay at their places without any error, and at known differences each keeps the letter it showed. In `coin` the copy of the genome is drawn by coin instead.

**Rule, written before the results.** Errors do not matter if `exact` closes at least half of the gap in missed letters and the 95% interval of the change of the distance lies below 0. They matter if it closes less than a quarter. Otherwise open.

| Reads | bcftools: missed letters | not called | wrong genotype | missed insertions and deletions | Clair3: missed letters |
|---|---|---|---|---|---|
| `now` | 3.00% | 2.78% | 0.22% | 4.83% | 1.78% |
| `coin` | 3.29% | 3.06% | 0.23% | 5.65% | 1.90% |
| `exact` | 3.51% | 3.27% | 0.24% | 5.68% | 2.09% |
| real | 3.95% | 3.29% | 0.66% | 8.54% | 2.60% |

1. **By the rule: errors do not matter for bcftools** (54% closed, 23 to 71; distance -0.52, -0.91 to -0.13). **Open for Clair3** (37%, -6 to 59; -0.31, -0.68 to +0.03).
2. **Letters that are not called:** real reads without errors miss as many as with them (3.27% and 3.29%). The places of the reads matter, and which copy of the genome they come from.
3. **Wrong genotypes look like DNA of somebody else.** 75 of 83 places where both copies are alike and bcftools called two different ones have a sure foreign letter among the reads. At such places that letter is the usual one of the reference 32 times in 10,000, and each of the other two only 0.5 times. Errors would not choose. A small share of the reads seems to come from another person, perhaps from family samples on the same flow cell. A simulator should not do this unasked.
4. **Insertions and deletions:** only 23% of the gap is closed. Errors or foreign DNA matter there. Which of them was not looked at.

**A correction.** An earlier version of this section said that about 60% of the wrong letters from real reads are most likely in the DNA. It had counted right letters with a wrong genotype among them. Split up, bcftools gives for real reads 64 wrong genotypes and 61 wrong letters at new places, and for `now` 22 and 8. Of the 61, about 48 sit within 1,000 letters of another one, which speaks for other copies of the sequence and not for errors. This leaves 13 against 7. It also said that depth is not the reason because its spread is alike. The places of the reads do explain a part.

## Traps mislead Clair3

**What callers make of the traps of 0.2.2** (HG003, NovaSeq 6000, wrong letters at new places, mean of two sets):

| Caller | real | without traps | traps of 0.2.2 | repaired |
|---|---|---|---|---|
| Clair3 | 119 | 88 | 268 | 167 |
| GATK, as called | 134 | 6 | 43 | 20 |
| GATK, recommended filters | 118 | 6 | 26 | 14 |
| bcftools | 61 | 4 | 8 | 5 |
| freebayes | 28 | 3 | 4 | 3 |
| Strelka2 | 196 | 330 | 341 | 334 |
| mean distance to real, as abs(ln) with 10 added | 0 | 1.29 | 1.00 | 1.13 |

The reads are the same byte for byte except for the traps, so they are the cause. They mislead Clair3 and bring GATK nearer to real reads. DeepVariant and octopus were not used: the first was left out to save time, the second does not run on this processor.

**Cause.** At a real trap the machine struggles with every read. In 33 training runs of four machines, reads with the wrong letter have quality 14 to 18 there and 4 to 9% errors around it, those with the right letter 23 to 28 and 1 to 3%, against 33 to 39 and 0.2% elsewhere. Mimik put one wrong letter into spotless reads. Clair3 believed 97 of 151 such traps, and 8 of 209 real ones.

**Repair,** tried on a branch and not adopted. Reads at traps are drawn to be as poor as in training runs, with fewer poor reads elsewhere, the right letters there get doubtful quality too, and traps come to act over the first 50 letters of a read. This last part was added after a first look at HG003 (166 with Clair3), with its reason in the training runs. Clair3 now believes 33 of 158.

**Rule, written before the results:** with Clair3 no further from real reads than without traps; over all callers no further than without traps; missed letters at most 0.05 points further; places where 3 and 4 molecules agree nearer to real reads in three of four runs; errors within 2%, quality values within 0.2 points, classifier at most +0.02; at most 3% slower. Machines without a human test need the last ones, and Clair3 on microbes instead.

| Model | what fails | errors | classifier | Clair3 on microbes, three runs: real, without, 0.2.2, repaired |
|---|---|---|---|---|
| `novaseq-6000` | Clair3 by a little (0.32, allowed 0.27), places with 3 molecules by one run (8 of 12) | +1.0% | +0.007 | human test above |
| `novaseq-x` | errors | +6.8% | not run | 1996, 1211, 1665, 1436 |
| `novaseq-x-q9` | classifier | -0.9% | +0.030 | 1487, 1284, 1697, 1489 |
| `nextseq-2000` | errors, classifier, Clair3 | +31% | +0.148 | 453, 327, 826, 837 |

So **no model passes in full.** For `novaseq-6000` the repair is better than 0.2.2 with Clair3 and worse with GATK. The traps of 0.2.2 bring `novaseq-x` nearer to real reads with Clair3 and change little for `novaseq-x-q9`, but they mislead it on `nextseq-2000`. GATK calls next to no wrong letters in microbes, real or simulated.

**Likely reasons for what is left,** not tested. Weak traps are far more frequent than strong ones and are given the poor reads that were measured at strong ones, which makes too many errors on machines with many traps. And real traps in human DNA sit mostly in stretches of C and T, such as `CTCC[T>A]CCC`, which Clair3 seems to know, while Mimik looks at the letter alone.

**Decision, after these results:** traps are taken out of all four models and out of the program in version 0.2.3. By the rule those of `novaseq-6000` had to go. For the others it is a choice of the owner of the project for a simpler program, as traps help with one caller and harm with another. What is lost: GATK calls 6 wrong letters instead of 43 (real 134), Clair3 on `novaseq-x` moves further from real reads (1211 wrong letters in three runs of microbes instead of 1665, real 1996), and errors gather less at single places than in real reads. Both `novaseq-x` models are again those from before traps, byte for byte. `novaseq-6000` and `nextseq-2000` are those from before plus copies, and were not judged again by the classifier in this form.

## Not shown

Microbes: one copy of the genome, about 10 deep, bcftools only, one draw. Human: one person, one flow cell, which is also one of those the model learned from. Development on open runs and no sealed test.
