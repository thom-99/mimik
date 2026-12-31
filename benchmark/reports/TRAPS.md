# Errors at the same place

State: 31 December 2026. Asked for by the owner of the project: errors of Illumina NovaSeq should pile up at the same places as in real reads, without any loss elsewhere.

**Traps were taken out again in version 0.2.3,** in all four models. On human reads of `novaseq-6000` they make Clair3 call more than twice as many wrong letters as real reads do, and a repair helped only in part, see [DEPTH.md](DEPTH.md). Copies stay. What follows tells how traps were built and tested in versions 0.2.0 to 0.2.2.

## What is missing

Twenty training runs of NovaSeq X, 20 reads deep, against Mimik's reads of the same genomes.

**A correction.** [REGIONS.md](REGIONS.md) says that two real reads err at the same place 23.5 times as often as chance would have it, and Mimik's 6.9 times, and takes this for a habit of the machine. That was measured on about one read per place and without asking whether the two reads came from one molecule. Most of the difference does come from there:

1. **Copies.** On this machine a molecule often spills into the next well and is read twice. 3 to 23% of the molecules of 19 runs are such copies, 0.6% in one, where chance gives 0.01%. Nearly all lie one well apart, on the same strand. Two copies share about as many errors as the two mates of a pair do, so they share the faults of the molecule and not those of the machine. Mimik writes no copies.
2. **Traps.** At a few places many different molecules get the same wrong letter, on one strand only (99%), mostly with low quality, a third of the reads there. Places for every million letters where 3, 4, 5, 6 or more molecules agree, median of the runs: 64, 20, 3.5, 2.4 on older NovaSeq X and 38, 1.6, 0, 0 in Mimik. On newer runs 33, 11, 4.5, 4.1 against 4.5, 0, 0, 0. Mimik gives every place a factor, but how many errors a read gets is fixed before it is written, and most get none, so no place can catch a large share of them.

## What is built

1. A pair is a copy of the one before it with the chance that training runs show. It takes the molecule with its faults and is read anew.
2. A few places, named by the letters around them, are traps with a wrong letter and a strength of their own, and with the low quality that such letters mostly have. Reads that are caught are written with one error more, and as many others with one less, so that the number of errors stays.

Chance and strength are measured on training runs. The network and all other tables stay as they are. Reads that are neither copies nor caught stay the same, byte for byte.

## Rule, written before any result of the new reads

Judged on the validation runs, eight of each kind of NovaSeq X, of which nothing above was taken. **Gains, all needed:**

1. Places where 3 or more, and 4 or more, different molecules make the same error on one strand: the distance to the real run, as the absolute logarithm of the ratio, is smaller than today on average and in at least six of eight runs.
2. The same for places where 3 or more reads agree when copies are left in, as a pipeline without that step sees them.

**No loss, all needed:**

3. The classifier does not find the reads easier to tell from real ones: mean change over the runs, three seeds, at most +0.02 with the upper end of its 95% interval at most +0.04 (0.04 is about one point in a hundred of being right).
4. Errors for each letter move by at most 2%, the shares of the quality values by at most 0.2 points.
5. Variant callers: wrong calls and missed ones are on average no further from those with real reads than today, with and without removal of copies.
6. At most 3% slower. The same seed gives the same reads at any number of threads. Models without the new tables write the same bytes as before.

A model takes only the part that passes. NovaSeq 6000 and the NextSeq models are measured in the same way, and get a part only if their own runs show the gap and the same rule holds.

## Results

**What passes.** Two changes were made after a first look at the validation runs, and both have their reason in a fault and not in a score. The new reads made 1 to 2% more errors at first, which better balancing cured. And letters from traps had high quality in 76 to 79% of cases, against 9 to 11% in real reads, because the network expected no error there. A caller would have believed them. Their quality now comes from the training runs. No strength or share was changed after a result. All numbers below are of the final version.

| model | places with 3+ molecules, per million letters: real, before, now | places with 4+ | nearer to real (3+, 4+) | classifier is right | errors | what the model takes |
|---|---|---|---|---|---|---|
| `novaseq-x` | 142, 27, 138 | 54, 2, 46 | 8 and 8 of 8 | 66.7%, now 66.5% | +0.7% | traps |
| `novaseq-x-q9` | 52, 11, 82 | 15, 0, 26 | 7 and 7 of 8 | 69.6%, now 69.4% | 0.0% | traps |
| `nextseq-2000` | 136, 39, 207 | 47, 2, 54 | 7 and 8 of 8 | 66.7%, now 66.6% | +1.1% | traps and copies |
| `novaseq-6000` | 102, 41, 83 | 27, 3, 23 | 8 and 11 of 12 | 70.0%, now 69.9% | +0.7% | traps and copies, by a decision after the result |
| `nextseq-2000-q40` | 522, 68, 653 | 177, 7, 241 | 3 and 4 of 4 | 66.2%, now 66.4% | +5.2% | nothing |

Classifier: 50% is guessing. On both NovaSeq X models the gain is small and beyond chance (distance -0.007 and -0.008, 95% intervals -0.010 to -0.004 and -0.012 to -0.003). Shares of the quality values move by 0.03 points at most. Places with two sure letters or more, those that a caller could believe: 14.7 per million letters in real reads of older NovaSeq X, 0.4 before, 14.2 now.

**NovaSeq 6000 missed the rule by one run and takes both all the same.** It is nearer to real reads in 8 of 12 runs at places with 3 or more molecules, and the rule asks for three in four, which is 9. In all other points it passes, and missed calls come nearer to those of real reads. Knowing this, the owner of the project decided on 31 December to switch traps and copies on. The rule was relaxed after the result, so this counts for less than a pass. The numbers were measured on 11 runs of microbes, while the network learned from human reads.

**One model takes nothing.** `nextseq-2000-q40` makes 5% more errors with traps, and the rule allows 2%.

**NovaSeq X takes no copies by itself.** With them, wrong calls are 0.05 to 0.10 per million letters further from real reads in the mean over the runs, when copies are not removed. That is one call in ten to twenty million letters and well within chance (±0.13 and ±0.10), but the rule says no further. Missed calls do not change beyond chance. `--copies 0.14` (older) and `--copies 0.08` (newer) turn them on, and then the raw counts of agreeing reads come nearer still (3 or more: 234 real, 31 before, 142 with traps, 188 with both).

**Variant callers.** Differences were planted into the genomes (one letter in 1,250, one short insertion or deletion in 5,000), reads thinned to 10 deep, three draws, bcftools.

| model | missed letters: real, before, now | missed insertions and deletions | wrong letters per million, copies left in |
|---|---|---|---|
| `novaseq-x` | 2.92%, 1.95%, 1.95% | 3.12%, 2.18%, 2.17% | 0.15, 0.05, 0.05 |
| `novaseq-x-q9` | 0.99%, 0.51%, 0.51% | 1.22%, 0.61%, 0.61% | 0.05, 0.02, 0.02 |
| `nextseq-2000` | 1.93%, 0.79%, 0.97% | 2.27%, 0.99%, 1.16% | 0.15, 0.00, 0.05 |
| `novaseq-6000` | 1.10%, 0.49%, 0.56% | 1.49%, 0.65%, 0.76% | 0.50, 0.01, 0.01 |

On `novaseq-x` one planted insertion or deletion of about 11,400 is found that was missed before. By the letter this is 0.009 points further from real reads. It is counted as no change.

**Traps are not why Mimik's reads are too easy for variant callers.** Callers pass over nearly all of them, as they do with real ones. Real reads lose 1.4 to 2.4 times as many calls as Mimik's do. A likely reason, tested since in [DEPTH.md](DEPTH.md), is places with few reads: the depth of real runs varies more (0.48 of the mean by letter on older NovaSeq X, 0.29 in Mimik).

**Two faults of the first caller test,** found before the verdict: it planted differences only where the real run had been covered well, which favoured real reads, and it took real reads from parts of the genome that it did not offer the caller, which gave them false calls. Numbers from before are not used.

**Same bytes, same speed.** Models without the tables write the same bytes as before (all six Illumina models). `novaseq-x`, `novaseq-x-q9` and `nextseq-2000` are 1.7 to 2.7% slower with them, `novaseq-6000` 0.4% (five rounds, so 0 to 1%). Reads are the same at 1, 3 and 8 threads. A model trained with `mimik train --start` keeps the tables of the model it starts from.

**Doing it again.** `python benchmark/copies.py measure NAME` finds the shares of copies in [copies.json](../records/copies.json) again. The code and numbers of traps, `src/illumina/traps.rs`, `benchmark/traps.py` and `benchmark/records/traps.json`, are kept in the history of the repository, last in version 0.2.2. For `novaseq-x-q9` it gave the same strengths and shares of copies, and qualities within 0.4 points of those tested.

**Not shown.** All of this is development on open runs and no sealed test. The number of traps fits the median laboratory, while single runs differ widely (places with 4 or more molecules: 3 to 32 per million letters on newer NovaSeq X).
