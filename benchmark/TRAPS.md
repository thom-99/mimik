# Errors at the same place

State: 30 December 2026. Asked for by the owner of the project: errors of Illumina NovaSeq should pile up at the same places as in real reads, without any loss elsewhere.

## What is missing

Twenty training runs of NovaSeq X, 20 reads deep, against Mimik's reads of the same genomes.

**A correction.** [REGIONS.md](REGIONS.md) says that two real reads err at the same place 23.5 times as often as chance would have it, and Mimik's 6.9 times, and takes this for a habit of the machine. That was measured on about one read per place and without asking whether the two reads came from one molecule. Most of the difference does come from there:

1. **Copies.** On this machine a molecule often spills into the next well and is read twice. 3 to 23% of the molecules of 19 runs are such copies, 0.6% in one, where chance gives 0.01%. Nearly all lie one well apart, on the same strand. Two copies share about as many errors as the two mates of a pair do, so they share the faults of the molecule and not those of the machine. Mimik writes no copies.
2. **Traps.** At a few places many different molecules get the same wrong letter, on one strand only (99%), mostly with low quality, a third of the reads there. Places for every million letters where 3, 4, 5, 6 or more molecules agree, median of the runs: 64, 20, 3.5, 2.4 on older NovaSeq X and 34, 1.6, 0, 0 in Mimik. On newer runs 33, 11, 4.5, 4.1 against 4.2, 0, 0, 0. Mimik gives every place a factor, but how many errors a read gets is fixed before it is written, and most get none, so no place can catch a large share of them.

## What is built

1. A pair is a copy of the one before it with the chance that training runs show. It takes the molecule with its faults and is read anew.
2. A few places, named by the letters around them, are traps with a wrong letter and a strength of their own. Reads that are caught are written with one error more, and as many others with one less, so that the number of errors stays.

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
