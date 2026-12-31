# Where in the genome are the reads wrong?

State: 29 December 2026. Proposed by the owner of the project.

**Question.** Averages over a genome can hide faults in places that matter. Do Mimik's reads go wrong as often as real ones in long runs of one letter, tandem repeats, extreme GC, simple sequence and repeated sequence?

## Method, written before any result

**Reads.** The open validation runs of every platform, and one human validation run where there is one. HG002, HG004 and everything sealed stay out. The simulated reads come from the ready-made models, and for long reads from the repaired copies that are to replace them. No training and no download. Only places count where the sample is known to equal its genome. Bacteria have few long repeats, so these are judged mainly by the human reads.

**Contexts of a place.** Length of its run of one letter (1, 2, 3, 4, 5, 6, 7, 8 to 9, 10 and more). Tandem repeats of units of 2, or of 3 to 6 letters, with three copies or more, short (up to 15 letters) and long. GC of the 101 bases around it, in steps of 10%. Variety of the 64 bases around it: different words of four letters, as a share of the most possible. Whether its word of 50 letters occurs more than once in the genome at hand.

**Measures in every context.** Substitutions, insertions and deletions for each base; errors that the qualities promise; depth relative to the mean; and how much more often two reads err at the same place than chance would have it.

**What counts as a weak spot.** The ratio of simulated to real, divided by the same ratio over the whole genome, so that a model that is too good or too bad everywhere is not blamed for every context. It is a weak spot if this is off by a factor of 1.5 or more, the 90% interval from leaving out one run in turn excludes 1, and the real runs hold at least 50 events there. For the single human run, one stretch of the genome is left out in turn instead.

**Corrected after the first look at the results.** The runs were summed before the division. They hold different genomes and differ in their mean error rate, so a run with high GC and many errors looked like a fault at high GC. Every context is now compared with the mean of its own run. Plain ratios are given as well, as a context that holds most of the errors sets the mean itself.

**Limit.** A place at which a quarter of the real reads agree on another letter counts as unknown. Errors that recur so strongly cannot be told from the sample's own differences and are missed, on the real side only.

## Result

`contexts.py`. Bacteria: eight runs of each platform, three of HAC. Human: one run of NovaSeq 6000, Revio, Sequel II, Sequel II 20 kb, SUP and HAC, 20 stretches of 100,000 bases. Numbers are how far a context stands out in simulated reads, divided by the same in real reads: 1 is right, 0.5 means half as many errors as there should be.

**A second look at the human reads.** People differ from each other mostly in repeats, so errors there may be variants of the sample that its truth set does not know. The careful version leaves out places where a quarter of the reads of either side show the same sort of difference. Only what holds in both versions is claimed. This version takes real errors away as well where they recur strongly, as in long runs on nanopore.

**1. In bacteria, long reads go wrong in the right places.** Runs of one letter up to 9, GC from 20 to 80% and repeats are within a factor of 1.5, with one exception each: short repeats of 3 to 6 letters on Revio (substitutions, 0.52), and very low GC on SUP (1.86).

**2. Long repeats of two letters are too clean on PacBio.** In human reads, Revio makes 0.28 times the errors it should there (0.20 without the careful step) and Sequel II 20 kb 0.51 times (0.43). On Sequel II and nanopore the careful step takes the finding away or leaves too few events. *Corrected later that day:* I wrote here that nothing tells the network how long the repeat is. It is told, but its training people show hardly any such repeat. The cause and a cure are in [REPEATS.md](REPEATS.md).

**3. Runs of 10 letters and more on Sequel II lose too many bases:** 1.94 times too many deletions in human reads (2.92 without the careful step). The model learned from bacteria, which have hardly any such runs. Revio, half of whose lessons are human, is right there.

**4. On NovaSeq X, errors do not gather enough at the same places.** Two real reads err at the same place 23.5 times as often as chance would have it (median of eight runs), in Mimik 6.9 times. It is no faint second strain, as that would show with high quality: among errors that the machine itself doubts it is 9.3 against 2.4, higher in eight of eight runs. NextSeq 2000 (5.8 and 5.4), MiSeq (1.4 and 1.5), Revio (10.2 and 9.9), Sequel II (7.6 and 8.1) and SUP (2.4 and 2.3) are right. *Corrected on 31 December:* most of this gap is no habit of the machine at a place. Many molecules are read twice, so that both reads carry the faults of one molecule, and I had not asked whether the two came from one. What remains are a few places that catch many reads. NovaSeq 6000 and NextSeq 2000 have both as well. See [TRAPS.md](TRAPS.md).

**5. Simple sequence on Illumina is too clean:** 0.61 on NovaSeq 6000 in human reads and 0.67 on NextSeq 2000 where the variety of words is 40 to 60%. Sequence that occurs again: 0.56 on NovaSeq X.

**6. Very high GC in human reads is too clean** on Sequel II 20 kb (0.38), and for insertions and deletions on nanopore (SUP 0.41 and 0.52, HAC 0.61 for deletions).

**7. HAC** makes 1.58 times too many errors in long repeats of 3 to 6 letters, and 1.7 times too many substitutions below 20% GC.

**What the numbers do not say.** The human part rests on one run of each platform and two million bases, so its intervals show how stretches of the genome differ, not how runs do. About 200 comparisons were made on each platform, at 90%, so some findings are chance. Those named under 2, 3 and 4 are the largest, or hold in a second version or in every run. Contexts with fewer than 50 real events were not judged: most long repeats in bacteria, and runs of 10 letters and more on Illumina. Depth could only be judged against GC: it was right within 1.5 everywhere but above 80% on HAC. How well reads can be placed was only touched by words of 50 letters that occur again within the genome at hand.

## Conclusions

1. NovaSeq X should learn places where errors recur. This may be part of why variant callers find its reads and those of NovaSeq 6000 too easy, which was not tested. A former try with a power law made seven times too many false calls on one strand, so the strand has to be part of it.
2. Long-read models need a feature for tandem repeats: length of the unit and copies so far.
3. Models that learned from bacteria should not be used for long runs of one letter in human DNA. The test on varied genomes will show whether other organisms teach them.
