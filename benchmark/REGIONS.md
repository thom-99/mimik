# Where in the genome are the reads wrong?

State: 29 December 2026. Proposed by the owner of the project.

**Question.** Averages over a genome can hide faults in places that matter. Do Mimik's reads go wrong as often as real ones in long runs of one letter, tandem repeats, extreme GC, simple sequence and repeated sequence?

## Method, written before any result

**Reads.** The open validation runs of every platform, and one human validation run where there is one. HG002, HG004 and everything sealed stay out. The simulated reads come from the ready-made models, and for long reads from the repaired copies that are to replace them. No training and no download. Only places count where the sample is known to equal its genome. Bacteria have few long repeats, so these are judged mainly by the human reads.

**Contexts of a place.** Length of its run of one letter (1, 2, 3, 4, 5, 6, 7, 8 to 9, 10 and more). Tandem repeats of units of 2, or of 3 to 6 letters, with three copies or more, short (up to 15 letters) and long. GC of the 101 bases around it, in steps of 10%. Variety of the 64 bases around it: different words of four letters, as a share of the most possible. Whether its word of 50 letters occurs more than once in the genome at hand.

**Measures in every context.** Substitutions, insertions and deletions for each base; errors that the qualities promise; depth relative to the mean; and how much more often two reads err at the same place than chance would have it.

**What counts as a weak spot.** The ratio of simulated to real, divided by the same ratio over the whole genome, so that a model that is too good or too bad everywhere is not blamed for every context. It is a weak spot if this is off by a factor of 1.5 or more, the 90% interval from leaving out one run in turn excludes 1, and the real runs hold at least 50 events there. For the single human run, one stretch of the genome is left out in turn instead.

**Limit.** A place at which a quarter of the real reads agree on another letter counts as unknown. Errors that recur so strongly cannot be told from the sample's own differences and are missed, on the real side only.
