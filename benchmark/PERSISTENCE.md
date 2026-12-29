# Does a molecule keep its character from end to end?

State: 29 December 2026. Proposed by the owner of the project.

**Question.** Real reads of the same mean quality differ: some are even, some hold long poor stretches, some lose more bases than others. If the first third of a real molecule tells more about its last third than it does in reads by Mimik, something that belongs to the whole molecule is missing.

**What Mimik does today.** It draws a length, one of 16 groups of mean quality, and then the course of 32 quality levels *of a real read of that group*, up to 300 for each group. So how even a molecule is should already last. Nothing tells the network whether a molecule loses more bases or has more clustered errors than its quality says.

## Test, written before any result

No training and no download. The repaired models, three seeds each, against the validation runs used so far: PacBio Sequel II (`ends`), PacBio Revio (`new`) and Nanopore SUP (`slide`). Aligned molecules of 4,500 bases or more, 200 bases left out at either end, cut in three equal parts in reading direction. Errors count only where the sample is known to equal its genome. Everything is measured within single runs, and then averaged over runs.

| Characteristic | Measure of what lasts from the first third to the last |
|---|---|
| Mean quality | rank correlation |
| Unevenness: spread of the means of 100 bases | rank correlation |
| Unevenness beyond what the mean quality of the same third tells | rank correlation |
| Deletions, insertions, substitutions, and errors within 100 bases of the one before | shared excess: mean of (count - expected)(count - expected) over both thirds, divided by the mean product of the expected counts. Chance adds nothing to it, however rare errors are |

Correlations are taken after length, GC and share of runs of one letter are accounted for. Expected counts come from a Poisson model with the number of bases, GC, runs of one letter and length, and in a second version also with the errors that the qualities promise. The mean of the whole read is never held fixed, as that would make correlations by itself.

**Missing** is a characteristic that is weaker in the simulated reads by 30% or more, with a 90% interval over runs that excludes zero, in all three seeds.

**Decision, for PacBio Sequel II and Revio:**
- Unevenness is missing on one of them: try groups of unevenness (proposal A).
- Only errors beyond their quality are missing: groups of unevenness would not help. Then a lasting number for the whole molecule goes to the network (proposal B).
- Neither: the proposal is dropped.

Nanopore SUP is reported beside them. So are the spread of unevenness over molecules, and unevenness by mean quality.
