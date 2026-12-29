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

## Result

`persistence.py`, eight runs of each machine, 700 to 1,500 molecules of each. Mean of the three seeds; the intervals of every seed are printed by the program.

| Lasts from the first to the last third | Revio, real | Mimik | Sequel II, real | Mimik | SUP, real | Mimik |
|---|---:|---:|---:|---:|---:|---:|
| Mean quality | 0.95 | 0.96 | 0.96 | 0.98 | 0.78 | 0.88 |
| Unevenness | 0.92 | 0.94 | 0.84 | 0.88 | 0.49 | 0.63 |
| Unevenness beyond quality | 0.04 | 0.01 | -0.03 | 0.03 | 0.21 | 0.20 |
| Deletions beyond quality | 0.14 | **0.00** | 0.23 | **0.03** | 0.02 | 0.00 |
| Insertions beyond quality | 0.42 | **0.01** | 0.53 | **0.10** | 0.01 | 0.00 |
| Substitutions beyond quality | 0.18 | **0.00** | 0.19 | 0.12 | 0.01 | 0.00 |
| Clustered errors beyond quality | 0.27 | **0.00** | 0.33 | 0.07 | 0.00 | 0.00 |

Bold: missing by the rule above in all three seeds. For Sequel II, substitutions and clustered errors are missing in two of three.

- **Unevenness is not missing**, as the courses of quality come from real molecules. At the same mean quality it is also of the right size: 1.09, 0.38, 0.16, 0.07, 0.01 against 1.05, 0.36, 0.16, 0.06, 0.01 by fifths of quality for Revio. Groups of unevenness (A) are dropped.
- **Errors beyond quality are missing on both PacBio machines.** Two real molecules that promise the same differ in how many errors they hold, and do so from end to end. In Mimik, chance alone decides.
- It is no second strain: on Revio, errors that no other molecule shows at the same place give the same picture (deletions 0.14 against 0.00, insertions 0.46 against 0.01).
- **SUP** has next to none of it. There the fault is the other way round: quality lasts too well. The model learned from many laboratories, and every run it writes holds molecules of all of them, which alone makes them differ more. This was not tested further.
- The median variance of the means of 1,000 bases is still too high for Revio (0.009, real 0.005), and too low for Sequel II (0.64, real 1.16).

**What could be gained at most.** A classifier that sees length, composition and quality of the thirds improves by 0.15 (0.09 to 0.22) in d' on Revio and by 0.26 (0.12 to 0.40) on Sequel II if it also sees the numbers of errors. With as many errors on both sides, by dropping some at random, it is 0.14 (0.08 to 0.20) and 0.42 (0.29 to 0.55). This holds everything about errors that quality does not tell, so a repair of the habit alone can gain less.

**Decision by the rule:** proposal B for PacBio, with a number that says how prone to errors a molecule is beyond its quality. Not for nanopore.
