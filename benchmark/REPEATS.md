# Repeats of two letters, such as CACACACA

State: 30 December 2026. Asked for by the owner of the project after REGIONS.md, finding 2: simulated reads make too few errors in long repeats of two letters. The question was why, and whether it helps to tell the network how long the repeat is.

## Why (measured before any change)

**1. The network is already told.** Models made since 28 December see the unit of a repeat, its length in five classes and whether they are at its start, inside or at its end (`src/repeat.rs`).

**2. It has no lessons there.** Known variants and doubtful places of the human samples are hidden from training, and people differ mostly in repeats. In the training set of PacBio Revio 5 of 54 human repeats of 20 to 27 letters are fully visible and none of the 65 longer ones. Bacteria have hardly any repeats beyond 15 letters. The sets of Nanopore SUP and PacBio Sequel II 20 kb look the same (0 and 2 of 65).

**3. It could not write the error if it knew it.** In real reads two thirds of the insertions of two or more letters inside of such a repeat continue it, and lengths change by whole units: 2, 4, 6 letters. Mimik writes inserted letters at random (2 to 6% continue the repeat, but for a handful on Revio) and goes from run to run, so its changes are mostly single letters.

**How errors are told from variants.** The two copies of a chromosome often differ in the length of a repeat, and a sample differs from its genome. So every place gets one or two true lengths and every class of length one habit of the machine, both found in turns from the reads alone (expectation maximisation, as programs for microsatellites do). Two lengths count only where they explain the reads far better. On simulated reads, whose truth is known, this gives the right share of wrong lengths to within 0.4 points.

## Two ways to repair it, written before either was tried

- **Lessons for the network.** Repeats at which the reads show the length of the reference and no other are no longer hidden, and inserted letters in a repeat continue it. Needs new training.
- **A habit apart from the network.** A table holds how often a repeat of each class is read one, two or more units too short or too long, as learned from the training reads by the method above. At each repeat the simulator draws from it, leaves out units or writes them once more, and the network does the rest. What the network does by itself already is taken off. Needs no new training.

## Rule, written before either was tried

*Data.* Lessons come from the training runs only. Judged on the human validation run of each platform, which no model learned from (HG003 on another PacBio Revio run, HG005 on another HAC flow cell and on other PacBio runs, HG005 and HG007 for SUP), and on open runs of other laboratories. HG002, HG004 and everything sealed stay out.

*Measure.* The share of reads with a wrong length, by class of length (9 to 11, 12 to 15, 16 to 19, 20 to 27, 28 to 39, 40 and more letters), found in the same way in real and simulated reads. The gap is the mean over all classes with at least 40 reads on both sides of the absolute logarithm of simulated over real.

*A platform gets the change if, with three copies of its model,*
1. the gap falls by at least half in every copy, and its mean ends below ln 1.5,
2. the distance to human reads and to the open runs rises by no more than 0.05 on average,
3. at least half of the insertions of two and more letters in such repeats continue them.

If both ways pass, the one without new training is taken unless the other leaves a gap smaller by 0.1. Without the table, reads must stay the same byte for byte.
