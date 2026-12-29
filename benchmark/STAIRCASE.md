# Quality in fixed steps, and the ends of reads

29 December 2026. A fault of all long-read models, found in a review by a second language model (Codex) and measured again here.

## The fault

Mimik gives every stretch of a long read a quality level: 500 bases for PacBio, 150 for nanopore. The level changes at places that all reads have in common, and the reads show it. Take windows of the size of a stretch, and compare how much neighbours differ when windows begin with a stretch and when they begin in its middle. The swing is the difference of the two over the mean. Real reads have none.

| Model | Windows | Real | Mimik | Trained on the very run, two runs | d' from this number alone |
|---|---:|---:|---:|---:|---:|
| `revio-hifi` | 500 | -0.02 | +0.38 | +0.41, +0.39 | 0.60 |
| `sequel2-hifi` | 500 | +0.01 | +0.35 | +0.26, +0.40 | 0.61 |
| `ont-r10-sup` | 150 | +0.01 | +0.48 | +0.56, +0.45 | 0.92 |

Eight validation runs each. With windows of the other size no model shows a swing (-0.04 to -0.01). So it comes from the stretches. The classifier of the final tests has no number that looks for it, so it is not known whether a repair makes its distances smaller.

## Step 1: a level that slides

The level is the mean of the same 500 or 150 bases, but around the place, and it moves on in fifths. Neighbouring levels then share four fifths of their bases and cannot be drawn one after another from a table of moves, so PacBio models follow the courses of real reads as nanopore models do. The network is the same, and Illumina has no part in this.

**Rule, written before any training.** `sequel2-hifi` and `ont-r10-sup`, three seeds each, against three seeds of the present recipe on the same reads. Judged on the eight validation runs of each platform. The step is taken for a platform if

1. the swing at the old size of a stretch (500 or 150) and the swing at the new one (100 or 30) are both at most half of what the swing at the old size was, for the mean of the three seeds,
2. the distance to the real run on the same genome does not rise by more than 0.05, for the mean of the three seeds, and
3. the distance on human reads does not rise by more than 0.1, for the mean of the three seeds.

A gain in distance is claimed only if its 90% interval, which leaves out every run in turn, lies below zero. These validation runs have guided many choices, so a small gain on them proves little. No sealed run is opened.
