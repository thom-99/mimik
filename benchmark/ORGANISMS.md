# One model for all organisms

State: 29 December 2026. Written before any of these runs was opened and before any training.

**Question:** does a model that learned from many kinds of organisms write more realistic reads for a kind that it has never seen? Mimik's models learned from what was at hand: `novaseq-6000` from human reads only, `sequel2-hifi` from bacteria only. These two are tested first. The other machines follow only if it helps here.

## Runs

`gather.py wide` draws runs of six kinds: bacteria, archaea, fungi, protists with algae, plants, and small animals (insects, worms and their kin). Order at random, one run of each study and laboratory, two of a species at most, true genome known. The first two fifths of every kind are sealed for a later final test. Human reads come from the runs that are already used for training. HG002 and HG004 are not used at all. A run is refused by the rules in `gather.refuse`, never for its error rate.

## Models

Every run gives as many bases as any other. Human reads count as one kind and give as many as the average other kind.

| Model | Learns from |
|---|---|
| Former | what the present model learned from |
| Varied without X | all kinds but X, for every kind X in turn |
| Varied | all kinds |
| Bacteria only (NovaSeq 6000) | as many runs of bacteria as there are, to tell the effect of more laboratories from that of more organisms |

For Sequel II the former model already holds 23 laboratories, so there the comparison tells the effect of organisms by itself. Three seeds each for Sequel II, two for NovaSeq 6000, where seeds hardly matter. The program is the same for all.

## Rule

Distance to the real run on the same genome, as in `STAIRCASE.md`. 0 cannot be told apart. The model without X is judged on the runs of X, so it never saw that kind.

**Varied genomes help on a machine if**

1. over all runs of kinds that the former model did not learn from, "varied without X" is closer than the former model on average, and the 90% interval that leaves out every run in turn lies below zero, and
2. on the kind that the former model learned from (human reads for NovaSeq 6000, the eight validation runs of bacteria for Sequel II), the varied model is not further away by more than 0.1.

If only the first holds, both models are kept and the user decides. If the first fails, the present model stays and the other machines are left as they are. Every kind is reported by itself, also those that get worse. A kind with fewer than two usable runs is reported but does not count.

**Added before any training:** human reads are an unseen kind for Sequel II. One validation run is at hand, so by the rule above it is reported and does not count. All models are also held against the finished ones, which for NovaSeq 6000 is older than the program.

Run with `benchmark/organisms.py`.

## Result: PacBio Sequel II

**Varied genomes help, by both conditions.** Distances are means of three seeds, smaller is better.

| Kind, never seen by the model | Runs | Former | Finished | Varied without it | By run, varied minus former |
|---|---:|---:|---:|---:|---|
| Archaea (one run, does not count) | 1 | 1.27 | 1.33 | **1.06** | -0.21 |
| Fungi | 5 | 1.77 | 1.83 | **1.62** | -0.36, -0.04, -0.11, -0.24, +0.00 |
| Protists and algae | 3 | 1.54 | 1.58 | **1.39** | +0.06, -0.03, -0.47 |
| Plants | 2 | 2.46 | 2.48 | **2.22** | -0.28, -0.19 |
| Small animals | 3 | 1.68 | 1.72 | **1.58** | -0.44, +0.04, +0.12 |
| Human reads (one run, does not count) | 1 | 2.03 | about 2.1 | **1.92** | |

1. **Unseen kinds, 13 runs: -0.15** (-0.24 to -0.05) against the former recipe, and -0.20 (-0.28 to -0.11) against the finished model. Each varied seed (1.65, 1.66, 1.65) is closer than each former one (1.83, 1.82, 1.75).
2. **Bacteria, eight validation runs: +0.03** (1.24 for 1.20), within the 0.1 allowed. Six of the eight runs are a little further away, two are clearly closer.

- **The gain is small.** A classifier is right in 87.2% of cases on unseen kinds instead of 88.6%, and in 80.8% instead of 79.9% on bacteria.
- **Not every run gains.** Four of 13 are not closer: one alga, two animals, and one fungus that stays the same.
- **Plants stay the hardest kind** (2.22), with or without the others.
- **Human reads in the lessons do not help on human reads:** the model with all kinds, human cells of another laboratory among them, lies at 2.05, the one without them at 1.92. By seed they overlap. So the distance there comes from the laboratory or the library rather than from the DNA.


## Result: Illumina NovaSeq 6000

State: 30 December 2026. **Varied genomes make no difference: the first condition fails.** Distances are means of two seeds, smaller is better. The present model learned from human reads only.

| Kind, never seen by the model | Runs | Former | Finished | Varied without it | Bacteria only | By run, varied minus former |
|---|---:|---:|---:|---:|---:|---|
| Bacteria | 9 | 0.95 | 0.96 | 0.91 | | -0.06, -0.01, -0.03, -0.00, -0.06, -0.03, -0.04, -0.06, -0.02 |
| Archaea | 6 | 0.54 | 0.60 | 0.56 | 0.71 | +0.00, +0.10, +0.05, -0.31, +0.11, +0.21 |
| Fungi | 4 | 0.51 | 0.52 | 0.55 | 0.77 | +0.14, +0.14, +0.10, -0.23 |
| Protists and algae | 3 | 0.71 | 0.81 | 0.69 | 0.94 | -0.07, +0.03, -0.03 |
| Small animals (one run, does not count) | 1 | 1.11 | 1.02 | 1.24 | 1.53 | +0.13 |

1. **Unseen kinds, 22 runs: -0.00** (-0.05 to +0.04) against the former recipe, and -0.04 (-0.09 to +0.01) against the finished model. A classifier is right in 69.1% of cases instead of 69.2%.
2. **Human reads:** 0.65 and 0.68 with all kinds, 0.68 and 0.68 before. The second condition holds.

- **Bacteria gain a little in nine of nine runs,** archaea and fungi rather lose. Together that is nothing.
- **Bacteria alone are a poor teacher.** That model is further away on every other kind and on human reads (0.82 and 0.85).
- No run of plants could be used.

**What follows by the rule:** the present NovaSeq 6000 model stays, and the other machines are left as they are. PacBio Sequel II, whose former model knew bacteria only, keeps its gain. Human reads already teach NovaSeq 6000 nearly all there is to know about other genomes, bacteria do not teach that to PacBio Sequel II.

# The models that learned from bacteria only

State: 30 December 2026, approved by the owner of the project. **Everything down to "Results" was written before any run was drawn.**

The rule above says to leave the other machines alone, as varied genomes made no difference on NovaSeq 6000. But that model had learned from human reads. The model of bacteria only that was trained beside it was clearly further from archaea, fungi and protists. That may come from its fewer laboratories, but it is the case of these five models: `novaseq-x` and `novaseq-x-q9`, `nextseq-2000` and `nextseq-2000-q40`, `miseq`. So they are tested as well, in this order.

- **Runs:** the same draw as above of archaea, fungi, protists with algae, plants and small animals. Two fifths of each kind are sealed. Downloads end at about 25 GB in all. If they reach that before all open runs were tried, the order of the draw decides what is left out.
- **Which model a run belongs to** shows only when it is read, as NovaSeq X and NextSeq 2000 each come with two sets of quality values.
- **Models:** the former recipe, trained again with the present program, and the varied ones, each without the kind that it is judged on. Two seeds each, as for NovaSeq 6000. No human reads take part.

**A varied model replaces the present one if**

1. over all runs of kinds other than bacteria, "varied without X" is closer than the former recipe on average, with the 90% interval below zero, and closer than the finished model on average, and
2. on the validation runs of bacteria the model of all kinds is not further away by more than 0.1.

At least four usable runs of at least two kinds are needed. With fewer, there is no verdict and the present model stays. Each of the five models is decided by itself.

# Results for the models of bacteria only

State: 30 December 2026.

**`miseq` is replaced, by a very small gain. The four others get no verdict and stay.**

| Usable runs | Archaea | Fungi | Protists | Plants | Small animals | Verdict |
|---|---:|---:|---:|---:|---:|---|
| `novaseq-x` | | 2 | 0 | 0 | 1 | none, three runs |
| `novaseq-x-q9` | | 2 | 0 | 1 | 0 | none, three runs |
| `nextseq-2000` | | 3 | 0 | | | none, three runs of one kind |
| `nextseq-2000-q40` | | 0 | 0 | | | none |
| `miseq` | 3 | 2 | 0 | | 0 | yes |

The draw took every run of NovaSeq X and NextSeq 2000 that fits, apart from the sealed ones. Three more MiSeq runs (an archaeon, a fungus, an alga) are without fault but have 300 cycles instead of the usual 301. By the older rule for MiSeq (`many.usable`) they do not count.

| MiSeq, distance, mean of two seeds | Runs | Former | Finished | Varied | By run, varied minus former |
|---|---:|---:|---:|---:|---|
| Archaea, never seen | 3 | 3.63 | 3.64 | **3.59** | +0.00, -0.06, -0.08 |
| Fungi, never seen | 2 | 2.40 | 2.42 | **2.34** | -0.11, -0.00 |
| Bacteria, known, all kinds taught | 8 | 2.54 | 2.55 | **2.49** | +0.00, +0.04, +0.00, -0.04, -0.29, -0.02, -0.06, -0.10 |

1. **Unseen kinds, 5 runs: -0.05** (90% interval -0.09 to -0.00) against the former recipe, -0.06 (-0.11 to -0.01) against the finished model. Both varied seeds (3.11, 3.07) are closer than both former ones (3.15, 3.13).
2. **Bacteria: -0.05,** so not worse.

- **The gain is hardly visible.** A classifier is right in 98.6% of cases instead of 98.7% on unseen kinds, and in 96.1% instead of 96.4% on bacteria.
- MiSeq runs differ far more from each other than any of these models do. Training on one's own run remains the way to imitate one.
- The installed model learned from 45 runs instead of 40. It is seed 1, as with PacBio Sequel II, not the better of the two.
