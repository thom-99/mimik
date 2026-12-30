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

