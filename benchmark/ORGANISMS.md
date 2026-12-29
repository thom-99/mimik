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
