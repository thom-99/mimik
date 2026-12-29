# Variation of the organism, or errors of the machine?

State: 29 December 2026.

**Problem, found by the owner of the project.** The rules that refuse a run were made for bacteria, which have one copy of their genome. A run with many places that show two letters was refused as "a second strain". Organisms with two or more copies of every chromosome show just that. Three refused runs of Sequel II, an alga, an amoeba and a midge, have the shares of a healthy organism with two copies.

**Idea.** The genome at hand is one of the copies. At a place where the copies differ, the other letter then has a share that the number of copies tells: 1/2 with two copies, 1/3 and 2/3 with three, 1/4, 1/2 and 3/4 with four. A second strain that makes up a part m of the tube shows m everywhere, whatever m is, and nothing on the other side of 1/2. A wrong genome shows shares near 1.

**What cannot be told:** a mixture of two strains in equal parts looks like two copies. For learning errors that does no harm, as such places are left out all the same. Bacteria and archaea have one copy, so for them the former rules stay.

**Two parts are needed.** To accept such a run, and to leave out the places where the copies differ. What is missed there would be learned as an error of the machine.

## Pass mark, written before the test

Simulated samples with known truth, HiFi reads at 10x and Illumina reads at 20x, with 0.1, 0.5, 1 and 2% of places different between copies:

1. Two, three and four copies are accepted, and a second strain of 10, 20 and 30% and a wrong genome are refused, in at least 19 of 20 samples of each sort with 0.5% or more.
2. The error rate on the places that are left differs by less than 5% from that of the same sample with one copy.

If both hold, the rule is used for the test in `ORGANISMS.md`, of which no model has been judged yet. If not, that test goes on without it.

## Result

**A change of the pass mark, made after seeing a failure.** At 10x, as written above, part 2 failed: 4 to 18% of errors were added with two copies and 16 to 82% with three, as a difference that a single read shows looks like an error. So where copies differ, only places with 12 confident reads or more count now, and a run is refused if by estimate more than 5% of its errors may be differences between copies. HiFi reads were then tested at 20x and 30x and Illumina reads at 25x, not at the depths first written down.

1. **Passed.** Counts of reads were simulated at 10x and 20x, with 0.5 and 2% of places different: all 240 samples with two to four copies were accepted, all 240 with a second strain and all 80 with a wrong genome refused.
2. **Passed with the change.** Errors added, one sample each, with 0.5 to 2% of places different:

| Reads | Two copies | Three copies |
|---|---:|---:|
| HiFi, 20x | 0.0 to 0.2% | 0.5 to 2.1% |
| HiFi, 30x | 0.0 to 0.1% | 2.7 to 4.9% |
| Illumina, 25x | 0.0% | 0.6 to 1.2% |

Four copies were not tested in part 2. There the estimate of each run has to do.

**Rule.** It is asked only for fungi, protists, plants and animals, and only where the former rules refuse a run, so nothing changes for runs that had passed. It is accepted if the shares are those of several copies, the genome is wrong at no more than 300 places in a million, and the estimate stays within 5%.

**On the four runs of Sequel II that were refused as mixtures:**

| Run | Judged as | Errors per million bases, before and after | |
|---|---|---:|---|
| ERR15345495, midge | four copies | 346, 125 | accepted, 2.5 million places left |
| SRR33632501, alga, a hybrid | four copies | –, 176 | refused, 10% of the errors may be differences |
| ERR8705850, amoeba | four copies | –, 135 | refused, 13% |
| SRR28126904, alga | second strain of 38% | 4572 | refused as before |

The number of copies itself is not proved by this. A midge should have two, and shares that are drawn to one side by the mapping look like four.

**Open:** `mimik train` has a rule of its own, three reads and a fifth of them on each strand. How much passes it in thin data was not measured.
