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
