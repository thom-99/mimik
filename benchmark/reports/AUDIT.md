# Audit of all sequencing runs, December 2026

Every run that taught, chose or judged a model was looked at again by the same facts. This page lists the faults and what follows from
them. `gather.py` applies the rules to every new run, and `gathered.json` keeps the facts of each.

## What was measured

| Fact | Question | Ruled out |
|---|---|---|
| machine | Do the read names and quality values belong to this machine? | if not |
| mapped | How many reads belong to the genome of the sample? | below 80% |
| differ | How often does the sample differ from its genome? | above 300 in a million bases |
| mixed | At how many places does a second strain show? Only bases of quality 30 or more count. | above 1,000 in a million |
| thin | How much of the genome is hardly covered? | above 60% |
| full | How many reads have their full length? | below 30% |
| cut | How many reads did somebody shorten at their poor end? | 10% or more |
| adapter | How many reads run into the adapter? | 50% or more |
| damage | How many confident errors were in the DNA before it was read, as after oxidation? | 50% or more, not in the final test |
| cycles | Did the machine fail at single cycles? | any, not in the final test |
| poor | How many HiFi reads promise less than 99%? | above 50% |

No run is ruled out because its reads hold many errors. That is what a model has to learn.

## Faulty runs among the old ones

| Run | Filed as | Fault | Where it was used |
|---|---|---|---|
| SRR33838381 | MiSeq | oxidised DNA, 65% of the confident errors, and one failed cycle | training until 2026-12-27, replaced |
| SRR7517878 | MiSeq | 73% mapped, 87% hardly covered, differs 400 times in a million | nowhere |
| SRR30616035 | MiSeq | one failed cycle | choice of methods |
| SRR25475145, SRR25474716 | MiSeq | not one read in a thousand belongs to the genome | drawn, left out of the final test |
| SRR1926311 | MiSeq | differs 5,992 times in a million, three failed cycles | final test |
| DRR046812 | MiSeq | 72% of the genome hardly covered | drawn |
| SRR1770413 | MiSeq | 71% mapped | final test |
| SRR12801201 | MiSeq | 56% of the reads run into the adapter | drawn |
| ERR3394482, SRR18244207 | HiSeq 2500 | 0.3% and 1.1% mapped | drawn |
| SRR9031867 | HiSeq 2500 | written by a MiSeq | drawn |
| SRR8404658 | HiSeq 2500 | seven quality values only, a different software | final test, the only sealed run |
| SRR12013804, SRR5280227 | HiSeq 2500 | the same | nowhere |
| SRR35971150 | NextSeq 2000 | differs 3,602 times in a million, and a second strain | choice of methods |
| SRR31620076 | NextSeq 2000 | differs 492 times in a million | choice of methods |
| SRR40349167 | NextSeq 2000 | written by a NextSeq 500 | drawn |
| SRR38946124 | NextSeq 2000 | 95% of the genome hardly covered | nowhere |
| SRR28349201, SRR29428862 | NovaSeq X | written by a NovaSeq 6000 | drawn, or nowhere |
| SRR39558287 | NovaSeq X | differs 1,892 times in a million, and a second strain | final test, the only run |
| SRR33540975 | NovaSeq X | one failed cycle | training |
| SRR35102198, SRR35607078 | NovaSeq 6000 | written by a NovaSeq X | drawn, left out of the final test |
| SRR25317270 | NovaSeq 6000 | written by a NextSeq 500 | drawn, left out |
| SRR18161368 | NovaSeq 6000 | six quality values, a different software | drawn, left out |
| SRR31768887 | NovaSeq 6000 | 41% mapped, 68% hardly covered | final test |
| SRR32205199 | NovaSeq 6000 | 39 quality values, 44% mapped | final test, by mistake, see `FINAL.md` |
| SRR22575049 | NovaSeq 6000 | eight failed cycles | final test |

*Drawn* means picked for the final test and refused there, or not needed.

The rules of the final test did not ask for all of these facts, so seven faulty runs took part. What that means for its results:

* **NovaSeq 6000**: the verdict stays without the three faulty runs. Mimik is found with 0.803, another real run with 0.810, and the
  difference is -0.007 (-0.040 to +0.026).
* **HiSeq 2500**: the result on the sealed run, 1.000 for every tool, says nothing about the model. A run with seven quality values can
  always be told from one with forty.
* **NovaSeq X**: 0.733 was measured on a run that holds two strains. The number is a description of that run only.
* **MiSeq**: the verdict had no value before and was not computed again.

## The new runs

A new draw asked the archive for runs of microbes whose own sample has a finished genome, one run of each study. Two fifths, 60 at most, were
sealed for the next final test and have not been opened. Of the others, this is what the rules left:

| Platform | Looked at | Of use | Main reasons against the rest |
|---|---:|---:|---|
| MiSeq | 84 | 52 | failed cycles (18), adapter (12) |
| HiSeq 2500 | 99 | 27 | quality values of another software (59), other machine (20), failed cycles (14) |
| NextSeq 2000 | 64 | 36: 22 older, 14 newer | quality values (12), failed cycles (12), other machine (9) |
| NovaSeq X | 112 | 56: 32 older, 24 newer | quality values (33), other machine (31) |
| Revio | 42 | 22 | hardly covered (14), other machine (5) |
| Sequel II | 60 | 31 | quality values (28), many reads below 99% (19) |
| ONT SUP | 10 | 8 | mapped, a second strain |
| ONT HAC | 2 | 1 | mapped |

A run can have several reasons. What this showed:

* **Two platforms hold two kinds of runs.** NextSeq 2000 and NovaSeq X write other quality values since an update of their software. A model
  writes one kind, so the newer runs need models of their own. Mimik had none.
* **Ten runs filed as HiSeq 2500 were written by a MiSeq.** Their read names are gone, but a MiSeq hardly ever gives a quality of 40 or
  more, and a HiSeq does so all the time. All runs that kept the name of a MiSeq fail this rule and no run with the name of a HiSeq does. With
  them the new HiSeq model was no better than the old one, without them it is. No such run was in the first final test.
* **ONT runs with a genome of their own sample are rare.** Only seven studies for SUP and three for HAC have one. For SUP seven more were drawn, held against a corrected relative.
* **The ONT SUP model had seen showcase runs only.** Its cells hold 0.08% errors, those of three other laboratories 0.2 to 1.1%.
* **Leftover adapter is no fact about the machine.** Laboratories trim long reads or do not, so clipped ends are left out when runs are compared.

## Weak rather than faulty

This describes the training runs of the former models, before this round.

* **HiSeq 2500**: the model learned from five flow cells of one library. One laboratory, one sample.
* **NextSeq 2000**: two runs of yeast, and both runs for the choice of methods are faulty.
* **Sequel II**: each model learned from one donor and one library. The 11 kb runs for the choice of methods used chemistry from before the release.
* **ONT R10**: all cells come from Oxford Nanopore itself.
* **Revio**: four cells from two laboratories.
* **NovaSeq X, MiSeq**: five and seven runs of microbes from different laboratories. Fewer than the differences between runs ask for.

The cells of long reads agree with each other in length, errors and promised accuracy, and none is faulty.

What became of it:

* **MiSeq, HiSeq 2500, NextSeq 2000 and NovaSeq X** learned again from 5 to 40 runs of as many studies, and have models for both kinds of quality values.
* **Revio** learned from its four human cells and 14 runs of microbes, half of the reads each. Runs of microbes alone gave as good a model for
  microbes and a much worse one for human reads (distance 2.2 to 2.4 instead of 1.1).
* **Sequel II**: `sequel2-hifi` learned from 23 runs of microbes. It is closer to other laboratories (1.79 instead of 2.98) and further from the human
  library that the former model came from (about 2.1 instead of 0.75). Mixtures of both were good at neither. `sequel2-hifi-20kb` stays as it was.
* **ONT SUP** learned from its five human cells and four laboratories that read microbes, half of the reads each. With only three usable
  laboratories nothing could be settled, so a second draw added runs whose species has a complete genome. That of the closest strain, corrected by
  the reads, stands for the one of the sample. On four laboratories that no training saw, the new model lies at 1.93 instead of 2.27, where two real runs lie
  1.63 apart. On human reads of Oxford Nanopore itself it is further away (1.83 instead of 1.54). A model of microbes alone came to 1.83 and 1.97 on
  the laboratories, but to 2.18 and 2.42 on human reads.
* **ONT HAC stays as it was**, as only one run could be used.

## Faults of ours

* A second strain was at first suspected in 18 more runs. It was poor bases that agree by chance. Only confident bases count now.
* Damage of the DNA was overestimated by 10 to 80% for the same reason, so models added errors to good bases that real reads do not have.
* Runs of the NextSeq and NovaSeq X were called cut although the software of the machine removes adapters by itself.
* The last base of a read was treated like any other. It is wrong in up to 30% of MiSeq reads and then mostly repeats the one before.
* Reads that should have had no error still got one now and then, because the corrections after training multiplied a small chance. Reads from
  short fragments were given the errors of whole reads: about 1.0 in 1,000 bases, where real runs have 0.3 to 0.6.
* The classifier does not see at which letter of a read an error or a quality stands. The first ten letters alone told MiSeq reads of Mimik from
  real ones at 0.62, where 0.5 is chance. After the corrections it is 0.51 to 0.52.
* 16 runs of the NovaSeq X were refused as cut at first. Only their adapters had been trimmed, so they are of use.
