# The final test, 28 December 2026

Mimik against real runs that no model had seen, next to ART, InSilicoSeq, Badread and CycSim. The rules were fixed beforehand in [PROTOCOL-1.md](PROTOCOL-1.md). Good and bad results are all here, whatever they say. Panel E, the speed test, has not been run yet. Nine models were trained again afterwards and tested on new sealed runs, see [FINAL-2.md](FINAL-2.md). What follows describes the former ones.

## In short

- **One clear success.** On NovaSeq 6000, a classifier finds Mimik's reads no more easily than it finds another real run. ART and InSilicoSeq fail the same test.
- **On MiSeq the test cannot tell good from bad.** Real MiSeq runs differ so much from each other that every tool passes, even those whose reads are always found. The verdict "as close" has no value there.
- **In no classifier test was a competitor harder to spot than Mimik.** But apart from NovaSeq 6000 and MiSeq, wherever there was a second real run to compare with, Mimik's reads were easier to spot than that run.
- **HiSeq 2500 is the weakest model.** On two of three data sets its reads were always found, as were those of the competitors.
- **Variant calling is not realistic enough.** NovaSeq reads are too easy for one of two callers. Sequel II reads give about twice as many false small insertions and deletions as real ones.
- **Most single statistics are undecided.** The runs differ too much for a clear answer. This is not a pass.

## How to read the numbers

- **Classifier:** a program tries to tell simulated reads from real ones. 0.5 means it can only guess, 1.0 means it is always right. Lower is better.
- **Another real run:** the same number for two real runs. A perfect simulator reaches this number, not 0.5.
- **VERDICT:** enough independent runs, the rules allow a decision. **Description:** what was seen, without a decision. **Inconclusive:** the runs at hand cannot tell. It is never a pass.

## All ten models

| Model | Counts as | Classifier: Mimik | Best competitor | Another real run | What it says |
|---|---|---:|---:|---:|---|
| NovaSeq 6000 | **VERDICT** | **0.831** | 0.969 (InSilicoSeq) | 0.838 | **Passed: as close as another real run.** ART and InSilicoSeq failed. Single statistics: 1 of 8 passed, as for every tool, 7 inconclusive |
| MiSeq | **VERDICT, but without value** | 0.989 | 1.000 (both) | 0.985 | "As close" by the rules, but so is every tool. Single statistics: all 8 inconclusive |
| NovaSeq X | description | 0.733 | 0.989 (InSilicoSeq) | none left | Closer than the competitors on one run. How far another real run would be is unknown |
| HiSeq 2500 | description | 0.945 / 1.000 / 1.000 | 1.000 / 1.000 / 1.000 | 0.656 / 0.556 / none | HG002, HG001 and one sealed run. Weak: only on HG002, the kind of data it learned from, better than the others |
| NextSeq 2000 | **no result** | - | - | - | Both sealed runs were refused by the rules. What is known comes from development, see [STATUS.md](STATUS.md) |
| ONT R10 SUP | description | 0.862 / 0.857 | 0.999 / 0.998 | 0.542 / 0.615 | HG002 and HG004. Much closer than the competitors, clearly not like a real run |
| ONT R10 HAC | description | 0.896 | 0.999 (CycSim) | 0.537 | HG002. The same |
| Revio HiFi | description | 0.835 | 1.000 (CycSim) | 0.678 | HG002. The same |
| Sequel II, 11 kb | **does not count** | (0.942) | (1.000) | (0.695) | HG002. A control of the panel failed, so the rules discard it. Only panel B is left |
| Sequel II, 20 kb | description | 0.972 / 0.900 | 1.000 / 1.000 | 0.768 / 0.715 | HG002 and HG001. Closer than CycSim, not like a real run. The panel of HG004 does not count, as a control failed |

Numbers of one row belong to the data sets in the order named. Rows must not be compared with each other: the real runs of the human data come from one laboratory and are more alike than those of the first three rows.

## Panel A and C: the two platforms with a verdict

| Platform | Tool | Found by the classifier | Further away than a real run by (90% interval) | Verdict |
|---|---|---:|---|---|
| NovaSeq 6000 | **Mimik** | 0.831 | -0.010 (-0.042 to +0.021) | **as close** |
| | ART | 1.000 | +0.159 (+0.107 to +0.211) | further |
| | InSilicoSeq | 0.969 | +0.129 (+0.083 to +0.174) | further |
| | Mimik with `--vary-run` | 0.839 | -0.002 (-0.035 to +0.031) | description only |
| MiSeq | **Mimik** | 0.989 | -0.000 (-0.009 to +0.009) | as close, without value |
| | ART | 1.000 | +0.011 (-0.000 to +0.022) | as close, without value |
| | InSilicoSeq | 1.000 | +0.011 (-0.000 to +0.021) | as close, without value |
| | Mimik with `--vary-run` | 0.993 | +0.003 (-0.006 to +0.013) | description only |

"As close" needs the whole interval below +0.05. **On MiSeq no tool could have failed.** Two real runs already reach 0.985 of at most 1.000, so nothing can be more than 0.015 further away. I should have seen this when the rule was written. The reason for the high number is mostly quality values: MiSeq runs of different years and software differ in them completely.

Single statistics, as a multiple of the gap between two real runs. 1 is as far away as another real run, and the limit is 1.25.

| Platform | Statistic | Mimik | ART | InSilicoSeq | Mimik with `--vary-run`, description |
|---|---|---|---|---|---|
| NovaSeq 6000 | substitutions /Mb | 0.77 (0.48 to 1.22) | 0.80 (0.53 to 1.19) | 0.89 (0.59 to 1.34) | 0.86 (0.57 to 1.28) |
| NovaSeq 6000 | deleted bases /Mb | 0.65 (0.25 to 1.70) | 0.56 (0.18 to 1.78) | 0.89 (0.34 to 2.38) | 0.84 (0.33 to 2.14) |
| NovaSeq 6000 | error-free reads % | 0.68 (0.38 to 1.22) | 2.16 (1.25 to 3.73) | 1.94 (1.14 to 3.30) | 0.74 (0.46 to 1.21) |
| NovaSeq 6000 | quality distance (Phred) | 0.91 (0.61 to 1.34) | 3.04 (2.10 to 4.39) **failed** | 0.97 (0.66 to 1.43) | 1.00 (0.67 to 1.50) |
| NovaSeq 6000 | quality by cycle (Phred) | 0.87 (0.59 to 1.28) | 1.53 (1.18 to 1.98) | 0.95 (0.65 to 1.39) | 1.00 (0.68 to 1.46) |
| NovaSeq 6000 | calibration (log2) | 0.66 (0.42 to 1.05) | 0.69 (0.44 to 1.09) | 0.65 (0.41 to 1.04) | 0.70 (0.44 to 1.13) |
| NovaSeq 6000 | sequence context (log2) | 1.08 (0.83 to 1.40) | 1.73 (1.05 to 2.85) | 1.70 (1.04 to 2.78) | 1.09 (0.84 to 1.42) |
| NovaSeq 6000 | GC coverage (relative) | 0.75 (0.59 to 0.96) **passed** | 0.75 (0.58 to 0.97) **passed** | 0.77 (0.61 to 0.97) **passed** | 0.82 (0.65 to 1.03) **passed** |
| MiSeq | substitutions /Mb | 0.54 (0.18 to 1.58) | 0.54 (0.17 to 1.72) | 0.44 (0.17 to 1.13) | 1.12 (0.41 to 3.01) |
| MiSeq | deleted bases /Mb | 0.74 (0.45 to 1.22) | 1.39 (0.74 to 2.61) | 1.36 (0.73 to 2.53) | 0.70 (0.35 to 1.41) |
| MiSeq | error-free reads % | 0.51 (0.24 to 1.11) | 1.19 (0.79 to 1.80) | 1.08 (0.72 to 1.61) | 1.30 (0.65 to 2.60) |
| MiSeq | quality distance (Phred) | 0.85 (0.50 to 1.46) | 1.23 (0.76 to 2.00) | 0.87 (0.49 to 1.52) | 1.55 (1.03 to 2.34) |
| MiSeq | quality by cycle (Phred) | 0.99 (0.74 to 1.33) | 1.23 (0.90 to 1.67) | 0.99 (0.72 to 1.37) | 1.57 (1.23 to 2.00) |
| MiSeq | calibration (log2) | 0.65 (0.42 to 1.00) | 0.77 (0.30 to 1.97) | 0.78 (0.30 to 2.03) | 1.03 (0.43 to 2.47) |
| MiSeq | sequence context (log2) | 0.72 (0.47 to 1.10) | 1.44 (0.95 to 2.20) | 1.45 (0.95 to 2.20) | 0.76 (0.50 to 1.14) |
| MiSeq | GC coverage (relative) | 1.26 (0.86 to 1.86) | 0.81 (0.62 to 1.07) | 0.89 (0.67 to 1.19) | 1.27 (0.88 to 1.83) |

Everything without a mark is inconclusive. In brackets the 90% interval.

- Mimik's middle value is below the limit in 15 of 16 cases, but the intervals are wide. Only one is proven, how depth follows GC on NovaSeq 6000, and every tool passes that one.
- The protocol expected NovaSeq 6000 to be decided in 95% of cases. That calculation was too hopeful. Four of the 24 runs were refused, and probably real runs vary more unevenly than it assumed.
- Among the other measures, NovaSeq 6000 has one that stands out: the rate of inserted bases is 3.1 times as far away as another real run (1.6 to 6.2). It is not proven after correction, but probably a real weakness.

### Runs that were refused

58 runs were drawn at random, 42 passed the fixed rules. None was replaced.

| Platform | Kept | Refused, and why |
|---|---:|---|
| NovaSeq 6000 | 20 of 24 | SRR35102198 and SRR35607078 come from a NovaSeq X, SRR25317270 from a NextSeq. SRR18161368 has other quality values |
| MiSeq | 20 of 24 | SRR12801201: 54% of reads run into the adapter. SRR25475145, SRR25474716: none of the genome agrees with the reference. DRR046812: only 26% does. This left *S. pombe* with one run, so its panel is not used either |
| NovaSeq X | 1 of 4 | SRR29428862 comes from a NovaSeq 6000. SRR32784887 and SRR41000634 have quality values 2, 9, 24 and 40 or 41, where the rule knows 2, 12, 24 and 40 |
| HiSeq 2500 | 1 of 4 | SRR9031867 comes from a MiSeq. SRR18244207, ERR3394482: none of the genome agrees with the reference |
| NextSeq 2000 | 0 of 2 | SRR40349167 comes from another NextSeq. SRR24878810 has quality value 0 as well |

**One run too many was kept.** This was found after the test, on 28 December 2026. SRR32205199 is filed as NovaSeq 6000 but has 38 different quality values, and that machine writes four. The program noted quality values only where there were fewer than twelve, so the rule never saw them. The numbers in this report stay as they were computed. Without the run, the verdict on NovaSeq 6000 is the same: Mimik 0.809, another real run 0.820, difference -0.012 (-0.047 to +0.024), so **as close**, and ART and InSilicoSeq are still further away. All single statistics that failed still fail, and one more passes for Mimik and for InSilicoSeq, the calibration of qualities.

**Six more runs would be refused today.** The [audit](AUDIT.md) of 28 December 2026 asked for more facts than the rules of this test. The verdict on NovaSeq 6000 stays without SRR31768887, SRR22575049 and SRR32205199: Mimik 0.803, another real run 0.810, difference -0.007 (-0.040 to +0.026). The sealed run of HiSeq 2500, SRR8404658, has only seven quality values, so every tool had to be found there and its 1.000 says nothing about the model. The run of NovaSeq X, SRR39558287, holds two strains. On MiSeq, SRR1926311 and SRR1770413 do not fit their genome; its verdict was without value before and was not computed again. The numbers in this report stay as they were.

**The rule on quality values was too strict** for NovaSeq X and NextSeq 2000: three of these runs carry the right machine name. It also shows a gap in the models, which write only the older set of values. The rule stayed as it was, because the test had begun. Both platforms could only have been described anyway.

Errors that come from damaged DNA and not from the machine made up 0 to 17% of the confident errors in the runs that were kept.

## Human genomes (description)

| Data | Tool | Found by the classifier | Another real run | Nearer than the limit | Counts |
|---|---|---:|---:|---|---|
| hiseq-2500 HG002 | Mimik | 0.945 | 0.656 | 3 of 8 | description |
| hiseq-2500 HG002 | ART | 1.000 | 0.656 | 2 of 8 | description |
| hiseq-2500 HG002 | InSilicoSeq | 1.000 | 0.656 | 0 of 8 | description |
| ont-r10-sup HG002 | Mimik | 0.862 | 0.542 | 0 of 8 | description |
| ont-r10-sup HG002 | Badread | 0.999 | 0.542 | 2 of 8 | description |
| ont-r10-sup HG002 | CycSim | 1.000 | 0.542 | 2 of 8 | description |
| ont-r10-sup HG004 | Mimik | 0.857 | 0.615 | 6 of 8 | description |
| ont-r10-sup HG004 | Badread | 0.999 | 0.615 | 1 of 8 | description |
| ont-r10-sup HG004 | CycSim | 0.998 | 0.615 | 2 of 8 | description |
| ont-r10-hac HG002 | Mimik | 0.896 | 0.537 | 0 of 8 | description |
| ont-r10-hac HG002 | Badread | 1.000 | 0.537 | 2 of 8 | description |
| ont-r10-hac HG002 | CycSim | 0.999 | 0.537 | 1 of 8 | description |
| revio-hifi HG002 | Mimik | 0.835 | 0.678 | 5 of 8 | description |
| revio-hifi HG002 | CycSim | 1.000 | 0.678 | 0 of 8 | description |
| sequel2-hifi HG002 | Mimik | 0.942 | 0.695 | 3 of 8 | no, a control failed |
| sequel2-hifi HG002 | CycSim | 1.000 | 0.695 | 1 of 8 | no, a control failed |
| sequel2-hifi-20kb HG002 | Mimik | 0.972 | 0.768 | 3 of 8 | description |
| sequel2-hifi-20kb HG002 | CycSim | 1.000 | 0.768 | 0 of 8 | description |
| sequel2-hifi-20kb HG004 | Mimik | 0.926 | 0.776 | 5 of 8 | no, a control failed |
| sequel2-hifi-20kb HG004 | CycSim | 0.999 | 0.776 | 2 of 8 | no, a control failed |
| hiseq-2500 HG001 | Mimik | 1.000 | 0.556 | 1 of 8 | description |
| hiseq-2500 HG001 | ART | 1.000 | 0.556 | 0 of 8 | description |
| hiseq-2500 HG001 | InSilicoSeq | 1.000 | 0.556 | 0 of 8 | description |
| sequel2-hifi-20kb HG001 | Mimik | 0.900 | 0.715 | 6 of 8 | description |
| sequel2-hifi-20kb HG001 | CycSim | 1.000 | 0.715 | 3 of 8 | description |

"Nearer" counts how many of eight statistics lie within 1.25 times the gap between two real runs. **Here the competitors are sometimes ahead.** On ONT HG002, Badread and CycSim have one or two of eight, Mimik none. The two real runs there are almost the same, so the limit is very narrow. On HG004, whose real runs differ more, Mimik has six of eight, the others one and two. On HiSeq HG002, ART has the more realistic rate of wrong bases (0.6 against 5.7 times the gap).

**Why HiSeq fails.** "HiSeq 2500" is not one kind of data. The sealed run knows only seven quality values, and nine in ten of its reads end in the lowest one. HG001 has values up to 41. Mimik learned from a third kind that ends at 40, and writes only that. The qualities alone give it away. Without them, HG001 reads are hard to tell apart (alignment 0.575, real runs 0.509).

**Failed controls.** Two of 152 controls were slightly outside of what chance allows, about what one expects from so many. The protocol says that such a panel does not count, so it does not, and nothing was repeated.

## Panel B: training on one's own run (description)

Somebody trains the tools on a piece of their own run. How well do the simulated reads match the rest of it? The other half of the run itself gives 0.49 to 0.52 everywhere, which is the best possible.

| Platform | Learned from | Mimik, own training | Mimik, model that comes with it | Best competitor, own training | Own training is |
|---|---:|---:|---:|---:|---|
| NovaSeq 6000 | 5.9 Mb | **0.627** | 0.719 | 1.000 (ART), InSilicoSeq could not learn from this run | better |
| MiSeq | 22.3 Mb | **0.840** | 0.981 | 1.000 | much better |
| NovaSeq X | 21.8 Mb | **0.626** | 0.717 | 0.941 (InSilicoSeq) | better |
| HiSeq 2500 | 18.5 Mb | 0.733 | 0.748 | 1.000 | no clear difference |
| ONT R10 SUP | 58.2 Mb | 0.852 | 0.850 | 1.000 | no difference |
| ONT R10 HAC | 19.5 Mb | 0.850 | 0.878 | 1.000 | perhaps slightly better |
| Revio HiFi | 21.7 Mb | 0.751 | 0.744 | 1.000 | no difference |
| Sequel II, 11 kb | 6.2 Mb | 0.759 | **0.691** | 0.998 | rather worse |
| Sequel II, 20 kb | 9.1 Mb | 0.899 | **0.834** | 0.995 | rather worse |

Mean of two seeds. **Train on your own run for Illumina. For Sequel II, use the model that comes with Mimik** unless you have more reads than the 6 to 9 Mb used here. NextSeq 2000 has no run that its model did not learn from.

## Panel D: variant calling on HG003

Variants are called from simulated and from real reads, and the mistakes are compared. 1 means as many mistakes as with real reads. *Alike* is 0.80 to 1.25. **Too easy is as bad as too hard**, as it makes a caller look better than it is.

**NovaSeq 6000**

| Caller, error, variant | second half of the real run | mimik | art |
|---|---|---|---|
| bcftools missed snv | 1.02 (0.85 to 1.20) alike | 0.76 (0.66 to 0.88) inconclusive | 0.64 (0.53 to 0.76) easier |
| bcftools missed indel | 1.01 (0.81 to 1.28) inconclusive | 0.56 (0.42 to 0.72) easier | 0.63 (0.49 to 0.79) easier |
| bcftools false snv | 1.05 (0.74 to 1.44) inconclusive | 0.22 (0.10 to 0.42) easier | 0.21 (0.10 to 0.43) easier |
| bcftools false indel | 0.91 (0.62 to 1.30) inconclusive | 0.40 (0.25 to 0.58) easier | 0.42 (0.25 to 0.60) easier |
| clair3 missed snv | 1.03 (0.83 to 1.30) inconclusive | 0.68 (0.55 to 0.84) inconclusive | 0.64 (0.50 to 0.87) inconclusive |
| clair3 missed indel | 0.89 (0.64 to 1.25) inconclusive | 0.76 (0.60 to 0.95) inconclusive | 0.86 (0.67 to 1.12) inconclusive |
| clair3 false snv | 0.97 (0.77 to 1.32) inconclusive | 0.65 (0.41 to 0.97) inconclusive | 0.81 (0.53 to 1.19) inconclusive |
| clair3 false indel | 0.82 (0.58 to 1.16) inconclusive | 0.82 (0.63 to 1.05) inconclusive | 0.65 (0.48 to 0.88) inconclusive |

**Sequel II, 20 kb**

| Caller, error, variant | second half of the real run | mimik | cycsim |
|---|---|---|---|
| bcftools missed snv | 0.95 (0.56 to 1.59) inconclusive | 0.86 (0.52 to 1.33) inconclusive | 5.22 (3.42 to 7.98) harder |
| bcftools missed indel | 1.12 (0.88 to 1.42) inconclusive | 0.99 (0.84 to 1.17) alike | 0.61 (0.48 to 0.75) easier |
| bcftools false snv | 1.05 (0.74 to 1.57) inconclusive | 1.06 (0.75 to 1.45) inconclusive | 0.76 (0.53 to 1.10) inconclusive |
| bcftools false indel | 1.02 (0.83 to 1.27) inconclusive | 2.04 (1.77 to 2.40) harder | 0.37 (0.28 to 0.47) easier |
| clair3 missed snv | 0.35 (0.05 to 4.80) inconclusive | too few errors | too few errors |
| clair3 missed indel | 0.95 (0.65 to 1.38) inconclusive | 0.95 (0.65 to 1.30) inconclusive | 4.33 (3.25 to 5.86) harder |
| clair3 false snv | too few errors | too few errors | too few errors |
| clair3 false indel | 0.92 (0.59 to 1.39) inconclusive | 1.76 (1.29 to 2.45) harder | 0.99 (0.71 to 1.39) inconclusive |

**Verdict, for this one person only: not realistic enough on either platform.**

- **NovaSeq 6000: too easy.** With bcftools, Mimik gives only 56% of the missed indels, 22% of the false SNVs and 40% of the false indels that real reads give. ART is too easy in all four cases. With Clair3 nothing is decided. This was the best case for Mimik, as these reads come from a flow cell that trained the model.
- **Sequel II, 20 kb: twice as many false indels** as real reads give (2.0 times with bcftools, 1.8 times with Clair3). Missed indels are alike with bcftools, the rest is undecided. CycSim is too hard in two cases and too easy in two.

## The option `--vary-run` (description)

The option gives every simulation the character of a run of its own. In the two platforms with enough runs it was **not closer to unseen runs than the average**: found slightly more often (NovaSeq 6000 0.839 against 0.831, MiSeq 0.993 against 0.989), and further away in 15 of 16 statistics. This is what one expects. The average is on the whole nearer to any given run than one more random run is. The option is meant for something else: many simulations that differ from each other as real runs do. This test did not ask about that. The default stays the average.

## What changed after the rules were frozen

The methods were frozen three times. Every record is kept (`freeze-1.json`, `freeze-2.json`, `freeze-3.json`). Models, simulator, choice of runs and the limits of all verdicts never changed.

1. **00:47, first freeze** (`ba6c381`). The test stopped while the MiSeq panels were being built: with `--vary-run`, fragments have other lengths, and 19,594 pairs were written instead of 20,000. No score existed.
2. **10:05, second freeze** (`6c255ac`). The pairs of the option are counted before they are written. The five MiSeq panels were then finished by calling the same function directly, so that nothing had to be downloaded again. Panels A and C ran, then panel B stopped: CycSim had written 2.02 and 2.05% too many bases for the two Sequel II platforms, where 2% were allowed.
3. **15:01, third freeze** (`19e862f`). The author raised this tolerance to 3% for all tools. Scores existed, but nobody had looked at them. Everything that had passed before also passes now.

## What this test cannot say

- The verdicts rest on bacteria. They say little about repeats and long homopolymers of human DNA.
- Long reads have no independent runs yet. Nothing here proves that a long-read model is good enough.
- Panel D is one person and two pieces of the genome of 5 Mb each.
- These runs are used up. Whoever improves a model because of these results needs new runs for the next test.

## All numbers

This is what the program printed. Where it says "not used", the rows of that panel are shown as a description, as there is nothing to compare them with. "Controls failed" marks panels that do not count.

### Drawn runs of other laboratories

| Platform | Tool | A: found by a classifier | Real runs among each other | Further away than a real run by (90% interval) | A | C: eight primary measures | Counts as |
|---|---|---:|---:|---|---|---|---|
| novaseq-6000 | Mimik | 0.831 | 0.838 | -0.010 (-0.042 to +0.021) | as close | 1 equivalent, 7 inconclusive | **verdict** |
| novaseq-6000 | Mimik with --vary-run | 0.839 | 0.838 | -0.002 (-0.035 to +0.031) | description | 1 equivalent, 7 inconclusive | description |
| novaseq-6000 | ART | 1.000 | 0.838 | +0.159 (+0.107 to +0.211) | further | 1 equivalent, 1 outside, 6 inconclusive | **verdict** |
| novaseq-6000 | InSilicoSeq | 0.969 | 0.838 | +0.129 (+0.083 to +0.174) | further | 1 equivalent, 7 inconclusive | **verdict** |
| miseq | Mimik | 0.989 | 0.985 | -0.000 (-0.009 to +0.009) | as close | 8 inconclusive | **verdict** |
| miseq | Mimik with --vary-run | 0.993 | 0.985 | +0.003 (-0.006 to +0.013) | description | 8 inconclusive | description |
| miseq | ART | 1.000 | 0.985 | +0.011 (-0.000 to +0.022) | as close | 8 inconclusive | **verdict** |
| miseq | InSilicoSeq | 1.000 | 0.985 | +0.011 (-0.000 to +0.021) | as close | 8 inconclusive | **verdict** |
| novaseq-x | Mimik | 0.733 | - | - | description | - | description |
| novaseq-x | ART | 1.000 | - | - | description | - | description |
| novaseq-x | InSilicoSeq | 0.989 | - | - | description | - | description |
| hiseq-2500 | Mimik | 1.000 | - | - | description | - | description |
| hiseq-2500 | Mimik with --vary-run | 1.000 | - | - | description | - | description |
| hiseq-2500 | ART | 1.000 | - | - | description | - | description |
| hiseq-2500 | InSilicoSeq | 1.000 | - | - | description | - | description |

Not used, as only calibration runs or only final runs are left: miseq-final-pombe, novaseq-x-final-yeast, hiseq-2500-final-ecoli.

### Human genomes

| Platform | Tool | A: found by a classifier | Real runs among each other | Further away than a real run by (90% interval) | A | C: eight primary measures | Counts as |
|---|---|---:|---:|---|---|---|---|
| hiseq-2500-38 | Mimik | 0.945 | 0.656 | - | description | 3 of 8 nearer than the margin | description |
| hiseq-2500-38 | ART | 1.000 | 0.656 | - | description | 2 of 8 nearer than the margin | description |
| hiseq-2500-38 | InSilicoSeq | 1.000 | 0.656 | - | description | 0 of 8 nearer than the margin | description |
| ont-r10-sup-38 | Mimik | 0.862 | 0.542 | - | description | 0 of 8 nearer than the margin | description |
| ont-r10-sup-38 | Badread | 0.999 | 0.542 | - | description | 2 of 8 nearer than the margin | description |
| ont-r10-sup-38 | CycSim | 1.000 | 0.542 | - | description | 2 of 8 nearer than the margin | description |
| ont-r10-sup-HG004 | Mimik | 0.857 | 0.615 | - | description | 6 of 8 nearer than the margin | description |
| ont-r10-sup-HG004 | Badread | 0.999 | 0.615 | - | description | 1 of 8 nearer than the margin | description |
| ont-r10-sup-HG004 | CycSim | 0.998 | 0.615 | - | description | 2 of 8 nearer than the margin | description |
| ont-r10-hac-38 | Mimik | 0.896 | 0.537 | - | description | 0 of 8 nearer than the margin | description |
| ont-r10-hac-38 | Badread | 1.000 | 0.537 | - | description | 2 of 8 nearer than the margin | description |
| ont-r10-hac-38 | CycSim | 0.999 | 0.537 | - | description | 1 of 8 nearer than the margin | description |
| revio-hifi-38 | Mimik | 0.835 | 0.678 | - | description | 5 of 8 nearer than the margin | description |
| revio-hifi-38 | CycSim | 1.000 | 0.678 | - | description | 0 of 8 nearer than the margin | description |
| sequel2-hifi-38 | Mimik | 0.942 | 0.695 | - | controls failed | 3 of 8 nearer than the margin | description |
| sequel2-hifi-38 | CycSim | 1.000 | 0.695 | - | controls failed | 1 of 8 nearer than the margin | description |
| sequel2-hifi-20kb-38 | Mimik | 0.972 | 0.768 | - | description | 3 of 8 nearer than the margin | description |
| sequel2-hifi-20kb-38 | CycSim | 1.000 | 0.768 | - | description | 0 of 8 nearer than the margin | description |
| sequel2-hifi-20kb-HG004 | Mimik | 0.926 | 0.776 | - | controls failed | 5 of 8 nearer than the margin | description |
| sequel2-hifi-20kb-HG004 | CycSim | 0.999 | 0.776 | - | controls failed | 2 of 8 nearer than the margin | description |
| hiseq-2500-HG001 | Mimik | 1.000 | 0.556 | - | description | 1 of 8 nearer than the margin | description |
| hiseq-2500-HG001 | ART | 1.000 | 0.556 | - | description | 0 of 8 nearer than the margin | description |
| hiseq-2500-HG001 | InSilicoSeq | 1.000 | 0.556 | - | description | 0 of 8 nearer than the margin | description |
| sequel2-hifi-20kb-HG001 | Mimik | 0.900 | 0.715 | - | description | 6 of 8 nearer than the margin | description |
| sequel2-hifi-20kb-HG001 | CycSim | 1.000 | 0.715 | - | description | 3 of 8 nearer than the margin | description |

### Training on somebody's own run (panel B)

| Platform | Set | Found by a classifier (95% interval) |
|---|---|---|
| novaseq-6000 | half-b | 0.513 (0.505 to 0.523) |
| novaseq-6000 | art-11 | 1.000 (1.000 to 1.000) |
| novaseq-6000 | art-23 | 1.000 (1.000 to 1.000) |
| novaseq-6000 | own-11 | 0.626 (0.612 to 0.642) |
| novaseq-6000 | own-23 | 0.628 (0.614 to 0.642) |
| novaseq-6000 | shipped-11 | 0.720 (0.708 to 0.733) |
| novaseq-6000 | shipped-23 | 0.718 (0.706 to 0.731) |
| novaseq-6000 | shuffled | 0.506 (0.490 to 0.519) |
| miseq | half-b | 0.514 (0.497 to 0.526) |
| miseq | art-11 | 1.000 (1.000 to 1.000) |
| miseq | art-23 | 1.000 (0.999 to 1.000) |
| miseq | iss-11 | 1.000 (1.000 to 1.000) |
| miseq | iss-23 | 1.000 (1.000 to 1.000) |
| miseq | own-11 | 0.841 (0.833 to 0.850) |
| miseq | own-23 | 0.838 (0.828 to 0.847) |
| miseq | shipped-11 | 0.979 (0.977 to 0.982) |
| miseq | shipped-23 | 0.983 (0.980 to 0.985) |
| miseq | shuffled | 0.502 (0.488 to 0.518) |
| novaseq-x | half-b | 0.498 (0.485 to 0.511) |
| novaseq-x | art-11 | 1.000 (1.000 to 1.000) |
| novaseq-x | art-23 | 1.000 (1.000 to 1.000) |
| novaseq-x | iss-11 | 0.941 (0.934 to 0.948) |
| novaseq-x | iss-23 | 0.940 (0.932 to 0.946) |
| novaseq-x | own-11 | 0.632 (0.621 to 0.643) |
| novaseq-x | own-23 | 0.620 (0.605 to 0.635) |
| novaseq-x | shipped-11 | 0.718 (0.706 to 0.731) |
| novaseq-x | shipped-23 | 0.716 (0.706 to 0.725) |
| novaseq-x | shuffled | 0.504 (0.488 to 0.520) |
| hiseq-2500 | half-b | 0.494 (0.482 to 0.508) |
| hiseq-2500 | art-11 | 1.000 (1.000 to 1.000) |
| hiseq-2500 | art-23 | 1.000 (1.000 to 1.000) |
| hiseq-2500 | iss-11 | 1.000 (1.000 to 1.000) |
| hiseq-2500 | iss-23 | 1.000 (1.000 to 1.000) |
| hiseq-2500 | own-11 | 0.728 (0.712 to 0.749) |
| hiseq-2500 | own-23 | 0.737 (0.719 to 0.754) |
| hiseq-2500 | shipped-11 | 0.751 (0.736 to 0.764) |
| hiseq-2500 | shipped-23 | 0.744 (0.729 to 0.758) |
| hiseq-2500 | shuffled | 0.499 (0.488 to 0.512) |
| ont-r10-sup | half-b | 0.496 (0.479 to 0.504) |
| ont-r10-sup | badread-11 | 1.000 (1.000 to 1.000) |
| ont-r10-sup | badread-23 | 1.000 (1.000 to 1.000) |
| ont-r10-sup | cycsim-11 | 1.000 (1.000 to 1.000) |
| ont-r10-sup | cycsim-23 | 1.000 (1.000 to 1.000) |
| ont-r10-sup | own-11 | 0.852 (0.830 to 0.869) |
| ont-r10-sup | own-23 | 0.852 (0.827 to 0.873) |
| ont-r10-sup | shipped-11 | 0.856 (0.837 to 0.876) |
| ont-r10-sup | shipped-23 | 0.844 (0.820 to 0.868) |
| ont-r10-sup | shuffled | 0.500 (0.484 to 0.517) |
| ont-r10-hac | half-b | 0.496 (0.467 to 0.522) |
| ont-r10-hac | badread-11 | 1.000 (1.000 to 1.000) |
| ont-r10-hac | badread-23 | 1.000 (1.000 to 1.000) |
| ont-r10-hac | cycsim-11 | 1.000 (1.000 to 1.000) |
| ont-r10-hac | cycsim-23 | 1.000 (1.000 to 1.000) |
| ont-r10-hac | own-11 | 0.853 (0.838 to 0.873) |
| ont-r10-hac | own-23 | 0.847 (0.821 to 0.874) |
| ont-r10-hac | shipped-11 | 0.877 (0.848 to 0.900) |
| ont-r10-hac | shipped-23 | 0.879 (0.858 to 0.899) |
| ont-r10-hac | shuffled | 0.511 (0.502 to 0.525) |
| revio-hifi | half-b | 0.507 (0.464 to 0.560) |
| revio-hifi | cycsim-11 | 1.000 (1.000 to 1.000) |
| revio-hifi | cycsim-23 | 1.000 (1.000 to 1.000) |
| revio-hifi | own-11 | 0.724 (0.693 to 0.757) |
| revio-hifi | own-23 | 0.777 (0.737 to 0.807) |
| revio-hifi | shipped-11 | 0.745 (0.714 to 0.771) |
| revio-hifi | shipped-23 | 0.742 (0.718 to 0.768) |
| revio-hifi | shuffled | 0.501 (0.450 to 0.565) |
| sequel2-hifi | half-b | 0.516 (0.477 to 0.559) |
| sequel2-hifi | cycsim-11 | 0.997 (0.992 to 1.000) |
| sequel2-hifi | cycsim-23 | 1.000 (1.000 to 1.000) |
| sequel2-hifi | own-11 | 0.734 (0.688 to 0.775) |
| sequel2-hifi | own-23 | 0.784 (0.747 to 0.839) |
| sequel2-hifi | shipped-11 | 0.695 (0.643 to 0.743) |
| sequel2-hifi | shipped-23 | 0.686 (0.641 to 0.723) |
| sequel2-hifi | shuffled | 0.531 (0.491 to 0.576) |
| sequel2-hifi-20kb | half-b | 0.499 (0.457 to 0.558) |
| sequel2-hifi-20kb | cycsim-11 | 0.996 (0.985 to 1.000) |
| sequel2-hifi-20kb | cycsim-23 | 0.994 (0.983 to 1.000) |
| sequel2-hifi-20kb | own-11 | 0.904 (0.880 to 0.926) |
| sequel2-hifi-20kb | own-23 | 0.893 (0.852 to 0.922) |
| sequel2-hifi-20kb | shipped-11 | 0.854 (0.819 to 0.894) |
| sequel2-hifi-20kb | shipped-23 | 0.813 (0.762 to 0.870) |
| sequel2-hifi-20kb | shuffled | 0.523 (0.456 to 0.580) |


Controls failed: sequel2-hifi-38: halves all: 0.437; sequel2-hifi-20kb-HG004: shuffled all: 0.541
