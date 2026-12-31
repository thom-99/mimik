# Second final test, 29 December 2026

After the [first final test](FINAL.md) all runs were [audited](AUDIT.md), nine models were trained again on many more runs, and a new draw was sealed. The rules were fixed beforehand in [PROTOCOL.md](PROTOCOL.md). Models, program and rules were frozen (`freeze.json`, commit `565934c`), then every model was tested once with `python benchmark/many.py final MODEL`. Nothing was changed after a result was seen. Good and bad results are all here.

## Result

**All eight models that could get a verdict passed: their reads lie as close to a real run as another real run does.** Nanopore SUP got no verdict, as only three of its four sealed runs were of use and the rules ask for four.

The numbers are distances in standard deviations (d'), as seen by a classifier that learned to tell two real runs apart. Smaller is better. *As close* means that the 90% interval of the difference stays below +0.3.

| Model | Runs | Two real runs | New model | Difference (90% interval) | Verdict | Former model | Difference (90% interval) | Verdict | Halves of one run |
|---|---:|---:|---:|---|---|---:|---|---|---:|
| `miseq` | 8 | 4.31 | **3.12** | -1.18 (-1.47 to -0.89) | as close | 3.16 | -1.15 (-1.60 to -0.70) | as close | -0.00 |
| `hiseq-2500` | 8 | 3.74 | **2.61** | -1.13 (-1.92 to -0.34) | as close | 3.09 | -0.65 (-1.07 to -0.23) | as close | -0.01 |
| `nextseq-2000` | 8 | 0.96 | **0.74** | -0.22 (-0.51 to +0.07) | as close | 0.88 | -0.08 (-0.24 to +0.09) | as close | 0.01 |
| `nextseq-2000-q40` | 8 | 0.88 | **0.65** | -0.23 (-0.39 to -0.08) | as close | 5.18 | +4.30 (+4.01 to +4.59) | further | 0.02 |
| `novaseq-x` | 8 | 1.06 | **0.74** | -0.32 (-0.54 to -0.10) | as close | 0.87 | -0.19 (-0.43 to +0.06) | as close | -0.01 |
| `novaseq-x-q9` | 8 | 0.96 | **0.71** | -0.25 (-0.39 to -0.11) | as close | 1.98 | +1.03 (+0.67 to +1.38) | further | -0.01 |
| `revio-hifi` | 8 | 1.56 | **1.35** | -0.21 (-0.69 to +0.27) | as close | 2.48 | +0.93 (+0.17 to +1.68) | inconclusive | 0.01 |
| `sequel2-hifi` | 8 | 1.97 | **2.01** | +0.04 (-0.17 to +0.26) | as close | 3.29 | +1.32 (+0.97 to +1.68) | further | 0.06 |
| `ont-r10-sup` | 3 | 1.48 | **2.06** | +0.59 (-0.57 to +1.75) | none, only three runs | 2.18 | +0.71 (+0.12 to +1.29) | none, only three runs | 0.12 |

## What it means, and what it does not

- **The large gains** are on Sequel II (3.29 to 2.01), Revio (2.48 to 1.35) and the newer runs of the NextSeq 2000 and NovaSeq X, for which there was no model. The former models failed there, or for Revio nothing could be settled.
- **The former models of MiSeq, HiSeq 2500, NextSeq 2000 and NovaSeq X would have passed as well.** The new ones are closer on average, but on MiSeq by next to nothing (3.12 against 3.16), and on HiSeq 2500 for only four of eight runs.
- **A model of many runs writes their average, and an average lies closer to most runs than they lie to each other.** To pass is therefore easier than to look like one particular run. For that there is `mimik train`.
- **Where real runs differ a lot, passing says less.** On MiSeq two real runs lie 4.31 apart, and Mimik 3.12 from them. On NovaSeq X it is 1.06 and 0.74.
- **Nanopore SUP is the weakest platform tested.** It lies 2.06 from a real run, and two real runs 1.48 apart.
- **Not tested:** nanopore HAC, as there is only one sealed run, and Sequel II of 20 kb, which is meant for human libraries. NovaSeq 6000 passed the first final test and has not changed.
- **All runs are microbes.** On human reads the new HiSeq 2500, Sequel II and nanopore SUP models were further from the validation run than the former ones ([AUDIT.md](AUDIT.md), README).
- Eight verdicts were made at 5% on each side without correction for their number.
- For the newer NextSeq 2000 the former model reaches the same distance for every run, as it writes other quality values. Any classifier sees that at once, and the number says no more than that.

## Every run

Distance of the new and of the former model to the real run on the same genome.

| Model | Run and distance of the new and the former model to it |
|---|---|
| `miseq` | SRR24223047 2.01/2.02, SRR28314635 3.21/2.40, SRR1999717 1.59/2.24, SRR33850404 3.46/3.91, SRR7663870 3.38/3.80, SRR11096018 2.13/2.83, SRR4897145 5.18/3.62, SRR24476456 2.29/2.59 |
| `hiseq-2500` | SRR11575092 2.64/3.12, SRR22388519 2.88/2.18, SRR37279948 2.08/1.82, SRR10389893 1.85/2.69, SRR5985704 2.36/4.11, SRR3216346 2.67/4.44, SRR11109606 3.09/3.02, SRR10438137 1.81/1.68 |
| `nextseq-2000` | SRR31488509 0.76/0.70, SRR28543202 0.63/0.77, SRR27329153 0.82/1.14, SRR34274612 1.01/0.90, SRR25778917 0.94/0.73, SRR31931840 0.62/0.69, SRR32478372 0.55/0.80, SRR28797807 0.51/0.95 |
| `nextseq-2000-q40` | SRR41349676 1.10/5.18, SRR34450844 0.46/5.18, SRR36366929 0.57/5.18, SRR34965681 0.65/5.18, SRR36489914 0.85/5.18, SRR35559050 0.38/5.18, SRR33530989 0.74/5.18, SRR33558856 0.54/5.18 |
| `novaseq-x` | SRR30352735 0.60/0.76, SRR36465472 0.55/0.53, SRR29479713 0.63/0.80, SRR32269937 0.77/0.88, SRR33399032 0.59/0.75, SRR32080091 1.22/1.45, SRR40876771 0.54/0.79, SRR29451337 0.90/0.94 |
| `novaseq-x-q9` | SRR35525806 0.84/1.74, SRR39369384 0.39/2.03, SRR34870377 0.93/1.76, SRR35060017 1.12/2.47, SRR39619131 0.49/2.19, SRR39758555 0.77/1.76, SRR37151496 0.51/2.09, SRR36316113 0.27/1.82 |
| `revio-hifi` | SRR34947915 1.63/1.66, SRR36719412 0.79/1.95, SRR41269460 1.05/2.24, SRR37368549 1.23/1.96, SRR32735229 0.87/2.08, SRR33150860 1.39/3.34, SRR39707740 1.18/2.90, SRR34291211 0.87/2.45 |
| `sequel2-hifi` | SRR34347629 1.46/3.34, SRR25242965 1.80/3.68, SRR24512027 1.01/2.53, SRR24058017 1.80/2.64, SRR40145261 1.12/2.33, SRR35148188 1.65/3.13, SRR30940508 1.08/2.06, SRR35211480 2.25/3.21 |
| `ont-r10-sup` | ERR15964283 1.48/1.90, ERR15479338 2.22/2.59, ERR17671489 2.50/2.12 |

## Sealed runs that were opened

Runs were opened in the order of the draw until eight were of use. Errors were never a reason to refuse one. Those left stay sealed.

| Platform | Sealed | Opened | Of use | Refused, with reasons |
|---|---:|---:|---:|---|
| hiseq-2500 | 60 | 28 | 8 | SRR7655556: quality values [2, 13, 22, 27, 32, 38, 40] are not those of this machine; SRR25740910: reads named M01746 come from another machine, quality values [2, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18] are not those of this machine; SRR9902563: quality values [2, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 24] are not those of this machine; SRR20937005: 57% of the reads run into the adapter, 69% of the genome is hardly covered; SRR10579999: quality values [2, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18] are not those of this machine; SRR8786602: quality values [2, 13, 22, 27, 32, 38, 40] are not those of this machine; SRR10595332: quality values [2, 13, 22, 27, 32, 38, 40] are not those of this machine; SRR16848028: quality values [2, 11, 25, 37] are not those of this machine; SRR27996658: reads named MNG003 come from another machine, quality values [2, 11, 25, 37] are not those of this machine; SRR3971168: quality values [2, 13, 22, 27, 32, 38, 40] are not those of this machine; SRR12042681: quality values [2, 11, 25, 37] are not those of this machine; SRR2912552: quality values [8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19] are not those of this machine, 53% of the reads run into the adapter; SRR10143191: quality values [2, 13, 22, 27, 32, 38, 40] are not those of this machine; SRR5572609: quality values [2, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 24] are not those of this machine; SRR3952284: quality values [2, 13, 22, 27, 32, 38, 40] are not those of this machine; SRR8714534: quality values [2, 13, 22, 27, 32, 38, 40] are not those of this machine; SRR8550728: reads named M04048 come from another machine, quality values [7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18] are not those of this machine; SRR8670595: quality values [2, 13, 22, 27, 32, 38, 40] are not those of this machine; SRR9672189: quality values [2, 13, 22, 27, 32, 38, 40] are not those of this machine; SRR10325924: quality values [2, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17] are not those of this machine |
| miseq | 60 | 12 | 11 | SRR21133399: 50% of the reads were cut, and not where the fragment ends |
| nextseq-2000 | 60 | 40 | 25 | SRR42249334: quality values [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12] are not those of this machine; SRR31926022: reads named A01083 come from another machine, quality values [2, 11, 25, 37] are not those of this machine; SRR40316041: reads named LH00162 come from another machine, quality values [2, 9, 24, 40] are not those of this machine; SRR33436066: quality values [2, 12, 24, 26, 34, 40] are not those of this machine, only 0% of the reads belong to the genome of the sample, 100% of the genome is hardly covered; SRR35839920: only 52% of the reads belong to the genome of the sample, 66% of the genome is hardly covered; SRR32189560: reads named NB501745 come from another machine, quality values [0, 14, 21, 27, 32, 36] are not those of this machine; SRR37634702: reads named LH00281 come from another machine, quality values [2, 9, 24, 40] are not those of this machine; SRR33405397: the sample differs from its genome 13303 times in a million bases; SRR33319771: quality values [2, 9, 20, 34] are not those of this machine, only 24% of the reads have full length; SRR40763855: reads named LH00941 come from another machine, quality values [2, 9, 24, 40] are not those of this machine; SRR35777316: only 14% of the reads have full length; SRR21266989: quality values [14, 21, 27, 32, 36] are not those of this machine; SRR31700745: reads named MG01HX07 come from another machine, quality values [2, 8, 12, 22, 27, 32, 37, 41] are not those of this machine; SRR41594723: reads named VL00280 come from another machine, quality values [9, 20, 34] are not those of this machine, 55% of the reads run into the adapter; SRR39251896: reads named LH00162 come from another machine |
| novaseq-x | 60 | 28 | 16 | SRR35500914: reads named A00261 come from another machine, quality values [2, 11, 25, 37] are not those of this machine; SRR29182579: reads named A01619 come from another machine, quality values [2, 11, 25, 37] are not those of this machine; SRR27319389: holds no pairs; SRR38108274: reads named A01056 come from another machine, quality values [2, 11, 25, 37] are not those of this machine; SRR35003493: reads named A01927 come from another machine, quality values [2, 11, 25, 37] are not those of this machine; SRR40316039: reads named VH00487 come from another machine, quality values [2, 12, 26, 34] are not those of this machine; SRR30676207: reads named A00709 come from another machine, quality values [11, 25, 37] are not those of this machine; SRR41628909: reads named A00917 come from another machine, quality values [2, 11, 25, 37] are not those of this machine; SRR38170963: 76% of the genome is hardly covered; SRR42004150: only 65% of the reads belong to the genome of the sample; SRR27241223: reads named A01619 come from another machine, quality values [11, 25, 37] are not those of this machine; SRR35264040: only 71% of the reads belong to the genome of the sample |
| ont-r10-hac | 1 | 0 | 0 | none |
| ont-r10-sup | 4 | 4 | 3 | SRR34718398: only 76% of the reads belong to the genome of the sample |
| revio-hifi | 28 | 24 | 8 | SRR30541373: 91% of the genome is hardly covered; SRR37421585: reads named m21107 come from another machine; SRR39988555: 91% of the genome is hardly covered; SRR40646000: 66% of the genome is hardly covered; SRR34500465: reads named m64108e come from another machine, quality values [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12] are not those of this machine; SRR40412272: only 12% of the reads belong to the genome of the sample, 100% of the genome is hardly covered; SRR33685511: 87% of the genome is hardly covered; ERR13656542: 83% of the genome is hardly covered; SRR41179475: 89% of the genome is hardly covered; SRR35110076: 99% of the genome is hardly covered; ERR13963662: 88% of the genome is hardly covered; SRR33296893: 99% of the genome is hardly covered; SRR29085466: 78% of the genome is hardly covered; SRR30540209: 93% of the genome is hardly covered; SRR40157266: 99% of the genome is hardly covered; SRR29606797: 97% of the genome is hardly covered |
| sequel2-hifi | 60 | 12 | 10 | SRR10851446: quality values [0] are not those of this machine, 100% of the reads promise less than 99%, which HiFi reads by definition do not; SRR24147545: quality values [0] are not those of this machine, 100% of the reads promise less than 99%, which HiFi reads by definition do not |
