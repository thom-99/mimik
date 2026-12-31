# Notes of the development until 29 December 2026

Kept as it was written. Scripts, documents and panels named here are in the history of the repository, at the commit `c25b4d7`.

Milestone one's audit and rules follow further down. This first part describes the tool. All results in this document are development evidence, not a validation.

**The final test ran on 28 December 2026, and its results are in [FINAL.md](FINAL.md).** On NovaSeq 6000, Mimik's reads were as hard to tell from a real run as another real run, and those of ART and InSilicoSeq were not. On MiSeq the test could not tell good from bad. The other platforms were only described, and NextSeq 2000 has no result. For it, the sealed runs, the calibration runs and HG001 were opened once. The RNA sample SAMN02199429 stays sealed. What follows was written before.

Nine models were trained again on 28 and 29 December. [AUDIT.md](AUDIT.md) tells why and on what, and [FINAL-2.md](FINAL-2.md) what the test on new sealed runs showed: eight are as close to a real run as another real run is, and nanopore SUP got no verdict. Its model was then trained again on 13 laboratories, see [NANOPORE.md](NANOPORE.md).

## Third round, 27 December 2026: last development before the final test

Nothing sealed was opened in this round: no HG001 read, no SEQC sample, no drawn calibration or final run. HG002 and HG004 were not scored again.

### Every reported issue

| Issue | Finding | What was done |
|---|---|---|
| Validation data in training masks | **Confirmed, and wider than reported.** MiSeq 163 places, ONT HAC 13,642. For NovaSeq 6000, the held-out run itself decided the places (58% usable, now 69%). ONT SUP used the known variants of a held-out donor. NovaSeq X: none | Masks for learning come from training runs only, masks for judging from all. MiSeq, NovaSeq 6000, HAC and SUP trained again |
| `pools.py` returns too few values | **Confirmed** | One code path for all panels, with a test |
| HiSeq HG001 goes to the HG002 builder | **Confirmed** | Only the HG002 panel uses the old builder, with a test |
| Unequal amounts | **Confirmed.** NovaSeq real runs held 29,936 or 40,000 reads, HAC 13 to 20 Mb, Sequel II 14.7 to 19.4 Mb for 16.5 | All real runs are cut to one length and amount. Unequal panels are refused |
| Short stretches of the reference | **Confirmed, with a worse fault behind it.** Asked for 20x, short stretches got 0 to 0.5x and the longest 40x | Every stretch gets its depth, now 19.7 to 20.1x. Stretches too short for a read give none and do not count |
| Empty output at very low depth | **Confirmed** | At least one read, and a warning |
| HAC model and `mimik train` differ | **Confirmed** | No separate setting is justified (below). The released HAC model is now trained the way `mimik train` does it |
| Old results used again, overwritten, or without origin | **Confirmed** | A result is used again only if reads, reference, masks, model, code and tools are identical. Older ones are set aside. Each holds its origin |
| Downloads not fully checked | **Confirmed** | A checksum is needed after the first download, and BAMs must be complete |
| Training pieces shrink with more data | **Mechanism confirmed, harm not found** (below) | Pieces hold at least 1,000 steps. Present trainings do not change |

### Do long reads need long training pieces?

The trainer takes a fixed number of steps from all reads, so more reads mean shorter pieces. Loss on an unseen run (errors / qualities), always the same number of steps, a tenth of the usual training, seeds 1 and 2:

| Longest piece | HAC, seed 1 | HAC, seed 2 | Revio, seed 1 | Revio, seed 2 |
|---|---:|---:|---:|---:|
| 15 | 0.06506 / 2.5566 | 0.06605 / 2.5529 | 0.00863 / 0.3815 | 0.00833 / 0.3776 |
| 50 | 0.06484 / 2.5511 | 0.06590 / 2.5483 | 0.00863 / 0.3797 | 0.00833 / 0.3758 |
| 128 | 0.06484 / 2.5493 | 0.06590 / 2.5471 | 0.00864 / 0.3795 | 0.00832 / 0.3751 |
| 400 | 0.06498 / 2.5518 | 0.06592 / 2.5482 | 0.00864 / 0.3792 | 0.00833 / 0.3746 |
| 1,000 | 0.06486 / 2.5529 | 0.06596 / 2.5493 | 0.00865 / 0.3792 | 0.00833 / 0.3752 |
| whole reads | 0.06535 / 2.5648 | 0.06630 / 2.5574 | 0.00867 / 0.3797 | 0.00832 / 0.3753 |

- Pieces of 50 to 1,000 steps are equally good. Pieces of 15 steps lose 0.2 to 0.3% on HAC and 0.6% on the qualities of Revio. Whole reads lose 0.4 to 0.7% on HAC, as fewer different reads fit in, and next to nothing on Revio.
- **The feared harm is far away.** Pieces are now 1,680 steps long on average for SUP, the shortest of all long-read platforms measured, and 9,800 for HAC. SUP would need more than thirty times its present reads to reach 50 steps.
- A minimum of 1,000 steps now rules it out. It costs nothing and changes no present training.
- The loss asks how well a model follows a real read. Whether long simulated reads drift was not tested here.

### Which runs may be used for what

`manifest.json` now lists all 130 runs that were considered, with part, origin and the reasons against them. `python benchmark/catalogue.py` checks the rules.

- **Hidden ties found.** The NovaSeq 6000 reads of HG002 and HG004 come from flow cell HV3C3DSXX, which also trained the model. The held-out runs of HiSeq 2500 and Sequel II share the library of the training runs. All are marked as dependent and cannot count as a test of a new run.
- **Runs for the final test were drawn at random** from the public archive, from its records alone. The first draw took one run per study. Half of its NovaSeq 6000 runs were one institute, which files every library as a study of its own. It was drawn again before any read was seen, with one run per laboratory and day of release. Of 263 NovaSeq 6000 studies, only 89 are independent by this rule.
- **Too few independent runs exist** for NextSeq 2000 (3), HiSeq 2500 at 2 x 250 (6) and NovaSeq X (7). Long reads have none yet. For these platforms no claim of equivalence will be possible.

### What the final test can prove

The old score counted measures "within real variation", with the largest gap between any two real runs as the limit. One odd run made every tool pass. The new test fixes the margin beforehand, uses runs as units and may answer *inconclusive*. Simulations with a tool that writes exactly the average run:

| Calibration and final runs, each | Recognised as equivalent |
|---|---:|
| 4 of one genome | 4% |
| 8 of one genome | 56% |
| 12 of one genome | 99% |
| 6 and 6 of two genomes (NovaSeq 6000) | 95% |
| 5, 3, 2, 1 and 1 of five genomes (MiSeq) | 52% |

A tool exactly on the margin passes wrongly in 1 to 2% of cases and fails wrongly in 4 to 8%. **All earlier counts such as "19 of 26" rest on one to six real runs and prove no equivalence.** They remain useful to compare tools with each other.

### Do variant callers behave the same? (HG003, reads of the second round)

Errors of the caller with simulated reads, divided by those with real reads. *Easier* and *harder* need an interval completely outside 0.80 to 1.25, *alike* one completely inside.

| Reads | Easier | Harder | Alike | Inconclusive |
|---|---|---|---|---|
| Mimik, NovaSeq 6000 | bcftools: missed indels 0.54, false SNVs 0.21, false indels 0.40. Clair3: false SNVs 0.55 | none | none | four, all between 0.70 and 0.78 |
| ART, NovaSeq 6000 | bcftools: all four, 0.21 to 0.64 | none | none | Clair3: all four, 0.64 to 0.86 |
| Mimik, Sequel II 20 kb | none | bcftools: false indels 2.41 | bcftools: missed indels 1.01 | six |
| CycSim, Sequel II 20 kb | bcftools: missed indels 0.61, false indels 0.37 | missed SNVs 5.2 (bcftools), missed indels 4.3 (Clair3) | none | four |

- **NovaSeq reads of Mimik are too easy for variant callers**, as those of ART are. Whoever tests a pipeline with them will see too few errors.
- **The regions are too small to prove much.** Two halves of the same real run come out as alike in one of 16 comparisons and as inconclusive in the others. The 10 Mb must grow about fourfold before *alike* can be expected for a perfect simulator.

### Should HAC models learn quality courses, as SUP models do?

`mimik train` lets qualities follow short courses of real reads on all nanopore data, but the released HAC model was older. Three seeds of each, on training places free of the leak, judged by flow cell PAY12990, which none saw:

| | With courses | Without |
|---|---:|---:|
| Loss on errors | **0.06170, 0.06408, 0.06297** | 0.06198, 0.06442, 0.06333 |
| Loss on qualities | **2.5126, 2.5101, 2.5055** | 2.5168, 2.5162, 2.5107 |
| Classifier on whole reads, 0.5 is best | 0.859, 0.878, 0.855 | 0.869, 0.873, 0.842 |
| Gap in Q30 to six real cells, points | 2.35 | **1.85** |
| Gap in qualities to six real cells, Phred | 0.84 | **0.71** |

- **With courses the loss is lower with every seed**, by 0.5% on errors and 0.2% on qualities. The classifier sees no difference (0.864 and 0.861, real cells 0.609). The overall level of quality is slightly further off with every seed.
- **Decision: a tie, so no new setting.** One way for all nanopore data is simpler, and the released model then equals what users get from `mimik train`.

### How real are the reads, one by one? (four questions asked before the final test)

`benchmark/anatomy.py` cuts every real run of a platform to one amount, maps it like simulated reads and measures every read. `portrait.py` compares the sets, `character.py` measures how runs differ, for `mimik dna --vary-run`, `stability.py` measures what chance alone changes. Only development and validation runs were read.

**Two faults of the measurement were found first.**

- **Margins.** The pieces of genome in the training folders have margins of 45 kb on both sides, where no real read lies and nothing can be judged. Simulated reads covered them evenly. In the development panels of NovaSeq 6000 and Revio, 23 to 26% of the simulated reads lay there and 1 to 8% of the real ones. A classifier can find such reads by their place alone, and they counted as free of errors. The classifier and all comparisons now use only places where both sets have reads and half the bases can be judged. The scoring panels have no such margins, so **all scores stand**, but earlier development values of the classifier for these two platforms were too pessimistic.
- **Trimmed ends.** A quarter of the real HiSeq reads miss one base, a sixteenth two and a sixty-fourth three. That is what a trimming program leaves that cuts any end resembling the first bases of the adapter. It is the laboratory's program and not the machine, so Mimik keeps writing untrimmed reads.

**Faults of Mimik that averages had hidden, and what was done:**

| Fault | Real | Mimik before | Change |
|---|---|---|---|
| Illumina: errors that both mates of a pair share, per Mb | 75 to 366 | 4 to 34 | The molecule itself carries errors, learned from overlapping mates |
| Illumina: reads with exactly one error (NovaSeq 6000) | 6.8 to 9.1% | 5.6% | Reads with one or two errors get exactly as many |
| Long reads: a wrong base inside a run of equal bases stands beside the base it resembles | 35 to 65% | 90% | The place is learned |
| Long reads: a second wrong base in the same run (SUP) | 6 to 19 in 10,000 | 1 to 4 | Learned |
| Nanopore: insertions of 100 bases and more, per Mb | 0.7 to 1.9 | 0 | Loops of short repeats and long jumps are learned |
| Reads joined from two unrelated molecules | nanopore 1.2 to 2.0%, HiFi 0.2 to 2.2% | 0 | Learned. Breaks that several reads share are variants and do not count |
| Nanopore: bases beyond the end of the molecule | damaged adapter, quality 8 to 9 | random bases, quality 15 to 16 | The adapter is found in the reads |
| HiFi: reads that promise more than 1% errors | none | 2.0 to 2.7%, with 10 to 13% of all errors | Such reads are written again, as the machine never gives them out |

**More faults that averages had hidden, found on the way:**

| Fault | Real | Mimik before | Change |
|---|---|---|---|
| Illumina: insertions and deletions in long runs of one base (NovaSeq 6000, runs of 7 and more) | 400 to 1,100 per Mb | about 8 per Mb | Each length borrowed 20 expected events from shorter ones, which drowned what was seen. Rates now follow a trend over lengths |
| Nanopore: stretches of 30 to 100 bases that have nothing to do with the molecule (SUP) | 6.4 to 8.0 per Mb | 0.7 to 0.8 | Learned by read quality, mostly in poor reads. Now 5.9 |
| Nanopore: a wrong base depends on whether a C and G stand side by side | up to 2-fold | ignored | The place of a wrong base is learned with its neighbours |

**Three faults that this round itself had brought in.** All were found by the same comparisons before anything was released, and each has a test now:

- **Errors of the molecule were counted twice.** The network had learned from all errors, and the molecule's came on top. HiSeq and NextSeq then showed too many errors early in the read. Errors of the machine now keep their own places.
- **Short fragments are damaged about twice as often.** Only their mates overlap, so only they show errors of the molecule, and their rate had been used for all reads. Wrong bases of good quality were 1.4 to 2 times too frequent. The rate is now scaled to what all reads show, and coincidences are taken off.
- **Masked bases counted as garbled.** In HiFi reads all 64 to 77 "garbled stretches" were places masked in the reference. Error clusters came out three times too frequent. HiFi reads have none now, and SUP keeps 396 of 495.

**Long reads ignored GC content.** Real Revio cells read regions of 60 to 70% GC 20 to 35% less often, all five alike, and nanopore cells 10 to 15% less. Mimik spread long reads evenly, as only the short-read model knew GC. `mimik train` now compares the GC share under whole reads with places drawn evenly. A long read has few independent places in a genome, so a smooth curve is fitted, held back when little was seen and level beyond what was seen. A test learns a known curve back within 8% and finds no effect where there is none.

| GC and coverage | Distance to real runs before (1 = two real runs) | after | All characteristics on unseen runs before (lower is better) | after |
|---|---:|---:|---:|---:|
| ONT SUP | 2.10 | **1.71** | 0.900 | **0.889** |
| ONT HAC | 1.13 | **0.95** | 0.865 | **0.854** |
| Revio | 3.20 | **2.11** | 1.271 | **1.242** |
| Sequel II, 11 kb | below 1.4 | | 0.668 | **0.664** |
| Sequel II, 20 kb | below 1.4 | | 1.377 | **1.345** |

Each step is small, but all five go the same way. Revio stays twice as far from real cells as they are from each other.

### Result of the study on whole reads

All ten models were trained again. *Unseen runs* is the mean score over all characteristics of a run, on runs that no training saw. Lower is better. For comparison, the average of the other real runs scores 0.86 to 1.02 on a run left out. Better and worse count only what is more than luck. Every number, by run, is in STUDY.md.

| Profile | Unseen runs, before | after | after, as a run of its own | Unseen runs | Relationships better / worse / luck | Properties of a run better / worse / luck | Still more than 1.5 times as far as two real runs |
|---|---:|---:|---:|---:|---|---|---|
| novaseq-6000 | 0.95 | 0.95 | 0.93 | 1 | 3 / 2 / 8 | 6 / 5 / 12 | none |
| novaseq-x | 21.89 | 18.68 | 19.34 | 2 | 11 / 1 / 1 | 14 / 8 / 2 | insert size and adapter 5.5; insert size and errors 5.4; read position and errors 5.1 |
| miseq | 0.88 | 0.81 | 0.70 | 1 | 2 / 0 / 11 | 9 / 7 / 8 | none |
| nextseq-2000 | 1.52 | 1.55 | 2.10 | 2 | 5 / 2 / 6 | 11 / 5 / 8 | insert size and errors 1.9; quality of mate 1 and mate 2 1.6 |
| hiseq-2500 | 2.92 | 2.59 | 2.64 | 2 | 5 / 2 / 6 | 13 / 6 / 5 | insert size and adapter 14.6; sequence context and errors 2.1; read quality and errors 1.9 |
| ont-r10-sup | 0.93 | 0.88 | 0.94 | 3 | 2 / 0 / 8 | 3 / 1 / 18 | sequence context and errors 3.4; GC and coverage 1.7; reported quality and errors 1.6 |
| ont-r10-hac | 0.93 | 0.86 | 0.83 | 3 | 3 / 0 / 7 | 1 / 2 / 19 | sequence context and errors 4.9 |
| revio-hifi | 1.23 | 1.17 | 1.07 | 1 | 1 / 0 / 9 | 5 / 0 / 17 | errors in the worst 100 bases 2.9; GC and coverage 2.1; read quality and errors 1.6 |
| sequel2-hifi | 0.87 | 0.64 | 0.74 | 2 | 0 / 2 / 8 | 5 / 3 / 14 | reported quality and errors 1.9; errors in the worst 100 bases 1.5 |
| sequel2-hifi-20kb | 1.35 | 0.93 | 0.74 | 2 | 3 / 0 / 7 | 5 / 0 / 17 | reported quality and errors 1.5 |

**Reading the table.**

- **Nine of ten platforms foresee unseen runs better than before or equally well.** NovaSeq 6000 is a tie, and NextSeq 2000 is 2% worse on its two runs.
- **Losses.** Sequel II 11 kb gained on unseen cells, but two relationships are worse: quality along the read (1.0 to 1.3) and indels in long runs (1.0 to 1.2). HiSeq mates share fewer errors than real ones, because only short fragments overlap, those are damaged twice as often, and Mimik gives all fragments one rate.
- **Errors now rise too little along HiSeq and NextSeq reads.** From the first to the last third they grow 6.7-fold in real HiSeq reads, 6.1-fold before this round and 5.3-fold now. For NextSeq it is 3.1, 2.8 and 2.0. Errors of the molecule are spread evenly over the read, and the network learned the rise from all errors together. NextSeq mates also agree less in quality (0.56 real, 0.54 before, 0.47 now).
- **Qualities of nanopore reads fall too little towards the end** (SUP by 0.62 in real reads, 0.34 in Mimik, 0.26 before), and poor reads and errors go together too tightly (-0.69 real, -0.76).
- **NovaSeq X looks bad for a reason outside the model.** Its two comparison runs come from one laboratory, machine and strain and are nearly alike, so the unit of measurement is tiny. Its five training runs differ 13-fold in confident errors (59 to 760 per Mb), each with a pattern of its own.
- **One MiSeq library was oxidised and has been replaced**, see below. That explains only a small part of the errors that Mimik writes at high quality for MiSeq: 565 per Mb at quality 30 and above before, 515 now, against 203 to 484 in the training runs.
- **Extreme reads.** Nanopore: dense clusters were 20 times too rare on SUP and are now 1.25% of reads against 0.84 to 0.97%. Reads with extremely many errors are still too rare (0.69 against 1.0%). Revio: clusters remain five times too rare.

**Classifier, NovaSeq 6000, 0.5 is best.**

| Judged by | Mimik | Another real run | ART | InSilicoSeq |
|---|---:|---:|---:|---:|
| Human, flow cell HV5TMDSX7, seen by no training | 0.738, 0.744 | 0.717, 0.722, 0.726, 0.742 | | |
| *E. coli* and *M. tuberculosis*, four runs drawn at random from the training part | 0.795 | 0.822 | 1.000 | 0.969 |

- **Mimik is about as hard to tell from a run as another real run is.** The new model did not change this. The former one had 0.74 to 0.76 on the human cell.
- By the rules of the protocol the answer for the bacteria is still *inconclusive* (-0.03, from -0.17 to +0.12), as only four runs judge. All measures of `fidelity.py` that apply are inconclusive or equal there too. The final test has more runs.
- The share of unmapped reads was taken out of the comparison. Real reads enter a panel because they map.

**Training on a run of one's own, Revio** (`custom.py`, classifier on all features, two simulations each):

| | Before this round | Now |
|---|---:|---:|
| Trained on the run itself | 0.809, 0.835 | **0.724, 0.777** |
| Model of several flow cells | 0.820, 0.808 | **0.745, 0.742** |
| CycSim | 1.000, 1.000 | 1.000, 1.000 |
| Two halves of the real run | 0.509 | 0.507 |

Both are harder to spot than before, and still tie with each other.

### How much of a result is chance? (seven models and 16 simulated sets of each platform)

Only one thing was changed at a time. Other training runs means another choice of two of four runs (MiSeq) or two of five (HAC). Numbers are standard deviations, in units of the spread between real runs or of the distance between two real runs:

| | Other training runs | Other training seed | Other simulation seed |
|---|---:|---:|---:|
| MiSeq: properties of a run, median of 24 | **0.468** | 0.001 | 0.022 |
| MiSeq: relationships, median of 13 | **0.272** | 0.007 | 0.025 |
| MiSeq: classifier, area under the curve (mean 0.969) | 0.007 | 0.002 | 0.001 |
| HAC: properties of a run, median | **0.640** | 0.000 | 0.321 |
| HAC: relationships, median | **0.314** | 0.019 | 0.105 |
| HAC: classifier, area under the curve (mean 0.926) | 0.009 | **0.023** | 0.003 |

- **Which runs a model learns from matters most**, on both platforms. One set of runs is not enough to judge a platform.
- **The training seed does nothing on MiSeq.** On HAC it moves the classifier by 0.023, and little else. The loss on errors moves by up to 4%.
- **One simulated set of long reads is a noisy measurement.** It holds a few thousand reads, so another simulation seed alone moves its properties by a third of the spread between real flow cells. Four sets per model halve that. For MiSeq one set is enough.
- These numbers decide in STUDY.md which changes are more than luck: those above two standard errors of the difference. MiSeq stands in for the other short-read platforms and HAC for the other long-read ones.

**Long reads: a bad seed costs realism.** ONT SUP, same reads, same program, judged by flow cells that no training saw. Eight simulations of each seed and four of the model before the GC effect:

| Model | Loss on errors | All characteristics on three unseen flow cells (lower is better) |
|---|---:|---:|
| Seed 2 | **0.0322** | 0.875 |
| Before the GC effect, tables otherwise alike | 0.0331 | 0.889 |
| Seed 3 | 0.0336 | **0.856** |
| Seed 1 | 0.0346 | 0.983 |
| Model before this round | | 0.929 |

- One seed of three is clearly worse, the others are alike.
- Revio, judged by the one cell that no training saw: losses 0.00801, 0.00814 and 0.00814, characteristics **1.17**, 1.88 and 1.43. The model before this round has 1.23.
- Sequel II 20 kb, two unseen cells: losses 0.0183, 0.0179 and 0.0183, characteristics 1.37, **0.93** and 0.91. Before this round 1.35.
- Sequel II 11 kb, two unseen cells: losses 0.0122, 0.0119 and 0.0122, characteristics 0.70, **0.65** and 0.71. Before this round 0.87.
- ONT HAC, three unseen cells: losses 0.0626, 0.0637 and 0.0635, characteristics **0.86**, 0.86 and 0.88. Before this round 0.93.
- **The seed with the lowest loss was a good one each time. But the loss does not find every bad one**: on 20 kb reads seeds 1 and 3 lose the same and differ by half in realism.
- **Rule, set after SUP and before the other platforms were seen: long-read models are the best of three seeds by the loss on errors of the validation run.** Results on that run are slightly flattered by the choice. The final test uses other runs.
- Earlier comparisons of long-read models with one seed each cannot show differences below about 5% in loss.

### Do more independent runs help? (MiSeq, four against seven)

The MiSeq model had learned from four runs, all of *E. coli* K-12, although four more had been drawn for training. Three of them joined: *E. coli* BL21, *Caulobacter* and one more K-12. The fourth, a yeast, is a cross of two strains, and only 11.6% of its genome could be judged. Both sides got the same number of reads, 225,700, and were judged by SRR27106981, which neither had seen.

| | Four runs, seeds 1 to 3 | Seven runs, seeds 1 to 3 | Falls by, 95% interval |
|---|---:|---:|---:|
| Loss on errors | 0.0546, 0.0533, 0.0540 | **0.0524, 0.0529, 0.0531** | 2.2% (-0.2 to 4.6) |
| Loss on qualities | 1.251, 1.241, 1.239 | **1.231, 1.218, 1.232** | 1.3% (0.0 to 2.7) |

- **Every model of seven runs beats every model of four**, but three seeds each do not exclude chance by the rule set beforehand. By the tie rule the model of more runs is released.
- One run gave 0.063 on average, two 0.059, four 0.054 to 0.055, seven 0.053. The gain gets smaller but has not ended.
- **The other platforms have hardly anything to add.** Of six more training runs drawn for NovaSeq X, NextSeq 2000 and HiSeq 2500, five were refused: one is in truth a NovaSeq 6000, one comes from a machine with other quality values, one is another substrain, and both HiSeq runs use only seven quality values, unlike the present model. Reasons are in `manifest.json`.
- **The three new runs have shorter fragments.** In two of them 30 and 37% of the fragments are shorter than the read, against 0 to 5% before. Average reads of the new model therefore run into the adapter more often: 3.8% of reads are clipped by more than a third, against 0.9% before and 4.0% in its seven training runs. Mimik has no option for the length of fragments. Whoever has longer ones can train on a run of their own.

**NovaSeq X, four against five runs.** One of three more runs drawn for training fits (SRR34500970, a second *M. tuberculosis*). Same number of reads, judged by SRR39853573:

| | Four runs, seeds 1 to 3 | Five runs, seeds 1 to 3 | Falls by, 95% interval |
|---|---:|---:|---:|
| Loss on errors | 0.00567, 0.00574, 0.00581 | **0.00556, 0.00568, 0.00567** | 1.9% (-0.9 to 4.5) |
| Loss on qualities | 0.0955, 0.0933, 0.0948 | 0.0919, 0.0939, 0.0968 | 0.4% (-5.1 to 5.8) |

A tie by the numbers, so the model of more runs is released.

**ONT HAC, one to five flow cells** at a fifth of the usual training and the same number of reads. From two flow cells on, more of them bring nothing: from 4 to 5 the loss on errors changes by -1.2% (-3.1 to 0.8), which rules out a gain of 1%. All cells come from one study with one protocol. More cells of the same kind are not worth collecting. Whether cells of other laboratories help was not tested.

### Does an oxidised library belong into a model? (MiSeq)

After training, one of the seven MiSeq runs turned out to come from oxidised DNA (SRR33838381, *E. coli* BL21). The question whether to keep it was the user's.

- **How it is told.** Oxidised G is read as T. The damage sits on one strand of the molecule, so mate 1 shows G to T and mate 2 shows C to A. The machine does not know which mate it reads, so its own errors show no such side. The pattern and its cause, the shearing of DNA in the presence of contaminants, were described by Costello et al. 2013 (doi 10.1093/nar/gks1443).
- **What was found.** 66% of the confident errors of this run are such an excess. In 26 other training and validation runs of all five Illumina platforms it is 0 to 19%.
- **Why it does not belong there.** The damage comes from the preparation of one library, not from the MiSeq. Mimik cannot write it either: it does not know sides, so it spread the errors over both mates (excess -11 per Mb of G and C instead of 3,548). Its reads looked like neither a clean nor an oxidised run.
- **The new rule.** A run does not train a model if more than half of its confident errors are damage. It was made after seeing this run, but any limit between 19 and 66% gives the same answer, and it looks at the side of errors, not at their number. Calibration and final runs are not refused for it, as users have such libraries too.
- **The replacement.** All independent MiSeq studies of the first draw were given out, 24 of them to the sealed test. Among further strains seven studies fit. They were taken in the random order of the draw, and the first one passed every rule: SRR5713464, *E. coli* W3110, 3% damage. Two of the next were refused for adapter in 60 and 62% of the reads, one because its cells mutate their own DNA.

Judged by SRR27106981 with the same number of reads:

| Seeds 1 to 3 | With the oxidised run | Without it | With the replacement |
|---|---:|---:|---:|
| Loss on errors | 0.0524, 0.0529, 0.0531 | 0.0555, 0.0533, 0.0542 | **0.0517, 0.0525, 0.0528** |
| Loss on qualities | 1.231, 1.218, 1.232 | 1.254, 1.240, 1.236 | 1.244, 1.227, 1.246 |

The replacement ties with the oxidised run: errors fall by 0.9% (-1.1 to 3.0), of which 0.3% may come from slightly easier places, and qualities rise by 0.9% (-0.7 to 2.6). Leaving the run out without a replacement costs 2.9% on errors (-0.7 to 6.5). The table under "Do more independent runs help?" was made with the oxidised run.

### Every proposed change, and what became of it

| Change | Evidence on development runs | Recommendation |
|---|---|---|
| Errors of the molecule, shared by both mates | Distance to real runs falls on all five short-read platforms (novaseq-6000 4.9 to 0.7; novaseq-x 9.0 to 2.5; miseq 1.2 to 0.6; nextseq-2000 2.0 to 0.8; hiseq-2500 9.6 to 1.7) | **Taken** |
| Indels in long runs of one base follow a trend over lengths | NovaSeq 6000: misfit of insertions 55 to 9, of deletions 19 to 7. HiSeq: 38 to 19, 24 to 9 | **Taken** |
| Garbled stretches, loops and jumps, joined molecules, real adapters in long reads | Error clusters of nanopore reads: ont-r10-sup 2.5 to 1.3; ont-r10-hac 2.5 to 1.3 | **Taken** |
| HiFi reads that promise more than 1% errors are written again | The machine never gives them out, Mimik wrote 2 to 3% | **Taken** |
| GC content under whole long reads | Better on all five platforms, by 0.4 to 2.3% | **Taken** |
| More independent runs, MiSeq 7 and NovaSeq X 5 instead of 4 | Loss lower with every seed for errors, within chance by the rule set beforehand | **Taken**, by the tie rule |
| Best of three seeds for long reads | A bad seed costs up to a tenth in realism on SUP and more on Revio | **Taken** for the models here. `mimik train` still trains one |
| A run of its own for every simulation | Foresees every one of 53 runs left out better than the average does, on eight platforms. On unseen runs closer than the average for three platforms, further for three and the same for two. Relationships inside a single dataset get less realistic on seven of eight | **Added as `--vary-run`, off by default.** Not for NextSeq 2000 and NovaSeq X, where fewer than four comparable runs exist |
| Keeping the characteristics of a run together, such as low quality and many errors | Judged jointly, runs left out are foreseen better than by characteristics drawn apart in only 19 of 52 cases. The first version of this test could not have seen a difference, as it judged each characteristic alone | **Cannot be shown** with 5 to 8 runs. The option keeps them together, which costs next to nothing (joint score up to 2% worse) |
| Errors counted down within a read, in full or simply | No gain in realism | **Rejected** |
| Longer training pieces | No difference from 50 steps on | **Rejected** |
| Sharper sequence context for nanopore | The network blurs rates of rare contexts. Better than before, still 3.4 and 4.9 times as far as two real runs | **Open**, needs another network input |
| More flow cells for HAC | A gain of 1% is ruled out from 4 to 5 cells | **Not worth it** |

**What the data cannot tell.** All flow cells of HiSeq 2500 and of each Sequel II group come from one library of one person. A distance of 1 is a strict test there, and says nothing about other libraries. MiSeq runs come from different studies, so 1 is a loose test. NextSeq 2000 has two runs in all. The two runs that judge NovaSeq X share laboratory, machine and strain, so distances look large whatever a model does. Revio has one flow cell of a library that no model saw.

## Second round, 25 and 26 December 2026

In short:

- **Better:** speed (2.0 to 2.3 times), variants missed with HiFi reads (now as with real ones), MiSeq, NovaSeq X, NextSeq 2000, Sequel II 11 kb, and ONT on held-out flow cells and on HG004.
- **Not better:** ONT on HG002, Sequel II 15 to 20 kb on HG002, false indel calls with HiFi reads (now twice too many), and variant calling with NovaSeq reads, where Mimik and ART are both easier than real reads.
- **More runs** helped clearly on three of five platforms and never hurt on a held-out run. They cost nothing in training time. More reads of the same run and a larger network help little.
- **Weakest point now:** a model writes the average of its runs. A flow cell that is better or worse than average is not matched. Whoever has reads of that cell should train on them with `mimik train`. This came closer than the released model on all three unseen cells, with only 2,100 to 2,800 reads (36 to 41 Mb).

This round worked on ONT accuracy, speed, variant calling and realism. Development used HG003, HG005, HG006, HG007 and the normal tissue of HG008, and bacteria and yeasts for NovaSeq X, NextSeq 2000 and MiSeq.

### Step 1: would more data or a larger network help?

ONT R10.4.1 SUP only. Every model saw the same ten windows. The score is the log likelihood per homopolymer run on three whole flow cells no model saw (PAW88001, PAY12990, PBA20413), averaged. Higher is better.

| Training | Runs | Network memory | Score | Against the present setup |
|---|---:|---:|---:|---:|
| A quarter of the data | 3 million | 64 | -1.480 | -0.047 |
| A quarter, read four times as often | 3 million | 64 | -1.452 | -0.019 |
| **Present setup**, three seeds | 12 million | 64 | -1.433 | noise 0.004 |
| Five flow cells, two seeds | 12 million | 64 | -1.432 | +0.002, noise |
| Four times the data | 48 million | 64 | -1.417 | +0.017 |
| Twice the size | 12 million | 128 | -1.419 | +0.015 |
| Both | 48 million | 128 | -1.404 | +0.030 |

A classifier then judged reads written by the best. 0.5 means they cannot be told from real ones. Two real flow cells score 0.58 and 0.67. Retraining alone moves these scores by about 0.03.

| Model | Short window | Whole read |
|---|---:|---:|
| Present setup | 0.687 | 0.881 |
| Four times the data | 0.678 | 0.878 |
| Twice the size | 0.655 | 0.847 |
| Both | 0.659 | 0.846 |

- **Volume** and **size** both help, by about 1% of the score each. Going from a quarter to the present amount gave three times as much, so returns shrink fast.
- **Variety** does not improve this score, because it asks how well a model follows a read whose quality is already known. It does improve complete simulated reads, which also need the right mix of good and poor reads. Judged against the same reads of the three held-out cells, a model of one cell scores 0.732 and 0.892 and a model of five cells 0.608 and 0.785, trained on equal numbers of runs. This is the largest gain of the three, well above the noise. My first conclusion, that variety adds nothing, looked only at the likelihood and was wrong.
- HiFi confirms the gain from volume. Four times the data improved its score from -1.729 to -1.701, with noise of about 0.003.
- **Choice.** Long-read training now uses 48 million runs. It takes 7 to 12 minutes instead of 3 to 4 and up to 1.7 GB, and writing reads stays as fast. The larger network is not used, because it would halve the speed.
- **A GPU** would allow networks four to sixteen times larger. Each doubling was worth about 0.015 here, so perhaps 0.03 to 0.05 in all, 2 to 3% of the score. This is an extrapolation. The larger cost would come later, as reads are written on the user's processor and time grows with the size of the network.
- All runs of this test took 1.7 hours together, the largest 33 minutes. Its training needed 1.7 GB.

### Step 2: ONT accuracy

Training now uses five flow cells of HG005, HG003, HG006 and HG007 (PAW87816, PAY87794, PAY87954, PAY77227, PBA16846). Three more are held out whole (PAW88001, PAY12990, PBA20413).

Faults found and fixed:

- At the ends of reads, a missing neighbour was read as the base A. This context cannot occur inside a run of A, so the network made nearly certain errors there.
- Inserted bases were credited to the wrong neighbouring run on one strand.
- Error rates were adjusted on pieces too short for the network to settle. Reads therefore held 15% too few substitutions beyond their first 1,000 bases.
- Errors now recur at the same places of the genome, as real ones do. The strength is learned.

| Per Mb unless stated | Real, held out | Before these fixes, one cell | Now, five cells |
|---|---:|---:|---:|
| Classifier, window and read (0.5 is best) | 0.503 and 0.571 | not measured on these cells | 0.608 and 0.785 |
| Substitutions | 3,497 | 15% too few | 2,968, 15% too few |
| Inserted bases, sizes below 50 | 2,328 | | 2,196 |
| Deleted bases | 3,424 | | 3,332 |
| Bases in reads with more than 3% errors | 6.1% | | 4.9% |

The remaining substitutions are missing because very poor reads are still slightly too rare. In all other reads the rates agree (1,356 against 1,288). Real reads also hold about two insertions above 50 bases per Mb. These are mostly large variants of the donors, not errors.

Development scorecard, eight flow cells as real data, CycSim and Badread trained on the same reads:

| Tool | Measures within real variation, of 25 |
|---|---:|
| **Mimik** | **22** |
| CycSim | 9 |
| Badread | 8 |

- **Runs of 6 to 8 bases** are wrong in 6.2% of simulated and 5.6% of real cases, within real variation. CycSim has 6.7%, Badread 9.7%.
- **Bases above Q40** still are wrong slightly too often. They hold about 0.5% of all wrong bases against 0.4% in real reads. It was three times too often before.
- **Still outside:** depth is too even at 1 kb, a few reads do not map while all real ones do, and errors by neighbouring bases differ slightly.
- **Caution:** eight flow cells vary more than two, which makes this scorecard easier to pass than earlier ones. It includes the five training cells. CycSim had to learn from a random 120 million bases, as more would not fit into 6 GB.

### Step 3: speed

Almost all time goes into the network. Reads in each thread are now written sixteen at a time with explicit vector loops, the memory is split into cells of 32 numbers, and draws and table rows have no unpredictable branches. The last two steps left every read unchanged.

Million bases per second on the human genome, compressed output, laptop with four fast and four slow cores:

| Platform | 1 thread, before | 1 thread, now | Gain | 2 | 4, before | 4, now | 8, before | 8, now |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| HiSeq 2500 | 1.34 | 2.89 | 2.2x | 5.7 | 3.5 | 7.1 | 4.0 | 8.1 |
| NovaSeq 6000 | 1.64 | 3.33 | 2.0x | 6.5 | 4.2 | 8.2 | 5.0 | 9.4 |
| Sequel II HiFi | 0.71 | 1.61 | 2.3x | 2.8 | 1.7 | 3.5 | 2.0 | 4.3 |
| ONT R10 SUP | 0.82 | 1.79 | 2.2x | 3.0 | 2.0 | 4.2 | 2.3 | 4.8 |

- The goal of 2x is reached on all four, with the classifier scores of the same models unchanged within noise.
- Beyond two threads the gain is small, before and now. The processor lowers its clock when more cores work, and threads five to eight share cores. A desktop or server should scale better, which was not tested.
- Memory stays at 3.0 to 3.1 GB, which is the genome itself. Loading it takes 6 seconds.
- The same seed gives identical reads with 1, 2, 3 and 4 threads.
- **Fault found:** a run stopped when a long read was planned on a small contig of mostly unknown bases. Such reads are now shortened to the longest known stretch.

### Step 4: variant calling

Real reads of HG003 from two regions of 5 Mb each, far from all training windows, were split into two halves of 15x. Simulated reads of the same depth came from a genome with the known variants of HG003. All sets were mapped and called alike with bcftools and Clair3. Both seeds and both halves are shown. Confident sequence is 9.6 Mb, so these are small numbers: 1.0 per Mb is about ten calls.

| NovaSeq 6000 | Real | Mimik, before | Mimik, final | ART |
|---|---:|---:|---:|---:|
| bcftools, missed SNVs % | 3.9 / 4.0 | 2.9 / 3.0 | 2.9 / 2.8 | 2.4 / 2.6 |
| bcftools, missed indels % | 8.5 / 8.6 | 5.3 / 4.9 | 5.0 / 4.2 | 5.4 / 5.3 |
| bcftools, false SNVs per Mb | 12.7 / 13.3 | 3.6 / 3.0 | 2.3 / 3.1 | 3.2 / 2.2 |
| bcftools, false indels per Mb | 8.3 / 7.6 | 3.3 / 3.4 | 3.7 / 2.6 | 3.2 / 3.3 |
| Clair3, missed SNVs % | 2.6 / 2.6 | 1.7 / 1.8 | 1.8 / 1.8 | 1.7 / 1.7 |
| Clair3, missed indels % | 6.3 / 5.6 | 4.9 / 4.2 | 5.0 / 3.3 | 5.0 / 5.2 |
| Clair3, false SNVs per Mb | 19.9 / 19.4 | 6.6 / 5.8 | 10.7 / 10.8 | 14.4 / 17.4 |
| Clair3, false indels per Mb | 9.4 / 7.7 | 6.9 / 5.9 | 7.5 / 5.7 | 5.4 / 5.7 |

*Final* is the model trained on four flow cells, with ART retrained on the same reads.

| Sequel II HiFi, 20 kb | Real | Mimik, before | Mimik, now | CycSim |
|---|---:|---:|---:|---:|
| bcftools, missed SNVs % | 1.2 / 1.1 | 1.2 / 0.8 | 1.2 / 1.1 | 6.1 / 5.7 |
| bcftools, missed indels % | 15.0 / 16.7 | 10.1 / 10.5 | 17.8 / 14.2 | 9.1 / 10.1 |
| bcftools, false SNVs per Mb | 6.5 / 6.8 | 5.7 / 4.8 | 7.2 / 6.8 | 5.0 / 5.0 |
| bcftools, false indels per Mb | 23.4 / 24.0 | 14.9 / 17.1 | **58.7 / 55.6** | 9.2 / 8.3 |
| Clair3, missed SNVs % | 0.3 / 0.1 | 0.4 / 0.1 | 0.2 / 0.3 | 0.5 / 0.4 |
| Clair3, missed indels % | 4.2 / 4.0 | 2.0 / 2.0 | 4.4 / 3.4 | 17.1 / 18.2 |
| Clair3, false SNVs per Mb | 1.1 / 1.6 | 5.1 / 5.4 | **5.2 / 6.1** | 310.8 / 316.8 |
| Clair3, false indels per Mb | 8.2 / 7.6 | 3.3 / 4.2 | 12.9 / 12.1 | 8.6 / 7.0 |

- **HiFi:** missed variants now agree with real reads for both callers. CycSim misses five times too many SNVs with bcftools and gives Clair3 200 times too many false ones.
- **HiFi false indels** are too many. The model copies its training runs, which insert 1,785 to 2,281 bases per Mb. HG003 was sequenced months earlier, with about half as many insertions and twice as many deletions. This is a difference between real runs.
- **HiFi false SNVs** from Clair3 are four times too many. They are single confident wrong bases, see step 5.
- **NovaSeq:** Mimik and ART are both easier than real reads, and neither is clearly better. Most false SNVs of real reads are not sequencing errors: 76 to 87% are seen on both strands, in about half of all reads and at high quality. They look like real differences missing from the truth, or reads of similar sequence elsewhere. No error model should imitate them. Of calls seen on one strand only, Clair3 makes about 5 per Mb with real reads, 3 with Mimik and 6 to 7 with ART. This split was counted with the one-run models.
- **Not simulated:** where the two mates of a NovaSeq pair overlap, real ones share about 60 confident wrong bases per Mb. These are errors of the molecule. Mimik draws the errors of each mate on its own.

### Step 5: realism

| Change | Result | Kept |
|---|---|---|
| Illumina reads can collapse at one cycle | HiSeq ends clipped in mapping: 1.00% of bases, real 1.02%, before 0.54%. NovaSeq 0.21%, real 0.50%, before 0.13%. Classifier unchanged (HiSeq 0.784, NovaSeq 0.594) | yes |
| HiFi wrong bases that repeat a neighbour have their own qualities | Real ones are often confident (19% above Q40), other wrong bases rarely (6%). Classifier on windows 0.591, before 0.636, about the size of the noise | yes |
| Four times the training data for HiFi | Correlation of qualities two bases apart: 0.11 to 0.16 standard deviations below real, before 0.28 | yes |
| Illumina is calibrated after training, as long reads already were | The new network wrote 88 wrong bases per Mb at Q37 where real reads have about 122, and no step noticed. On held-out runs the calibration gap falls from 0.33 to 0.12 (NovaSeq) and from 0.28 to 0.14 (HiSeq). Measures within real variation: NovaSeq 9 of 26, before 6; HiSeq 19, before 17. Errors cluster slightly less than before (22% against 25%, real 28%). Classifiers move within noise: NovaSeq 0.617 after 0.594, HiSeq 0.767 after 0.784. Costs 3% speed | yes |
| The same with repeated steps for places where errors recur | The spread runs into its limit, errors cluster less, no gain | no |
| Second-last quality as an extra input | No gain on ONT (+0.004) or HiFi (-0.004) | no |
| Four times the training data for Illumina | No gain: HiSeq 0.784, before 0.779 | no |
| Power law for places where errors recur | Shared errors at the right frequency on NovaSeq, but seven times too many one-strand false calls in Clair3, and no gain on ONT | no |

HiFi qualities still follow their neighbours slightly too loosely. Lone confident wrong bases remain about five times too common in HiFi, because real ones come close to other errors. HiSeq stays the easiest Illumina platform to recognise. Two attempts in a row brought no gain beyond noise there, so I stopped.

The held-out NovaSeq scorecard first fell from 10 to 6 measures with the new design. The calibration step above was the answer. NovaSeq has only two real runs to compare, so its limits are narrow and single measures change sides easily.

### One run or several

These rules were written down before any result. One model learns from one run, the other from several, with the same total number of reads, code and settings, each with three seeds. One whole flow cell or SMRT cell serves validation only. The classifier on that cell decides first, then the scorecard with the same real runs and limits for both. The several-run model is kept if it is better or equal within the noise. The one-run model is kept only if it is better by more than the noise. A tie is reported as a tie. The design of the model does not change. HG002 is scored only after the decision.

NovaSeq X and MiSeq were added to the test under the same rules, also before any result. The noise is the spread between the three seeds of one arm. Where the several-run model is kept, the released one is the training with the default seed, not the best of three.

| Platform | Classifier, one run | Several runs | Real against real | Decision |
|---|---:|---:|---:|---|
| NovaSeq 6000 | 0.712 | 0.696 | 0.626 | tie, several kept |
| ONT HAC, windows | 0.662 | 0.618 | 0.520 | several better |
| Revio, windows | 0.615 | 0.588 | 0.554 | tie, scorecard better, several kept |
| MiSeq | 0.999 | 0.949 | 0.889 | several better |
| NovaSeq X | 0.846 | 0.749 | 0.677 | several better, species differ too |

Means of three seeds on a held-out run, 0.5 is best. Step 1 had found no gain from five ONT SUP cells in the *likelihood* of held-out reads. The classifier was not asked there, so the two findings do not contradict each other, but they show that the likelihood alone can miss such a gain.

**NovaSeq 6000: a tie, the several-run model is kept**

All five runs are human, PCR-free, 2 x 150 or 151, with original qualities (2, 11, 25, 37). Machine and flow cell come from the read names.

| Flow cell | Machine, lab | Sample | Role |
|---|---|---|---|
| HV3C3DSXX | A00744, Google | HG005 | one-run set, and a quarter of the other |
| HWYJHDSXX | A00740, Google | HG006 | a quarter |
| HWWK3DSXX | A00744, Google | HG007 | a quarter |
| H3LLJDSXC | A00132, New York Genome Center | HG008, normal tissue | a quarter |
| HV5TMDSX7 | A00733, Baylor | HG008, normal tissue | validation only |

| Seed | One run | Several runs |
|---|---:|---:|
| Classifier on the held-out cell, 0.5 is best | 0.723, 0.710, 0.703 | 0.710, 0.688, 0.691 |
| Measures within real variation, of 26 | 22, 22, 22 | 23, 23, 23 |

- **Result.** Several runs are better by 0.016 on average and with each seed, but the seeds of one arm differ by up to 0.022. That is a tie. Real reads of the four training cells against the held-out cell score 0.626, so different cells are easy to tell apart too.
- **What changed.** The several-run model gets inserted bases into the real range and its qualities are closer (0.08 against 0.13 Phred). Errors still cluster too little (22% against 29%), qualities follow their neighbours too loosely, and depth is too even.
- **The runs differ strongly.** In aligned bases without clipping, first and second mates hold 1,821 and 3,210 wrong bases per Mb on HV3C3DSXX, 1,366 and 3,740 on HWYJHDSXX, 2,568 and 5,052 on HWWK3DSXX. A new run can lie anywhere in this range, and no simulator can know where.
- **Masks.** HG008 has no known variants, so places were masked where at least a fifth of the reads on each strand disagree with the reference. On HG006 and HG007 this gives the same error rates as the known variants (3,355 against 3,350 and 3,262 against 3,258 per Mb).
- **Same flow cell.** HG002 and HG004 of this platform were sequenced on HV3C3DSXX, the cell of the original training data. Their scores are therefore no test of a new run.
- **Rejected.** SEQC2 sets on a NovaSeq (early quality codes no present machine writes), and all sets with recalibrated qualities (1000 Genomes, the New York BAM of HG008, for which the original FASTQ files were used).
- **Final scores**, each once. HG002: Mimik is closest on 22 of 26 measures, ART on 6, the same as before this round. There is one real run, so *within* cannot be counted. HG004, not used for training: 23 against 5. *E. coli* runs of other labs: 19 of 26 within real variation against 12 for ART, before 20 of 25 against 15. All ART figures come from ART retrained on the four runs. InSilicoSeq cannot learn these qualities.
- **Next steps for the model**, not done here: errors that both mates share where they overlap, stronger clustering of errors, and uneven coverage.

**ONT R10.4.1 HAC: five flow cells are better**

All eight flow cells used for SUP also have public HAC reads, all from basecaller `dna_r10.4.1_e8.2_400bps_hac@v5.0.0`, checked in the read groups. The one-cell set is PAW87816 (HG005), as before. The other set takes a fifth each from PAW87816, PAY87794 and PAY87954 (HG003), and PAY77227 and PBA16846 (HG006). PAY12990 (HG007) serves validation only. All were sequenced by Oxford Nanopore, so other laboratories are not covered.

| Seed | One cell | Five cells |
|---|---:|---:|
| Classifier, window of 200 steps | 0.658, 0.676, 0.652 | **0.629, 0.626, 0.598** |
| Classifier, whole read | 0.892, 0.895, 0.871 | **0.866, 0.870, 0.814** |
| Measures within real variation, of 25 | 19, 19, 19 | 20, 19, 21 |

- **Result.** Five cells win with every seed, by 0.044 on windows where the seeds of one arm differ by at most 0.031. The two groups do not overlap. Real reads of the five training cells against the held-out cell score 0.520 and 0.558, so clear differences remain.
- **What changed.** Quality calibration moves into the real range (0.24 to 0.40 against 0.52 to 0.59) and qualities are twice as close (0.48 against 0.96 Phred). Substitutions, insertions, deletions and long reads all come closer.
- **Still outside.** Depth is too even, errors depend on neighbouring bases slightly differently, and a few reads do not map while all real ones do.
- **Final score on HG002, once: a loss.** 0 of 25 measures are within real variation, before 7. CycSim has 3 and Badread 4, both retrained on the five cells. Mimik is closest on 10 measures, before 15, level with CycSim. The HG002 cells hold 9,462 substitutions per Mb. The former training cell happens to be similar with 10,280, while the five cells hold 5,992 to 10,280 and the model writes about 7,000. The earlier score was partly this lucky match. The two HG002 cells also share one library, so the limits are narrow. The rule was set before and the model stays.
- **What it means.** One model of an average flow cell cannot match a cell that is better or worse than average. A user who wants to imitate a particular run should train on that run.

**Revio HiFi: the classifier ties, the scorecard prefers four cells**

All cells have the same chemistry (binding 102-739-100, sequencing 102-118-800) and basecaller 5.0, read from the files. HG008 has no known variants and is masked as above.

| SMRT cell | Sample, lab | Role |
|---|---|---|
| m84039_230928_220759_s4 | HG003, PacBio | one-cell set, and a quarter of the other |
| m84039_231006_220627_s2 | HG003, PacBio | a quarter |
| m84059_240304_183205_s3 and 203144_s4 | HG008, normal duodenum, Baylor | a quarter each |
| m84039_240114_032308_s2 | HG008, normal pancreas, PacBio | validation only |

| Seed | One cell | Four cells |
|---|---:|---:|
| Classifier, window of 200 steps | 0.633, 0.604, 0.607 | 0.600, 0.602, 0.561 |
| Classifier, whole read | 0.853, 0.804, 0.808 | 0.810, 0.798, 0.747 |
| Measures within real variation, of 25 | 20, 19, 21 | **23, 22, 23** |

- **Result.** On the classifier the arms differ by 0.027 on windows, less than the 0.041 between seeds. That is a tie. The scorecard is better with every seed. Real reads of the four training cells against the held-out cell score 0.554 and 0.525.
- **What changed.** Substitutions fall from about 240 to 170 per Mb (held-out cell 110), and calibration and qualities come closer.
- **Final score on HG002**, once: 12 of 25 within real variation, before 11, and closest on 21, as before. CycSim, retrained on the four cells, has 2 and 5. Substitutions are now right (176 for 174 per Mb).
- **Fault found on the way.** Every read of the Baylor cells still held the 16-base sample barcode TGCGACGTGCGAGTAT at both ends. The first four-cell models copied it and clipped 79% of reads. The barcodes are now cut before training. The numbers above are from the repeated trainings.
- **Still outside.** Depth is too even, and GC affects it slightly differently.

**NovaSeq X: four runs are better, but they are also four species**

The machine was checked in the read names (LH…). Only runs with the same quality codes as the present one (2, 12, 24, 40) were used, as the newer software writes others. No further *E. coli* K-12 run fitted: they had other codes, were trimmed, or came from a flow cell of the test panel. The runs therefore differ in species too, and **the effects of runs and species cannot be separated**.

| Run | Species | Machine and flow cell | Role |
|---|---|---|---|
| SRR33540975 | *E. coli* K-12 | LH00269, 22C3JNLT4 | one-run set, and a quarter of the other |
| SRR41893973 | *P. aeruginosa* PAO1 | LH00305, 2252MCLT1 | a quarter |
| SRR31892396 | *M. tuberculosis* H37Rv | LH00190, 22FKJMLT4 | a quarter |
| SRR35259559 | *S. pombe* 972h- | LH00600, 22HN5KLT4 | a quarter |
| SRR39853573 | *E. coli* Nissle 1917 | LH00169, 22FKJJLT4 | validation only |
| SRR39858473 | *E. coli* Nissle 1917 | LH00169, 22LFGNLT4 | real against real only |

| Seed | One run | Four runs |
|---|---:|---:|
| Classifier on the held-out run | 0.847, 0.847, 0.843 | **0.752, 0.747, 0.747** |
| Measures within real variation, of 26 | 1, 1, 1 | 3, 3, 3 |

- **Result.** Four runs win with every seed, by far more than the noise. The validation run is *E. coli*, as is the one-run set, so species should rather have helped the one-run model. The two Nissle runs, from one lab, score 0.677 against each other.
- **Final score** on the *E. coli* runs from other labs, once: 14 of 25 within real variation, before 10, and closest on 19, before 17. ART and InSilicoSeq, retrained on the four runs, have 9 and 8.
- **Few measures pass on the validation run**, because only two real runs from one lab set narrow limits. Both have very few errors: about 950 substitutions per Mb. The one-run set holds 3,100, the other three runs 5,173, 2,318 and 1,097, so both models write about 3,000.
- **Equal depth.** The trainer expects one depth over the whole reference. Each genome was cut to 4.4 Mb so that equal numbers of reads give equal depth.
- **Read length.** Two training runs and the validation run have 150 bases, the others 151. Both models wrote 151, so both lose the two length measures.

**MiSeq: four runs are better**

All five runs are *E. coli* K-12 strains, 2 x 301, untrimmed, with original qualities. Species is the same in both sets, so it plays no part. 2 x 300 exists only as the v3 kit with 600 cycles, but no record states the kit.

| Run | Strain | Machine and flow cell, lab | Role |
|---|---|---|---|
| DRR398230 | MDS42 | names not kept, RIKEN | one-run set, and a quarter of the other |
| SRR28521145 | BW25113 | M00385, J3BLL | a quarter |
| ERR1473739 | MG1655 | MISEQ01, AF8K7, Manchester | a quarter |
| DRR198805 | MG1655 | names not kept, Tokyo Institute of Technology | a quarter |
| SRR27106981 | BW25113 | M04654, K8YTT | validation only |

| Seed | One run | Four runs |
|---|---:|---:|
| Classifier on the held-out run | 0.999, 0.999, 0.999 | **0.951, 0.951, 0.945** |
| Measures within real variation, of 26 | 24, 24, 24 | 25, 25, 25 |

- **Result.** Four runs win with every seed, by far more than the noise. Real reads of the four training runs against the held-out run score 0.889, so MiSeq runs are very different from each other.
- **What changed.** The one-run model has far too few errors for most runs (about 4,000 substitutions per Mb, while real runs have 4,125 to 15,120). The four-run model writes about 9,800, errors cluster nearly as in real reads, and qualities are closer (1.1 against 2.8 Phred).
- **Limits.** 24 of 26 is easy to reach because real runs differ so much. Both models clip too little: the held-out run has many fragments shorter than its reads.
- **Final score** on the runs from other labs, once: 24 of 26 within real variation, before 21, and closest on 22, before 12. ART and InSilicoSeq, retrained on the four runs, have 19 each.
- **Rejected** for fragments mostly shorter than the reads: SRR28783769 (68%), DRR075949 (55%).

### Average of all flow cells, or one flow cell per simulation?

Rules, fixed before the first result:

- **Question.** A model writes the average of its flow cells. Does it match an unseen flow cell better when only its small tables (quality levels, error and quality factors, lengths, clips, folds) are set to one flow cell, while the network stays shared?
- **Data.** ONT SUP and HAC reads of the same eight flow cells of HG003, HG005, HG006 and HG007, on the ten training windows. The network saw five of them. PAW88001, PAY12990 and PBA20413 are unseen. The reads of each cell are split at random into a half to fit and a half to compare. HG002 and HG004 are not used.
- **Arms**, each compared with the second half of an unseen cell: *average*, today's model. *Random*, each of the five training cells. *Closest*, the training cell nearest to the first half. *Fitted*, tables set to the first half. *Fitted, 300 reads*. *Real*, the first half itself, which shows the best possible result.
- **Measures.** First the classifier on short windows, then the mean gap over all scorecard measures, each divided by the median gap between two real training cells and capped at 3. Two simulation seeds per arm.
- **Variety.** The spread of five simulations of the average model and of the five single cells, against the spread of the eight real cells.
- **Decision.** An arm is better only if it wins on both measures, on SUP and on HAC, by more than the difference between seeds. *Fitted* decides whether users should be able to fit a model to their own reads. *Closest* and the variety decide whether a model should hold several cells. If neither wins, the design stays as it is.

**Result: one shared model, and `mimik train` for users who have their own reads**

Means over the three unseen cells. The classifier scores 0.5 when it cannot tell simulated from real windows. A gap of 1 is the usual distance between two real cells. Lower is better for both.

| Tables set to | SUP windows | SUP gap | HAC windows | HAC gap | Decision |
|---|---:|---:|---:|---:|---|
| average of five cells (today) | 0.684 | 1.18 | 0.666 | 1.30 | stays the default |
| one random cell | 0.704 | 1.27 | 0.674 | 1.41 | worse everywhere |
| the closest of five cells | 0.675 | 1.04 | 0.673 | 1.16 | fails on HAC |
| the cell itself, 2,100 to 2,800 reads | 0.665 | 0.87 | 0.662 | 1.05 | wins on all four |
| the cell itself, 300 reads | 0.671 | 1.37 | 0.669 | 1.17 | fails |
| *nothing shared: `mimik train` on the same reads (added later)* | **0.661** | **0.85** | **0.640** | **0.97** | wins on all four, at least as good as fitting |
| real reads of the cell | 0.504 | 0.60 | 0.498 | 0.46 | |

- **Fitting to a cell works.** It closes about half of the avoidable gap on SUP and a third on HAC, mostly in qualities, error-free reads and error rates. Without the two length measures it still falls from 1.21 to 0.93 and from 1.34 to 1.12. It wins on 19 of 25 and 17 of 24 measures.
- **The win on HAC windows is thin:** 0.004 for 0.003 between seeds, and nearly all of it comes from PAY12990.
- **300 reads are too few.** A few poor or good reads then decide the error rate: 5,378 substitutions per Mb for 3,820 real ones, and 1,874 for 2,830. How many are enough between 300 and 2,100 was not tested.
- **Learning from several cells is right even when one is written.** The average is nearer to an unknown cell than a random single one.
- **The average varies too little.** Five simulations spread 0.4 times as much as real cells, five single cells 0.8 times. Whoever tests how a pipeline copes with good and bad runs needs several cells. The rules do not make this the default, as the closest cell did not win on HAC.
- **It does not make reads much harder to recognise.** Most of the distance between 0.68 and 0.50 remains, so it lies in how errors and qualities follow each other within a read and not in the level of the flow cell.

**Is that better than training on the same reads?** The tool can already do this, and the test left it out. Rule, fixed before the result: each unseen cell also gets a model trained from nothing on the same half of its reads. Fitting is worth building only if it beats this model as defined above, on both measures, on SUP and on HAC, by more than the difference between seeds. If training from nothing is as good or better, users only need `mimik train`, and fitting could at most serve those with too few reads for it.

**No. Fitting will not be built.** Training from nothing beats today's average on all four numbers, and fitting never beats that training:

| Fitting against training on the same reads | Trained | Fitted | Between seeds | |
|---|---:|---:|---:|---|
| SUP windows | 0.661 | 0.665 | 0.001 | fitting loses |
| SUP gap | 0.85 | 0.87 | 0.11 | tie |
| HAC windows | 0.640 | 0.662 | 0.001 | fitting loses |
| HAC gap | 0.97 | 1.05 | 0.06 | fitting loses |

- Whole reads are also harder to recognise after training: 0.864 for 0.874 on SUP and 0.862 for 0.902 on HAC.
- A network of one cell follows its reads better than a network shared by five. The gain is in long homopolymers, quality along the read and clustered errors.
- **Cost.** The six trainings took 25 minutes together on four to eight threads, about 26 minutes of processor time each.
- **What training cannot do:** it needs 8x or more on 300,000 usable positions and refuses the sets of 300 reads. Fitting failed on these as well, so it does not fill this gap. The released model is the choice there.
- This holds for human ONT R10.4.1 reads of three cells. PacBio and Illumina were not tested.

The machine lost power after 30 of the first 76 sets. The tools were rebuilt, and two sets written again were identical, so all sets are comparable. A second loss came before the first number of the added arm.

### What gives long reads away within a read?

Rule, written before any result. At most four ideas are tried, on ONT SUP first. Each one is trained on the first half of the reads of an unseen flow cell (PAW88001, PAY12990, PBA20413) and judged on the second half, so differences between flow cells play no part. Screening uses PAY12990 alone. An idea that lowers the whole-read classifier by more than 0.03, which is what retraining alone can do, goes on to all three cells with two seeds for writing. It is adopted if the mean over the cells falls by more than 0.03 for whole reads, does not rise for windows, writing slows by less than 10%, and a final model trained as before does not lose more than one measure on the held-out panel. Otherwise nothing changes.

**Result: two ideas nearly pass, none is adopted.** Means of two writing seeds. 0.5 means that written reads cannot be told from real ones.

| Idea | Whole reads: PAW88001 | PAY12990 | PBA20413 | Mean | Windows, mean |
|---|---:|---:|---:|---:|---:|
| As released | 0.887 | 0.863 | 0.841 | 0.8636 | 0.661 |
| Quality levels every 150 bases instead of 500 | | 0.838 | | | |
| Each quality sees the last two instead of one | | 0.871 | | | |
| Dip clock: how long the quality has been low or high | 0.891 | 0.818 | 0.854 | 0.8543 | 0.656 |
| Quality levels copied from the course of a real read, every 150 bases | 0.885 | 0.817 | 0.799 | **0.8337** | 0.649 |
| Clock and real courses together | 0.892 | 0.805 | 0.806 | 0.8340 | **0.646** |

- **What gave reads away** at the start: neighbouring windows were too alike in quality, slow drift over thousands of bases was too weak, and dips in quality had the wrong lengths.
- **Real courses** are better by 0.0299 and the rule asked for more than 0.03. They are not worse on any cell and remove the likeness of neighbouring windows. This is the best candidate for later. `research/paths.patch` holds it. It would need models that keep their own stretch length, so that released ones go on as before.
- **The clock** looked good on the screening cell (0.045 better) and failed on the other two. One cell is not enough to judge an idea.
- **Limits.** Every variant was trained once per cell, and retraining alone can move a result by about 0.03. So a gain of this size is not proven either way. The combination was no idea of its own and was judged by the same rule.
- **Still visible:** qualities in long homopolymers are too high relative to the rest, on all three cells.
- An earlier reading of single features named qualities stuck at the maximum as a giveaway. That came from the way ties were ranked and was wrong.

**Adopted after all, by decision of the user.** The quality courses of real reads missed the rule by 0.0001 and were not worse on any cell, so the user chose to take them. This is a choice, not a passed test: the limits above still hold.

Rule for the released models, written before any of them was trained again. All five long-read models learn from the same reads as before. A new model replaces the old one if, on real reads of runs or cells that it did not learn from, the whole-read classifier (mean of two writing seeds) does not rise, windows do not rise by more than 0.01, and the scorecard on its development panel does not lose more than one measure. Otherwise the old model stays for that platform. HG002 and HG004 are not used.

**Result: only ONT SUP takes the new model.** Every model was trained once with either method. Classifier on whole cells or runs that neither model learned from, means of two writing seeds, and measures within real variation of 25:

| Platform | Whole reads, old | New | Windows, old | New | Scorecard, old | New | Decision |
|---|---:|---:|---:|---:|---:|---:|---|
| ONT SUP | 0.861 | **0.842** | 0.656 | 0.654 | 21 | 22 | **new** |
| ONT HAC | 0.893 | 0.910 | 0.655 | 0.674 | 20 | 20 | old stays |
| Revio | 0.852 | 0.874 | 0.625 | 0.649 | 23 | 22 | old stays |
| Sequel II 11 kb | 0.866 | 0.875 | 0.617 | 0.641 | 22 | 23 | old stays |
| Sequel II 15 to 20 kb | 0.920 | 0.896 | 0.706 | 0.687 | 23 | 20 | old stays |

- **Mean over the five:** 0.878 with either method. The gain seen on ONT SUP does not carry over.
- **Sequel II 15 to 20 kb** was harder to recognise but wrote 3,180 inserted bases per Mb where real reads have 1,731 and the old model 1,990. Substitutions and clipping left the real range too.
- **Training on own reads:** `mimik train` uses quality courses for nanopore and the former method for PacBio. ONT HAC is trained with courses as well, because a BAM does not reliably tell SUP from HAC. Whether they help or harm there is open.
- **Limits.** Retraining alone moves these scores by about 0.03, more than any difference in the table. ONT SUP has the best support, with three more cells trained and judged one by one.
- **Checks.** The final code trains the same tables and writes the same reads as the experiment. All ten released models of format 20 write the same reads as before. Writing takes the same time (8.7 s CPU for 1x of *E. coli*).
- **HG002 and HG004 were not scored.** The scores of ONT SUP on them, below, belong to the model before this one.

## Results, 26 December 2026

Every simulator learned from the same reads and ran with seeds 11 and 23. Each panel has 25 or 26 measures. *Within* counts measures whose gap to real reads is no larger than the largest gap between two real runs. *Closest* counts measures on which a tool is nearest to the real reads, ties included. *Before* is the state at the start of this round. Each panel was scored once with the final model.

**HG002, a sample never used for training**

| Platform | Real runs | Mimik within / closest | Before | Competitors within / closest |
|---|---:|---:|---:|---|
| HiSeq 2500 (repeated, see below) | 5 | **13 / 19** | 11 / 14 | ART 9 / 9, InSilicoSeq 9 / 5 |
| NovaSeq 6000 | 1 | – / **22** | – / 22 | ART – / 6, InSilicoSeq failed |
| Sequel II HiFi, 11 kb | 6 | **21 / 20** | 19 / 19 | CycSim 11 / 8 |
| Sequel II HiFi, 15 to 20 kb | 6 | **12 / 20** | 16 / 18 | CycSim 11 / 7 |
| Revio HiFi | 2 | **12 / 21** | 11 / 21 | CycSim 2 / 5 |
| ONT R10.4.1 HAC | 2 | 0 / **10** | 7 / 15 | CycSim 3 / **10**, **Badread 4** / 5 |
| ONT R10.4.1 SUP | 2 | 1 / **11** | 0 / 10 | **CycSim 5** / 8, Badread 1 / 7 |

**HG004, scored for the first time, never used for training**

| Platform | Real runs | Mimik within / closest | Competitors within / closest |
|---|---:|---:|---|
| NovaSeq 6000 | 1 | – / **23** | ART – / 5, InSilicoSeq failed |
| Sequel II HiFi, 15 to 20 kb | 6 | **18 / 22** | CycSim 11 / 6 |
| ONT R10.4.1 SUP | 2 | **15 / 22** | CycSim 6 / 4, Badread 5 / 3 |

HG004 is the mother of HG002, and its NovaSeq reads share flow cell HV3C3DSXX with part of the training data.

**Runs from other labs, *E. coli* and yeast**

| Platform | Trained on | Mimik within / closest | Before | Competitors within / closest |
|---|---|---:|---:|---|
| NovaSeq 6000 | human, four runs | **19 / 24** | 20 / 24 | ART 12 / 9, InSilicoSeq failed |
| NovaSeq X (repeated, see below) | four species, one run each | **13 / 19** | 10 / 17 | ART 9 / 8, InSilicoSeq 8 / 7 |
| NextSeq 2000 | yeast, two runs | **16 / 20** | 12 / 15 | ART 11 / 8, InSilicoSeq 10 / 6 |
| MiSeq 2 x 301 | *E. coli*, four runs | **24 / 22** | 21 / 12 | ART 19 / 9, InSilicoSeq 19 / 8 |

**Held-out runs of the training samples**, which guided the development: HiSeq 18 of 26 (before 15), NovaSeq 6000 9 (10, both with the one-run model), Sequel II 11 kb 22 of 25 (21) and 20 kb 23 (23), ONT SUP 21 (10). Limits differ between panels, so these numbers cannot be compared across platforms.

`pixi run --locked summary` prints these with the error rates. Each panel folder holds all measures in `mimik.md`.

### Scores repeated with equal read length

A review found that Mimik ignored `--read-length` and always wrote the longest length of its model. The scorer now refuses unequal amounts. It refused four of 32 saved panels. Three were repeated with reads of one length for all tools, with the same models and seeds, and the fourth (hiseq-2500) had been replaced before. All other panels pass.

| Panel | Length before | Now | Mimik within / closest before | Now |
|---|---|---:|---:|---:|
| hiseq-2500-38 (HG002) | Mimik 250, others 249 | 249 | 8 / 15 | **13 / 19** of 26 |
| novaseq-x-lab | Mimik 151, others 150 | 150 | 14 / 19 | **13 / 19** of 25 |
| hiseq-2500-train (development) | Mimik 250, others 249 | 249 | 19 of 26 | **18** of 26 |

The reads of the other tools are the same as before and so are their counts within real variation.

- **HiSeq 2500 rose because of one base.** Real reads of 250 bases seem to be wrong in 11 to 12% of their last bases, which comes from trimming and not from the machine (next section). The HG002 reads end at 249, so Mimik lost points for a base that they do not have. Without it, 67.8% of its reads are free of errors (before 59.9%, real 69.1%). The column *Before* of the table above still holds reads of 250.
- **NovaSeq X lost one measure by a hair:** GC coverage is off by 0.0698, as much as the limit. It was 0.0697.
- **Found on the way:** 19.5% of the 250th bases that Mimik wrote were wrong. This is fixed, see the next section.
- A first try of the HG002 score was cut off when the computer lost power. Nothing of it was seen. The two files that list every use of the test samples name it.

Without `--read-length`, reads are the same as before. Illumina runs now hold up to 1.7% more pairs for the same `--coverage` (NextSeq 2000), because adapters no longer count as depth.

### The last base of HiSeq 2500 reads

Mimik wrote 19.5% wrong bases at cycle 250, against 11 to 12% in real reads. An earlier version of this file blamed the way errors are spread over a read. That was wrong.

- **Cause: the public reads were trimmed.** The adapter starts with A. The program that removed adapters also removed a single A at the end of a read. So no real read of 250 bases ends in A (of 37,710 checked, 0.0%; 29% of the bases in the middle are A), and the reads that did are now 249 bases long. Wherever an A was due at cycle 250, only the reads with an error there kept their full length. Mimik learned that this place is always wrong.
- **What the machine really does:** where C, G or T was due, 5.4, 9.4 and 4.7% of the last bases are wrong. The base before is wrong in about 4%.
- **Fix:** training now notices reads of full length that almost never end in the first base of the adapter. It then learns no errors from their last cycle and lets it behave like the one before. Mimik now writes 5.9% wrong bases there (4.3% at cycle 249).
- **Effect on scores:** 18 of 26 measures within real variation on the HG005 panel, as before (`hiseq-2500-train`). HG002 was not scored again, as its reads end at 249. The new model is in `data/models`, and its HG002 score of 13 belongs to the model before.
- **Other platforms:** the reads of NovaSeq 6000, NovaSeq X, NextSeq 2000 and MiSeq end in all four bases as they should. Training on the NovaSeq 6000 reads again gives exactly the same model.
- **Tried and left out:** telling the network how many errors a read still lacks. It gave 16 of 26 on HiSeq 2500 (also with twice as many rounds of calibration) and the same 17 and 23 of 26 on NovaSeq 6000, and it would have needed a new model format.

### What does not work well

- **A new flow cell can lie outside what the model writes.** On HG002, ONT SUP reaches 1 of 25 measures and HAC 0. Mimik writes 3,227 (SUP) and 7,007 (HAC) substitutions per Mb for 5,084 and 9,462 real ones. The training flow cells vary by a factor of 1.7 among themselves, and a model writes their average. On HG004, whose cells are close to that average, SUP reaches 15. Both HG002 cells also hold one library, which makes the limits narrow.
- **HiSeq 2500 on HG002** has too many errors. Mimik writes 4,862 substitutions per Mb for 3,387. The HG005 runs it learned from have 5,158, with longer fragments and lower qualities.
- **Sequel II HiFi of 15 to 20 kb on HG002** got worse on *within*, from 16 to 12. Mimik inserts 2,076 bases per Mb for 1,093, as its training runs do (1,785 to 2,281).
- **Reads can still be recognised.** On held-out runs a classifier scores 0.58 to 0.63 on short windows and 0.76 to 0.88 on whole long reads, and 0.61 to 0.95 on Illumina pairs. Real runs against each other score 0.50 to 0.68, and 0.89 on MiSeq.
- **Coverage.** Mimik spreads reads evenly except for GC. Real coverage varies more.
- **Errors cluster too little** on NovaSeq 6000 (22% for 28%), and mates that overlap share no errors, while real ones share about 60 confident wrong bases per Mb.
- **Weak tests.** HG002 and HG004 have one NovaSeq 6000 run each. The MiSeq runs differ so much that nearly every tool passes. With two seeds, ONT error rates move by about 10%, because a few very poor reads hold many errors.

### What each model covers

A model imitates the runs it learned from: instrument, chemistry, basecaller, library type and fragment length. HiFi libraries of 11 kb and 20 kb need separate models. Short-fragment Illumina libraries give short-fragment models. NovaSeq 6000 learned from human reads and held up on *E. coli*. No other platform was tested that far from its training species.

Not covered: ONT R9, single-end reads, RNA, CLR, circular sequences, and reads joining two unrelated molecules. ONT R9 is missing because the public HG005 and HG002 reads used different basecallers.

### Checks

- The same seed gives identical reads with 1 and 3 threads on all ten platforms, checked again for each model replaced today.
- Reads that map with confidence lie inside the origin stated in their header. The exceptions are clipped alignments at the right place and perfect copies elsewhere. A read that folds back lists both parts.
- 55 Rust and 50 Python tests pass from a clean clone.

### Speed and memory

Step 3 above holds the speeds on the human genome. The later calibration costs Illumina about 3%. NovaSeq X and NextSeq 2000 are as fast as NovaSeq 6000, MiSeq as HiSeq, and Revio and HAC slightly faster than Sequel II and SUP. The genome needs its own size in memory, 3 GB for human, so two haplotypes should need about 6 GB. At 3 Mb/s, 30x of a human genome from long reads takes about 9 hours on two threads.

Single thread, in Mb per second: ART 11 to 13, Mimik about 3, InSilicoSeq 0.3. On HiFi, CycSim 2.2 to 2.5, Mimik 1.6. On ONT, Mimik 1.8, CycSim 0.9, Badread 0.3. The competitors were measured on the small panels before this round.

### Version 0.2: speed, memory and use

Measured on the same laptop, old and new build in turns. Medians of three to six runs, 8 threads unless stated. The laptop slows down when warm, so differences below about 5% mean nothing.

| | Before | Now |
|---|---:|---:|
| Read the human genome (3.1 Gb) | 6.1 s | **2.8 s** |
| Read 200,000 contigs of 300 bases | 126 s | **0.4 s** |
| Load a model, processor time | 207 ms | **23 ms** |
| Load a model, peak memory | 20 MiB | **12.5 MiB** |
| NovaSeq X, 4.6 Mb at 1x | 0.54 s | **0.41 s** |
| NovaSeq X, 4.6 Mb at 10x | 4.7 s, 93 MiB | 4.3 s, **29 MiB** |
| ONT, 4.6 Mb at 2x | 2.3 s | **1.8 s** |
| ONT, 4.6 Mb at 6x | 5.2 s, 128 MiB | 4.9 s, 74 MiB |

- **Depth on fragmented references.** Contigs too short for a read counted for depth but gave no reads, so depth fell short. Short contigs and contigs with gaps also got less than their share. Both now follow one rule, in a test with gaps, short contigs and two haplotypes. On references with gaps, a seed therefore gives other Illumina reads than before. Without gaps the reads are the same.
- **Pipeline.** Finished reads are written while others are made. Blocks are small in small jobs. Their size depends on the job and not on the number of threads, as the compressed files would differ otherwise. Smaller blocks than now were not faster for long reads, because reads are written side by side in groups of 16.
- **More memory does not help.** Room for 16 MB or for 1 GB of finished reads took the same time within the noise. So Mimik keeps 64 MB at most, and `--memory` only sets a limit.
- **Training memory.** HiSeq training now peaks at 0.74 GiB instead of 1.05, with the same model. The learning data is released before the comparison step.
- **Not done.** The number of reads that training learns from does not shrink with `--memory`. Training stops with a message instead, as a smaller sample would give another model.

### Faster training, same results

Every change here leaves all output byte for byte the same. The compressed reads of all ten models were compared with 1 and 5 threads, and two models were trained at full size with the old and the new program.

| | Before | Now | Gain |
|---|---:|---:|---:|
| Train ONT HAC, 4 slow cores | 766 s | **469 s** | 1.63x |
| Train HiSeq 2500, 4 threads on 2 fast cores | 103 s | **77 s** | 1.33x |
| Memory for training HiSeq 2500 | 625 MiB | **513 MiB** | |
| Write ONT SUP, processor time, one fast core, 4.6 Mb at 1x | 2.97 s | 2.70 s | 1.10x |
| Write NovaSeq 6000 | 1.58 s | 1.43 s | 1.11x |
| Write HiSeq 2500 | 1.82 s | 1.66 s | 1.10x |
| Write Revio | 2.41 s | 2.32 s | 1.04x |

- **Training.** Updates of the large tables are collected and made 64 at a time. The aligner that compares written with real long reads fills eight cells at once. Illumina's comparison sorts its readings only in the one round that needs them.
- **Writing.** The memory of four reads is worked on together, and quality skips numbers that are zero.
- **Many threads.** With eight threads, repeated runs differed by up to 60% as the laptop warmed up. The gain in writing cannot be shown there.
- **No gain, not kept.** 32 reads side by side instead of 16, heavier compiler optimisation, fetching table rows early, adding table rows in larger blocks, larger memory pages.
- **What is left.** The multiplications run at about 90% of what the processor can do. Much faster writing would need smaller networks or coarser numbers. Both change the reads and need a new validation.

### Every use of HG002

[hg002.tsv](../records/hg002.tsv) lists 22 scorings since the network was built, seven of them the final scores of this round and one the repeat of HiSeq 2500. [lab.tsv](../records/lab.tsv) lists those of HG004 and of runs from other labs. Before that, HiSeq 2500 was scored about five times (12 and 11 of 26), Sequel II twice (21 and 21 of 25). HG002 scores were seen between model versions, so they are not an untouched test. Every change was chosen for a reason found on HG005.

- The first HiSeq score of the network was 6 of 26. Competitors had learned from an older, cleaner set of reads. All tools now share one set.
- InSilicoSeq once scored 3 of 26 because this benchmark fed it shortened reads. The fair figure is 9.

### Corrections to earlier statements

- Nanopore error rates were first reported as nearly right by the trainer's own count. After alignment they were 12% too low. That is fixed.
- The first NovaSeq 6000 training set was mapped with the HiFi settings. Training refused it, so no result was affected. It was rebuilt.
- Two public runs chosen for NovaSeq X and MiSeq training had fragments of about 100 and 160 bases, so most of their reads end in adapter. They were replaced after the first NovaSeq X score showed 31% adapter reads. That score stays in [lab.tsv](../records/lab.tsv). It also showed that Mimik always wrote TruSeq adapters. It now learns them.
- The seven-measure score of HAC on HG002 was partly luck. Its single training cell was as error-rich as the HG002 cells. Five cells are better on a held-out cell and score 0 on HG002.
- I had first given 2,250 wrong bases per Mb for the original NovaSeq 6000 flow cell beside about 3,300 for two others. Counted the same way it is about 2,500.
- Two Revio runs from Baylor still held a 16-base sample barcode at both ends of every read. The first several-run models learned it. It was found before HG002 was scored, the barcodes were cut and those models trained again.
- The step 4 table for NovaSeq 6000 first showed the one-run model. It now shows the final one.
- Archive labels are unreliable. Several runs listed as NextSeq 2000 or NovaSeq X have read names of a NovaSeq 6000. Instruments here were checked by read name.

## The model, chosen 25 December 2026

One small recurrent network serves every platform. It walks along the read, remembers what happened, and draws each error and each quality value from what it has seen.

- **Long reads** (`src/long.rs`). One step per homopolymer run, memory of 64 numbers. It sees six bases on either side, the run length, the last error and the last quality. A slower layer gives every 500 bases a quality level. ONT SUP models take the levels of 150-base stretches from the courses of real reads instead. Reads that fold back along the opposite strand, and ragged ends, are learned as rates and sizes. HiFi and nanopore share all code. Fold-backs come out as zero for HiFi.
- **Illumina** (`src/illumina/`). One step per cycle, memory of 32 numbers. Both mates get a quality level that depends on fragment length, and an error class that depends on the level. Indels use tables by homopolymer length.
- **Calibration**. After training, the model writes reads, aligns them and compares its error and quality counts with the real ones. It then shifts its odds until they agree.

### Why this one

All candidates saw the same training reads. They were judged on whole sequencing runs of HG005 that no model had seen. HG002 played no part.

| Held-out log likelihood per base, higher is better | ONT R10 SUP | HiFi | HiSeq qualities |
|---|---:|---:|---:|
| Tables with read classes (the first design) | -1.724 | -1.817 | -1.423 |
| Hidden states | -1.630 | -1.770 | -1.389 |
| Best table variant tried | -1.575 | -1.732 | -1.406 |
| Small recurrent network | -1.462 | -1.645 | -1.298 |

These come from Python versions of the models. The Rust network was then judged by the classifier and the scorecards.

A classifier then tried to tell simulated from real reads. 0.5 means it cannot. The last column compares two real runs.

| Classifier score, short window / whole read | Read classes | Hidden states | Network, final | Real against real |
|---|---:|---:|---:|---:|
| ONT R10 SUP | 0.99 / 1.00 | 0.80 / 0.96 | 0.69 / 0.87 | 0.58 / 0.67 |
| Sequel II HiFi | 0.86 / 1.00 | 0.65–0.68 / 0.95–0.97 | 0.62 / 0.84 | 0.50 / 0.48 |
| HiSeq 2500, both mates | | | 0.78 | 0.64 |
| NovaSeq 6000, both mates | | | 0.59 | 0.52 |
| Revio HiFi | | | 0.59 / 0.80 | 0.52 / 0.50 |
| ONT R10 HAC, before the last fix | | | 0.70 / 0.89 | 0.60 / 0.73 |
| Sequel II HiFi, 15 to 20 kb | | | 0.69 / 0.92 | 0.57 / 0.60 |

- **Cost of the network.** Training takes one to four minutes and 0.5 GB. Models are about 1 MB. The hidden-state version wrote long reads about six times faster. The network was chosen because fidelity comes first.
- **Size.** Networks with 96 numbers were not clearly better and cost twice the time. With 32, long reads were easier to recognise.
- **Noise.** Retraining alone moves the HiFi scores by about 0.03. Smaller differences mean nothing.

### What the data required

- **Errors are counted after alignment.** An aligner explains neighbouring errors in the simplest way, so it reports about 12% fewer than were written. The first networks were therefore too accurate on nanopore data. Calibration now counts what an aligner reports.
- **Poor reads matter most.** Reads below Q20 are about 3% of ONT bases and hold a third of the errors. The model learns from a piece of every read and separates the poorest reads more finely.
- **Fold-backs.** 2.7% of R10 reads continue along the opposite strand, at about 10 Phred lower quality. Without them 1.3 to 1.8% of bases were missing.
- **Recurring errors.** With known variants masked, errors that recur at one place stay in the training data. For your own sample the trainer must guess: a difference seen on both strands in at least 20 to 30% of reads counts as a variant.
- **Fragment length.** On HiSeq 2500 longer fragments have clearly lower quality.

# Milestone 1 audit and analysis contract

Initial audit (24 December 2026) found seven passing synthetic tests, a locked smoke environment and three generators. No registered real runs, held-out samples, candidate registration test, competing callers, uncertainty estimates, scaling study or full rerun existed. No Mimik implementation is in scope.

## Development rules set before comparisons

Keep HG002, including every movie, library, derivative and truth file, together. Keep airway donors together. Never use development evidence to fit a production profile. Require disjoint studies and molecular provenance before promoting any held-out comparison. Do not fetch held-out reads. Treat related family members and common study effects as dependent.

Compare only within a declared assay, instrument, chemistry, protocol and reference. Report absolute differences by endpoint. Independent sample or library is the replication unit. Movie, flowcell and simulation seed ranges describe technical variation only. Use paired genomic blocks for regional sampling uncertainty. Retain all excluded counts. Aligned discrepancies include variants and mapper errors. No extrapolation from mapped subsets to original library yields.

The initial rule, superseded below, required at least ten independent matched run pairs per stratum. Set each tolerance to the smaller of the empirical 90th percentile absolute real-pair difference and the largest perturbation preserving downstream precision and recall within one percentage point. Freeze the calibration data and thresholds before testing. Compare paired absolute deviations from independent real runs against the incumbent. Use a two-sided 95% paired bootstrap interval over independent samples. Entirely below minus tolerance wins, entirely above tolerance loses, entirely inside ties. Otherwise or without calibration report inconclusive. Keep wall time, memory and disk separate.

For the SV pilot evaluate PASS insertions and deletions at least 50 bp. Require one-to-one same-type matches within 100 bp and size ratio at least 0.7. Restrict real calls and truth to Tier 1. Report unmatched counts and support, with undefined ratios for empty denominators. Never use caller order from this small interval to select a winner.

## Acceptance audit after execution

| Section 1.7 deliverable | Evidence | Status |
|---|---|---|
| Inputs, acquisition, splits and gaps | datasets.json, acquire.py and coverage below. Verified 21 files twice | Partial coverage |
| Pinned environments, commands and measurements | pixi.lock, inSVert revision, RSEM source digest, command logs, timing TSVs and routes | Reproduced on Linux. Transient scratch peaks and broad thread scaling remain open |
| Independent metrics and deliberate failures | 22 passing tests. All seven section 1.6 controls represented | Partial. Alignment proxies and assembly flags need further validation |
| Laptop and full development procedures | README, six smoke runs and eight stress runs | Reproduced |
| Baselines, real comparisons, downstream and reports | 51 metric records and 36 caller evaluations across real and synthetic inputs | Exploratory. Independent calibrated comparisons remain open |
| Rules, sealed inputs and extension | Rules above, 11 held-out source records, collision and sealed-access tests, additional generators through shared scoring | Metadata frozen only. No calibrated final comparison |
| Clean rerun | Separate Pixi prefixes, fresh input verification, separate output directories and repeat commands | Reproduced on the same host, with shared package caches and local inSVert source |

The second copy reproduced primary aligned identities for all 51 comparisons, counts for all 14 synthetic trials, called event matches and unmatched calls for both callers, Kallisto estimates and compressed output sizes in all 16 scaling trials. Resource times varied. Initial and replay runs used the same host and were interleaved with other work. These are reproducibility checks, not independent biological replication.

## Coverage by intended profile

| ID | DNA evidence | Bulk RNA evidence |
|---|---|---|
| ont-r10-sup | HG002 PromethION R10.4.1 v5.0.0 SUP, two flowcells, four 100 kb windows | Outside scope |
| ont-r10-hac | The same molecules basecalled with v5.0.0 HAC | Outside scope |
| ont-r9 | HG002 PromethION R9.4.1, three flowcells of one library. HG005 training uses different Guppy | Outside scope |
| revio-hifi | HG002, two movies of one library | Outside scope |
| sequel2-hifi | Drosophila A4 x ISO1 HiFi, one library, 400 reads from 16 strata. HG005 CCS for training | Outside scope |
| sequel2-clr | Drosophila A4 x ISO1 CLR, one library, 400 subreads from 16 strata | Outside scope |
| novaseq-x | Four header-verified Arabidopsis libraries, two flowcells of one instrument. Read characteristics only | Untested |
| novaseq-6000 | One complete Arabidopsis library, read characteristics only | Yeast prefix with constant qualities, unsuitable for calibration |
| nextseq-2000 | One Arabidopsis archive prefix, read characteristics only | SIRV-Set 3 and ERCC controls, two technical repeats of one sample |
| hiseq-2500 | HG002 148-cycle Rapid v1, two runs. HG002 2x250, five flowcells of one library, with HG005 training | Arabidopsis prefix, read characteristics only |
| miseq | One complete yeast library, read characteristics only. Synthetic stress | Arabidopsis single-end prefix, read characteristics only |

Additional evidence includes partial yeast and Arabidopsis ONT runs of unverified chemistry and four [airway](https://bioconductor.org/packages/release/data/experiment/html/airway.html) donors on HiSeq 2000. All eleven intended profiles remain unvalidated. Phased triploidy, short inserts, circular boundaries, short contigs and extreme repeats have synthetic or unit evidence only. Multiple tissues, stranded protocols and polyploid real truth remain gaps.

## Findings and exclusions

- The [NIST protocol](https://giab.s3.amazonaws.com/data/AshkenazimTrio/HG002_NA24385_son/NIST_HiSeq_HG002_Homogeneity-10953946/README_NIST_Illumina_pairedend_HG002.txt) confirmed pooled PCR-free libraries. The 150/350 pilot differs in read length and insert target. The separate one-CPU 148/550 trial retains a 35 bp insert SD. Observed real insert tails are wider. The real identities were 99.609–99.622%, ART 99.802–99.804%, art_modern filtered 99.770–99.777% and unfiltered 97.686–97.689%. In unfiltered seed 11, 30,955 of 33,728 substitutions were at Q3. The tool warned of quality binning. The [art_modern](https://github.com/YU-Zhejian/art_modern) modes must be reported separately. BWA-MEM changed the order of the two real runs. InSilicoSeq HiSeq emitted 126 cycles.
- Revio contrasts with the ONT within-library spread of 86.326–90.734% identity. [CycSim](https://academic.oup.com/gigascience/article/doi/10.1093/gigascience/giag079/8728720) training took 6.85 s for CCS and 48.44 s for ONT with about 2.2 GiB peak RSS each. Results distinguish full, context-independent and chimera-disabled modes. The source BAM must be converted to FASTQ. Rustyread required explicit Badread nanopore2020 files. The plant and yeast prefixes had 67/473 and 469/958 unmapped reads versus zero in the corresponding transfer simulations. Archive ordering, sample divergence and chemistry differences preclude attributing the gaps to the algorithm alone.
- Both callers recovered the two [GIAB Tier 1](https://www.nature.com/articles/s41587-020-0538-8) events on both long-read inputs. Sniffles had one additional eligible ONT insertion. All eight unchanged simulations had zero eligible calls. At 12× RSII, Sniffles recovered 3/4 and 2/4 events versus cuteSV 4/4 and 3/4. Both recovered 4/4 on both 30× RSII trials. Caller comparisons are sensitive to position tolerance. The real ONT deletion breakpoint offsets were 97 and 93 bp. No reliable ranking follows. Sniffles initially skipped the entire small contig. Discarded those results and reran with --all-contigs. The ONT assembly split flag reflects collinear segments and cannot establish a misassembly.
- Polyester emitted its requested counts on both seeds. Kallisto mean absolute errors for the 11 five-fragment isoforms were 8.68 and 2.83 fragments. Low-confidence R1 placements accounted for 2,687 and 2,688 of 4,730 pairs. The packaged RSEM simulator emitted single FASTA for a paired quality model. The [upstream source](https://github.com/deweylab/RSEM/blob/v1.3.3/simulation.cpp#L199-L216) places model type input inside an assertion. Rebuilding with assertions produced the expected pairs. These RSEM and Polyester inputs differ in abundance and library preparation.
- ART masked gap-overlapping reads in the initial MiSeq stress trial, emitting 989/1,000. Unmasked reruns retained the requested quantity. In 20,000-pair trials ART plus gzip delivered 4,922–4,931 pairs/s at one CPU and 10,189–10,562 at four. Only compression uses multiple workers here. Do not equate wgsim's simpler qualities with ART's.
- Candidate review included [HI.SIM](https://github.com/thegenemyers/HI.SIM), which requires FastK profiles, and [BEERS2](https://beers2.readthedocs.io/en/latest/introduction.html), which needs separate upstream molecule inputs. Neither has a matched model here. ReSeq conflicted with the main dependency solve. NanoSim, Flux Simulator, LongISLND and other alternative modes have no matched execution evidence. Bioconda lrsim identifies a linked-read simulator, so its name alone did not establish suitability. These exclusions leave the strongest competitor unresolved.

## Decision

Keep the final sources sealed. S3 ETags are object identifiers and can be multipart. They do not prove file integrity. Confirm versions, rights, checksums and absence of competitor training overlap before any future final use. The registry prevents automatic download of final inputs. Independent matched pairs and calibrated downstream tolerances are missing. Every superiority or equivalence decision remains inconclusive. The next evidence priority is independently prepared, known-chemistry libraries with matched truth. If these gaps are resolved, HiSeq 2500 DNA has the most directly comparable pilot workloads for a later implementation decision.

## Validation extension, 24 December 2026

Before new comparisons, reserve HG002 GRCh37 chromosome 20 bases 30,000,001–35,000,000 for a development sensitivity analysis. Use the same signed INS/DEL and Tier 1 rules as the pilot. Replace greedy assignment with maximum cardinality and minimum total breakpoint distance, report tolerances 25, 50, 100 (primary) and 200 bp without choosing the best. Analyse each platform and depth separately. Do not rank callers from one individual.

Use PRJNA356896 ERCC-only technical libraries as concentration controls, grouped by mixture and dilution. Compare recovered relative abundance with declared molar concentration by rank and dropout, separately by method. Estimate absolute real-pair variation using disjoint replicate pairs within each condition. Keep dilution, mixture and biological variation separate. Calibrate only exploratory tolerances using the smaller of empirical pair variation and the change to the endpoint at a one percentage point loss in detection. No confirmatory decision from these technical replicates. Retain the previous decision code only as a historical comparison pending calibration review.

## Workstation interruption

The user reported a laptop crash while the development rerun and NanoSim fitting overlapped. Cause unconfirmed. Treat both outputs as incomplete until verified. On restart, run one workload at a time with a hard process-tree memory limit (start at 6 GiB), two CPU threads, limited swap and monitored available memory. Verify enforcement before heavy work. Inspect partial results before resuming.

Restart excluded truncated dev-ka_ytm_y, reseq-ww6n05vu and nanosim-_o37jo94. The previous kernel log did not establish the cause. The launcher now requires a single named user scope with 6 GiB memory, a 4 GiB reclaim threshold, zero swap and a two-CPU quota. It checks free memory and disk each second. Verify the limits and integrity of the inputs before continuing.

## Analysis amendments before further comparisons

- Use fixed seed 42 to sample at most 5,000 complete pairs or single records uniformly without replacement from each complete ENA archive, and compare with its same-sized prefix. Report censored tails from partial archives separately. Keep the two Drosophila datasets together by BioSample. Compare read length, mean Phred, Q30 fraction, mate cycle profiles and adapter hits separately. Constant qualities cannot establish empirical calibration.
- Use HG002 chromosome 20 in both GRCh37 and GRCh38 as development only. On GRCh38 use four disjoint 100 kb windows starting at 5, 15, 35 and 55 Mb (zero-based), with 100 kb flanks for remapping. Separate PAW70337 and PAW71238. Pair R10.4.1 HAC and SUP by read ID within flowcell and report missing mates between basecalls. Select up to 100 shared primary molecules per window by stable ID hash, without filtering on identity. Exclude overlapping mappings from duplicate counting. This measures a length-biased regional sample conditional on prior mapping.
- Report aligned identity, full-length perfect fraction and aligned identity ≥99% separately. Primary substitution analysis on HG002 requires MAPQ ≥20, unambiguous calls on GIAB v4.2.1 benchmark bases with known variants and five flanking bases masked. Report excluded counts, retain all observations separately, and test mask sensitivity. This reduces biological confounding without certifying errors. Compare spectral rates per canonical opportunity and length, quality and substitution behaviour by cycle. Use one query ID per recurrent allele and keep duplicates as a separate proxy.
- Use NextSeq 2000 uMRT SIRV-Set 3 technical repeats as independent input truth. Compare molar fractions with TPM normalised within each module, by transcript and gene, and report zeros. Measure junction recovery against the supplied annotation and R1 strand and coverage only on informative placements. Do not treat assigned fragments as input molecules. Exclude PRJNA312485 because of reference RNA overlap risk with SEQC.
- Replace the provisional mean bootstrap and fixed ten-pair cutoff for future decisions. Within a frozen stratum compare the median paired difference in absolute endpoint loss, one observation per independent sampling cluster, averaging seeds first. Use an exact binomial order-statistic interval for the median and an independent interval for the 90th percentile of matched absolute real gaps. Split family error 0.05 equally over the predeclared endpoints and both intervals. Bound both tolerance limits by a separately frozen downstream safety cap. A win or loss must clear the upper tolerance, equivalence must fall strictly inside the lower tolerance. Require informative bounds, disjoint calibration, a meaningful safety cap and justified independent units. Otherwise abstain. No confirmatory decisions on these pilots. Report sign-test power at specified alternatives, not post-hoc power.
- For ERCC controls retain replicate pairs 1/2 and 3/4 by mixture and dilution. Explore controlled count thinning at 95%, 90%, 80%, 50%, 25% and 10% retention. Require all previous levels within one percentage point of baseline detection. With 92 targets even one extra dropout crosses that boundary. Report the resulting rank shifts as a technical sensitivity limit, never a portable biological margin.

## Execution notes after restart

The limited launcher verified 62 inputs and 31 tests passed after extending the evaluator. Added 13 ENA survey libraries to development, including complete MiSeq yeast and NovaSeq 6000 plant pairs checked against ENA MD5. NovaSeq X assay labels on ERR14827383 and ERR18043252 have questionable instrument headers and are excluded from profile claims. Both Drosophila runs have BioSample SAMN12476704. The independent count check uses the [GSE91395 probe table](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE91nnn/GSE91395/suppl/) from the original experiment. Treat TempO-Seq as technical targeted RNA only, including a discrepancy between NextSeq 500 metadata and an M01238 instrument token.

NanoSim 3.2.3 fitted the mismatch and indel models in the HG005 training interval, then failed on an empty unmapped quality class. The scoped run took 890 s, peaked at 1.14 GiB including cache and left at least 19 GiB available. Check recovery using its own aligned-class quality estimator, seed 42, without inventing unmapped observations. Exclude the packaged [CoREse lrsim](https://github.com/CoREse/lrsim) HG002 distribution from HG002 evaluation. Fit that distinct long-read tool on HG005.

## Continuation, 24 December 2026

- **Adapter metric corrected.** `reads` searched only the TruSeq motif, so tagmented libraries scored zero. Both motifs are now counted separately and `adapter_hits` is the larger. Of the 13 earlier survey runs, three changed (ERR2436465 0 to 280 reads in the sampled prefix). No other survey field changed.
- **Prefix bias measured.** In all six complete paired archives the 5,000-pair prefix overstates Q30 relative to a uniform sample, by 0.7 to 1.9 percentage points. Do not compare quality between a prefix and a simulator.
- **R10.4.1 paired basecalls** (`pixi run r10`). SUP exceeded HAC identity for 95 to 99 of 100 shared molecules in each of eight flowcell and window combinations, median gain 0.56 to 0.91 points. Pooled identity 96.2 to 97.6% HAC, 97.6 to 98.6% SUP. Substitutions on benchmark bases away from known variants were 6.8 to 13.9 per kb HAC and 3.5 to 7.8 per kb SUP. Windows varied more than flowcells. The lr:hq preset moved identity by at most 0.12 points. One individual, mapped reads only.
- **SIRV-Set 3 on NextSeq 2000** (`pixi run sirv`). Known molar input, two technical repeats, Kallisto and RSEM, with a Polyester control at the same input and depth. Total variation from the 69 equimolar isoforms was 0.22 to 0.26 in real libraries and 0.03 to 0.07 in the control, using identical quantifiers. Most real error is therefore not quantifier ambiguity, and Polyester's near-uniform coverage does not reproduce it. 112 of 113 annotated junctions were recovered in every dataset, so the remaining one is a mapper limit. The libraries are unstranded. SIRV molar share was 0.33 to 0.34 against 0.44 nominal. The spike-in lot is unknown and the design is nominal, so pipetting error cannot be separated from library bias. Both repeats share one BioSample and count as one independent unit. A full repeat reproduced every count, junction, orientation and abundance estimate exactly.
- **Sequel II CLR and HiFi** (`pixi run sequel`). [SRR9969843](https://www.ncbi.nlm.nih.gov/sra/SRR9969843) is documented by PacBio as Sequel II CLR and shares its flies with HiFi run SRR10188371. Reads come from 16 evenly spaced spot blocks, not an archive prefix. Neighbouring CLR subreads can share a ZMW.
  - Against dm6 alone, HiFi identity was 95.8% and 77% of discrepant bases lay in insertions or deletions of at least 50 bp. The mother is strain A4, so this was biological variation. Reads are now mapped to both parents, using an A4 assembly released before these data. HiFi reads split 200 to 195, consistent with an F1. `small_event_identity` excludes events of at least 50 bp and is reported beside identity, never instead of it.
  - HiFi small-event identity was 99.61% real and 99.68 to 99.69% for CycSim trained on HG005. Homopolymer error averaged equally over run lengths was 0.41 real and 0.05 to 0.06 simulated. Matching mean identity hid this failure. CycSim also kept its training lengths, median 10.5 kb against 19.2 kb.
  - CLR small-event identity was 89.3% real and 86.3 to 87.0% for PBSIM3 ERRHMM-SEQUEL with matched length moments. PBSIM3 had 3.9 to 4.0% substitutions against 2.8%. Unmapped reads were 34 of 400 real and 3 to 11 of about 400 simulated.
- **Earlier ReSeq design withdrawn as fidelity evidence.** `pixi run reseq` completes, but its model is trained on ART output, so agreement with ART (99.81% against 99.80 to 99.81%) is circular. Real HG002 runs are 99.61 to 99.62%. It is retained only as an execution test. It also emitted 1.5% fewer pairs than requested.
- **Matched 2x250 design** (`pixi run illumina`), fixed before scoring. ART, InSilicoSeq and ReSeq train on the same HG005 reads and are compared with five HG002 flowcells, average seeds first, using absolute gaps per endpoint against all real flowcell pairs. The five flowcells sequence one library of one person, so their spread is technical only. Insert targets differ between the two samples, so insert size is not an evaluated endpoint.
- **Repeated records in a public BAM.** The S3 copy of HG002 2x250 still holds the merge error GIAB [reported fixed in February 2019](https://giab.s3.amazonaws.com/data/AshkenazimTrio/HG002_NA24385_son/NIST_Illumina_2x250bps/novoalign_bams/README_update_feb2019), 110,734 repeated primary records in the slice. `extract` collapses exact copies, counts them and rejects conflicting ones. The other 17 registered BAMs have none, so earlier results stand.
- **InSilicoSeq 2.0.1 training fails silently** with NumPy 2, exiting zero without a model. The benchmark restores the removed alias and checks every trained product.
- **Superseded.** An earlier table here compared tools on adapter-masked HG005 reads and counted HG002 variants as errors. It wrongly implied hundreds of sequencing indels per Mb. Away from known variants the real rates are about 12 inserted and 24 deleted bases per Mb. Use the scorecard below.
- InSilicoSeq first emitted 25-base reads because 87 hard-clipped supplementary records in 99,357 set its read length. Training now uses primary records and every simulation is checked for median length and quantity.
- ReSeq 1.1 trained in 201 s and fitted qualities in a further 220 s with two threads, then aborted with an out-of-range vector access. It also aborted when simulating its own training reference, without substitution or indel errors, without reference bias, and after refitting on unclipped proper pairs free of N. Cause unresolved. It is recorded as a failure on these data, not as poor fidelity.

## Tool development, 24 December 2026, replaced by the results above

The owner chose to start the tool before milestone one is complete. The note in `mimik-design.md` lists what is deferred.

- **Scoring command.** `pixi run --locked score PROFILE NAME FILES -- COMMAND` compares any simulator with real data and incumbents. Panels exist for hiseq-2500, sequel2-hifi, sequel2-fly and sequel2-clr. `=` marks a gap within the largest gap between real datasets. It is a development signal. The fly HiFi and CLR panels compare halves of one library, so their real gap is only a technical floor.
- **HiSeq training data.** Seven HG005 flowcells without adapter masking replace the vendor BAM. Every tool trains on the same 50,000 pairs at 249 cycles and is scored on five HG002 flowcells of one library, 5,000 pairs each.
- **InSilicoSeq 2.0.1** crashes on these data unless the fragment length is given explicitly. It now receives the same insert mean and spread as ART.
- **Mimik 0.1.0** trains and simulates paired Illumina DNA and PacBio HiFi. Only HiSeq 2500 and Sequel II have been tried.

**HiSeq 2500, HG002**

| Endpoint | Real | ART | InSilicoSeq | Mimik, two seeds |
|---|---:|---:|---:|---:|
| Substitutions per Mb | 3,387 | 2,347 | 2,858 | 4,350 and 4,352 |
| Inserted, deleted bases per Mb | 11.8, 23.6 | 1.7, 3.4 | 0.4, 0.4 | 10.6 to 13.1, 30.0 to 32.1 |
| Reads without errors | 69.1% | 57.7% | 58.4% | 64.0 and 64.2% |
| Neighbouring quality correlation | 0.655 | 0.151 | 0.328 | 0.635 |
| Clipped reads | 5.15% | 0.14% | 0.26% | 3.2 and 3.4% |
| Endpoints within real variation | | 9 of 26 | 10 of 26 | 12 and 11 of 26 |

- **What the data required.** Read quality classes for both mates carry the long-range quality pattern. A low-quality read end can collapse, where 47% of bases below Q20 are wrong. The chance rises from zero to about 90% with the length of the low-quality suffix. Errors also vary between reads beyond what quality explains.
- **Fragment length drives quality.** Pairs longer than about 800 bases average 33 low-quality bases per read against 14. minimap2 does not flag them as proper pairs, so training on that flag lost 9% of reads and made simulated errors look 13% too frequent. Training now uses pairs that face each other.
- **Transfer.** Against its own training reads Mimik gives 4,245 substitutions per Mb for 4,277 real. The excess on HG002 comes from different libraries, whose fragments are shorter and qualities higher.

**Sequel II HiFi, HG002, six SMRT cells of one 11 kb library**

| Endpoint | Real | CycSim | Mimik, two seeds |
|---|---:|---:|---:|
| Substitutions per Mb | 147 | 704 | 234 and 312 |
| Inserted, deleted bases per Mb | 822, 600 | 1,087, 1,337 | 723 and 856, 1,047 and 1,205 |
| Error in homopolymers of 9 or more | 14.9% | 5.1% | 14.7 and 18.6% |
| Bases at Q30 or better | 97.3% | 61.8% | 96.7 and 96.2% |
| Clipped reads | 22.3% | 20.3% | 22.8 and 22.1% |
| Endpoints within real variation | | 11 of 25 | 21 and 21 of 25 |

- **What the data required.** Chances of longer and shorter homopolymers by run length and read accuracy class, qualities that respond to run position and error, and a few unrelated bases at 10 to 12% of read ends.
- **Chemistry.** HG002 used pre-release chemistry 101-490-900, training used 101-644-500. Mimik has too many substitutions and deletions here, which may reflect that.
- **Small samples.** One cell gives 205 to 285 reads in this region, so real gaps are wide.
- **Transfer limit.** On the fly library Mimik passes 2 of 25 endpoints and CycSim 8. That library has 19.5 kb reads against 10.4 kb in training. Longer molecules get fewer passes and are less accurate. Strain differences also count as errors there. A model should be trained on the library type it imitates.
- **Known gaps.** Errors cluster less than in real HiFi reads, and quality calibration differs. Dinucleotide repeats have no model of their own.
- **Caution.** Design choices were made on HG005, but HG002 scores were read between versions. These are development results. The sealed final partition remains untouched.
- **Not built at that time.** Single-end reads, RNA, circular sequences, ONT, CLR and built-in profiles. Homopolymer error above ten bases is probably underestimated, because recurrent errors look like variants during training.
