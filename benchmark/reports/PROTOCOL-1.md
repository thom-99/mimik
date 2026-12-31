# Protocol of the final test

This protocol says, before any sealed read is opened, what will be measured, on which runs, and which result counts as what. `protocol.json` holds every number, and the tests check that the code uses the same ones. **State: rehearsed on development data, then frozen. `freeze.json` names the commit and holds the checksums of this text, the program, all ten models, the code and the tools. No sealed run was opened before. Results are in `FINAL.md`.**

**Frozen three times.** The first freeze is commit `ba6c381`, its record is kept in `freeze-1.json`. The final test then stopped while the MiSeq panels were being built: with `--vary-run`, every seed has its own fragment lengths, so the reads missed the 20,000 pairs by more than the 2% allowed. `drawn.py` now counts these pairs once and corrects the coverage before it writes them. This concerns the option only, which is described and never judged. Models, program, rules, thresholds and the default mode are the same in both freezes. At that time the sealed runs of the drawn platforms and HG001 had been downloaded and the drawn ones compared with their references, but no classifier, no comparison and no score had been computed.

The second freeze is commit `6c255ac`, its record is `freeze-2.json`. Panels A and C were computed with it, and panel B of seven platforms. Panel B of the two Sequel II platforms was then refused, because CycSim wrote 2.02% and 2.05% more bases than asked for. The author decided to raise the tolerance for unequal amounts from 2% to 3%, for all tools and all panels. Scores existed at that time, but nobody had looked at them. Whatever passed at 2% also passes at 3%, so no finished result changes, and panel B is only described and never judged.

## The question

A simulator is good enough when its reads differ from a real run no more than another real run does. Real runs differ from each other, so a run is the unit of every verdict. Reads and seeds only make the measurement of one run sharper.

Three answers are possible: close enough, too far, or **inconclusive**. Inconclusive is never reported as a pass.

**What is judged is the default mode of `mimik dna`**, which writes the average run of a platform. With the option `--vary-run`, every seed gives a run of its own. Its reads go through panels A and C next to the others, with four seeds, but they are **only described**. They never get a verdict, and they never replace a result of the default mode. The option exists for three of the drawn platforms: NovaSeq 6000, MiSeq and HiSeq 2500. NovaSeq X and NextSeq 2000 know too few runs for it.

## Data

| Part | Used for | May be seen |
|---|---|---|
| Training | the models, and rehearsals of this protocol | always |
| Validation | choices between models | always |
| Development | scorecards, HG002 and HG004 | logged at every use |
| Calibration | how much real runs differ from each other | after the freeze |
| Final | the verdicts | once, after the freeze |

- `manifest.json` lists every run that was considered, its part and the reasons against it. `catalogue.py` checks it. Accuracy is never a reason, or only flattering runs would remain.
- Calibration and final runs were **drawn at random** from the public archive before a read was seen. No two of a platform share study, laboratory or day of release, as far as the archive tells.
- A drawn run is dropped only by rules fixed here: names or quality values of another platform, adapter in half of the reads or more, fewer than 20,000 pairs or no pairs at all, a flow cell that trained the model, or less than half of the genome in agreement with the reference. Dropped runs are listed with the reason and not replaced.
- Damage of the DNA is no reason to drop a drawn run, although it is one for training runs. The archive holds such runs, so the test takes them as they come. Their share of damage is reported.
- A download that fails is repeated. A run is never dropped for the network.
- Runs are compared only with runs of the same genome. If the rules leave a genome with calibration runs only or final runs only, it says nothing and is named.

| Platform | Calibration and final runs | Genomes | What can be concluded |
|---|---:|---|---|
| NovaSeq 6000 | 12 and 12 | *E. coli* 6, *P. aeruginosa* 6 | All verdicts. An average run is recognised as one in 95% of cases |
| MiSeq | 12 and 12 | five, with 5, 3, 2, 1 and 1 | All verdicts, but only about 52% of average runs would be recognised |
| NovaSeq X, HiSeq 2500 | 2 and 2 | two | Description only |
| NextSeq 2000 | 1 and 1 | one | Description only |
| ONT HAC and SUP, Revio, Sequel II 11 kb and 20 kb | none | HG002, and HG004 for ONT SUP and Sequel II 20 kb | Description only, on the human development runs. Independent public runs with raw platform output are missing |
| HG001, `final.json` | HiSeq 2500: one lane of each of four flow cells of one library. Sequel II 20 kb: the runs of one study | human | Description only. Tells whether the models hold on a human genome that nothing was tuned on |

## Panels

| Panel | Platforms | Counts as |
|---|---|---|
| A and C, drawn runs | the five Illumina platforms | verdict for NovaSeq 6000 and MiSeq, description for the others |
| A and C, human genomes | HiSeq 2500, ONT HAC and SUP, Revio, Sequel II 11 kb and 20 kb on HG002 or HG004. HiSeq 2500 and Sequel II 20 kb on HG001 | description |
| B | all but NextSeq 2000, which has no run that its model did not learn from | description |
| D | NovaSeq 6000 and Sequel II 20 kb on HG003 | verdict for this sample only. For Sequel II the donor and the flow cells are new to the model. The NovaSeq 6000 reads come from other regions of a flow cell that trained the model, so its result shows the best case |
| E | all ten | description |

A panel without calibration runs of its own takes every second of its real runs in their place. Such a panel is always a description, whatever its numbers say.
The real runs of a human panel come from one laboratory, often from one library. They lie closer to each other than drawn runs do, so every tool looks further away there. Numbers of human and drawn panels must not be compared with each other. Where only one real run exists, nothing says how far another real run would be.

Every tool gets the same reference, the same number of bases or pairs, the same read length and the same mapping and scoring. Competitors learn from the same reads as Mimik. Real runs are cut to the same amount. A panel whose sets are unequal is refused by the program.

### A. Can a classifier tell simulated reads from real ones?

`realism.py`. Two kinds of classifier learn on four fifths of the genome and are judged on the last one. The better kind is chosen inside the learning part. They see sequence, qualities, alignment and all together, and never names, order or file format.

- **Verdict:** the area for simulated against final runs, minus the area for calibration against final runs. *As close* if the 90% interval lies below +0.05, *further* if it lies above.
- **The controls must hold**, or no result of the panel counts: halves of one run and shuffled labels give 0.5, and real reads with moved qualities are found.

### B. How good is `mimik train` on somebody's own run?

`custom.py`. Held-out reads are cut by genome into three parts that share no molecule. They are the validation reads of a platform: one run each, but two for HiSeq 2500 and both Sequel II models, and three for ONT SUP. The first trains the simulators, the second the classifier, the third judges. Compared are Mimik trained on the run, the distributed model, competitors trained on the run, and the other half of the run itself.

- Reported for every platform as a description with intervals over the genome, as no platform has more than three such runs.

### C. Do the statistics agree?

`fidelity.py`. For each measure, the gap between simulated and final runs is divided by the gap between calibration and final runs. 1 means as far away as another real run.

- **Margin 1.25.** At this value the simulated reads lie 1.3 standard deviations from the average real run. About one in five real runs lies further away. The margin was fixed from this calculation and not from any run.
- *Equivalent* if the ratio is surely below the margin, *outside* if surely above, each at 5% after correction for the eight primary measures (Holm). Otherwise *inconclusive*. *Not applicable* where a platform has no such measure.
- The share of unmapped reads is left out. Real reads enter a panel because they map to its genome, so theirs is always 0.
- **Eight primary measures** for each kind of read decide and are listed in `protocol.json`. All others are described, corrected as a second family.
- Simulations of the procedure itself: a tool exactly on the margin passes wrongly in 1 to 2% of cases, and fails wrongly in 4 to 8%. The second is above 5%, so *outside* results near the margin need care.
- The former count of measures "within real variation" is shown for continuity only. It took the largest gap between any two real runs as the limit, so one odd run made every tool pass.

### D. Does an analysis behave the same?

`behaviour.py`. Variants are called with bcftools and Clair3 from real and simulated reads of HG003. For each kind of error, the number with simulated reads is divided by the number with real reads. *Alike* between 0.80 and 1.25, *easier* below, *harder* above, with intervals from drawing 100 kb blocks of the genome again. Easier is a fault as much as harder.

### E. What does it cost?

`speed.py`. Three amounts, 1 to 8 threads, five repeats in random order, each from a cool processor. Wall time, processor time, memory and disk for simulation and training. Files are compared between repeats and numbers of threads, which must be the same bytes.

## More data?

`saturation.py` asks about more runs, more reads, longer training and a larger network one at a time, with three seeds. The measure is the loss on a run that no training saw. More of something is worth its cost if it lowers the loss by 1% or more.

- *Saturated* only if the interval rules out a gain of 1%. A gain that cannot be seen is *unclear*, not saturated.
- Training stops growing when runs and reads are both saturated, or when the next doubling would take more than 30 minutes or 8 GB on the reference laptop, or when no further independent run exists. The reason is reported.
- A gain in loss counts only if the classifier area does not rise by more than 0.03, the noise between two trainings.

## Order of work

1. Finish models, code and this protocol. Commit.
2. Rehearse: `python benchmark/final.py rehearse` runs every step on training and development data. It uses the models of the former release, whose results are already known. The path of HiSeq 2500 was rehearsed with stand-in runs written by Mimik, as all its microbial runs are sealed.
3. `python benchmark/freeze.py write`, commit `freeze.json`. From here on the programs refuse to open sealed runs if protocol, manifest, code, tools or models differ from the frozen state.
4. `python benchmark/final.py final` downloads the sealed runs and runs panels A to D. It goes on where it was interrupted and never repeats a finished step.
5. `python benchmark/speed.py PROFILE` for panel E, one platform after another on an idle computer.
   Every table is published, whatever it says. If a fault in a program makes a result invalid, the work stops and the fault is reported before anything is repeated.
6. No model or method is changed on the strength of these results and then tested on the same runs. A later version needs a new draw.

## Known limits

- Drawn runs are microbes with small genomes. They say little about repeats, long homopolymers of human DNA or mapping problems.
- "Laboratory" is what the archive records. Two entries of one laboratory under different submissions cannot always be recognised.
- The strain in a tube may differ from the reference. Places where a quarter of the reads on both strands disagree are left out, which also hides systematic errors that strong.
- Long reads have no independent final runs yet. A claim of equivalence for them is not possible.
