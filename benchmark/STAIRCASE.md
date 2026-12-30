# Quality in fixed steps, and the ends of reads

29 December 2026. A fault of all long-read models, found in a review by a second language model (Codex) and measured again here.

## The fault

Mimik gives every stretch of a long read a quality level: 500 bases for PacBio, 150 for nanopore. The level changes at places that all reads have in common, and the reads show it. Take windows of the size of a stretch, and compare how much neighbours differ when windows begin with a stretch and when they begin in its middle. The swing is the difference of the two over the mean. Real reads have none.

| Model | Windows | Real | Mimik | Trained on the very run, two runs | d' from this number alone |
|---|---:|---:|---:|---:|---:|
| `revio-hifi` | 500 | -0.02 | +0.38 | +0.41, +0.39 | 0.60 |
| `sequel2-hifi` | 500 | +0.01 | +0.35 | +0.26, +0.40 | 0.61 |
| `ont-r10-sup` | 150 | +0.01 | +0.48 | +0.56, +0.45 | 0.92 |

Eight validation runs each. With windows of the other size no model shows a swing (-0.04 to -0.01). So it comes from the stretches. The classifier of the final tests has no number that looks for it, so it is not known whether a repair makes its distances smaller.

## Step 1: a level that slides

The level is the mean of the same 500 or 150 bases, but around the place, and it moves on in fifths. Neighbouring levels then share four fifths of their bases and cannot be drawn one after another from a table of moves, so PacBio models follow the courses of real reads as nanopore models do. The network is the same, and Illumina has no part in this.

**Rule, written before any training.** `sequel2-hifi` and `ont-r10-sup`, three seeds each, against three seeds of the present recipe on the same reads. Judged on the eight validation runs of each platform. The step is taken for a platform if

1. the swing at the old size of a stretch (500 or 150) and the swing at the new one (100 or 30) are both at most half of what the swing at the old size was, for the mean of the three seeds,
2. the distance to the real run on the same genome does not rise by more than 0.05, for the mean of the three seeds, and
3. the distance on human reads does not rise by more than 0.1, for the mean of the three seeds.

A gain in distance is claimed only if its 90% interval, which leaves out every run in turn, lies below zero. These validation runs have guided many choices, so a small gain on them proves little. No sealed run is opened.

### Result

Taken for both platforms. Means of three seeds, eight validation runs each.

| | `sequel2-hifi`, former | Sliding level | `ont-r10-sup`, former | Sliding level |
|---|---:|---:|---:|---:|
| Swing at the old stretch, real reads 0.01 | 0.29 | **0.01** | 0.46 | **0.00** |
| Swing at the new stretch, real reads 0.00 | 0.01 | 0.03 | 0.01 | 0.00 |
| Distance to the run on the same genome, by seed | 1.38, 1.31, 1.31 | 1.25, 1.28, 1.25 | 1.89, 1.98, 2.26 | 1.92, 1.94, 2.12 |
| New minus former | | -0.08 (-0.11 to -0.04) | | -0.05 (-0.09 to -0.02) |
| Human reads, by seed | 2.13, 2.15, 2.11 | 1.98, 1.94, 1.93 | 1.85, 1.87, 2.04 | 1.84, 1.76, 2.00 |

- The intervals leave out every run in turn. They do not hold the chance between trainings. For nanopore, seeds lie further apart than the recipes, and the best former copy, which is the finished model, is not beaten.
- With windows of 500, neighbours in Sequel II reads now differ as much as in real ones (g1 of 1.64, real 1.62, before 2.12).
- PacBio changed in two ways at once, the sliding mean and the courses of real reads. Which of them brought how much was not tested.

## Step 2: the ends of reads

Real reads begin and end poorly, Mimik's hardly do. Quality of the first and last 10, 30 and 100 aligned bases against the middle of the read, with models of step 1:

| | First 10 | 11 to 30 | 31 to 100 | 31 to 100 before the end | 11 to 30 | Last 10 |
|---|---:|---:|---:|---:|---:|---:|
| `ont-r10-sup`, real | -12.0 | -6.0 | -2.3 | -1.0 | -2.5 | -8.6 |
| three seeds | -8.9, -5.5, -7.7 | -0.4, -4.3, -1.7 | 0.7, -0.2, 0.5 | -0.4, -0.5, -0.6 | -0.6, -0.4, -0.5 | -1.1, -0.9, -1.0 |
| `sequel2-hifi`, real | -1.3 | -0.7 | -0.5 | -0.4 | -0.5 | -0.8 |
| three seeds | 0.6, -6.0, -3.0 | 0.3, -0.5, 0.1 | -0.1, -0.4, -0.2 | -0.1, -0.1, -0.1 | -0.2, -0.2, -0.2 | 0.0, 0.1, 0.1 |

The network learns from one piece of every read. The start of a piece was drawn from all places where it fits, so the first and the last base were in a piece as rarely as one time where the middle was in a hundred or more. Now the middle of a piece is drawn, and the ends teach half as much as other places.

**Rule, written before training.** Three seeds against the three of step 1, same reads and runs. The step is taken for a platform if

1. the gap to real reads in the six numbers above, as mean of their absolute values over all seeds, falls by at least a third,
2. the distance to the run on the same genome does not rise by more than 0.05, and
3. the distance on human reads does not rise by more than 0.1.

**Expected:** beginnings get better, and ends hardly do, because nothing tells the network that the end is near.

### Result

**Taken for PacBio, not for nanopore.** Means of three seeds, eight validation runs each.

| | `sequel2-hifi`, step 1 | With step 2 | `ont-r10-sup`, step 1 | With step 2 |
|---|---:|---:|---:|---:|
| 1. Gap at the ends of reads | 0.87 | **0.52** | 3.56 | **3.84, worse** |
| of it at the beginning | 1.25 | 0.57 | 3.74 | 4.32 |
| of it at the end | 0.49 | 0.48 | 3.38 | 3.37 |
| 2. Distance to the run on the same genome, new minus former | | -0.06 (-0.08 to -0.03) | | +0.01 (-0.02 to +0.03) |
| 3. Human reads, by seed | 1.98, 1.94, 1.93 | 2.06, 2.11, 1.92 | 1.84, 1.76, 2.00 | 1.96, 1.80, 1.97 |

- **Sequel II:** beginnings of reads are better and much more alike between seeds. Human reads got worse by 0.08, just within the 0.1 allowed.
- **Nanopore SUP:** the first ten bases of a real read lie 12.0 below its middle, Mimik's 5.2 instead of 7.3 before. Showing the network more beginnings does not help it, so the fault lies elsewhere.
- **Ends did not change on either platform**, as expected. The network does not know that the end of a read is near.

So `mimik train` draws pieces by their middle for PacBio and by their start for nanopore.

## The three other long-read models

`ont-r10-hac` (swing 0.29), `revio-hifi` (0.38) and `sequel2-hifi-20kb` (0.37) have the common steps as well. They are trained again from the same reads as before, with every step that passed for their maker: PacBio as judged on `sequel2-hifi`, nanopore as judged on `ont-r10-sup`.

**Rule, written before training.** Means of three seeds against three seeds of the former recipe. A new model is taken if

1. the swing at the old stretch is at most half of the former one,
2. the distance to the run on the same genome does not rise by more than 0.05, and
3. the distance on human reads does not rise by more than 0.1.

| Model | Runs for 2 | Reads for 3 |
|---|---|---|
| `revio-hifi` | eight validation runs | validation run of NIST |
| `ont-r10-hac` | the three usable runs of other laboratories, none of which it learned from | validation flow cell PAY12990 |
| `sequel2-hifi-20kb` | none exist, so 2 does not apply | validation reads of the laboratory it learned from |

**HAC counts as improved** only if the mean over its four sets, the three runs and the human reads, falls by at least 0.1. If not, dropping the model is proposed to the user, also if the rule above is met.

No sealed run is opened, and HG002 and HG004 are not scored. Every result is reported, also a worse one.

**Added on 29 December at 19:28, when only Revio had been judged:** the finished models of HAC and Sequel II 20 kb are older than the former recipe. The program has since learned which errors come together and what lies shortly before a place, and these two models were not trained again. So the new models are also held against the finished ones. A finished model is replaced only if the new one is not further away than it by the same limits, and HAC has to be closer than the finished model by 0.1 as well to count as improved.

### Result

Means of three seeds. *Former* is the former recipe with the present program, *finished* the model that came with Mimik so far.

| | `revio-hifi` | `sequel2-hifi-20kb` | `ont-r10-hac` |
|---|---:|---:|---:|
| 1. Swing at the old stretch, former | 0.36 | 0.34 | 0.45 |
| new, real reads -0.02, 0.03, -0.01 | **0.02** | **0.06** | **0.01** |
| 2. Same genome, new minus former | **-0.09** (-0.11 to -0.07) | no runs | **+0.13, worse** (-0.06 to +0.31) |
| new minus finished | -0.04 (-0.07 to -0.01) | no runs | +0.12, worse (-0.11 to +0.35) |
| 3. Human reads, former | 1.30, 1.51, 1.43 | 1.60, 1.60, 1.16 | 1.17, 1.29, 1.54 |
| new | 1.18, 1.16, 1.27 | 1.25, 1.33, 1.31 | 1.26, 1.27, 1.29 |
| finished | 1.30 | 1.57 | 1.52 |
| Verdict | **taken** | **taken** | **not taken** |

- **Revio** is closer on all eight runs, and on human reads by 0.21.
- **Sequel II 20 kb** is closer on human reads by 0.16, but one former seed (1.16) was closer than all new ones. The reads are of the one laboratory that it learned from, so this says nothing about others.
- **HAC** fails the second condition. Over its four sets, the three runs and the human reads, the mean distance is 2.06 for the former recipe, 2.11 for the finished model and 2.14 for the new one. It did not improve by 0.1 but got worse, so dropping it is proposed to the user. With three runs, the difference may be chance.
- HAC reads are also too good: a mean quality of 34.8 for 31.6 in real reads, and the first ten bases lie 2.0 below the middle for 11.3 in real ones. Neither step changes that.

**Decision of the owner, 29 December, 21:20:** `ont-r10-hac` stays among the ready-made models for now, in its finished version. It may be removed later.

# Step 3: a course keeps its beginning and its end

30 December 2026. **A cause of the good beginnings and ends, found by reading the code, and one that needs no training.** A model keeps the quality levels along real reads, their *courses*, and writes a read along one of them. If the course is longer than the read, the program took a piece of it at random. The poor beginning and the poor end of the real read were then mostly lost. Level of a stretch minus that of the middle, in steps of 32, over all read groups:

| Model | | First stretch | Second | Third | Last but one | Last |
|---|---|---:|---:|---:|---:|---:|
| `ont-r10-sup`, copy slide-1 | in real reads | -3.2 | -3.0 | -2.7 | -2.2 | -2.4 |
| | as cut so far | -1.5 | -1.3 | -1.1 | -0.6 | -0.7 |
| `ont-r10-hac`, finished model | in real reads | -0.9 | -0.2 | -0.3 | -1.7 | -4.2 |
| | as cut so far | -0.3 | 0.2 | 0.0 | -0.3 | -0.5 |

So step 2 was wrong to say that nothing tells the network that the end is near. The level would, if it were there. Now a course that is too long keeps both ends and loses a part between them, where the levels on both sides are most alike.

**Rule, written before any read was written with it.** No model is trained. The three copies that exist of a platform write again with the same seeds, once cut as before and once this way: `ont-r10-sup` slide-1 to 3, `ont-r10-hac` old-1 to 3 and `sequel2-hifi` ends-1 to 3. The change is taken for a platform if

1. the gap to real reads in the six numbers of step 2, as mean of their absolute values over all copies, falls by at least a third,
2. the distance to the run on the same genome does not rise by more than 0.05, and
3. the distance on human reads does not rise by more than 0.1.

If it passes for one platform and not for another, only the former gets it. The first run of a read teaches the network nothing either (`known` leaves out both ends). Whether that matters is seen in what is left of the gap.

**Outcome: Nanopore SUP passes, Nanopore HAC and PacBio Sequel II do not.** Means of three copies:

| | SUP | HAC | PacBio Sequel II |
|---|---:|---:|---:|
| 1. Gap in the six numbers, before | 3.56 | 4.21 | 0.52 |
| after | 1.98 | 3.30 | 0.41 |
| change (asked: a third less) | **-44%** | -22% | -21% |
| 2. Distance on the same genome (asked: not above +0.05) | -0.03 (-0.06 to -0.01) | -0.02 (-0.07 to +0.03) | +0.01 (-0.01 to +0.02) |
| 3. Human reads, before | 1.87 | 1.33 | 2.03 |
| after (asked: not above +0.1) | 1.86 | 1.32 | 1.97 |

It harmed nothing and helped the ends everywhere, but only SUP reaches the mark that was set. So whole courses are a setting of the model (`whole`, off if absent) and not a change for all. Without it the five long-read models write the same reads as before, byte for byte.

**What is left at the ends of SUP reads.** Quality minus that of the middle, letters 1 to 10, 11 to 30 and 31 to 100 from each end:

| | First 10 | 11 to 30 | 31 to 100 | 31 to 100 | 11 to 30 | Last 10 |
|---|---:|---:|---:|---:|---:|---:|
| Real reads | -12.0 | -6.0 | -2.3 | -1.0 | -2.5 | -8.6 |
| Before | -7.3 | -2.1 | 0.3 | -0.5 | -0.5 | -1.0 |
| Whole courses | -8.7 | -4.0 | -1.0 | -1.0 | -2.9 | -3.9 |

The first and the last ten letters are still too good by 3 to 5. One stretch of a course is 30 letters long, so it cannot tell the outermost ten from the next twenty. The network could, but it never learned from the first and the last run of a read, as `known` leaves both out in training. This is the next thing to try, and **it needs new training**: let both runs teach, and tell the network how far the nearer end is. A test would take three copies of SUP against the three that exist, with the same six numbers.

