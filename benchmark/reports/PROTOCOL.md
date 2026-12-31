# Protocol of the second final test

The first final test (`PROTOCOL-1.md`, `FINAL.md`) found most models too far from real runs. Since then all runs were audited (`AUDIT.md`), many more were gathered, the program learned more about short reads, and most models were trained again. The runs of the first test are used up, so this test has a **new draw**. This text says, before a sealed run of it is opened, what will be measured and which result counts as what.

**State: final, 29 December 2026.** Frozen in `freeze.json` before the first sealed run was opened. The rehearsal on validation runs changed neither margin nor rules.

## The question

A simulator is good enough when its reads differ from a real run no more than another real run does. A run is the unit of every verdict, as reads and seeds only make the measurement of one run sharper. Three answers are possible: **as close**, **further**, or **inconclusive**, which is never reported as a pass.

What is judged is the default mode of `mimik dna`.

## Data

- `gathered.json` holds the draw. For every platform, the public archive was asked for runs of microbes whose own sample has a finished genome. One run was drawn from each study, at random, with no two of a platform from one laboratory, day of release or flow cell as far as the archive tells. Two fifths of each platform, 60 at most, were **sealed** at once by the same random order. The others are open for training and validation.
- A run is held against the genome of **its own sample**. In the first test many runs had to share a genome, which left few of them.
- **ONT SUP** had only two sealed runs, as few microbes read this way have a genome of their own sample. A second draw on 29 December took one run of each laboratory left whose species has a complete genome, by the same rules, and sealed two of seven before any was opened. Their genome is the closest of twelve of the species, corrected by the reads until it is that of the sample (`gather.corrected`). Errors that most reads of a run share are hidden by that, for real and simulated reads alike.
- Runs are opened in the order of the draw until eight are of use or none is left. A run is ruled out only by the rules in `gather.refuse`: another machine or quality values it cannot write, reads cut by somebody, adapter in half of the reads, another strain or too little of the genome. **Errors are never a reason.** Damage of the DNA and failed cycles rule out a training run, but not a sealed one. All that were opened are listed with their reasons.
- A download that fails is repeated. No run is passed over for the network.

| Model | Sealed runs drawn | What can be concluded |
|---|---:|---|
| `miseq`, `hiseq-2500`, `nextseq-2000`, `nextseq-2000-q40`, `novaseq-x`, `novaseq-x-q9` | 60 for each machine | Verdict |
| `sequel2-hifi` | 60 | Verdict |
| `revio-hifi` | 28 | Verdict |
| `ont-r10-sup` | 4 | Verdict only if all four are of use |
| `ont-r10-hac` | 1 | Nothing, a comparison needs two runs |
| `novaseq-6000` | none | Its model passed the first test and has not changed |

## The measurement

`many.py`. For two real runs *i* and *j*, a classifier learns to tell reads of *i* from reads of *j*. Then simulated reads, written on the genome of *j*, take the place of *j*. The same two genomes are in both numbers, so what they add cancels out.

- The classifier sees qualities, errors and how they go together. It sees neither the bases nor what the laboratory decides: short reads are cut to one length, only those of longer fragments count, and clipped ends of long reads are left out.
- The unit is d', the distance in standard deviations. Unlike the area under a curve it has no upper end, where differences would vanish.
- **Verdict:** the distance of simulated reads minus that of the other real run, averaged over all pairs. The 90% interval comes from leaving out every run in turn, as a run is in many pairs. *As close* if it lies below +0.3, *further* if it lies above. Two sets that lie 0.3 apart are told from each other in 58% of cases, where 50% is chance.
- **Fewer than four runs** are described and get no verdict.
- **Control:** halves of one run have to lie less than 0.2 apart on average, or no result of the platform counts.
- The **former model** goes through the same steps, so that everybody can see what the work of this round has changed.

## What it does not say

- All runs are microbes. They say little about long repeats, long homopolymers or mapping in human DNA. How the models do on human reads was looked at on validation runs only.
- The average of a platform is judged. A single run of somebody can lie far from it, for which there is `mimik train`.
- Up to nine models are judged at 5% on each side without correction for their number, so a verdict in such a table may be wrong by chance.
- Whether variant callers behave alike, and the statistics of single measures, were part of the first test and are not repeated.

## Order of work

1. Finish models, code and this text. Rehearse every step with `python benchmark/many.py rehearse MODEL` on validation runs. Commit.
2. `python benchmark/freeze.py write`, commit `freeze.json`. The record of the first test is kept as `freeze-3.json`.
3. `python benchmark/many.py final MODEL` for each model, once. The program refuses if anything has changed since the freeze, and it refuses a second time.
4. `python benchmark/many.py show` for the table. Every result is published, whatever it says.
5. No model or method is changed on the strength of these results and then tested on the same runs.
