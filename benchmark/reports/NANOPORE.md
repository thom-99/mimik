# More laboratories for nanopore, 29 December 2026

The second final test left ONT SUP as the weakest model, taught by four laboratories. This round looked for more of them, of any organism, and trained again. **The new SUP model is a little closer to laboratories that it does not know, and as close to human reads as before. HAC stays as it was.** No sealed run was opened.

## Why runs were hard to find

The archives list 116,685 nanopore runs of whole genomes since June 2024, from 6,673 studies. What is missing is the name of the basecaller, without which a run is of no use for a model of one basecaller.

- 82% of the studies exist only as copies that the archive made. These have lost the names of the reads, and the basecaller with them.
- The first search therefore read original files only. It found the basecaller in 153 of 759 studies, and this one in 50.
- It was also too strict: one basecaller version, only microbes, and only genomes up to 15 million letters.

`gather.py told` reads the descriptions of the experiments instead, where many laboratories name the basecaller. It takes genomes of up to 45 million letters, and plants by their chloroplasts.

| | SUP | HAC |
|---|---:|---:|
| Studies that fit the basecaller | 70 | 9 |
| Laboratories drawn from them | 28 | 4 |
| Sealed, and still closed | 11 | 1 |
| Open | 17 | 3 |
| Of use | 10 | 2 |

Most of the other studies were large animals and plants without a usable genome, laboratories that had been drawn before, or short reads. Of the other seven open SUP runs, two moulds of 41 Mb were not opened, as each needs 0.4 GB. Two *Arabidopsis* and a liverwort did not cover their chloroplast. Two were written by a simpler basecaller than their description says: 0% and 5% of their bases had a quality of 40 or more, against 38% or more in all other laboratories and 27% or more with HAC. This is a rule now (`gather.refuse`) for runs whose reads do not name their basecaller. It was made after these runs were seen, and before any sealed run of this draw is opened.

The three usable runs of the second final test teach as well. They test nothing any more. So 13 laboratories teach and 8 judge, where 4 taught and 4 judged before.

## Do more laboratories help?

Real reads of the teaching laboratories, mixed, stand for a perfect model of them. Distance to the eight judging laboratories, smaller is better:

| Real reads of | Distance |
|---|---:|
| 1 laboratory | 2.19 |
| 2 | 1.97 |
| 4 | 1.82 |
| 8 | 1.65 |
| 13 | 1.57 |
| 13, and human cells of Oxford Nanopore as one more | 1.61 |
| 13, half of the reads human | 1.82 |
| Human cells of Oxford Nanopore only | 2.34 |

They help, each less than the one before. But the reads of a model lie 1.15 away from the reads it was taught (the version with human cells as one laboratory), while the eight judging laboratories together lie only 0.83 away from them. **The model, not the number of laboratories, is now what holds nanopore back.** Its reads differ too much in quality from each other (a spread of 5.8 against 4.4 in the judging laboratories), and in the model before, errors gathered too little.

## ONT SUP

Eight laboratories that no model learned from. The difference to the model before counts pairs with the seven other laboratories, with a 90% interval that leaves out every laboratory in turn.

| Model | Seed | Same genome | Difference to the model before | Human reads |
|---|---:|---:|---:|---:|
| Before, 4 laboratories | | 2.14 | | 1.83 |
| 15 laboratories with one of the wrong basecaller, half human | 1 | | +0.01 (-0.06 to +0.08), other judges | 1.93 |
| 13 laboratories, human cells as one more | 1 | 2.01 | -0.12 (-0.26 to +0.01) | 2.45 |
| | 2 | 1.99 | -0.14 (-0.25 to -0.02) | |
| **13 laboratories, half human** | **1** | **1.89** | **-0.26 (-0.41 to -0.12)** | **1.85** |
| | 2 | 1.98 | -0.16 (-0.27 to -0.05) | 1.87 |
| | 3 | 2.26 | +0.10 (+0.02 to +0.17) | 2.04 |

- The three copies of the last recipe are 0.11 closer on average (-0.21 to -0.01). **Chance in the training counts as much as nine more laboratories.** The loss does not tell a good copy from a bad one: the third had the best loss.
- Copy 1 was the first and had been seen to be good, so its -0.26 is flattered. It was held against four laboratories by which nothing had been chosen. They had been refused as part of the sample does not fit its genome, which touches both models alike. The rule was set before: closer on average and in three of four.

| Fresh laboratory | Before | Copy 1 | Copy 2 | Copy 3 |
|---|---:|---:|---:|---:|
| ERR16979024 | 2.85 | 2.68 | 2.86 | 2.91 |
| ERR18200148 | 3.43 | 3.35 | 3.35 | 3.48 |
| SRR34718398 | 2.10 | 1.68 | 1.79 | 2.16 |
| SRR36752982, 200 reads only | 0.69 | 0.85 | 1.10 | 0.98 |
| Mean | 2.27 | **2.14** | 2.28 | 2.38 |

Copy 1 passed and is the model `ont-r10-sup` now. The honest size of the gain is 0.1 to 0.2. It makes 1.5% errors, where the model before made 1.15% and most judging laboratories have 1.0 to 2.0%. Two real laboratories lie 2.03 apart, Mimik and a real one 1.92. That is no verdict, as the interval of -0.56 to +0.35 reaches beyond the margin of 0.3. **The numbers of the [second final test](FINAL-2.md) belong to the model before.** The new one was never tested on sealed runs.

## ONT HAC

The present model learned from human cells only. With three laboratories, each was left out once:

| Left out | Before | Taught by the two others and human cells |
|---|---:|---:|
| ERR17541599 | 1.86 | 1.26 |
| SRR32484837 | 2.12 | 1.83 |
| SRR36553030 | 2.93 | 3.14 |
| Human reads, all three laboratories teach | 1.52 | 2.09 |

Closer in two of three and clearly further away on human reads. Three laboratories do not justify that price, so the model stays.

## What is left

- 11 sealed SUP runs, enough for a verdict in a third final test. Opening them needs about 1.3 GB.
- The way the model draws good and poor reads and lets errors gather, and training that depends less on chance.
- SUP 5.2 is told by 52 studies of 29 laboratories, enough for a model of its own.

# A wider search, 30 December 2026

The search above looked at one run of each study. This one reads the file names and descriptions of all 115,491 runs, and the first bytes of one file for every set-up of a study. No model is trained in this round.

**Rules, written before the draw:**

1. A run fits if its laboratory names the basecaller (mode and version 5.0) in the file, in words or in a file name, or tells the mode and a version of Dorado that stands for 5.0. Duplex, corrected, enriched and mixed samples stay out, as before.
2. Limits as before: at least 5,000 reads, 100 million letters and 1,000 letters a read on average, a genome of the sample or of its species of up to 45 million letters, or the chloroplast of a plant.
3. One run of each laboratory, in random order. A laboratory that was drawn before for SUP or HAC is left out, also under another name.
4. HAC is drawn first, then SUP. Two fifths are sealed before a read is seen. PRJEB85558 stays open, as its files were looked at before.
5. Of PRJEB85558 the four runs that were asked for are checked too (ERR14251427, ERR14251415, ERR14294026, ERR14251439). All of them are one laboratory, one flow cell and one basecaller.
6. HAC only, as it has so few laboratories: PRJNA1498578 of Heinrich Heine University holds seven *Curvibacter* strains without a species name, so no genome can be found by name. A strain may take the genome of the closest named strain of its genus if at least 80% of its reads align to it, and these at 95% of the letters or more, the usual border between species. After that come the same checks as for all others. It is looked at outside the draw, so it can never be sealed.

**A limit corrected, before any HAC run that is only described was judged.** A description counts as wrong if few bases have a quality of 40 or more. The limit of 20% came from SUP and would have refused real HAC reads. Aalborg gives the same reads by three basecallers of version 5.0, so it can be read off:

| Sample | Simple basecaller | HAC |
|---|---:|---:|
| *Desulfobacca acetoxidans* | 1% | 14% |
| *Sphaerobacter thermophilus* | 2% | 22% |
| *Salmonella bongori* | 2% | |
| *Thermanaerovibrio acidaminovorans* | | 14% |

The limit for HAC is 8% now and stays at 20% for SUP, whose laboratories all have 38% or more. A basecaller that the original file names is proof, also where the archive's copy, which is read for the check, has lost it. No run of the draws before changes sides.

## What the draw found

| | HAC | SUP |
|---|---:|---:|
| Studies that fit the basecaller and were not used before | 8 | 83 |
| New laboratories drawn | 3 | 14 |
| Sealed before any read was seen | 1 | 6 |
| Open | 2 | 8 |
| By rule 6 | 1 | |
| **New laboratories of use, open** | **3** | **6** |
| Usable open laboratories before | 3 | 18 |

No model was trained. The other SUP studies were large animals and plants without a usable genome, or laboratories that had been drawn before: of 1,308 runs left out for that reason, most are of Sciensano.

| New HAC laboratory | Run | Organism | Basecaller known from | Reads that fit | Errors |
|---|---|---|---|---:|---:|
| Aalborg University | ERR14251433 | *Methanocaldococcus jannaschii* | file | 99.7% | 1.1% |
| Revivicor | SRR38631073 | *Escherichia coli* | MinKNOW 25.05 | 94.3% | 0.7% |
| Heinrich Heine University | SRR39753937 | *Curvibacter* AEP2.5 | description | 92.9% | 1.1% |
| University of Leicester | SRR38285092 | *Elymus ciliaris*, chloroplast | Dorado 7.9.8 | sealed | |

The four runs of Aalborg that were asked for are all of use: ERR14251427 (99.8% of the reads fit, 1.0% errors), ERR14251415 (99.9%, 0.9%), ERR14294026 (99.0%, 1.5%) and ERR14251439 (99.1%, 1.2%). They are in `gathered.json` under `extra`, as they are no laboratories of their own. ERR14251415 is filed as *Trichormus variabilis*, but its label says PCC 7120, and that is what it is: 99.8% like GCA_000009705.1 and 85% like both genomes of *T. variabilis*.

Notes on single runs:

- Of six *Curvibacter* strains looked at, AEP2.5 (91% of the reads align, 98.0% the same) and AEP2.7 (99%, 96.8%) belong to the species of AEP1-3, GCA_002163715.1. The seventh was not looked at. AEP2.5 has 1,860 confident errors in a million letters, where other HAC runs have 70 to 210. No rule speaks against it, but look at that before it teaches.
- California State University names Dorado 7.9.8 with super accurate basecalling, but only 1% of the letters have high quality. The simple basecaller wrote them.
- The draw first held a run of MD Anderson Cancer Center (SRR40569180), as the check for contradicting kits took the sample name MB11409 for a kit of version 14. The check was mended and the run taken out unopened. The sealed runs stayed the same.
- HAC studies that name no version and stay out: USDA (PRJNA1170244, PRJNA1148104), Kyushu Medical (PRJDB42318), Sun Yat-Sen (PRJNA1424892), Nagasaki (PRJDB40029), Westerdijk (PRJNA1124242), Indonesia (PRJNA1434713). *Pythium* of USDA (PRJNA1228585) is HAC 5.0 by its file name and date, but has no genome. The benchmark of the University of Zurich (PRJEB90249) was made before version 5.0, as [its paper](https://link.springer.com/article/10.1186/s12920-025-02305-2) says.
- Oklahoma State University (*Theileria orientalis* from cattle blood): none of 1,500 reads touches the genome of the parasite. The reads are of the host.
- When the draw was made, 115 further set-ups had been read, and all but five of those whose file name tells a mode. The reading goes on. What it finds later is left for another draw.


# New training of HAC and SUP, 30 December 2026

Approved by the owner of the project: train HAC and then SUP with the new laboratories and all improvements so far. **Everything down to "Results" was written before any training.**

**One laboratory less for HAC.** The *Curvibacter* run of Düsseldorf (SRR39753937) has 1,754 confident errors in a million letters, where three others have 104 to 113. 56% of them lie in 5% of the genome (11 and 14% in the two runs whose genome is known nearly everywhere), and at no place do a fifth of the reads agree. So some reads come from a related bacterium. It neither teaches nor counts. Five clean laboratories remain: Pseudomonas (ERR17541599), INIAV (SRR36553030), Pittsburgh (SRR32484837), Aalborg (ERR14251433, with two more of its runs, ERR14251427 and ERR14251415, to teach) and Revivicor (SRR38631073).

**What is new in the training**

- the laboratories above, each with as many letters, and human cells as the other half,
- the table for repeats of two letters ([REPEATS.md](REPEATS.md)), if the corrected trainer passes there,
- quality courses that keep both ends (`whole`), for SUP, where they passed,
- *to be tested on HAC first:* the first and last run of letters of a read teach their qualities. So far they taught nothing, so the network never learned how a read begins. It is kept if the gap at the ends of reads falls by at least a third against the same training without it, and the distances do not rise by more than 0.05. The gap is that of [STAIRCASE.md](STAIRCASE.md): the mean difference from real reads in six quality numbers at both ends. One copy for each laboratory left out decides, on that laboratory. *Added before any result:* the same copies are also judged with whole courses switched on, which helped HAC by 22% alone and harmed nothing. If both pass, the one with the smaller gap is taken.

**Rule for HAC.** Three copies of each training. Every one of the five laboratories is left out once and judged by the models that never saw it. The new recipe replaces the present model if

1. over the five laboratories it is closer than the present recipe (human cells only, with the same repeat table) on average, and the 90% interval that leaves out one laboratory in turn lies below zero, and
2. the model of all five laboratories is not further from the human validation run by more than 0.3, the margin of the final tests.

If only the first holds, the user decides. If the first fails, HAC has not improved, and the user is asked whether to drop it.

**Rule for SUP.** The 6 new laboratories of use join the 13 that teach already. The eight validation runs that no model learned from judge. The new model replaces the present one if its three copies are closer on average there, with the 90% interval below zero, and not further from human reads by more than 0.1. If it is a tie, the model of more laboratories is kept, as decided on 27 December, but only if it is no further away on human reads. *Added before any SUP result:* the present recipe is judged with the table for repeats and whole courses, which it has earned already, so that only the new training makes a difference.

## Results

**Read starts, HAC.** One copy for each laboratory left out, judged on that laboratory. INIAV has too few reads of 4,000 letters for the measure at the ends, so four laboratories count there.

| | Gap at the ends | Change | Distance, five laboratories |
|---|---:|---:|---:|
| As before | 3.22 | | 2.45 |
| First and last run teach their qualities | 2.94 | -9% | -0.02 (-0.17 to +0.14) |
| Whole courses alone | 2.08 | -35% | not judged |
| **Both** | **1.59** | **-51%** | -0.05 (-0.24 to +0.15) |

The lesson fails alone and passes with whole courses (asked: a third less), so HAC and SUP are trained with both. Most of the gain comes from the whole courses. Averaged by laboratory instead of over the pooled numbers, both together bring -37% and whole courses alone -34%.

**HAC has not improved: the first condition fails, and the second as well.** Three copies each. Distance to the real run on the same genome, every laboratory judged by models that never saw it.

| Left out | Present recipe | New |
|---|---:|---:|
| Pseudomonas, ERR17541599 | 1.86 | 1.73 |
| INIAV, SRR36553030 | 2.89 | 3.00 |
| Pittsburgh, SRR32484837 | 2.16 | 2.01 |
| Aalborg, ERR14251433 | 2.20 | 1.70 |
| Revivicor, SRR38631073 | 3.48 | 3.59 |
| **Mean** | **2.52** | **2.41** |
| Human reads, all five laboratories teach | **1.33** | **1.76** |

1. -0.11, and the interval of -0.35 to +0.13 includes zero. Most of the gain is one laboratory, Aalborg. Two of five are further away.
2. Human reads are 0.43 further away, where 0.3 was allowed.

A classifier is right in 95.6% of cases instead of 96.3% on other laboratories, and in 89% instead of 83% on human reads. Lengths of two-letter repeats are close to real (gaps 0.20, 0.12, 0.14). Real HAC runs of two laboratories lie 2.72 apart, further than any model from its run on average, so one model can hardly be close to all of them. This is the second training with more laboratories that did not help, after three and now five. By the rule the user is asked whether HAC is dropped.

**SUP: the new training fails clearly.** Three copies each, eight laboratories that no model learned from.

| | Present recipe | New: 19 laboratories and lessons on read ends |
|---|---:|---:|
| Distance to the run on the same genome | 1.97 | 2.23 |
| Human reads | 1.86 | 1.99 |

The change is +0.26 (+0.13 to +0.39), further away in seven of eight laboratories, and +0.13 on human reads, where 0.1 was allowed. The present recipe stays.

**A second attempt, written after this result and before its own.** The new training changed two things at once, the laboratories and the lesson on read ends. To tell them apart, the same 19 laboratories are trained once more without that lesson, three copies, everything else alike. The same rule holds against the present recipe. As it is a second look at the same eight laboratories, a gain only counts if the 95% interval lies below zero instead of the 90% interval. There is no third attempt.

**The second attempt fails too: +0.27** (95% interval +0.10 to +0.44), human reads 2.07 for 1.86. So the lesson on read ends was not the cause.

**But both trainings had a flaw that I found only afterwards: the reads lay too thinly.** The trainer learns errors only where at least 8 reads cover a place, 3 of them from each strand. The other laboratories share half of all letters, so with 19 instead of 13 each gives fewer, and `many.mix` still spread them over 270,000 letters of genome. Share of the reads that lie on places that can teach errors:

| Training set | Human | Other laboratories, mean |
|---|---:|---:|
| SUP, present model, 13 laboratories | 83% | 84% |
| **SUP, 19 laboratories** | 83% | **60%** |
| HAC, five laboratories | 84% | 86% |

So these two results say that this training set is worse, and not that more laboratories do harm. HAC had no such flaw. No third attempt is made without the word of the owner of the project, as the rule above excludes one.

**A last attempt, allowed by the owner of the project after reading the above.** Written before it is trained. `many.mix` takes shorter stretches of genome, so that the reads of every laboratory lie about 15 deep. Before any training, the reads of the other laboratories have to lie on places that can teach errors in at least 84% on average, as in the set of the present model. No lessons on read ends, three copies, the same eight laboratories and human reads, and the 95% interval below zero, as in the second attempt. Whatever comes out, this is the end of it.

**Result: a tie, so the present recipe stays.** 90% of the reads of the other laboratories lay on places that can teach errors, 78% or more in all but one (74%).

| Training set | Three copies, same genome | Mean | Against the present recipe (95% interval) | Human reads, mean |
|---|---|---:|---:|---:|
| 13 laboratories, present recipe | 1.87, 1.92, 2.11 | 1.97 | | 1.86 |
| 19 laboratories, enough depth | 2.08, 1.93, 2.06 | 2.02 | +0.05 (-0.06 to +0.17) | 1.83 |
| 19 laboratories, too thin | 2.33, 2.16, 2.22 | 2.24 | +0.27 (+0.10 to +0.44) | 2.07 |

So the thin reads made nearly all of the loss, and more laboratories do no harm and no good here. Real reads say the same without any network: 1,500 reads mixed from the 13 laboratories lie 1.66 from the judges, and from all 19 they lie 1.68 (1 laboratory 2.86, 4 laboratories 1.99, 8 laboratories 1.81).

## Why results change so often

- **Luck in the training.** Copies that differ only in their random start spread by 0.12 for SUP (10 degrees of freedom), 0.04 for PacBio Revio and 0.03 for PacBio Sequel II. Three copies against three can therefore not show a change of SUP below about 0.22, and of PacBio below 0.06 to 0.09. One model that writes four times scores 1.87 to 1.88, so it is the training and not the measurement.
- **The intervals above are too narrow.** They cover the choice of laboratories and not the luck in the training. With both, the loss of the thin set is +0.27 ± 0.25. Smaller changes of SUP that were reported in this file were within luck.
- **The best of three copies looks better than it is**, by about 0.10 for SUP. The figure to quote for a recipe is the mean of its copies.
- **Where the distance comes from:** mostly from qualities (1.74 to 2.03 by them alone, 1.35 to 1.41 by errors alone). Over 18 copies the distance goes with how much quality jumps from one letter to the next, more than in real reads of the same mean and spread: correlation 0.88, and 0.85 among copies of one training set. Without this one number about half of the difference between copies and of the loss of the thin set is gone.
- **A team of three copies**, each read from one of them, is a little closer than the mean of the copies in all four cases: SUP by 0.04, SUP thin by 0.03, Revio by 0.02, Sequel II by 0.05.
