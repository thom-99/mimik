# Details

Everything that is too long for the [README](../README.md): how real the reads are, the finer points of each option, and where the project stands.

- [How real are the reads?](#how-real-are-the-reads)
- [An average run, or a run of its own](#an-average-run-or-a-run-of-its-own)
- [Simulating reads](#simulating-reads)
- [Simulating RNA-Seq reads](#simulating-rna-seq-reads)
- [Training on your own reads](#training-on-your-own-reads)
- [Models](#models)
- [Memory, messages and exit codes](#memory-messages-and-exit-codes)
- [Where the project stands](#where-the-project-stands)
- [Ideas to test next](#ideas-to-test-next)

## How real are the reads?

Mimik was tested twice on sealed runs that nobody had looked at. A classifier learned to tell two real runs apart, and then had to do the same with a simulated run. The question is whether Mimik's reads lie further from a real run than another real run does.

**Eight of the ten models passed: their reads are as close to a real run as another real run is. Only `nextseq-2000-q40` is still the very version that was tested.** The numbers are distances to a real run, smaller is better. [FINAL-2.md](../benchmark/reports/FINAL-2.md) has every number, good and bad.

| Model | Between two real runs | Mimik | Verdict |
|---|---:|---:|---|
| `novaseq-6000` | | | as close, in the [first test](../benchmark/reports/FINAL.md), by another measure |
| `miseq` | 4.31 | 3.12 | as close |
| `nextseq-2000` | 0.96 | 0.74 | as close |
| `nextseq-2000-q40` | 0.88 | 0.65 | as close |
| `novaseq-x` | 1.06 | 0.74 | as close |
| `novaseq-x-q9` | 0.96 | 0.71 | as close |
| `revio-hifi` | 1.56 | 1.35 | as close |
| `sequel2-hifi` | 1.97 | 2.01 | as close |
| `ont-r10-sup`, the model before the present one | 1.48 | 2.06 | none, only three runs could be used. The weakest of these |
| `sequel2-hifi-20kb` | | | none, too few runs |

- **Nine models were replaced after the test** and not tested on sealed runs since: the four long-read models, `miseq`, and `novaseq-x`, `novaseq-x-q9`, `nextseq-2000` and `novaseq-6000`. The last two of these write some molecules twice ([TRAPS.md](../benchmark/reports/TRAPS.md)). In development each came closer to real reads than the one before, `miseq` and `ont-r10-sup` by little. `ont-r10-sup` learned from 13 laboratories instead of 4. [STAIRCASE.md](../benchmark/reports/STAIRCASE.md), [REPEATS.md](../benchmark/reports/REPEATS.md), [NANOPORE.md](../benchmark/reports/NANOPORE.md) and [ORGANISMS.md](../benchmark/reports/ORGANISMS.md) have the numbers.
- **Nanopore HAC is no longer offered.** A classifier recognised its reads 96% of the time on other laboratories (50% would be guessing), and training twice with more laboratories did not help: real HAC runs of two laboratories differ more than those of most platforms, and only five laboratories with usable public runs were found. [NANOPORE.md](../benchmark/reports/NANOPORE.md) has the numbers. You can still train on your own HAC reads.
- **HiSeq 2500 is no longer offered.** Its model passed as well (2.61, two real runs 3.74), but few laboratories still use the machine. The reports keep its results. You can still train on your own HiSeq reads.
- **Runs of a platform differ a lot**, most of all on MiSeq. A model of many laboratories writes their average, which lies closer to most runs than they do to each other. It is not a copy of any one of them. For that, train on the run.
- **All sealed runs were microbes.** On human reads some new models are further away than the former ones: Sequel II (about 2.1 instead of 0.75) and nanopore SUP (1.85 instead of 1.54). For human Sequel II libraries of 15 to 20 kb use `sequel2-hifi-20kb`.
- **`nextseq-2000-q40` and `novaseq-x-q9`** are for runs whose machines write other quality values than those of `nextseq-2000` and `novaseq-x`.
- **Before you judge a variant caller with these reads:** NovaSeq 6000 reads were too easy for bcftools, and Sequel II reads gave twice as many false indels as real ones.

The [first test](../benchmark/reports/FINAL.md) also compared Mimik with other simulators.

## An average run, or a run of its own

Real sequencing runs differ, and `mimik dna` offers two ways to deal with that:

- **By default every simulation is the average of the runs that the model learned from.** Another seed gives other reads of the same typical run. Use this for a single dataset, for teaching and for comparing tools.
- **`--vary-run` makes every seed a sequencing run of its own.** Its share of good and poor reads, its errors, its fragments or read lengths and how coverage follows GC are drawn together, so a run of poor quality also has more errors, as in the training runs. Use it when you simulate many datasets and their variation matters, such as when you ask how much a result changes from run to run.

How much do simulated runs differ from each other? 100% is as much as two real runs do. Every run lies on another genome, which adds a little to both columns. Measured on the genomes of up to eight runs that the models had not learned from:

| Model | Default | `--vary-run` |
|---|---:|---:|
| `miseq` | 21% | 48% |
| `nextseq-2000` | 8% | 69% |
| `nextseq-2000-q40` | 6% | 69% |
| `novaseq-x` | 5% | 177% |
| `novaseq-x-q9` | 15% | 116% |
| `revio-hifi` | 40% | 119% |
| `sequel2-hifi` | 72% | 129% |
| `ont-r10-sup` | 6% | 82% |

**The option is not closer to a given real run.** On all nine models tested, HiSeq 2500 among them, the average was closer (NovaSeq X 0.61 against 1.08, MiSeq 2.80 against 3.01), so for a single dataset the average is the better choice. The final test of 28 December said the same of NovaSeq 6000 and MiSeq. On NovaSeq X the option makes runs differ more than real ones do, on MiSeq less. Inside a single dataset, relationships such as that between read quality and errors were less realistic with it on seven of eight platforms, measured on the former models.

The option needs a model that knows at least four comparable runs. A model that you train on one run has too few. Mimik then stops and says so. `mimik models --info` tells which models can do it.

## Simulating reads

The name of each read tells where in the genome it comes from, here bases 93,972 to 94,122 of `chr1`, read backwards:

```
@read_1 hap=1 ref=chr1:93972-94122 strand=-
```

`--ends single` writes single-end Illumina reads into one file. With the same seed, they are exactly the first reads (R1) of a paired simulation of twice the coverage. Training still needs paired reads, because Mimik learns the length of the fragments from both ends.

`--read-length` writes shorter Illumina reads, any length up to the longest that the model learned. A shorter read is the beginning of the longest one.

`--copies 0.1` makes a tenth of the Illumina read pairs copies of the pair before them, as real machines read some molecules twice. The name of such a read ends with `copy=` and the name of the first one. Real NovaSeq and NextSeq runs have 0.08 to 0.16 in the median, and 0.006 to 0.45 in single runs. By default only `nextseq-2000` and `novaseq-6000` write copies (0.16 each). Use `--copies 0` for none.

Depth and sampling count the same bases: known ones in stretches that hold the shortest usable read. That is the read length for Illumina, and for long reads the shortest read of the model or 1,000 bases, whichever is less. Every such stretch gets the depth asked for, also in references of many short pieces. Only the ends of a piece stay a little thinner. Letters other than A, C, G and T count as unknown and end a stretch. Mimik says how many sequences and bases it leaves out, and warns from 1% on. It writes at least one read, and warns when the depth differs from the one asked for by more than 5%.

The same seed gives the same files at any number of threads.

Models trained from 27 December 2026 on also write what happens rarely, as often as the training reads showed it: errors of the molecule that both Illumina mates share, reads of two molecules joined by accident, adapters left at the ends of long reads, long insertions of short repeats and long deletions. Long reads cover regions of high GC less often, as they do in the training reads. None of it comes from the genome, so a variant caller should not report it. A read in two parts, joined or folded back, lists both origins in the order in which they were read: `ref=chr1:101-900,chr7:51-450 strand=+,-`. Variants that all reads of the training sample share are left out.

## Simulating RNA-Seq reads

`mimik rna` draws fragments from transcripts and reads them with an Illumina model. The machine model is the same as for DNA. What the preparation of an RNA library does to the fragments comes from a library that is built into Mimik.

**How real are they?** The last test took 12 public runs of human and mouse RNA that nobody had looked at before. The question was whether the reads of Mimik lie closer to a run than another real run does, in at least 8 of the 12.

| What was compared | Mimik closer in | |
|---|---:|---|
| Letters at the start of the reads | 12 of 12 | passed |
| GC content of the fragments | 11 of 12 | passed |
| Place along the transcript | 8 of 12 | passed, but only just |
| How many transcripts have uneven halves | 8 of 12 | passed, but only just |
| Fragment length | 7 of 12 | **failed by one run** |
| How evenly a transcript is covered | 6 of 12 | **failed by two runs** |

In the two that failed, Mimik is about as far from a run as another real run is. The average library cannot be close to every laboratory. If you know the fragment length of yours, tell Mimik, see below. The [report](../benchmark/reports/RNA.md) has every number, also those of the two rounds before.

**Against other simulators.** On the 12 runs of the round before, of which RSEM could do 11, Mimik imitates the letters at read starts best, and its reads themselves are much more real than those of RSEM: a classifier is right 81% of the time on Mimik's and 99% on RSEM's (50% would be guessing), and it tells two real runs of the same machine apart 86% of the time. Polyester writes no qualities. Both come closer to the fragment lengths of a run, as Polyester was given them and RSEM had learned from the run. Salmon finds the expression of transcripts and genes best in RSEM's reads. For genes it does slightly worse on Mimik's reads than on Polyester's. The [report](../benchmark/reports/RNA.md#other-simulators) has all numbers.

**Which transcripts, and how many reads.** The table gives the TPM of each transcript, so its share of the RNA molecules. A long transcript breaks into more fragments than a short one and gets more reads, as in a real run. For transcripts that are hardly longer than a usual fragment, Salmon and Kallisto count this in another way than RSEM, and expect more reads for the same TPM: 3.5 times as many at 200 bases with the average library. Mimik follows the tool that made the table, and Salmon for tables of your own. Transcripts that the table does not name get none. If the table names one that is expressed but missing from the FASTA or GTF, Mimik stops, because table and sequences then belong to different versions. The GTF files of Ensembl keep the version of a transcript apart, and tables with `ENST00000361624.2` fit them too. Mimik takes one table for each run. For two conditions or several replicates, give it one table each.

**Two ways in.** With `--transcriptome`, reads come from the sequences in the FASTA, and their names tell the transcript, the place in it and the direction:

```
@read_1 tx=ENST00000421017.6:735-885 strand=-
```

With `--reference` and `--annotation`, Mimik joins the exons itself, and the names tell the place in the genome as well. A read across a splice site has several parts there:

```
@read_1 tx=ENST00000421017.6:735-885 strand=- genomic=chr15:60351753-60351819,60352383-60352466 gstrand=+
```

Places count from 1, and both ends belong to the read, as in GTF files. Both ways write the same reads if FASTA and GTF list the same transcripts in the same order. Those of GENCODE do not, so there the reads differ, but not their properties.

**The table of true counts.** `sample.counts.tsv` has one line for each transcript: its length, its TPM, and the number of pairs written from it. With `--annotation` it also names the gene.

**Bacteria.** Their genes often share one RNA with their neighbours, an operon, and annotations tell where genes are but not which of them share. With `--bacteria`, Mimik joins neighbours on the same strand as often as in 12 public runs: 92% if they lie up to 15 bases apart, 55% at 60 to 100, 27% at 150 to 500, and none beyond. The names of the genes decide, so the same genome always gets the same operons. Genes that share an RNA may still have different TPM. Then part of the RNA carries only some of them, and each gene keeps the TPM of your table. Every RNA also begins a little before its first gene and ends a little behind the last, by 50 and 70 bases on average. A read on a shared RNA names its first and last gene:

```
@read_6 tx=thrA..thrC:1445-1549 strand=- genomic=chr:1781-1885 gstrand=-
```

The annotation needs one line for each gene, with its `gene_id` or `locus_tag`, as GTF or GFF3. The table of expression names the same genes, and its first column may also be called `gene_id`. The table of true counts tells how many pairs touch each gene, so a pair on two genes counts for both, and the counts add up to a little more than the pairs. The library is one of its own, learned from 24 public runs, each of another species and laboratory. On 12 further runs, Mimik came closer than another real run in six of seven measures. The one it failed asks how many genes have two halves that differ by more than a factor of 2. Mimik gets the typical run about right (21%, and 18% in real runs), but laboratories go from 8 to 51%, and it does not imitate that. The [report](../benchmark/reports/RNA-BACTERIA.md) has every number, also those of a first round that failed two measures. Reads from the other strand of genes, from between them and from RNA that is not in the annotation do not occur, though in real runs they are about an eighth.

**RNA that starts late or ends early.** In real runs, one transcript in five or six has two halves whose numbers of fragments differ by more than a factor of 2. Mostly there is a step: the RNA of this sample starts later or ends earlier than the annotation says, and few molecules reach the annotated end. Mimik gives each transcript from 600 bases on the step, or none, of a real one of similar length. Its letters decide which, so it is the same in every simulation, as the same transcripts are affected in different laboratories. A step moves fragments within a transcript and does not change how many it gets.

**The library.** Fragment lengths, the letters at the ends of fragments, the GC content, the place along the transcript and the unevenness that remains were learned from 28 public runs of human and mouse RNA, one per study. Most of their libraries were primed with short random pieces of DNA, which prefer some letters, so the first bases of the reads are not evenly mixed. They also stick where they do not quite fit, which leaves wrong letters in the first six bases of a read (at the very first base in about 4% of fragments at the 3' end, and 0.6% at the other). By default you get the average library. With `--vary-run`, each seed takes the library of one of these runs, together with a sequencing run of its own.

**Fragment length.** It differs a lot between laboratories: in the 12 test runs the mean went from 124 to 293 bases, and the average library has about 250. To imitate one run, give its mean with `--fragment-length 180`. All lengths are then stretched or shrunk alike. Told only this number, Mimik came closer to the fragment lengths of all 12 runs than another real run did, at a quarter of its usual distance (0.06 instead of 0.26). For paired runs Salmon writes it into `aux_info/meta_info.json` (`frag_length_mean`), and Kallisto tells it on the screen (`estimated average fragment length`).

**What it does not do.** All reads come from the transcripts you give. Real runs also hold reads of introns, of ribosomal RNA, of genes nobody annotated and of poly-A tails. Mimik writes none of them. Transcripts below 300 bases get somewhat too few reads (0.5 to 0.7 times as many as in real runs, over 12 runs), as the average library has few fragments that short. With the mean fragment length of the run it is 0.7 to 1.3 times. There is no RNA mode for long reads, single cells or UMIs, and `mimik train` does not learn from RNA.

**Time and memory.** A million pairs of 151 bases took 32 seconds with 6 threads of a laptop, and 129 seconds with one. The same number of DNA pairs took 27 seconds with 6. Mimik needed 0.6 GB with the transcripts of GENCODE, and 3.5 GB with the human genome and its GTF.

## Training on your own reads

To imitate one run of your own, train on its reads. In the final test, 6 to 22 Mb of reads were enough to come clearly closer to the run than the models that then came with Mimik on NovaSeq 6000, NovaSeq X and MiSeq. On HiSeq 2500, nanopore and Revio there was little or no difference. On Sequel II, 6 to 9 Mb were too few, and the model that comes with Mimik was closer. Training needs a region covered 8x or more.

Sort the BAM by coordinate for training. It then needs about 1.2 bytes per reference base and up to 0.6 GB (Illumina) or 3.1 GB (long reads) for the reads it learns from, so about 4 and 7 GB for a human genome. Unsorted BAMs take 8 to 16 bytes more for every base near a read. Mimik stops with a message when the memory does not suffice.

Every training starts from the same random numbers, so the same reads give the same model. `--seed 2` gives another one. For short reads they are equally good. For long reads chance matters: models of three seeds differed by up to 7% in how well they foresaw an unseen run, and the worst one also wrote less realistic reads. The long-read models here are the best of three by that measure, but for `ont-r10-sup`, where it did not tell a good model from a bad one, and `mimik models --info` tells the seed. `--budget 2` lets the network learn from twice as many places, which takes twice as long. The summary and `mimik models --info` tell what the network saw.

`--start data/models/revio-hifi.mimik` lets a training begin with what a ready-made model knows, instead of from nothing. The model has to be of the same platform and know the quality values of your reads, or Mimik says why not. It was tested on 19 runs that the ready-made models had not learned from, judged on reads left out of the training. The numbers are average distances to the run, smaller is better:

| Reads to learn from | Runs | Ready-made model, not trained | Trained from nothing | Trained with `--start` | `--start` better in |
|---|---:|---:|---:|---:|---:|
| Illumina, about 2 Mb | 10 | 1.14 | 0.84 | 0.39 | 10 of 10 |
| Illumina, 12,000 pairs | 12 | 1.25 | 0.34 | 0.29 | 11 of 12 |
| Illumina, 120,000 pairs | 12 | 1.25 | 0.29 | 0.26 | 8 of 12 |
| Long reads, 3 to 7 Mb of one region | 6 | 1.54 | 1.36 | 0.97 | 6 of 6 |
| Long reads, all at hand, up to 80 Mb | 7 | 1.60 | 0.84 | 0.76 | 4 of 7 |

So use it when you have few reads. With many it hardly matters. In one of the nanopore runs with 8 Mb spread thinly over the whole genome, any training made things worse than the ready-made model, with `--start` most of all. NovaSeq 6000 and Sequel II of 20 kb were not tested, as every run at hand had served for their models.

## Models

`mimik models` lists the models at hand, and `mimik models --info novaseq-6000` tells where one comes from: instrument, chemistry, basecaller, read lengths, origin and licence of the reads, and known limits. `--info` also takes the path of a `.mimik` file. What nobody recorded is shown as such. Mimik looks into the folders named in `MIMIK_MODELS`, into `models` beside the program and into `data/models` of this project.

`mimik train` fills in what the read groups of the BAM tell. `python benchmark/label.py` adds the entries of `benchmark/records/models.json` to the models of this project, and `python benchmark/character.py store PROFILE MODEL` the characteristics of its training runs, which `--vary-run` needs.

## Memory, messages and exit codes

- `--memory 12G` sets the most that `dna` and `train` may use. The default is what the system and its control groups leave free. A simulation needs the reference (one byte per base) and about 2 to 15 MB per thread. With less, fewer threads work. Reads never depend on it. More memory does not make Mimik faster.
- Everything Mimik says goes to standard error, except for `mimik models`. The progress line appears on terminals only. `--quiet` leaves warnings and errors.
- Mimik ends with 0 when all went well, with 2 when the command line is wrong and with 1 for any other failure. No unfinished output stays behind.

## Where the project stands

State: 1 January 2027. Results named here are from development and not from a sealed test.

**Done**

- **Varied genomes.** Most models had learned from bacteria or from human cells only. Learning from fungi, archaea and others as well makes reads of organisms that the model never saw a little more real on PacBio Sequel II (a classifier recognises them 87.2% of the time instead of 88.6%, 50% would be guessing), hardly on MiSeq (98.6% instead of 98.7%) and not on NovaSeq 6000. `sequel2-hifi` and `miseq` now learn from them. For NovaSeq X and NextSeq 2000 there are too few public runs to tell. [ORGANISMS.md](../benchmark/reports/ORGANISMS.md) has the numbers.
- **Repeats of two letters, such as CACACACA.** Mimik got their length wrong far too seldom. A table of how often a repeat gains or loses whole units closes most of the gap in all four long-read models. Models that you train yourself do not have this table yet.
- **PacBio models** follow the quality along a read better, and `sequel2-hifi` has learned from varied genomes.
- **Nanopore SUP** has the table too, and its reads begin more like real ones. Six more laboratories were tried three times and gave no better model, so it still learns from 13. The [report](../benchmark/reports/NANOPORE.md) also tells why results of SUP vary so much from one training to the next.
- **Molecules that are read twice on Illumina.** In real runs many are. `novaseq-6000` and `nextseq-2000` now write such copies, and `--copies` turns them on or off for any Illumina model. [TRAPS.md](../benchmark/reports/TRAPS.md) has the numbers.
- **Errors at the same place on Illumina were built in and taken out again.** In real reads a few places catch many reads. Versions 0.2.0 to 0.2.2 imitated this in four models. In human reads of `novaseq-6000` it made Clair3 call 268 wrong letters, where real reads give 119 and Mimik without such places 88. Other callers gained from it (GATK: 43 with, 6 without, 134 in real reads). A repair helped only in part, so version 0.2.3 does without, and Illumina errors gather less at single places than in real reads. [DEPTH.md](../benchmark/reports/DEPTH.md) has the numbers.
- **Nanopore HAC** did not get better with more data and is no longer offered.
- **RNA-Seq for Illumina** is new: `mimik rna`, with libraries learned from 28 public runs. On 12 other runs it passed four of six measures. Bacteria have a library and shared RNAs of their own (`--bacteria`), and passed six of seven. [RNA.md](../benchmark/reports/RNA.md) and [RNA-BACTERIA.md](../benchmark/reports/RNA-BACTERIA.md) have the numbers.

All models but `nextseq-2000-q40` are newer than the sealed final test, so its results are those of the models before them.

**Next**

1. PacBio molecules that make more errors than their quality tells, from one end to the other.
2. A test with variant callers, a third sealed test and a full speed test.
3. Single-end reads (`--ends single`) against real single-end runs. So far they are only known to equal the first reads of simulated pairs.

**Known weak points:** human reads of models that learned from microbes, Illumina errors that gather too little at single places, so that most variant callers make fewer wrong calls than with real reads, and Illumina reads that are more evenly spread over the genome than those of unusually uneven runs. In RNA-Seq, a library of usual fragment length and evenness, while laboratories differ a lot in both, somewhat too few reads of transcripts below 300 bases, and no extra letters as some kits add them.

## Ideas to test next

None of this is built or proven. Each idea is kept only if it passes a rule that is written down before the test.

- **Steadier training, first for nanopore SUP.** Copies of a model that are trained on the same data, and differ only in their random start, should be equally good. For PacBio they nearly are. For nanopore SUP their distances from real reads spread by 0.12 (0.03 to 0.04 for PacBio), so with three copies on each side a change below about 0.2 cannot be told from luck. The training now keeps the network as it is after its last step.
  - *To test:* keep the average of the network over many of the last steps.
  - *Expected gain:* small. A classifier may recognise SUP reads about 91% of the time instead of 92% (50% would be guessing). The main benefit is that later improvements can be told from luck.
  - *Known so far:* letting each read come from one of three copies made reads slightly more real in all four comparisons, by 0.02 to 0.05.
- **Qualities of nanopore SUP that jump less.** In nearly all copies the quality changes too much from one letter to the next, and the copies that do so most are the least real (correlation 0.88 over 18 copies). Whether this is the cause is not known.
- **More nanopore data, not only more laboratories.** With real reads in place of a model, 19 laboratories represent others no better than 13. Whether a larger total amount of data helps has not been tested.
- **Runs that were refused but might be rescued.** Of 577 runs that were checked, 275 were refused, none of them for its number of errors. For up to 76 the reason can be debated: the machine failed in a few cycles (38), which could be left out while the rest of the run is kept; there were too few reads or the genome was too large (23); or most reads ran into the adapter (15).
- **Runs that now only judge.** Up to eight good runs of each model are held back to judge it. They could teach as well once a recipe is settled.
- **Matching one laboratory.** Real nanopore laboratories differ from each other about as much as Mimik's reads differ from them, so no general model can match them all. `mimik train --start` already learns from a user's own reads and helps most when these are few (see [above](#training-on-your-own-reads)). *To test:* the same for the present nanopore SUP recipe, with three copies, as luck in the training weighs most there.
