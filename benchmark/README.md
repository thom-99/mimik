# Test bench

Python scripts that find real sequencing runs, prepare the training data and measure how real Mimik's reads are. The program in `src/` does not need them. Run everything from the project root, after `pixi shell`. Data lands in `data/`, which Git ignores.

```sh
pixi run --locked test                                    # all tests of these scripts
python benchmark/many.py rehearse MODEL                   # how real are the reads of a model? On validation runs
python benchmark/many.py show                             # results of the last sealed test
```

## Scripts

Each one explains its commands at the top of the file.

| Script | What it does |
|---|---|
| `gather.py` | Draws public runs at random, seals some for the final test, fetches and checks the others |
| `catalogue.py`, `alleles.py` | What the reads of a run tell: damage, wrong strain, a second strain, several copies of the genome |
| `many.py` | Training data from many runs, and the test: is a simulated run as close to a real one as another real run is? |
| `realism.py` | What the classifier sees of a read, and how well it tells two sets apart |
| `organisms.py` | Does learning from many kinds of organisms help on one that the model never saw? |
| `contexts.py`, `persistence.py` | Where in the genome, and along a molecule, reads go wrong |
| `repeats.py`, `copies.py` | Tables of single models: repeats of two letters, molecules read twice |
| `character.py`, `label.py` | Write into a model how its training runs differ, and where it comes from |
| `rna.py` | Learns from public RNA-Seq runs how a library is made, and tests `mimik rna` on others |
| `bacteria.py` | The same for bacteria, where neighbouring genes share an RNA |
| `calling.py`, `behaviour.py` | Do variant callers make the same mistakes on simulated as on real reads? |
| `speed.py` | Time, memory and disk of Mimik, ART and CycSim on the same work |
| `measure.py` | Runs a program, notes what it costs, and checks that it wrote the amount asked for |
| `freeze.py`, `provenance.py` | Fix all methods before a final test, and use a saved result only while its inputs are the same |

## Variant callers and speed

```sh
pixi install --locked -e calling -e competitors           # once: Clair3, bcftools, RTG Tools and CycSim
python benchmark/calling.py novaseq-6000 data/models/novaseq-6000.mimik
python benchmark/behaviour.py novaseq-6000-HG003          # verdict on the calls that were saved
python benchmark/speed.py novaseq-6000 quick              # without quick for the full test. Close other programs first
```

Both need GNU time and data that Git does not hold. [calling.json](records/calling.json) names the reads and variants of HG003, for `novaseq-6000` and `sequel2-hifi-20kb`. The references in `data/panel` and the ART and CycSim profiles were made by `windows.py` and `regions.py`, which are at commit `c25b4d7`.

## Rules

- **Sealed runs stay closed** until a final test. `many.py final` opens them once, and only after `freeze.py write`.
- The rule for passing is written down before any result.
- A run is refused for faults, never for its accuracy. [gathered.json](records/gathered.json) keeps every run with the reasons.
- HG002 and HG004 never teach a model. Every use of them is logged in [hg002.tsv](records/hg002.tsv) and [lab.tsv](records/lab.tsv).

## Reports

| Report | Question |
|---|---|
| [FINAL-2](reports/FINAL-2.md), [FINAL](reports/FINAL.md) | How real are the reads? The two sealed tests, with their rules in [PROTOCOL](reports/PROTOCOL.md) and [PROTOCOL-1](reports/PROTOCOL-1.md) |
| [AUDIT](reports/AUDIT.md) | Which runs taught the models, and which were refused? |
| [FINDING-DATA](reports/FINDING-DATA.md) | Where to look for more runs. Read this first if you want to add some |
| [NANOPORE](reports/NANOPORE.md) | Do more laboratories make a better nanopore model? |
| [ORGANISMS](reports/ORGANISMS.md) | Does one model fit all organisms? |
| [ALLELES](reports/ALLELES.md) | Variation of the organism, or errors of the machine? |
| [REGIONS](reports/REGIONS.md), [REPEATS](reports/REPEATS.md), [TRAPS](reports/TRAPS.md) | Where in the genome are reads wrong, and what was done about it? |
| [STAIRCASE](reports/STAIRCASE.md), [PERSISTENCE](reports/PERSISTENCE.md) | How do quality and errors change along a long read? |
| [RNA](reports/RNA.md) | Are RNA-Seq reads as close to a real run as another real run is? |
| [STATUS](reports/STATUS.md) | Notes of the development until 29 December 2026 |

## Checking the classifier

`realism.tell` groups rows by contig once, then applies the overlap limits in the original row order. For the AUC interval, all 200 bootstrap draws share one ranking of the scores. Each draw only changes the weights of the blocks. Tied scores still count half.

Run `PYTHONPATH=benchmark python benchmark/tests/test_realism.py` from the project root. To time a change, compare the complete result of `tell` on identical inputs and seeds before comparing times. This measures the classifier and its interval separately from simulation and feature extraction.

## What is gone

The scripts of finished experiments were taken out on 31 December 2026: the first final test, other comparisons with simulators, and structural variants. Some reports still name them. They are all at commit `c25b4d7`: `git show c25b4d7:benchmark/windows.py` shows one, `git worktree add ../mimik-before c25b4d7` puts the whole project of that day into a folder of its own.
