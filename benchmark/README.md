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
| `repeats.py`, `traps.py` | Tables of single models: repeats of two letters, places that catch many reads, molecules read twice |
| `character.py`, `label.py` | Write into a model how its training runs differ, and where it comes from |
| `freeze.py`, `provenance.py` | Fix all methods before a final test, and use a saved result only while its inputs are the same |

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
| [STATUS](reports/STATUS.md) | Notes of the development until 29 December 2026 |

## Checking the classifier

`realism.tell` groups rows by contig once, then applies the overlap limits in the original row order. For the AUC interval, all 200 bootstrap draws share one ranking of the scores. Each draw only changes the weights of the blocks. Tied scores still count half.

Run `PYTHONPATH=benchmark python benchmark/tests/test_realism.py` from the project root. To time a change, compare the complete result of `tell` on identical inputs and seeds before comparing times. This measures the classifier and its interval separately from simulation and feature extraction.

## What is gone

The scripts of finished experiments were taken out on 31 December 2026: the first final test, comparisons with other simulators, variant callers, structural variants and speed. Some reports still name them. `git checkout c25b4d7 -- benchmark research pixi.toml pixi.lock` brings them back.
