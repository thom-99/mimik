# Faster, smaller, and safe against mistaken results

An audit of nine proposals of 30 December 2026. Everything was measured first. No sealed run was opened, and no file was deleted.

## Where the time goes

| Work | Measured |
|---|---|
| Judging PacBio Sequel II for the test of organisms, 154 sets, first time | 32 minutes |
| The same comparisons again, reads kept | 36 seconds: features 1.2, classifiers 34.9 |
| One set of long reads: written and mapped / features / classifier | 20 s / 3.9 s / 0.7 s |
| One set of short reads | 2.3 s / 6.4 s / 1.3 s |
| Scanning for GC while long reads are placed, one thread, 40 Mb | 0.18 to 0.26 s of 28 to 42 s, **0.4 to 0.9%** |

So reads are what costs, not features or classifiers.

## Verdict on every proposal

| | Proposal | Verdict |
|---|---|---|
| 4 | Notes of completion | **Built.** The fault was real: a name was enough for a result to be used again, whatever model or seed had made it, and a mapping that was cut off passed as finished |
| 2 | Identity of kept features | **Built.** Genome, mask and pairing now count. Reading genome and mask only when needed was left out, as it takes 14 ms |
| 3 | Remember comparisons | **Built**, as it took few lines. A repeat no longer trains classifiers, so it should take a few seconds instead of 36 (single set: 0.07 to 0.13 s instead of 0.6 to 1.1). A first benchmark gains nothing |
| 5 | Packed alignments | **Built** for new sets, at the fastest level. They take 20% (Illumina), 38% (PacBio) and 37% (nanopore) of the text. The usual level saves only 8% more in twice the time. Old sets stay as they are and can still be read |
| 6 | What to keep | **Half.** `storage.py` tells what takes room, and never deletes. The three modes were not built: packing brings most of the gain |
| 1 | Index for GC | **Rejected.** It could save 1% of the time at most |
| 7 | Shared memory | **Rejected.** A set is 0.3 to 3.5 MB, handing it over takes milliseconds. Classifiers already use one thread each, so they do not crowd the processor |
| 8 | Profile of the simulator | **Open.** Linux does not let this account use its profiler |
| 9 | Regular test of speed | **Half.** The tests that interrupt and damage work are there. Workloads of repeat-rich, large and broken genomes are not, and measuring them needs an idle computer |

## Were former results affected?

No sign of it. All 1,644 alignments in `data/many` end in a full line, none is older than its genome, and no features are older than genome or mask. Where a name tells the model (Sequel II and NovaSeq 6000 in the test of organisms), no alignment is older than that model, and all Sequel II sets hold all their reads. For other names the model cannot be told any more. The final tests had the checksums of model and program in the name.

## How it works now

- `provenance.make` has a folder filled beside its place. It takes its name when it is finished, together with `done.json`: checksums of model, program, genome and alignment, all arguments with the seed, version of the mapper, reads written and mapped. Before it is used again, inputs and the checksum of the alignment have to fit.
- If anything differs, the old folder is set aside under a name with the time, and only once the new one is finished.
- Two processes never make the same folder. The second one waits and finds it done.
- Simulated sets without a note are made again when they are asked for, as nobody can tell their model. Real reads without a note are used as they are, since they were checked.
- Changing `realism.py` makes all kept features outdated, as before. They are made again when needed, 4 to 6 seconds each.

**Same numbers as before:** on a PacBio Sequel II and an Illumina NovaSeq X run, old and new code gave the same feature matrices and the same distances to the last bit. The simulator was not changed.

This covers `many.py`, `organisms.py`, `contexts.py` and `persistence.py`. The older parts (`anatomy.py`, `development.py`, `calling.py`, `haploid.py`) are as they were; `anatomy.py` had a check of its own. Training folders are not covered either.

`test_robust.py` kills a process at work, cuts an alignment, damages kept features, changes seed, model and mask under the same name, and asks for one result six times at once.
