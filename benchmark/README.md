# Reproduce the development benchmark

The [status and analysis contract](STATUS.md) records the acceptance audit and limitations. The [manifest](datasets.json) lists inputs grouped by partition. The simulator and trainer live in `src/`. [STATUS.md](STATUS.md) says how they perform.

## Test the tool

```bash
pixi run --locked regions PROFILE              # training and validation runs, HG005 or HG003
pixi run --locked pools PROFILE                # the same for platforms in pools.json: one run and several, one held out
pixi run --locked pools PROFILE keep           # makes the several-run set the training set
pixi run --locked regions panel=PROFILE        # scorecard on those runs, for development
pixi run --locked windows PROFILE              # HG002 test panel with trained competitors
pixi run --locked haploid PROFILE              # E. coli or yeast runs from other labs
pixi run --locked hg002 PANEL MODEL NOTE       # two seeds of Mimik beside them, logged
```

How real single reads are, and how much runs differ, is measured on development runs. [STUDY.md](STUDY.md) holds the results. Run these from the project root, after `pixi shell`:

```bash
python benchmark/anatomy.py real PROFILE                 # all real runs, cut to one amount and mapped alike
python benchmark/anatomy.py simulate PROFILE LABEL MODEL SEED ...
python benchmark/portrait.py ties|tails|spread|plots PROFILE LABEL   # relationships, extreme reads, differences between runs, figures
python benchmark/character.py draw PROFILE MODEL LABEL COUNT         # every simulation is a run of its own
python benchmark/character.py loo|judge PROFILE [LABEL ...]          # does it foresee runs left out, and unseen ones?
python benchmark/stability.py PROFILE                    # what other data, another training seed and another simulation seed change
python benchmark/stability.py change PROFILE OLD NEW     # was a change more than luck?
python benchmark/study.py OLD NEW [CHARACTER]            # writes STUDY.md and a page with figures for every profile
```

The final test ran on 28 December 2026. Its results are in [FINAL.md](FINAL.md). It has its own [protocol](PROTOCOL-1.md), with every number in [protocol.json](protocol.json) and every run in [manifest.json](manifest.json):

```bash
pixi run --locked catalogue                    # check all runs and their parts, show the coverage of each platform
pixi run --locked final rehearse               # every step of panels A to D on training and development data
pixi run --locked final final                  # the test itself, once, after the freeze. Goes on where it was interrupted
pixi run --locked final table                  # the results of all tools beside each other
pixi run --locked drawn rehearse PROFILE       # only the panels of one platform, from runs that are not sealed
pixi run --locked realism PANEL [TOOL ...]     # A: classifier, with controls
pixi run --locked realism summary PANEL ...    # A: verdict over the panels of all genomes
pixi run --locked custom PROFILE [MODEL]       # B: mimik train on one run, against the distributed model
pixi run --locked fidelity TOOL PANEL ...      # C: equivalent, outside or inconclusive for each measure
pixi run --locked behaviour FOLDER ...         # D: variant calling, folders of data/calling
pixi run --locked speed PROFILE [quick]        # E: time, memory and disk. Close other programs first
pixi run --locked saturation plan PROFILE      # would more runs, reads, training or size help? Then run and report
pixi run --locked frozen                       # are the methods frozen, and what changed since
```

**Looking for more sequencing runs?** Read [FINDING-DATA.md](FINDING-DATA.md) first: what must be known about a run, why most lack it, where to search, what is sealed, and the 369 nanopore studies already known.

Nine models are newer than that test. [AUDIT.md](AUDIT.md) tells which runs they learned from and which were refused. A second test on new sealed runs, listed in [gathered.json](gathered.json), ran on 29 December 2026 by its own [protocol](PROTOCOL.md). Its results are in [FINAL-2.md](FINAL-2.md):

```bash
python benchmark/many.py rehearse MODEL        # the whole test on validation runs
python benchmark/many.py final MODEL           # the test itself, once, after the freeze. Opens the sealed runs
python benchmark/many.py show                  # all results beside each other
```

`final final`, `drawn final` and the HG001 panels refuse to start before `frozen write`. What a verdict is about is the default mode of `mimik dna`. The option `--vary-run` is only described.

`hg002` writes a row to [hg002.tsv](hg002.tsv) or [lab.tsv](lab.tsv) each time. Panels ending in `-train` hold no HG002 and are not logged. Scripts in `research/` compare models and explain gaps. They read data written by `research/src`, a small exporter.

## Setup

Use Linux x86-64, Pixi, Git, curl, GNU time at `/usr/bin/time`, taskset, GNU make and g++ (tested with 13.3). Run from the repository root. Start in a fresh checkout for the shell globs below. Later, pass one completed directory per suite to the report command. Allow several GB of local disk and run the suites sequentially.

```bash
pixi install --locked
pixi run --locked setup-r
pixi run --locked test
pixi run --locked smoke
pixi run --locked stress
```

The Bioconda installer verifies and installs GenomeInfoDbData 1.2.11, skipped by default during Pixi installation. The two synthetic suites run offline after setup. Expect six and eight records respectively in their results.jsonl files. Outputs under data/ are local. A nonzero exit means the run is incomplete. Keep failed logs outside the globs used for reporting.

## Full development run

```bash
pixi install --locked -e competitors
pixi install --locked -e additional
pixi run --locked acquire
pixi run --locked rsem-build
git clone https://github.com/thom-99/insvert_demo.git data/insvert
git -C data/insvert checkout --detach 5008c4cf064e287fde7c205e62e1998f367a1eff
export INSVERT="$PWD/data/insvert"
pixi run --locked sv
pixi run --locked development
pixi run --locked extra
pixi run --locked matched
pixi run --locked transfer
pixi run --locked rna-control
pixi run --locked survey
pixi run --locked r10
pixi run --locked spikes
pixi run --locked sirv
pixi run --locked sequel
pixi run --locked illumina

# Score any simulator against a panel. The command runs beside ../ref.fa
pixi run --locked score novaseq-6000
pixi run --locked score novaseq-6000 NAME r1.fq r2.fq -- COMMAND ...
pixi run --locked scaling
pixi run --locked report data/dev-* data/extra-* data/matched-* data/rna-* data/sv-* data/scale-* data/transfer-*
```

An existing checkout of that revision can be supplied through INSVERT. The separate competitors environment isolates HTSlib versions. The RSEM build verifies the v1.3.3 archive and compiles only the simulator with assertions enabled. Keep the two environments and the inSVert checkout available. No further downloads are needed after setup and acquisition.

Acquisition checks SHA-256 on every training and development file. Human genomic JSON uses the uppercase DNA digest to exclude changing API timestamps. BAM digests refer to exact regional output from the locked samtools with program header insertion disabled. The original indexes belong to remote BAMs and stay in data/real/index. ENA prefixes have independent partial-file hashes. Rerun acquisition to reuse verified inputs. Move a corrupted file aside before retrying. Do not silently update a changed digest.

### Reading outputs

The first directory passed to report receives summary.md, comparisons.json, variants.json and routes.json. Each execution creates new suite directories. The report compresses native FASTQ once and reuses the result on subsequent calls. Run reporting on unchanged outputs. The expected development set contains 51 regional and transfer metric records, 36 caller evaluations, 16 resource trials and 36 FASTQ routes. Inspect per-sample metrics.json, expression.json, assembly.json, calls.json, source.json and individual command logs for denominators and exclusions. Paths in TSV timing rows correspond to sibling logs with the command on line one. The four values are elapsed, user and system seconds and peak KiB.

To add a packaged competitor, register its command and ordered read filenames in competitors.py for the applicable mapper preset. Run in an isolated folder with the same reference, budget and seed. Supply FASTQ in original orientation, convert source BAM independently and retain its truth. Split interleaved pairs before scoring. The matched task exercises separate ART profiles through the same scorer. The placement control maps an independently supplied candidate with known truth. No candidate can alter scoring.

## Inputs and denominators

- The manifest defaults apply unless overridden. Unknown fields stay unknown. Split registration is by biological source, with study, library, URL and hash collision checks. Review provenance manually for renamed derivatives. All HG005 reads used for training come from GRCh37 chromosome 20 bases 12,000,001–12,500,000. Development uses HG002 bases 10,000,001–10,500,000. Local coordinates are relative to each extracted region. Protocol and lab overlap across GIAB samples limits generalisation.
- Regional BAM processing reverses SAM strand transformations, removes secondary, supplementary and unmapped records and counts incomplete pairs. Stable shuffle seed 42 selects at most 5,000 pairs or 100 long reads per read group. Calls and layout assembly use all eligible long reads in the slice. Read group indices follow sorted IDs. Only the preselected molecules can be evaluated. Reads extending outside the slice can clip. No base is certified as a sequencing error from reference disagreement alone.
- Real RNA uses the four airway BAM subsets and Ensembl 75 on GRCh37 chromosome 1 bases 11,000,001–11,400,000. All annotated junctions are eligible. Transcript quantification includes reconstructed isoforms of at least 500 bases. The cutoff is a limitation for short isoforms. Reverse-complement negative-strand spliced transcripts. Estimate counts with Kallisto, sum by annotated gene and assess ambiguous R1 placement separately with minimap2 at MAPQ below 20. Polyester supplies fragment counts of 5, 25, 100 and 300 repeated across 44 transcripts. Compare header-derived counts to these requests. RSEM transfers an ART-trained synthetic library to equal TPM on those transcripts. Compare against its emitted fragment counts. Neither simulation establishes real abundance or original molecule truth.
- Transfer uses complete FASTQ quartets from the first 4 MiB of each compressed archive. This is a convenience sample. CycSim receives a target equal to the real base count and may overshoot. Report observed counts. No assumptions of read order randomness, strain identity or chemistry equivalence apply.
- The smoke suite uses a 50 kb seed-42 chromosome with two positive-strand transcripts. Stress seed 75 combines 25% and 75% expected GC segments, a duplicated block, a gap and homopolymer and tandem repeats. ART masking is explicitly disabled in stress. Synthetic results cannot validate a real profile.

## Equal amounts

Every score of simulated reads starts with a check of what was asked for ([workload.py](workload.py)): Illumina reads must all have the requested length and long reads the requested bases, both within 3% of the amount, or one long read. A panel whose competitors differ is refused as well. When competitors learned from shorter reads than a panel asks for, all tools write the shorter length.

## Metrics

Read counts include both mates. Length quantiles use the nearest sorted index and N50 uses cumulative bases. Primary alignment identity is exact matches divided by matches, substitutions and inserted and deleted bases. Report pooled and arithmetic mean per mapped read. Include MAPQ 0 and ambiguous symbols by literal equality. Report clips separately and classify skipped intervals against zero-based half-open junctions. Supplementary records are counted separately.

Context tables give reference and observed base counts, true and false mismatch counts per trinucleotide, indel lengths and within-exon event spacing in reference coordinates. Clusters use gaps of at most five bases. Recurrence counts distinct locus and wrong-base combinations supported at least twice. For complete unspliced runs of at least three units, require both adjacent reference bases to align and match. Report reference and observed mono- and dinucleotide copy counts, interrupted sequences and distinct loci. Homopolymer summaries weight by observation or average error fractions across supported lengths. These are alignment estimates subject to gap placement.

Quality tables report substitution counts and aligned opportunities per Phred value. Cycles hold the sum and count per mate, capped at 300 for single streams. Neighbour correlation is pooled within records. Identity groups use floor log2 length and rounded mean reported quality. Coverage counts aligned query observations per reference base including zeros in 100, 1,000 and 10,000 base windows. GC bins use rounded percentages in 100 base windows. Coordinate duplicates, exact adapter motifs, SA tags and proper-pair overlap are proxies. They do not identify PCR duplicates, all adapters or true chimeras.

Report paired regional mismatch-rate differences in percentage points over common covered 10 kb windows with 1,000 paired bootstrap draws, seed 42. A long molecule can span multiple windows. Intervals describe spatial variation conditional on these reads. The decision rule in STATUS.md requires independent replication and separate downstream calibration.

### Read by read

Averages hide rare reads, links between properties and differences between runs. These programs look at every read. They use development and validation runs only.

```sh
python benchmark/anatomy.py real PROFILE                       # every real run, cut to one amount and mapped alike
python benchmark/anatomy.py simulate PROFILE LABEL MODEL 1 2   # as many reads of a model, one set for each seed
python benchmark/portrait.py ties|spread|tails|gaps|plots PROFILE LABEL
python benchmark/portrait.py told PROFILE LABEL ...            # classifier against runs that no model saw
python benchmark/stability.py PROFILE                          # what other data, training seeds and simulation seeds change
python benchmark/stability.py change PROFILE OLD NEW           # is a change more than luck?
python benchmark/character.py draw PROFILE MODEL LABEL 8       # every simulated run gets a character of its own
python benchmark/character.py store PROFILE MODEL              # write them into a model, for `mimik dna --vary-run`
python benchmark/character.py judge PROFILE LABEL ...
```

- **Relationships** are curves such as error rate by read length. Their distance to real runs is given in units of the distance between two real runs. 1 means as close as another real run.
- **Extreme reads** lie beyond limits that the worst 1% of the training runs set. The same limits hold for all sets, and every run is listed alone.
- Only reads with at least half of their bases on judgeable reference count, and coverage only in the middle half of each piece. The margins of the pieces hold no real reads.
- A simulated set is used again only while model, program, reference and amount are the same.

### Structural variation

Use canonical reference coordinates to specify phased variants and confirm all three resulting sequences independently. PBSIM3 origins in MAF files refer to the altered haplotype. Remap reads to the canonical reference before calling. The unchanged controls use the full target depth on one copy. Triploids use one third per copy at 12× and 30×. Simulations use legacy QSHMM ONT and RSII. No HiFi consensus is implied. Include small contigs in Sniffles. Both callers use minimum support three. Evaluate PASS insertions and deletions as specified in STATUS.md. Match greedily by nearest eligible breakpoint in truth order. Real Tier 1 intervals use BED coordinates, requiring the anchor and deletion span inside a single interval. Other call types are outside the pilot.

Stratify by type, absolute size, breakpoint repeats and phased truth dosage. A 20-base breakpoint window qualifies with at least five identical bases or four repeats of a two- to four-base motif. Dosage refers to truth support, not genotype correctness. Never assign unmatched calls an invented dosage. Miniasm layouts are unpolished. Multiple placement segments of at least 1 kb, MAPQ 20 and 70% matching bases flag candidates for review. Collinear splits can occur without a misassembly.

### Cost

Scaling uses matched ART and wgsim quantities, 2,000 or 20,000 pairs at 150 bases per mate. Limit affinity to one or four CPUs and vary pigz workers accordingly. Generation is serial for these workloads. Wall time includes process startup. Record retained file bytes, gzip bytes and separate peak RSS by stage. Route measurements sum GNU time stages for native generation, necessary BAM conversion and single-worker gzip. Interleaved FASTQ stays interleaved for this cost. Mapping, validation, model learning and optional deinterleaving are separate. FASTA-only Polyester cannot produce a comparable FASTQ route. Small timing differences, uncontrolled caches and concurrent workstation activity limit interpretation.
