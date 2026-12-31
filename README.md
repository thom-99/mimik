# Mimik

Mimik simulates sequencing reads that behave like real ones, for Illumina, PacBio HiFi and Nanopore DNA. It can learn from reads you have sequenced yourself and write new ones that imitate them. If you have no reads of your own, it comes with ready-made models of common sequencing machines, so you can start right away.

## Installation

For Linux (x86-64):

```sh
mkdir -p ~/.local
curl -L https://github.com/thom-99/mimik/releases/latest/download/mimik-linux-x86_64.tar.gz | tar xz -C ~/.local
```

**"command not found"?** Run this one time, then open a new terminal.

```sh
echo 'export PATH="$HOME/.local/bin:$PATH"' >> ~/.bashrc
```

## Simulate starting from your own reads

You need your reads as a BAM file, aligned to the genome they come from. First, Mimik learns how your reads look and saves this as a model:

```sh
mimik train --reference ref.fa --bam reads.bam --platform illumina --output my.mimik
```

For long reads, use `--platform pacbio` or `--platform nanopore` instead.

Then use your model to simulate reads of the same genome, or of any other:

```sh
mimik dna --reference genome.fa --model my.mimik --coverage 30x --output sample
```

Your reads have to cover at least a part of the genome with 8x coverage or more. If you have only a few reads, add `--start` and the ready-made model whose machine is the same as yours, or the most similar one. This way Mimik can learn more effectively: it starts from what the ready-made model already knows and refines it on your own reads.

## Simulate reads from a ready-made model

Mimik comes with models of common Illumina, PacBio and Nanopore machines. You can list all of them, and get more information on each one:

```sh
mimik models                    
mimik models --info novaseq-x   
```

Then give the name of the model you want to `--model`. For instance, to simulate Illumina NovaSeq X reads:

```sh
mimik dna --reference genome.fa --model novaseq-x --coverage 30x --output sample
```

## What you get

For Illumina, Mimik writes read pairs in two files, `sample_R1.fastq.gz` and `sample_R2.fastq.gz`. Long reads and single-end Illumina reads come in one file, `sample.fastq.gz`. The name of each read tells where in the genome it comes from:

```
@read_1 hap=1 ref=chr1:93972-94122 strand=-
```

## Useful options

These go with `mimik dna`:

| Option | What it does |
|---|---|
| `--seed 1` | Gives the same reads every time |
| `--reference a.fa b.fa` | Takes one FASTA for each haplotype. They share the coverage |
| `--ends single` | Writes single-end reads instead of pairs (Illumina) |
| `--read-length 100` | Writes shorter reads (Illumina) |
| `--copies 0.1` | Sets the share of reads that are duplicates (Illumina) |
| `--vary-run` | Makes each seed a sequencing run of its own. Useful for many datasets that should differ as real runs do. Needs a ready-made model |
| `--threads 4`, `--memory 12G` | Limits what Mimik may use |

`mimik dna --help` and `mimik train --help` show all of them. [Details](docs/details.md) explains the finer points, and how real the reads are.

## Build it yourself

You need Git and [Pixi](https://pixi.sh).

```sh
git clone https://github.com/thom-99/mimik.git
cd mimik
pixi run --locked -e build build
target/release/mimik models
```

## Licence

The code is under the [MIT licence](LICENSE). **The Nanopore model `ont-r10-sup` is not:** it is CC BY-NC 4.0, so no commercial use, and credit goes to Oxford Nanopore Technologies. The [model licences](data/models/LICENSE.md) list all terms.
