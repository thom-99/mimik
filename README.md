# Mimik

Mimik simulates sequencing reads that behave like real ones, for Illumina, PacBio HiFi and Nanopore DNA, and for Illumina RNA-Seq. It can learn from reads you have sequenced yourself and write new ones that imitate them. If you have no reads of your own, it comes with ready-made models of common sequencing machines, so you can start right away.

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

With an Illumina model you get two files, `sample_R1.fastq.gz` and `sample_R2.fastq.gz`, because paired-end sequencing is the default. If you want single-end reads, add `--ends single` and you will receive a single file, `sample.fastq.gz`. With PacBio and Nanopore models you always get a single file.

## Simulate RNA-Seq reads

`mimik rna` simulates RNA-Seq with the Illumina models. It needs a table that says how strongly each transcript is expressed. The results of Salmon (`quant.sf`), Kallisto (`abundance.tsv`) and RSEM (`isoforms.results`) work as they are. So does a table of your own with the columns `transcript_id` and `tpm`, separated by tabs.

### Human and mouse

Give the sequences of the transcripts:

```sh
mimik rna --transcriptome transcripts.fa --expression quant.sf --model novaseq-6000 --reads 10M --output sample
```

Or give the genome and its annotation. Then each read also tells where in the genome it comes from:

```sh
mimik rna --reference genome.fa --annotation genes.gtf --expression quant.sf --model novaseq-6000 --reads 10M --output sample
```

This is the default. Mimik learned it from human and mouse samples, and other animals, plants or fungi have not been tested.

### Bacteria

RNA of bacteria is different: genes that are neighbours often share one RNA. Add `--bacteria`, and Mimik imitates that. Give the genome and its genes, as GTF or GFF3:

```sh
mimik rna --reference genome.fa --annotation genes.gff --bacteria --expression quant.sf --model novaseq-6000 --reads 10M --output sample
```

The table then holds genes instead of transcripts, with the names that the annotation uses (`gene_id` or `locus_tag`).

### What you get

Two files of reads, here 10 million pairs, and `sample.counts.tsv` with the true number of pairs of every transcript or gene. Read 1 runs against the transcript, as in common stranded libraries. For others, add `--strand unstranded` or `--strand forward`.

## Useful options

These go with `mimik dna`, and all but the second also with `mimik rna`. The fragment length is for `mimik rna` only:

| Option | What it does |
|---|---|
| `--seed 1` | Gives the same reads every time |
| `--reference a.fa b.fa` | Takes one FASTA for each haplotype. They share the coverage |
| `--ends single` | Writes single-end reads instead of pairs (Illumina) |
| `--read-length 100` | Writes shorter reads (Illumina) |
| `--fragment-length 180` | Sets the mean length of the RNA fragments (`mimik rna`) |
| `--copies 0.1` | Sets the share of reads that are duplicates (Illumina) |
| `--vary-run` | Makes each seed a sequencing run of its own. Useful for many datasets that should differ as real runs do. Needs a ready-made model |
| `--threads 4`, `--memory 12G` | Limits what Mimik may use |

`mimik dna --help`, `mimik rna --help` and `mimik train --help` show all of them. [Details](docs/details.md) explains the finer points, and how real the reads are.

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
