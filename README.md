# Mimik

Mimik learns from real sequencing reads and writes simulated ones that behave like them, for Illumina, PacBio HiFi and Nanopore DNA.

## Installation

For Linux (x86-64):

```sh
mkdir -p ~/.local
curl -L https://github.com/thom-99/mimik/releases/latest/download/mimik-linux-x86_64.tar.gz | tar xz -C ~/.local
```

That's it: type `mimik` to start. Ten ready-made models are included. To update later, run the same two lines again.

**"command not found"?** Run this one time, then open a new terminal. It tells your terminal where Mimik is installed.

```sh
echo 'export PATH="$HOME/.local/bin:$PATH"' >> ~/.bashrc
```

## Basic usage

Give Mimik a genome, a sequencing machine and a coverage:

```sh
mimik dna --reference genome.fa --model novaseq-x --coverage 30x --output sample
```

You get `sample_R1.fastq.gz` and `sample_R2.fastq.gz`, or a single `sample.fastq.gz` for long reads. The name of each read tells where in the genome it comes from:

```
@read_1 hap=1 ref=chr1:93972-94122 strand=-
```

## Detailed usage

### Choose a machine

| Model | Machine | Reads | Learned from |
|---|---|---|---|
| `novaseq-6000` | Illumina NovaSeq 6000 | up to 2 × 151 | human |
| `novaseq-x` | Illumina NovaSeq X | up to 2 × 151 | microbes |
| `novaseq-x-q9` | the same, for runs with quality 9 instead of 12 | up to 2 × 151 | microbes |
| `nextseq-2000` | Illumina NextSeq 2000 | up to 2 × 151 | microbes |
| `nextseq-2000-q40` | the same, for runs with best quality 40 instead of 34 | up to 2 × 150 | microbes |
| `miseq` | Illumina MiSeq | up to 2 × 301 | microbes |
| `revio-hifi` | PacBio Revio | HiFi | human and microbes |
| `sequel2-hifi` | PacBio Sequel II and IIe | HiFi | human and many other organisms |
| `sequel2-hifi-20kb` | PacBio Sequel II, 15 to 20 kb libraries | HiFi | human |
| `ont-r10-sup` | Nanopore R10.4.1, SUP basecalling | long | human, microbes, plants |

`mimik models` shows this list in the terminal. `mimik models --info novaseq-x` tells more about one model, such as where its reads came from and what it is not good at.

### Adjust the simulation

| Option | What it does |
|---|---|
| `--reference a.fa b.fa` | Takes one FASTA for each haplotype. They share the coverage |
| `--seed 1` | Gives the same reads every time |
| `--vary-run` | Makes each seed a sequencing run of its own, instead of an average run |
| `--read-length 100` | Writes shorter reads (Illumina) |
| `--copies 0.1` | Sets the share of read pairs that are duplicates (Illumina) |
| `--threads 4`, `--memory 12G` | Limits what Mimik may use |

Simulating one dataset? Leave `--vary-run` out, as the average run is closer to real ones. Use it when you simulate many datasets that should differ from each other, as real runs do.

### Train on your own reads

Mimik can also learn from your own data. Align your reads to their genome, then:

```sh
mimik train --reference ref.fa --bam reads.bam --output my.mimik
mimik dna --reference genome.fa --model my.mimik --coverage 30x --output sample
```

- Part of the genome has to be covered at least 8x.
- Sort the BAM by coordinate, which saves a lot of memory.
- If Mimik asks for the platform, add `--platform illumina`, `pacbio` or `nanopore`.
- Only a few reads? Add `--start` and a ready-made model of the same platform, such as `--start novaseq-x`.

### Know the limits

- Models that learned only from microbes were not tested on human reads.
- Illumina reads are spread too evenly over the genome. In our test, NovaSeq 6000 reads were too easy for the variant caller bcftools.
- PacBio Sequel II reads gave about twice as many false indels as real ones.

[Details](docs/details.md) has the test results, the finer points of each option and what comes next. The [test bench](benchmark/README.md) shows how Mimik is tested.

### Build it yourself

You need Git and [Pixi](https://pixi.sh).

```sh
git clone https://github.com/thom-99/mimik.git
cd mimik
pixi run --locked -e build build
target/release/mimik models
```

## Licence

The code is under the [MIT licence](LICENSE). **The Nanopore model `ont-r10-sup` is not:** it is CC BY-NC 4.0, so no commercial use, and credit goes to Oxford Nanopore Technologies. The [model licences](data/models/LICENSE.md) list all terms.
