//! Commands and options.

use crate::colour::{mint, BOLD, DIM, RED, YELLOW};
use clap::builder::styling::Styles;
use clap::{Args, Parser, Subcommand, ValueEnum};
use mimik::memory;
use std::path::PathBuf;

fn styles() -> Styles {
    let plain = Styles::styled().header(BOLD).usage(BOLD).error(RED).invalid(YELLOW);
    plain.literal(mint()).valid(mint()).placeholder(DIM)
}

/// Simulate sequencing reads that behave like real ones
#[derive(Parser)]
#[command(version, styles = styles(), after_help = "\x1b[1mExample:\x1b[0m mimik dna --reference genome.fa --model novaseq-x --coverage 30x --output sample")]
pub struct Cli {
    #[command(subcommand)]
    pub command: Command,
}

#[derive(Subcommand)]
pub enum Command {
    /// Simulate reads of a genome
    Dna(Dna),
    /// Simulate reads of RNA (RNA-Seq)
    Rna(Rna),
    /// Learn a model from aligned reads
    Train(Train),
    /// List the models at hand, or describe one
    Models {
        /// Name of a listed model, or path of a .mimik file
        #[arg(long, value_name = "MODEL")]
        info: Option<PathBuf>,
    },
}

#[derive(ValueEnum, Clone, Copy, PartialEq)]
pub enum Ends {
    Paired,
    Single,
}

#[derive(Args)]
pub struct Dna {
    /// Genome to read, one FASTA for each haplotype
    #[arg(long, required = true, num_args = 1.., value_name = "FASTA")]
    pub reference: Vec<PathBuf>,
    /// Model of the sequencing machine: a name that `mimik models` lists, or a .mimik file
    #[arg(long)]
    pub model: PathBuf,
    /// Depth over all haplotypes, such as 30x
    #[arg(long, value_name = "DEPTH", value_parser = coverage)]
    pub coverage: f64,
    /// Beginning of the names of the new files
    #[arg(long, value_name = "PREFIX")]
    pub output: String,
    /// Same number, same reads [default: another one each time]
    #[arg(long, value_name = "NUMBER")]
    pub seed: Option<u64>,
    /// Make each seed a sequencing run of its own instead of an average one
    #[arg(long)]
    pub vary_run: bool,
    /// paired writes both ends of each fragment into two files, single one end into one file [default: paired]
    #[arg(long, value_name = "ENDS", hide_possible_values = true, help_heading = "Illumina only")]
    pub ends: Option<Ends>,
    /// Length of each read [default: the longest of the model]
    #[arg(long, value_name = "BASES", help_heading = "Illumina only")]
    pub read_length: Option<usize>,
    /// Share of reads that are duplicates, 0 to 0.9 [default: as the model]
    #[arg(long, value_name = "SHARE", value_parser = share, help_heading = "Illumina only")]
    pub copies: Option<f32>,
    #[command(flatten)]
    pub common: Common,
}

#[derive(ValueEnum, Clone, Copy, PartialEq)]
pub enum Strand {
    Forward,
    Reverse,
    Unstranded,
}

#[derive(Args)]
#[command(group(clap::ArgGroup::new("route").required(true).args(["transcriptome", "reference"])))]
pub struct Rna {
    /// Sequences of the transcripts
    #[arg(long, value_name = "FASTA", conflicts_with = "annotation")]
    pub transcriptome: Option<PathBuf>,
    /// Or the genome, together with --annotation
    #[arg(long, value_name = "FASTA", requires = "annotation")]
    pub reference: Option<PathBuf>,
    /// Exons of the transcripts in this genome
    #[arg(long, value_name = "GTF", requires = "reference")]
    pub annotation: Option<PathBuf>,
    /// The genome is that of bacteria: takes genes instead of exons, from GTF or GFF3, and neighbours often share one RNA
    #[arg(long, requires = "annotation", conflicts_with = "transcriptome")]
    pub bacteria: bool,
    /// TPM of each transcript: a table of Salmon, Kallisto or RSEM, or one with the columns transcript_id and tpm
    #[arg(long, value_name = "TABLE")]
    pub expression: PathBuf,
    /// Model of an Illumina machine: a name that `mimik models` lists, or a .mimik file
    #[arg(long)]
    pub model: PathBuf,
    /// Read pairs to write, or reads with --ends single, such as 10M
    #[arg(long, value_name = "NUMBER", value_parser = amount)]
    pub reads: u64,
    /// Beginning of the names of the new files
    #[arg(long, value_name = "PREFIX")]
    pub output: String,
    /// Way of read 1 along the transcript: forward, reverse or unstranded
    #[arg(long, value_name = "WAY", hide_possible_values = true, default_value = "reverse")]
    pub strand: Strand,
    /// Same number, same reads [default: another one each time]
    #[arg(long, value_name = "NUMBER")]
    pub seed: Option<u64>,
    /// Make each seed a library and sequencing run of its own instead of an average one
    #[arg(long)]
    pub vary_run: bool,
    /// paired writes both ends of each fragment into two files, single one end into one file [default: paired]
    #[arg(long, value_name = "ENDS", hide_possible_values = true)]
    pub ends: Option<Ends>,
    /// Length of each read [default: the longest of the model]
    #[arg(long, value_name = "BASES")]
    pub read_length: Option<usize>,
    /// Mean length of the fragments, 60 to 1000 [default: as usual, about 250, or 210 with --bacteria]
    #[arg(long, value_name = "BASES", value_parser = clap::value_parser!(u32).range(60..=1000))]
    pub fragment_length: Option<u32>,
    /// Share of reads that are duplicates, 0 to 0.9 [default: as the model]
    #[arg(long, value_name = "SHARE", value_parser = share)]
    pub copies: Option<f32>,
    #[command(flatten)]
    pub common: Common,
}

#[derive(Args)]
pub struct Train {
    /// Genome that the reads were aligned to
    #[arg(long, value_name = "FASTA")]
    pub reference: PathBuf,
    /// Aligned reads: Illumina pairs, PacBio HiFi or nanopore
    #[arg(long)]
    pub bam: PathBuf,
    /// The new model, a .mimik file
    #[arg(long, value_name = "MODEL")]
    pub output: PathBuf,
    /// illumina, pacbio or nanopore [default: what the BAM says]
    #[arg(long)]
    pub platform: Option<String>,
    /// Model to start from, by name or file. Helps most with few reads
    #[arg(long, value_name = "MODEL")]
    pub start: Option<PathBuf>,
    /// How much to learn from, times the usual amount. Takes as much more time and memory
    #[arg(long, value_name = "TIMES", default_value = "1", value_parser = budget)]
    pub budget: f64,
    /// Same number, same model
    #[arg(long, value_name = "NUMBER", default_value_t = 1)]
    pub seed: u64,
    #[command(flatten)]
    pub common: Common,
}

#[derive(Args)]
#[command(next_help_heading = "Running")]
pub struct Common {
    /// Processor threads [default: all]
    #[arg(long, value_name = "NUMBER", value_parser = clap::value_parser!(u16).range(1..))]
    pub threads: Option<u16>,
    /// Most memory to use, such as 12G [default: what is free]
    #[arg(long, value_name = "SIZE", value_parser = memory::parse)]
    pub memory: Option<usize>,
    /// Replace files that exist
    #[arg(long)]
    pub overwrite: bool,
    /// Show only warnings and errors
    #[arg(long)]
    pub quiet: bool,
}

fn budget(text: &str) -> std::result::Result<f64, String> {
    text.parse::<f64>().ok().filter(|x| (0.01..=100.0).contains(x)).ok_or("use a number from 0.01 to 100".into())
}

fn share(text: &str) -> std::result::Result<f32, String> {
    text.parse::<f32>().ok().filter(|x| (0.0..=0.9).contains(x)).ok_or("use a share from 0 to 0.9, such as 0.1".into())
}

fn amount(text: &str) -> std::result::Result<u64, String> {
    let end = text.find(|c: char| !c.is_ascii_digit() && c != '.').unwrap_or(text.len());
    let times = match &text[end..] {
        "" => 1.0,
        "k" | "K" => 1e3,
        "m" | "M" => 1e6,
        "g" | "G" => 1e9,
        _ => 0.0,
    };
    let n = text[..end].parse::<f64>().unwrap_or(0.0) * times;
    ((1.0..1e12).contains(&n) && n.fract() == 0.0)
        .then_some(n as u64)
        .ok_or("use a whole number such as 500000, 500k or 10M".into())
}

fn coverage(text: &str) -> std::result::Result<f64, String> {
    match text.trim_end_matches(['x', 'X']).parse::<f64>() {
        Ok(v) if v.is_finite() && v > 0.0 => Ok(v),
        _ => Err("use a positive depth such as 30x".into()),
    }
}
