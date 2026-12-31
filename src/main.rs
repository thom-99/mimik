
mod catalog;
mod screen;

use clap::{Parser, Subcommand};
use mimik::character::FEWEST;
use mimik::engine::{self, Out, Totals};
use mimik::model::{Model, Profile};
use mimik::problem::Problem;
use mimik::{bam, fasta, illumina, long, memory, Effort, Result};
use screen::{bases, count, duration, Screen};
use std::fs::{self, File, OpenOptions};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::time::Instant;

/// Simulate sequencing reads that behave like real ones.
#[derive(Parser)]
#[command(version)]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Simulate whole-genome reads
    Dna {
        /// Reference FASTA, one file per haplotype
        #[arg(long, required = true, num_args = 1..)]
        reference: Vec<PathBuf>,
        /// Trained .mimik model
        #[arg(long)]
        model: PathBuf,
        /// Total depth, such as 30x
        #[arg(long, value_parser = coverage)]
        coverage: f64,
        /// Output prefix
        #[arg(long)]
        output: String,
        /// Illumina only. Bases per mate, up to the longest that the model learned, which is the default
        #[arg(long)]
        read_length: Option<usize>,
        /// Reproduces the same reads at any thread count
        #[arg(long)]
        seed: Option<u64>,
        /// Behave like a sequencing run of its own, another one for every seed. For many datasets whose variation matters. Without it
        /// all are the same average run, which suits a single typical dataset
        #[arg(long)]
        vary_run: bool,
        /// Illumina only. Share of read pairs that are copies of the pair before them, as real machines read some molecules twice. 0 for
        /// none. Real NovaSeq and NextSeq runs have 0.08 to 0.16 in the median. By default the share of the model, see `models --info`
        #[arg(long, value_name = "SHARE", value_parser = share)]
        copies: Option<f32>,
        #[command(flatten)]
        common: Common,
    },
    /// Learn a model from aligned reads
    Train {
        /// FASTA the reads were aligned to
        #[arg(long)]
        reference: PathBuf,
        /// Aligned paired Illumina, PacBio HiFi or Nanopore reads
        #[arg(long)]
        bam: PathBuf,
        /// illumina, pacbio or nanopore, read from the BAM when omitted
        #[arg(long)]
        platform: Option<String>,
        /// New .mimik file
        #[arg(long)]
        output: PathBuf,
        /// Another number gives another model. For long reads they differ in quality. The same one repeats a training
        #[arg(long, default_value_t = 1)]
        seed: u64,
        /// How much the network learns from, times the usual amount. Time and memory grow with it
        #[arg(long, default_value = "1", value_parser = budget)]
        budget: f64,
        /// A .mimik file of the same kind of machine to start from instead of from nothing. Few reads then teach much more
        #[arg(long, value_name = "MODEL")]
        start: Option<PathBuf>,
        #[command(flatten)]
        common: Common,
    },
    /// List the models at hand, or describe one
    Models {
        /// Name of a listed model or path of a .mimik file
        #[arg(long, value_name = "MODEL")]
        info: Option<String>,
    },
}

#[derive(clap::Args)]
struct Common {
    /// CPU threads, all available by default
    #[arg(long, value_parser = clap::value_parser!(u16).range(1..))]
    threads: Option<u16>,
    /// Most memory to use, such as 12G. What the system has free by default
    #[arg(long, value_parser = memory::parse)]
    memory: Option<usize>,
    /// Show only warnings and errors
    #[arg(long)]
    quiet: bool,
    /// Replace existing output files
    #[arg(long)]
    overwrite: bool,
}

fn budget(text: &str) -> std::result::Result<f64, String> {
    text.parse::<f64>().ok().filter(|x| (0.01..=100.0).contains(x)).ok_or("use a number from 0.01 to 100".into())
}

fn share(text: &str) -> std::result::Result<f32, String> {
    text.parse::<f32>().ok().filter(|x| (0.0..=0.9).contains(x)).ok_or("use a share from 0 to 0.9, such as 0.1".into())
}

fn coverage(text: &str) -> std::result::Result<f64, String> {
    match text.trim_end_matches(['x', 'X']).parse::<f64>() {
        Ok(v) if v.is_finite() && v > 0.0 => Ok(v),
        _ => Err("use a positive depth such as 30x".into()),
    }
}

/// Output written beside its destination and renamed only when complete.
struct Pending {
    path: PathBuf,
    temp: PathBuf,
    overwrite: bool,
}

impl Pending {
    fn new(path: PathBuf, inputs: &[&Path], overwrite: bool) -> Result<Self> {
        if path.is_dir() {
            return Err(Problem::new("The output is a folder").file(&path).advice("Choose another --output.").into());
        }
        if path.exists() {
            let real = fs::canonicalize(&path).ok();
            if real.is_some() && inputs.iter().any(|i| fs::canonicalize(i).ok() == real) {
                return Err(Problem::new("The output is also an input").file(&path).advice("Choose another --output.").into());
            }
            if !overwrite {
                return Err(Problem::new("The output already exists").file(&path).advice("Choose another --output, or replace it with --overwrite.").into());
            }
        }
        let temp = beside(&path, "partial");
        OpenOptions::new().write(true).create_new(true).open(&temp)
            .map_err(|e| Problem::new("Cannot write the output").file(&path).cause(e).advice("Choose another --output, in a folder that exists and is yours."))?;
        Ok(Pending { path, temp, overwrite })
    }
}

impl Drop for Pending {
    fn drop(&mut self) {
        // Gone already when the file was published.
        let _ = fs::remove_file(&self.temp);
    }
}

/// A name of this process next to a file.
fn beside(path: &Path, end: &str) -> PathBuf {
    let mut name = path.to_path_buf().into_os_string();
    name.push(format!(".{}.{end}", std::process::id()));
    name.into()
}

/// Renames finished files to their destinations, all or none. Two mates of different runs would pass for a pair, so files
/// that are replaced are set aside until the last one is in place.
fn publish(files: Vec<Pending>) -> Result<()> {
    let place = |p: &Pending, old: &Path| -> Result<()> {
        let taken = fs::symlink_metadata(&p.path).is_ok();
        if taken && !p.overwrite {
            return Err("it was created while this run was writing. Use --overwrite to replace it".into());
        }
        // One file alone is replaced in a single step.
        if taken && files.len() > 1 { fs::rename(&p.path, old)? }
        Ok(fs::rename(&p.temp, &p.path)?)
    };
    let olds: Vec<PathBuf> = files.iter().map(|p| beside(&p.path, "old")).collect();
    for (i, (p, old)) in files.iter().zip(&olds).enumerate() {
        if let Err(e) = place(p, old) {
            for (p, old) in files.iter().zip(&olds).take(i) { let _ = fs::rename(&p.path, &p.temp); let _ = fs::rename(old, &p.path); }
            let _ = fs::rename(old, &p.path);
            let kept = olds.iter().find(|old| old.exists()).map_or("Nothing was changed.".into(), |old| format!("The previous file is now {}.", old.display()));
            return Err(Problem::new("Cannot write the output").file(&p.path).cause(e).advice(kept).into());
        }
    }
    olds.iter().for_each(|old| { let _ = fs::remove_file(old); });
    Ok(())
}

fn run(cli: Cli) -> Result<()> {
    match cli.command {
        Command::Train { reference, bam, platform, output, seed, budget, start, common } => train(&reference, &bam, platform, output, Effort { seed, budget, start, ..Default::default() }, &common),
        Command::Dna { reference, model, coverage, output, read_length, seed, vary_run, copies, common } => dna(&reference, &model, coverage, &output, Wish { read_length, seed, vary_run, copies }, &common),
        Command::Models { info } => {
            let text = match info { Some(which) => catalog::info(&which)?, None => catalog::list()? };
            // Whoever reads this may stop early, as `head` does.
            let _ = writeln!(std::io::stdout(), "{text}");
            Ok(())
        }
    }
}

/// Applies the limits of threads and memory.
fn limits(common: &Common) -> Result<()> {
    if let Some(n) = common.memory { memory::limit(n) }
    if let Some(n) = common.threads {
        rayon::ThreadPoolBuilder::new().num_threads(n as usize).build_global()
            .map_err(|e| Problem::new("Cannot start the threads").fact("Requested", n).cause(e).advice("Ask for fewer with --threads."))?;
    }
    Ok(())
}

/// Name of the program and its version.
const TITLE: &str = concat!("mimik ", env!("CARGO_PKG_VERSION"));

fn file_name(p: &Path) -> String { p.file_name().map_or_else(|| p.display().to_string(), |n| n.to_string_lossy().into_owned()) }

/// Time and memory, the last lines of every summary.
fn spent(clock: Instant) -> Vec<(&'static str, String)> {
    memory::used().map(|x| ("Peak RAM", memory::show(x[1]))).into_iter().chain([("Elapsed", duration(clock.elapsed()))]).collect()
}

fn train(reference: &Path, bam: &Path, platform: Option<String>, output: PathBuf, mut effort: Effort, common: &Common) -> Result<()> {
    let clock = Instant::now();
    let mut screen = Screen::new(common.quiet);
    if output.extension().is_none_or(|e| e != "mimik") {
        return Err(Problem::new("Unsuitable name for a model").fact("Requested", output.display()).advice(format!("Give it the ending .mimik, such as --output {}", output.with_extension("mimik").display())).into());
    }
    let inputs: Vec<&Path> = [reference, bam].into_iter().chain(effort.start.as_deref()).collect();
    let pending = Pending::new(output.clone(), &inputs, common.overwrite)?;
    limits(common)?;
    let bam::Info { platform: stated, genome, about, .. } = bam::info(bam)?;
    if let (Some(a), Some(b)) = (&platform, &stated) {
        if a != b {
            return Err(Problem::new("The platform does not match the BAM").fact("Requested", a).fact("In the BAM", b).advice("Leave out --platform to use the one in the BAM.").into());
        }
    }
    let Some(name) = platform.or(stated) else {
        return Err(Problem::new("The BAM does not name its platform").file(bam).advice("Add --platform illumina, pacbio or nanopore.").into());
    };
    let (shown, sample) = match &name[..] {
        "illumina" => ("Illumina", illumina::train::SAMPLE),
        "pacbio" => ("PacBio HiFi", long::SAMPLE),
        "nanopore" => ("Nanopore", long::SAMPLE),
        _ => return Err(Problem::new("Unsupported platform").fact("Requested", &name).fact("Supported", "illumina, pacbio, nanopore").advice("Choose a supported platform with --platform.").into()),
    };
    screen.table(TITLE, &[
        ("Platform", shown.into()), ("Reference", file_name(reference)), ("Input", file_name(bam)),
        ("Threads", rayon::current_num_threads().to_string()), ("Output", output.display().to_string()),
    ]);
    screen.space();
    memory::ahead(reference, genome, bam, (sample * effort.budget) as usize)?;
    effort.guided = name == "nanopore";
    screen.progress("Reading the reference", 0.0);
    let genome = fasta::read(reference)?;
    let mut report = |step: &'static str, share: f64| screen.progress(step, share);
    let (profile, made, reads, identity) = if name == "illumina" {
        let (m, made) = illumina::train::train(bam, &genome, &effort, &mut report)?;
        let (n, x) = (m.reads, m.mean_identity);
        (Profile::Illumina(m), made, n, x)
    } else {
        let (m, made) = long::train(bam, &genome, &effort, &mut report)?;
        let (n, x) = (m.reads, m.mean_identity);
        (if name == "pacbio" { Profile::Pacbio(m) } else { Profile::Nanopore(m) }, made, n, x)
    };
    let network = catalog::made(&made);
    Model { made: Some(made), ..Model::new(about, profile) }.save(&pending.temp)?;
    publish(vec![pending])?;
    screen.finish();
    screen.space();
    let rows = [("Learned from", format!("{} reads", count(reads))), ("Network saw", network), ("Mean identity", format!("{:.2}%", 100.0 * identity)), ("Saved", output.display().to_string())];
    screen.table("", &rows.into_iter().chain(spent(clock)).collect::<Vec<_>>());
    Ok(())
}

/// What a simulation may leave open.
struct Wish {
    read_length: Option<usize>,
    seed: Option<u64>,
    vary_run: bool,
    copies: Option<f32>,
}

fn dna(reference: &[PathBuf], path: &Path, coverage: f64, output: &str, wish: Wish, common: &Common) -> Result<()> {
    let Wish { read_length, seed, vary_run, copies } = wish;
    let clock = Instant::now();
    let mut screen = Screen::new(common.quiet);
    let mut inputs: Vec<&Path> = reference.iter().map(|p| p.as_path()).collect();
    inputs.push(path);
    let mut model = Model::load(path)?;
    let seed = seed.unwrap_or_else(|| {
        std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map_or(1, |d| d.subsec_nanos() as u64)
    });
    if vary_run {
        model.vary(seed).map_err(|e| Problem::new("This model cannot vary the run").fact("Model", file_name(path)).cause(e)
            .fact("Runs known", model.runs.len()).fact("Needed", FEWEST).advice("Leave out --vary-run to get the average run, or use another model. `mimik models --info MODEL` tells which can."))?;
    }
    if let Some(share) = copies {
        let Profile::Illumina(m) = &mut model.profile else {
            return Err(Problem::new("--copies does not apply to long reads").fact("Model", file_name(path)).advice("Omit it.").into());
        };
        m.copies = share;
    }
    let (platform, layout, length) = match &model.profile {
        Profile::Illumina(m) => {
            let n = read_length.unwrap_or(m.lengths[0]);
            if n == 0 || n > m.lengths[0] {
                return Err(Problem::new("Unsupported read length").fact("Requested", format!("{n} bp")).fact("Model", file_name(path)).fact("Supported", format!("1 to {} bp", m.lengths[0]))
                    .advice("Choose a shorter length, omit --read-length for the longest, or use a model of longer reads.").into());
            }
            ("Illumina", vec!["paired-end".into(), format!("2 {} {n} bp", screen.times())], n)
        }
        Profile::Pacbio(_) | Profile::Nanopore(_) if read_length.is_some() => {
            return Err(Problem::new("--read-length does not apply to long reads").fact("Model", file_name(path)).advice("Omit it. The lengths of long reads come from the model.").into());
        }
        Profile::Pacbio(m) => ("PacBio", vec!["HiFi".into(), format!("N50 {}", bases(m.read_lengths()[2]))], 0),
        Profile::Nanopore(m) => ("nanopore", vec!["long reads".into(), format!("N50 {}", bases(m.read_lengths()[2]))], 0),
    };
    let names = if length > 0 { vec![format!("{output}_R1.fastq.gz"), format!("{output}_R2.fastq.gz")] } else { vec![format!("{output}.fastq.gz")] };
    let pending = names.iter().map(|n| Pending::new(n.into(), &inputs, common.overwrite)).collect::<Result<Vec<_>>>()?;
    limits(common)?;
    memory::references(reference)?;
    screen.table(TITLE, &[("Model", screen.join(&[vec![catalog::title(&model, path)], layout].concat()))]);
    let haplotypes = reference.iter().map(|p| fasta::read(p)).collect::<Result<Vec<_>>>()?;
    let genome = &match &model.profile {
        Profile::Illumina(m) => { let x = illumina::simulate::yields(&m.insert, length); engine::Genome::new(&haplotypes, length, |n| x[n.min(x.len() - 1)]) }
        Profile::Pacbio(m) | Profile::Nanopore(m) => engine::Genome::new(&haplotypes, m.needs(), m.yields()),
    }?;
    let mut about = vec![reference.iter().map(|p| file_name(p)).collect::<Vec<_>>().join(", "), bases(genome.size)];
    if haplotypes.len() > 1 { about.push(format!("{} haplotypes", haplotypes.len())) }
    let mut rows = vec![("Reference", screen.join(&about))];
    let (contigs, lost) = genome.left_out;
    if contigs + lost > 0 { rows.push(("Left out", format!("{} sequences, {} ({:.1}%)", count(contigs as u64), bases(lost as f64), 100.0 * genome.missing()))) }
    rows.extend([("Coverage", format!("{coverage}{}", screen.times())), ("Threads", rayon::current_num_threads().to_string()), ("Seed", seed.to_string())]);
    if vary_run { rows.push(("Run", "one of its own, drawn with the seed".into())) }
    if let Profile::Illumina(m) = &model.profile { if m.copies > 0.0 { rows.push(("Copies", format!("{:.1}% of the pairs repeat the molecule before them", 100.0 * m.copies))) } }
    rows.push(("Output", names.join(", ")));
    screen.table("", &rows);
    if genome.missing() >= 0.01 {
        screen.warn(&format!("{:.1}% of the known bases yield no reads ({} sequences are left out). They lie in stretches shorter than {} bases, and count for neither depth nor reads.",
            100.0 * genome.missing(), count(contigs as u64), genome.shortest));
    }
    screen.space();
    let mut out = pending.iter().map(|p| Ok(Box::new(BufWriter::new(File::create(&p.temp).map_err(engine::unwritten)?)) as Out)).collect::<Result<Vec<_>>>()?;
    let step = match platform { "Illumina" => "Mimicking Illumina reads", "PacBio" => "Mimicking PacBio reads", _ => "Mimicking nanopore reads" };
    screen.progress(step, 0.0);
    let progress = |share: f64| screen.progress(step, share);
    let mut totals: Totals = match &model.profile {
        Profile::Illumina(model) => illumina::simulate::run(&illumina::simulate::Job { model, genome, coverage, length, seed }, &mut out, progress)?,
        Profile::Pacbio(model) | Profile::Nanopore(model) => long::run(&long::Job { model, genome, coverage, seed }, &mut out, progress)?,
    };
    for o in &mut out { o.flush().map_err(engine::unwritten)? }
    drop(out);
    publish(pending)?;
    screen.finish();
    screen.space();
    let depth = totals.genomic as f64 / genome.size;
    if (depth / coverage - 1.0).abs() > 0.05 {
        screen.warn(&format!("The reads give {depth:.2}{0} instead of {coverage}{0}. The reference is so small that one read more or less changes a lot.", screen.times()));
    }
    let mut rows = if length > 0 { vec![("Read pairs", count(totals.reads / 2)), ("Total reads", count(totals.reads))] } else { vec![("Total reads", count(totals.reads)), ("Read N50", bases(totals.n50() as f64))] };
    rows.extend([("Coverage", format!("{depth:.2}{}", screen.times())), ("Mean identity", format!("{:.2}%", 100.0 * totals.mean_identity()))]);
    if totals.threads < rayon::current_num_threads() { rows.push(("Threads", format!("{}, as memory allowed no more", totals.threads))) }
    rows.extend(spent(clock));
    screen.table("", &rows);
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_pair_is_replaced_whole_or_not_at_all() {
        let d = std::env::temp_dir().join(format!("mimik-pair-{}", std::process::id()));
        let _ = fs::remove_dir_all(&d);
        fs::create_dir_all(&d).unwrap();
        let (one, two) = (d.join("1"), d.join("2"));
        let read = |p: &Path| fs::read_to_string(p).unwrap_or_default();
        let write = |overwrite: bool| -> Vec<Pending> {
            let files: Vec<Pending> = [&one, &two].map(|p| Pending::new(p.clone(), &[], overwrite).unwrap()).into();
            files.iter().for_each(|p| fs::write(&p.temp, "new").unwrap());
            files
        };
        let names = || fs::read_dir(&d).unwrap().count();
        // Nothing there yet, and the second place is taken while the reads are written.
        let files = write(false);
        fs::write(&two, "foreign").unwrap();
        assert!(publish(files).unwrap_err().to_string().contains("while this run was writing"));
        assert_eq!((read(&one), read(&two), names()), ("".into(), "foreign".into(), 1));
        // Both are replaced, but the second rename fails because its source is gone.
        fs::write(&one, "old").unwrap();
        let files = write(true);
        fs::remove_file(&files[1].temp).unwrap();
        assert!(publish(files).unwrap_err().to_string().contains("Nothing was changed"));
        assert_eq!((read(&one), read(&two), names()), ("old".into(), "foreign".into(), 2));
        publish(write(true)).unwrap();
        assert_eq!((read(&one), read(&two), names()), ("new".into(), "new".into(), 2));
        fs::remove_dir_all(&d).unwrap();
    }
}

/// Ends with 0 when all went well, 2 when the command itself is wrong (from clap) and 1 for any other failure.
fn main() {
    if let Err(e) = run(Cli::parse()) {
        eprintln!("Error: {e}");
        std::process::exit(1);
    }
}
