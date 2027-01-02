mod catalog;
mod cli;
mod colour;
mod output;
mod screen;

use clap::Parser;
use cli::{Cli, Command, Common, Dna, Ends, Rna, Train};
use mimik::character::FEWEST;
use mimik::engine::{self, Out, Totals};
use mimik::illumina::simulate::Source;
use mimik::model::{Model, Profile};
use mimik::problem::Problem;
use mimik::rna::{Library, Strand, Transcripts};
use mimik::{bam, fasta, illumina, long, memory, Effort, Result};
use output::{publish, Pending};
use screen::{bases, count, duration, Screen};
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::time::Instant;

/// Ends with 0 when all went well, 2 when the command itself is wrong (from clap) and 1 for any other failure.
fn main() {
    if let Err(e) = run(Cli::parse()) {
        let on = colour::wanted(&std::io::stderr());
        eprintln!("{} {}", colour::paint(on, colour::RED, "Error:"), colour::columns(on, &e.to_string()));
        std::process::exit(1);
    }
}

fn run(cli: Cli) -> Result<()> {
    match cli.command {
        Command::Train(a) => train(a),
        Command::Dna(a) => dna(a),
        Command::Rna(a) => rna(a),
        Command::Models { info } => {
            let text = match info {
                Some(which) => catalog::info(&which)?,
                None => catalog::list()?,
            };
            // Whoever reads this may stop early, as `head` does.
            let mut out = std::io::stdout();
            let _ = writeln!(out, "{}", colour::columns(colour::wanted(&out), &text));
            Ok(())
        }
    }
}

/// Applies the limits of threads and memory.
fn limits(common: &Common) -> Result<()> {
    if let Some(n) = common.memory {
        memory::limit(n)
    }
    if let Some(n) = common.threads {
        rayon::ThreadPoolBuilder::new().num_threads(n as usize).build_global().map_err(|e| {
            Problem::new("Cannot start the threads").fact("Requested", n).cause(e).advice("Ask for fewer with --threads.")
        })?;
    }
    Ok(())
}

/// Name of the program and its version.
const TITLE: &str = concat!("mimik ", env!("CARGO_PKG_VERSION"));

fn file_name(p: &Path) -> String {
    p.file_name().map_or_else(|| p.display().to_string(), |n| n.to_string_lossy().into_owned())
}

/// Time and memory, the last lines of every summary.
fn spent(clock: Instant) -> Vec<(&'static str, String)> {
    memory::used().map(|x| ("Peak RAM", memory::show(x[1]))).into_iter().chain([("Elapsed", duration(clock.elapsed()))]).collect()
}

fn train(a: Train) -> Result<()> {
    let Train { reference, bam, output, platform, start, budget, seed, common } = a;
    let (reference, bam, common) = (reference.as_path(), bam.as_path(), &common);
    let start = start.map(|m| catalog::find(&m)).transpose()?;
    let mut effort = Effort { seed, budget, start, ..Default::default() };
    let clock = Instant::now();
    let mut screen = Screen::new(common.quiet);
    if output.extension().is_none_or(|e| e != "mimik") {
        return Err(Problem::new("Unsuitable name for a model")
            .fact("Requested", output.display())
            .advice(format!("Give it the ending .mimik, such as --output {}", output.with_extension("mimik").display()))
            .into());
    }
    let inputs: Vec<&Path> = [reference, bam].into_iter().chain(effort.start.as_deref()).collect();
    let pending = Pending::new(output.clone(), &inputs, common.overwrite)?;
    limits(common)?;
    let bam::Info { platform: stated, genome, about, .. } = bam::info(bam)?;
    if let (Some(a), Some(b)) = (&platform, &stated) {
        if a != b {
            return Err(Problem::new("The platform does not match the BAM")
                .fact("Requested", a)
                .fact("In the BAM", b)
                .advice("Leave out --platform to use the one in the BAM.")
                .into());
        }
    }
    let Some(name) = platform.or(stated) else {
        return Err(Problem::new("The BAM does not name its platform")
            .file(bam)
            .advice("Add --platform illumina, pacbio or nanopore.")
            .into());
    };
    let (shown, sample) = match &name[..] {
        "illumina" => ("Illumina", illumina::train::SAMPLE),
        "pacbio" => ("PacBio HiFi", long::SAMPLE),
        "nanopore" => ("Nanopore", long::SAMPLE),
        _ => {
            return Err(Problem::new("Unsupported platform")
                .fact("Requested", &name)
                .fact("Supported", "illumina, pacbio, nanopore")
                .advice("Choose a supported platform with --platform.")
                .into())
        }
    };
    screen.table(
        TITLE,
        &[
            ("Platform", shown.into()),
            ("Reference", file_name(reference)),
            ("Input", file_name(bam)),
            ("Threads", rayon::current_num_threads().to_string()),
            ("Output", output.display().to_string()),
        ],
    );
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
    let rows = [
        ("Learned from", format!("{} reads", count(reads))),
        ("Network saw", network),
        ("Mean identity", format!("{:.2}%", 100.0 * identity)),
        ("Saved", output.display().to_string()),
    ];
    screen.table("", &rows.into_iter().chain(spent(clock)).collect::<Vec<_>>());
    Ok(())
}

/// A model that is ready to write reads, as the options of `dna` and `rna` ask.
struct Machine {
    path: PathBuf,
    model: Model,
    seed: u64,
    vary_run: bool,
    platform: &'static str,
    layout: Vec<String>,
    /// Cycles of an Illumina read, and whether both ends of a fragment are read.
    length: usize,
    paired: bool,
}

struct Wishes {
    model: PathBuf,
    seed: Option<u64>,
    vary_run: bool,
    ends: Option<Ends>,
    read_length: Option<usize>,
    copies: Option<f32>,
}

impl Machine {
    fn new(w: Wishes, screen: &Screen) -> Result<Self> {
        let Wishes { model, seed, vary_run, ends, read_length, copies } = w;
        let path = catalog::find(&model)?;
        let mut model = Model::load(&path)?;
        let seed = seed.unwrap_or_else(|| {
            std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map_or(1, |d| d.subsec_nanos() as u64)
        });
        if vary_run {
            model.vary(seed).map_err(|e| Problem::new("This model cannot vary the run").fact("Model", file_name(&path)).cause(e)
                .fact("Runs known", model.runs.len()).fact("Needed", FEWEST).advice("Leave out --vary-run to get the average run, or use another model. `mimik models --info MODEL` tells which can."))?;
        }
        if let Some(share) = copies {
            let Profile::Illumina(m) = &mut model.profile else {
                return Err(Problem::new("--copies does not apply to long reads")
                    .fact("Model", file_name(&path))
                    .advice("Omit it.")
                    .into());
            };
            m.copies = share;
        }
        let (platform, layout, length) = match &model.profile {
            Profile::Illumina(m) => {
                let n = read_length.unwrap_or(m.lengths[0]);
                if n == 0 || n > m.lengths[0] {
                    return Err(Problem::new("Unsupported read length")
                        .fact("Requested", format!("{n} bp"))
                        .fact("Model", file_name(&path))
                        .fact("Supported", format!("1 to {} bp", m.lengths[0]))
                        .advice("Choose a shorter length, omit --read-length for the longest, or use a model of longer reads.")
                        .into());
                }
                let layout = match ends {
                    Some(Ends::Single) => vec!["single-end".into(), format!("{n} bp")],
                    _ => vec!["paired-end".into(), format!("2 {} {n} bp", screen.times())],
                };
                ("Illumina", layout, n)
            }
            Profile::Pacbio(_) | Profile::Nanopore(_) if ends.is_some() => {
                return Err(Problem::new("--ends does not apply to long reads")
                    .fact("Model", file_name(&path))
                    .advice("Omit it. Long reads always come in one file.")
                    .into());
            }
            Profile::Pacbio(_) | Profile::Nanopore(_) if read_length.is_some() => {
                return Err(Problem::new("--read-length does not apply to long reads")
                    .fact("Model", file_name(&path))
                    .advice("Omit it. The lengths of long reads come from the model.")
                    .into());
            }
            Profile::Pacbio(m) => ("PacBio", vec!["HiFi".into(), format!("N50 {}", bases(m.read_lengths()[2]))], 0),
            Profile::Nanopore(m) => ("nanopore", vec!["long reads".into(), format!("N50 {}", bases(m.read_lengths()[2]))], 0),
        };
        let paired = length > 0 && ends != Some(Ends::Single);
        Ok(Machine { path, model, seed, vary_run, platform, layout, length, paired })
    }

    /// Names of the files that will hold the reads.
    fn files(&self, output: &str) -> Vec<String> {
        if self.paired {
            vec![format!("{output}_R1.fastq.gz"), format!("{output}_R2.fastq.gz")]
        } else {
            vec![format!("{output}.fastq.gz")]
        }
    }

    fn show(&self, screen: &mut Screen) {
        let name = screen.like(self.platform, &catalog::title(&self.model, &self.path));
        screen.table(TITLE, &[("Model", screen.join(&[vec![name], self.layout.clone()].concat()))])
    }

    /// Rows about the run that both commands show.
    fn rows(&self) -> Vec<(&'static str, String)> {
        let mut rows = vec![("Threads", rayon::current_num_threads().to_string()), ("Seed", self.seed.to_string())];
        if self.vary_run {
            rows.push(("Run", "one of its own, drawn with the seed".into()))
        }
        if let Profile::Illumina(m) = &self.model.profile {
            if m.copies > 0.0 {
                rows.push(("Copies", format!("{:.1}% of the reads are duplicates", 100.0 * m.copies)))
            }
        }
        rows
    }

    /// Writes the reads that `run` makes, with progress on the screen.
    fn write(
        &self,
        screen: &mut Screen,
        files: &[Pending],
        run: impl FnOnce(&mut [Out], &mut dyn FnMut(f64)) -> Result<Totals>,
    ) -> Result<Totals> {
        screen.space();
        let mut out = files
            .iter()
            .map(|p| Ok(Box::new(BufWriter::new(File::create(&p.temp).map_err(engine::unwritten)?)) as Out))
            .collect::<Result<Vec<_>>>()?;
        let step = match self.platform {
            "Illumina" => "Mimicking Illumina reads",
            "PacBio" => "Mimicking PacBio reads",
            _ => "Mimicking nanopore reads",
        };
        screen.progress(step, 0.0);
        let totals = run(&mut out, &mut |share| screen.progress(step, share))?;
        for o in &mut out {
            o.flush().map_err(engine::unwritten)?
        }
        Ok(totals)
    }

    /// Rows about the reads that were written, `more` of them between their number and their identity.
    fn summary(&self, totals: &Totals, more: Vec<(&'static str, String)>, clock: Instant) -> Vec<(&'static str, String)> {
        let mut rows = vec![("Total reads", count(totals.reads))];
        if self.paired {
            rows.insert(0, ("Read pairs", count(totals.reads / 2)))
        }
        rows.extend(more);
        rows.push(("Mean identity", format!("{:.2}%", 100.0 * totals.mean_identity())));
        if totals.threads < rayon::current_num_threads() {
            rows.push(("Threads", format!("{}, as memory allowed no more", totals.threads)))
        }
        rows.extend(spent(clock));
        rows
    }
}

fn dna(a: Dna) -> Result<()> {
    let Dna { reference, model, coverage, output, seed, vary_run, ends, read_length, copies, common } = a;
    let clock = Instant::now();
    let mut screen = Screen::new(common.quiet);
    let machine = Machine::new(Wishes { model, seed, vary_run, ends, read_length, copies }, &screen)?;
    let inputs: Vec<&Path> = reference.iter().chain([&machine.path]).map(|p| p.as_path()).collect();
    let names = machine.files(&output);
    let pending = names.iter().map(|n| Pending::new(n.into(), &inputs, common.overwrite)).collect::<Result<Vec<_>>>()?;
    limits(&common)?;
    memory::references(&reference)?;
    machine.show(&mut screen);
    let haplotypes = reference.iter().map(|p| fasta::read(p)).collect::<Result<Vec<_>>>()?;
    let (length, seed) = (machine.length, machine.seed);
    let genome = &match &machine.model.profile {
        Profile::Illumina(m) => {
            let x = illumina::simulate::yields(&m.insert, length);
            engine::Genome::new(&haplotypes, length, |n| x[n.min(x.len() - 1)])
        }
        Profile::Pacbio(m) | Profile::Nanopore(m) => engine::Genome::new(&haplotypes, m.needs(), m.yields()),
    }?;
    let mut about = vec![reference.iter().map(|p| file_name(p)).collect::<Vec<_>>().join(", "), bases(genome.size)];
    if haplotypes.len() > 1 {
        about.push(format!("{} haplotypes", haplotypes.len()))
    }
    let mut rows = vec![("Reference", screen.join(&about))];
    let (contigs, lost) = genome.left_out;
    if contigs + lost > 0 {
        rows.push((
            "Left out",
            format!("{} sequences, {} ({:.1}%)", count(contigs as u64), bases(lost as f64), 100.0 * genome.missing()),
        ))
    }
    rows.push(("Coverage", format!("{coverage}{}", screen.times())));
    rows.extend(machine.rows());
    rows.push(("Output", names.join(", ")));
    screen.table("", &rows);
    if genome.missing() >= 0.01 {
        screen.warn(&format!("{:.1}% of the known bases yield no reads ({} sequences are left out). They lie in stretches shorter than {} bases, and count for neither depth nor reads.",
            100.0 * genome.missing(), count(contigs as u64), genome.shortest));
    }
    let mut totals = machine.write(&mut screen, &pending, |out, progress| match &machine.model.profile {
        Profile::Illumina(model) => {
            let ends = if machine.paired { 2 } else { 1 };
            let fragments = illumina::simulate::fragments(model, genome, coverage, length, ends);
            illumina::simulate::run(
                &illumina::simulate::Job { model, source: Source::Dna(genome), fragments, length, ends, seed },
                out,
                progress,
            )
        }
        Profile::Pacbio(model) | Profile::Nanopore(model) => {
            long::run(&long::Job { model, genome, coverage, seed }, out, progress)
        }
    })?;
    publish(pending)?;
    screen.finish();
    screen.space();
    let depth = totals.genomic as f64 / genome.size;
    if (depth / coverage - 1.0).abs() > 0.05 {
        screen.warn(&format!("The reads give {depth:.2}{0} instead of {coverage}{0}. The reference is so small that one read more or less changes a lot.", screen.times()));
    }
    let mut more = vec![("Coverage", format!("{depth:.2}{}", screen.times()))];
    if length == 0 {
        more.insert(0, ("Read N50", bases(totals.n50() as f64)))
    }
    screen.table("", &machine.summary(&totals, more, clock));
    Ok(())
}

fn rna(a: Rna) -> Result<()> {
    let Rna {
        transcriptome,
        reference,
        annotation,
        bacteria,
        expression,
        model,
        reads,
        output,
        strand,
        seed,
        vary_run,
        ends,
        read_length,
        fragment_length,
        copies,
        common,
    } = a;
    let clock = Instant::now();
    let mut screen = Screen::new(common.quiet);
    let machine = Machine::new(Wishes { model, seed, vary_run, ends, read_length, copies }, &screen)?;
    let Profile::Illumina(model) = &machine.model.profile else {
        return Err(Problem::new("This model cannot write RNA reads")
            .fact("Model", file_name(&machine.path))
            .cause("RNA reads are made for Illumina machines only")
            .advice("Choose an Illumina model. `mimik models` lists them.")
            .into());
    };
    let sources: Vec<PathBuf> = [transcriptome.clone(), reference.clone(), annotation.clone()].into_iter().flatten().collect();
    let inputs: Vec<&Path> = sources.iter().chain([&expression, &machine.path]).map(|p| p.as_path()).collect();
    let mut names = machine.files(&output);
    names.push(format!("{output}.counts.tsv"));
    let mut pending = names.iter().map(|n| Pending::new(n.into(), &inputs, common.overwrite)).collect::<Result<Vec<_>>>()?;
    limits(&common)?;
    memory::references(&sources)?;
    machine.show(&mut screen);
    let transcripts = match (&transcriptome, &reference, &annotation) {
        (Some(path), ..) => Transcripts::given(path, &expression)?,
        (_, Some(genome), Some(genes)) if bacteria => Transcripts::bacterial(genome, genes, &expression)?,
        (_, Some(genome), Some(genes)) => Transcripts::annotated(genome, genes, &expression)?,
        _ => unreachable!("the command line asks for one of both"),
    };
    let mut library = Library::new(vary_run.then_some(machine.seed), bacteria);
    if let Some(mean) = fragment_length {
        library.stretch(mean as f64)
    }
    let way = match strand {
        cli::Strand::Forward => (Strand::Forward, "forward"),
        cli::Strand::Reverse => (Strand::Reverse, "reverse"),
        cli::Strand::Unstranded => (Strand::Unstranded, "unstranded"),
    };
    let source = mimik::rna::Rna::new(&transcripts, library, way.0)?;
    let files = sources.iter().map(|p| file_name(p)).collect::<Vec<_>>().join(", ");
    let ((all, expressed), shared) = (transcripts.listed(), transcripts.shared());
    let (title, name) = if bacteria { ("Genes", "genes") } else { ("Transcripts", "transcripts") };
    let mut rows = vec![
        ("Library", if bacteria { "bacteria" } else { "human and mouse" }.into()),
        (title, screen.join(&[files, count(all as u64)])),
        ("Expression", screen.join(&[file_name(&expression), format!("{} {name} above 0", count(expressed as u64))])),
    ];
    if let Some((several, rnas)) = shared {
        rows.push(("RNAs", format!("{}, of which {} carry several genes", count(rnas as u64), count(several as u64))))
    }
    let (short, share) = source.left_out();
    if short > 0 {
        rows.push((
            "Left out",
            format!(
                "{} {} shorter than any fragment ({:.1}% of the TPM)",
                count(short as u64),
                if bacteria { "RNAs" } else { name },
                100.0 * share
            ),
        ))
    }
    rows.extend([("Reads", format!("{}{}", count(reads), if machine.paired { " pairs" } else { "" })), ("Strand", way.1.into())]);
    rows.extend(machine.rows());
    rows.push(("Output", names.join(", ")));
    screen.table("", &rows);
    if share >= 0.01 {
        screen.warn(&format!("{:.1}% of the expressed molecules yield no reads, as their transcripts are shorter than any fragment of a usual library.", 100.0 * share))
    }
    let (length, seed, ends) = (machine.length, machine.seed, if machine.paired { 2 } else { 1 });
    let table = pending.pop().expect("the table of counts");
    let totals = machine.write(&mut screen, &pending, |out, progress| {
        illumina::simulate::run(
            &illumina::simulate::Job { model, source: Source::Rna(&source), fragments: reads, length, ends, seed },
            out,
            progress,
        )
    })?;
    File::create(&table.temp)
        .map(BufWriter::new)
        .and_then(|mut f| transcripts.counts(&totals.counts, &mut f).and_then(|_| f.flush()))
        .map_err(engine::unwritten)?;
    pending.push(table);
    publish(pending)?;
    screen.finish();
    screen.space();
    let seen = totals.counts.iter().filter(|&&n| n > 0).count();
    screen.table("", &machine.summary(&totals, vec![(title, format!("{} with reads", count(seen as u64)))], clock));
    Ok(())
}
