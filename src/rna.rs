//! Bulk RNA. Transcripts and their abundance come from the user. How a library breaks transcripts into fragments was
//! learned from public runs and is the same for every machine, see `Library`.

use crate::engine::{Genome, Place};
use crate::fasta::{self, complement, gc_percent, Contig};
use crate::illumina::cuts;
use crate::operon::{self, Gene};
use crate::problem::Problem;
use crate::rng::Rng;
use crate::uneven::{mix, normal};
use crate::Result;
use serde::{Deserialize, Serialize};
use std::collections::{hash_map::Entry, HashMap};
use std::io::{BufRead, Write};
use std::path::Path;

/// Which way read one, or the only read, runs along the transcript.
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Strand {
    Forward,
    Reverse,
    Unstranded,
}

/// Exons of a transcript in the genome, from low to high places.
struct Origin {
    contig: String,
    plus: bool,
    exons: Vec<(usize, usize)>,
}

impl Origin {
    fn len(&self) -> usize {
        self.exons.iter().map(|e| e.1 - e.0).sum()
    }

    /// Where these bases of the transcript lie, from low to high places.
    fn places(&self, from: usize, to: usize) -> Vec<(usize, usize)> {
        let all = self.len();
        let (mut from, mut to) = if self.plus { (from, to) } else { (all - to, all - from) };
        let mut out = Vec::new();
        for &(a, b) in &self.exons {
            let n = b - a;
            if from < n && to > 0 {
                out.push((a + from, a + to.min(n)))
            }
            (from, to) = (from.saturating_sub(n), to.saturating_sub(n))
        }
        out
    }
}

/// Genes of bacteria with their TPM, which of them each RNA touches, and how many RNAs carry several.
struct Operons {
    genes: Vec<Gene>,
    tpm: Vec<f64>,
    on: Vec<Vec<usize>>,
    several: usize,
}

/// All transcripts of a job. Those that are not expressed keep their length and lose their bases.
pub struct Transcripts {
    pub contigs: Vec<Contig>,
    pub lengths: Vec<usize>,
    pub tpm: Vec<f64>,
    /// Whether the TPM follow the rule of RSEM, see `Library::offers`.
    pub rsem: bool,
    /// From an annotation only.
    pub genes: Vec<String>,
    origins: Vec<Origin>,
    operons: Option<Operons>,
}

impl Transcripts {
    /// Reads the sequences of the transcripts themselves.
    pub fn given(path: &Path, expression: &Path) -> Result<Self> {
        let mut contigs = fasta::named(path, "transcriptome")?;
        let mut names = HashMap::new();
        for (i, c) in contigs.iter().enumerate() {
            names.insert(c.name.clone(), i);
        }
        // GENCODE writes gene and other names behind the first bar.
        for (i, c) in contigs.iter().enumerate() {
            names.entry(short(&c.name).into()).or_insert(i);
        }
        let (tpm, rsem) = abundance(expression, &[], &names, contigs.len(), path, "")?;
        let lengths = contigs.iter().map(|c| c.seq.len()).collect();
        for (c, _) in contigs.iter_mut().zip(&tpm).filter(|x| *x.1 == 0.0) {
            *c = Contig::new(std::mem::take(&mut c.name), Vec::new())
        }
        Ok(Transcripts { contigs, lengths, tpm, rsem, genes: Vec::new(), origins: Vec::new(), operons: None })
    }

    /// Puts transcripts together from the exons of an annotation.
    pub fn annotated(reference: &Path, annotation: &Path, expression: &Path) -> Result<Self> {
        let (mut ids, mut genes, mut origins, mut names) = (Vec::new(), Vec::new(), Vec::<Origin>::new(), HashMap::new());
        let advice = "Use a GTF file, plain or gzip, with the transcript_id of every exon. For bacteria, add --bacteria.";
        let number = lines(annotation, advice, |x| {
            if x.kind != "exon" {
                return Ok(());
            }
            let Some(id) = tag(x.about, "transcript_id").filter(|x| !x.is_empty()) else {
                return Err("the exon has no transcript_id. GFF3 files cannot be used".into());
            };
            let (from, to, plus) = x.place()?;
            let i = *names.entry(id.to_string()).or_insert_with(|| {
                ids.push(id.to_string());
                genes.push(tag(x.about, "gene_id").unwrap_or("").to_string());
                origins.push(Origin { contig: x.contig.into(), plus, exons: Vec::new() });
                ids.len() - 1
            });
            if origins[i].contig != x.contig || origins[i].plus != plus {
                return Err(format!("the exons of {id} lie on different sequences or strands"));
            }
            // Ensembl keeps the version apart, while the names in its FASTA files have it.
            if let (0, Some(v)) = (origins[i].exons.len(), tag(x.about, "transcript_version")) {
                names.entry(format!("{id}.{v}")).or_insert(i);
            }
            origins[i].exons.push((from, to));
            Ok(())
        })?;
        if ids.is_empty() {
            return Err(wrong_line(annotation, number, "it holds no exon", advice).into());
        }
        for (o, id) in origins.iter_mut().zip(&ids) {
            o.exons.sort_unstable();
            if o.exons.windows(2).any(|x| x[0].1 > x[1].0) {
                return Err(Problem::new("Exons of a transcript overlap")
                    .file(annotation)
                    .fact("Transcript", id)
                    .advice("Correct the annotation, or take this transcript out of it.")
                    .into());
            }
        }
        let (tpm, rsem) = abundance(expression, &[], &names, ids.len(), annotation, " For bacteria, add --bacteria.")?;
        let contigs = spliced(reference, &fasta::read(reference)?, ids, &origins, &tpm)?;
        Ok(Transcripts { contigs, lengths: origins.iter().map(Origin::len).collect(), tpm, rsem, genes, origins, operons: None })
    }

    /// RNAs of bacteria, from the genes of an annotation. Neighbours often share one, see `operon`.
    pub fn bacterial(reference: &Path, annotation: &Path, expression: &Path) -> Result<Self> {
        let (mut genes, mut names) = (Vec::<Gene>::new(), HashMap::new());
        let advice = "Use a GTF or GFF3 file, plain or gzip, with the gene_id or locus_tag of each gene.";
        let number = lines(annotation, advice, |x| {
            let Some(name) = gene_name(x.about) else { return Ok(()) };
            // The gene comes first. Further lines hold its parts, or what lies beyond the start of a circle.
            if let Entry::Vacant(new) = names.entry(name.to_string()) {
                let (start, end, plus) = x.place()?;
                new.insert(genes.len());
                genes.push(Gene { name: name.into(), contig: x.contig.into(), plus, start, end })
            }
            Ok(())
        })?;
        if genes.is_empty() {
            return Err(wrong_line(annotation, number, "it names no gene", advice).into());
        }
        let (given, rsem) = abundance(expression, &["gene_id"], &names, genes.len(), annotation, "")?;
        let genome = fasta::read(reference)?;
        let sizes: HashMap<&str, usize> = genome.iter().map(|c| (&c.name[..], c.seq.len())).collect();
        // A gene across the start of a circular genome ends with the sequence.
        for g in &mut genes {
            g.end = sizes.get(&g.contig[..]).map_or(g.end, |&n| if g.start < n { g.end.min(n) } else { g.end })
        }
        let rnas = operon::rnas(&genes, &given);
        let (mut ids, mut origins, mut tpm) = (Vec::new(), Vec::new(), Vec::new());
        for r in &rnas {
            let (first, last) = (&genes[r.genes[0]], &genes[r.genes[r.genes.len() - 1]]);
            let end = sizes.get(&first.contig[..]).map_or(r.end, |&n| r.end.min(n.max(last.end)));
            ids.push(match r.genes.len() {
                1 => first.name.clone(),
                _ if first.plus => format!("{}..{}", first.name, last.name),
                _ => format!("{}..{}", last.name, first.name),
            });
            origins.push(Origin { contig: first.contig.clone(), plus: first.plus, exons: vec![(r.start, end)] });
            tpm.push(r.tpm)
        }
        let (several, on) = (rnas.iter().filter(|r| r.genes.len() > 1).count(), operon::touched(&genes, &rnas));
        let contigs = spliced(reference, &genome, ids, &origins, &tpm)?;
        let lengths = origins.iter().map(Origin::len).collect();
        Ok(Transcripts {
            contigs,
            lengths,
            tpm,
            rsem,
            genes: Vec::new(),
            origins,
            operons: Some(Operons { genes, tpm: given, on, several }),
        })
    }

    /// Adds everything that these bases of a transcript are counted for: the transcript, or the genes of bacteria they touch.
    pub fn touched(&self, transcript: usize, start: usize, size: usize, out: &mut Vec<u32>) {
        let Some(x) = &self.operons else { return out.push(transcript as u32) };
        let (a, b) = self.origins[transcript].places(start, start + size)[0];
        out.extend(x.on[transcript].iter().filter(|&&i| x.genes[i].start < b && a < x.genes[i].end).map(|&i| i as u32))
    }

    /// Number of RNAs that carry several genes, and of all, for bacteria only.
    pub fn shared(&self) -> Option<(usize, usize)> {
        self.operons.as_ref().map(|x| (x.several, x.on.len()))
    }

    /// Lines of the annotation or the transcriptome that the table of counts has, and how many of them are expressed.
    pub fn listed(&self) -> (usize, usize) {
        let tpm = self.operons.as_ref().map_or(&self.tpm, |x| &x.tpm);
        (tpm.len(), tpm.iter().filter(|&&x| x > 0.0).count())
    }

    /// Table of the fragments that every transcript gave.
    pub fn counts(&self, counts: &[u64], out: &mut impl Write) -> std::io::Result<()> {
        let count = |i: usize| counts.get(i).unwrap_or(&0);
        if let Some(x) = &self.operons {
            writeln!(out, "gene_id\tlength\ttpm\tcount")?;
            for (i, (g, tpm)) in x.genes.iter().zip(&x.tpm).enumerate() {
                writeln!(out, "{}\t{}\t{tpm}\t{}", g.name, g.end - g.start, count(i))?
            }
            return Ok(());
        }
        let gene = |i: usize| self.genes.get(i).map_or(String::new(), |g| format!("\t{g}"));
        writeln!(out, "transcript_id{}\tlength\ttpm\tcount", if self.genes.is_empty() { "" } else { "\tgene_id" })?;
        for (i, c) in self.contigs.iter().enumerate() {
            writeln!(out, "{}{}\t{}\t{}\t{}", c.name, gene(i), self.lengths[i], self.tpm[i], count(i))?
        }
        Ok(())
    }
}

/// Value of an attribute of a GTF line.
/// A line of an annotation.
struct Line<'a> {
    contig: &'a str,
    kind: &'a str,
    about: &'a str,
    rest: [&'a str; 3],
}

impl Line<'_> {
    /// The base before the first, the last one, and whether it lies on the plus strand.
    fn place(&self) -> std::result::Result<(usize, usize, bool), String> {
        let [from, to, strand] = self.rest;
        let (Ok(from), Ok(to), true) = (from.parse::<usize>(), to.parse::<usize>(), ["+", "-"].contains(&strand)) else {
            return Err(format!("place or strand of the {} is invalid", self.kind));
        };
        if from == 0 || to < from {
            return Err(format!("the {} ends before it starts", self.kind));
        }
        Ok((from - 1, to, strand == "+"))
    }
}

fn wrong_line(path: &Path, number: usize, why: &str, advice: &str) -> Problem {
    Problem::new("Cannot read the annotation").file(path).fact("Line", number).cause(why).advice(advice)
}

/// Hands on every line of an annotation, and gives the number of lines.
fn lines(path: &Path, advice: &str, mut take: impl FnMut(Line) -> std::result::Result<(), String>) -> Result<usize> {
    let (mut input, mut line, mut number) = (fasta::open(path, "annotation")?, String::new(), 0);
    let wrong = |number: usize, why: &str| wrong_line(path, number, why, advice);
    while {
        line.clear();
        number += 1;
        input.read_line(&mut line).map_err(|e| wrong(number, &e.to_string()))? > 0
    } {
        // Sequences may follow the genes.
        if line.starts_with("##FASTA") {
            break;
        }
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let [contig, _, kind, from, to, _, strand, _, about] = line.trim_end().split('\t').collect::<Vec<_>>()[..] else {
            return Err(wrong(number, "it does not have nine columns").into());
        };
        take(Line { contig, kind, about, rest: [from, to, strand] }).map_err(|why| wrong(number, &why))?
    }
    Ok(number - 1)
}

/// Letters of each expressed transcript, from the genome.
fn spliced(reference: &Path, genome: &[Contig], ids: Vec<String>, origins: &[Origin], tpm: &[f64]) -> Result<Vec<Contig>> {
    let found: HashMap<&str, &Contig> = genome.iter().map(|c| (&c.name[..], c)).collect();
    let mut contigs = Vec::with_capacity(ids.len());
    for ((id, o), &tpm) in ids.into_iter().zip(origins).zip(tpm) {
        let mut seq = Vec::new();
        if tpm > 0.0 {
            let end = o.exons.last().map_or(0, |e| e.1);
            let Some(c) = found.get(&o.contig[..]).filter(|c| c.seq.len() >= end) else {
                let why = match found.get(&o.contig[..]) {
                    Some(c) => format!("{} has {} bases, but an exon ends at {end}", c.name, c.seq.len()),
                    None => format!("it has no sequence {}, but for example {}", o.contig, genome[0].name),
                };
                return Err(Problem::new("The annotation does not fit the reference")
                    .file(reference)
                    .fact("Transcript", id)
                    .cause(why)
                    .advice("Use the genome that the annotation was made for.")
                    .into());
            };
            o.exons.iter().for_each(|&(a, b)| seq.extend_from_slice(&c.seq[a..b]));
            if !o.plus {
                seq.reverse();
                seq.iter_mut().for_each(|b| *b = complement(*b))
            }
        }
        contigs.push(Contig::new(id, seq))
    }
    Ok(contigs)
}

/// The gene_id or locus_tag, as GTF or GFF3 writes it.
fn gene_name(about: &str) -> Option<&str> {
    let gff = |name: &str| about.split(';').find_map(|x| x.trim().strip_prefix(name)?.strip_prefix('='));
    tag(about, "gene_id").or_else(|| gff("gene_id")).or_else(|| gff("locus_tag")).filter(|x| !x.is_empty())
}

fn tag<'a>(about: &'a str, name: &str) -> Option<&'a str> {
    about.split(';').find_map(|x| x.trim().strip_prefix(name)?.strip_prefix(' ')).map(|x| x.trim().trim_matches('"'))
}

fn short(name: &str) -> &str {
    name.split('|').next().unwrap_or(name)
}

/// TPM of every transcript, from a table of Salmon, Kallisto, RSEM or the user, and whether it is from RSEM. Transcripts
/// that the table lacks have none. The hint follows the advice if the table names others.
fn abundance(
    path: &Path,
    genes: &[&str],
    names: &HashMap<String, usize>,
    n: usize,
    transcripts: &Path,
    hint: &str,
) -> Result<(Vec<f64>, bool)> {
    let mut input = fasta::open(path, "expression table")?;
    let wrong = |number: usize, why: String| {
        Problem::new("Cannot read the expression table").file(path).fact("Line", number).cause(why).advice(
            "Use quant.sf of Salmon, abundance.tsv of Kallisto, isoforms.results of RSEM, or a table with the columns transcript_id and tpm, separated by tabs.",
        )
    };
    let mut line = String::new();
    input.read_line(&mut line).map_err(|e| wrong(1, e.to_string()))?;
    let head: Vec<&str> = line.trim_end().split('\t').collect();
    let column = |names: &[&str]| head.iter().position(|h| names.contains(h));
    let (Some(id), Some(tpm)) = (column(&[&["Name", "target_id", "transcript_id"], genes].concat()), column(&["TPM", "tpm"]))
    else {
        let why = if genes.is_empty() && head.contains(&"gene_id") {
            "it holds genes and not transcripts, which only goes with --bacteria"
        } else {
            "its first line does not name the columns"
        };
        return Err(wrong(1, why.into()).into());
    };
    let rsem = head.contains(&"effective_length");
    let (mut out, mut unknown, mut number) = (vec![None; n], Vec::new(), 1);
    while {
        line.clear();
        number += 1;
        input.read_line(&mut line).map_err(|e| wrong(number, e.to_string()))? > 0
    } {
        if line.trim().is_empty() {
            continue;
        }
        let x: Vec<&str> = line.trim_end().split('\t').collect();
        let (Some(name), Some(value)) = (x.get(id), x.get(tpm)) else {
            return Err(wrong(number, "columns are missing".into()).into());
        };
        let Some(value) = value.parse::<f64>().ok().filter(|v| v.is_finite() && *v >= 0.0) else {
            return Err(wrong(number, format!("the TPM of {name} is '{value}'")).into());
        };
        match names.get(*name).or_else(|| names.get(short(name))) {
            Some(&i) if out[i].is_some() => return Err(wrong(number, format!("{name} occurs twice")).into()),
            Some(&i) => out[i] = Some(value),
            None if value > 0.0 => unknown.push(name.to_string()),
            None => (),
        }
    }
    if let Some(one) = unknown.first() {
        return Err(Problem::new("Expressed transcripts are missing")
            .fact("Missing", format!("{} of the expression table, such as {one}", unknown.len()))
            .fact("Looked in", transcripts.display())
            .advice(format!("Use the transcripts that the table was made with, or take these rows out of it.{hint}"))
            .into());
    }
    let out: Vec<f64> = out.into_iter().map(|x| x.unwrap_or(0.0)).collect();
    if out.iter().all(|&x| x == 0.0) {
        return Err(Problem::new("No transcript is expressed").file(path).advice("At least one TPM must be above 0.").into());
    }
    Ok((out, rsem))
}

/// Equal parts of a transcript that differ in how often fragments start there.
pub const PARTS: usize = 20;
/// Transcripts up to these lengths behave alike, and all longer ones.
pub const SIZES: [usize; 4] = [1000, 2000, 4000, 8000];
/// No fragment is this many times as frequent as the usual one, for all reasons together and for its lumps alone.
const TOP: [f64; 2] = [60.0, 8.0];
/// Stretches that share a lump are about this long, first around the ends of fragments and then around their middle.
const LUMPS: [usize; 2] = [50, 800];
/// Letters that give a stretch its lump.
const WORD: usize = 12;

/// How the laboratory turns transcripts into fragments.
#[derive(Serialize, Deserialize, Clone)]
pub struct Library {
    /// Weight by fragment length in bases, where transcripts are long enough.
    pub insert: Vec<f32>,
    /// Weight by GC percent of the fragment.
    pub gc: Vec<f32>,
    /// Weight of the letters around the first and the last base of a fragment, see `cuts`. Primers prefer some.
    pub ends: [Vec<f32>; 2],
    /// Where fragments start along the transcript, [size of the transcript][part].
    pub places: Vec<f32>,
    /// Spread of what is left, around the ends of fragments and along the transcript, see `lump`.
    pub lumps: [f32; 2],
    /// Chance of a wrong letter in the first bases from either end, see `Rna::prime`.
    pub primers: [Vec<f32>; 2],
    /// Steps of real transcripts by their length, see `border`. All libraries share them.
    #[serde(default)]
    pub borders: Vec<[f32; 5]>,
}

/// Some stretches of a transcript give more fragments than others for reasons that are not known. A standard normal value
/// stands in for them. It follows from the letters alone, so that transcripts with the same exon agree there.
fn lump(seq: &[u8], at: usize, long: usize, salt: u64) -> f64 {
    let from = at.saturating_sub(long / 2);
    let piece = &seq[from..(at + long / 2 + WORD).min(seq.len())];
    let (mut word, mut least) = (0u64, u64::MAX);
    for (i, &b) in piece.iter().enumerate() {
        word = (word << 2 | fasta::code(b) as u64 & 3) & ((1 << (2 * WORD)) - 1);
        if i + 1 >= WORD {
            least = least.min(mix(word ^ salt << 32))
        }
    }
    normal(least, salt)
}

/// The usual library, and those of single runs.
#[derive(Serialize, Deserialize)]
struct Libraries {
    usual: Library,
    runs: Vec<Library>,
    borders: Vec<[f32; 5]>,
}

/// Learned from human and mouse, and from bacteria.
#[derive(Deserialize)]
struct Kingdoms {
    animals: Libraries,
    bacteria: Libraries,
}

impl Library {
    /// The usual one, or with a seed that of a single run.
    pub fn new(run: Option<u64>, bacteria: bool) -> Self {
        let all: Kingdoms = serde_json::from_str(include_str!("rna.json")).expect("a sound file");
        let mut all = if bacteria { all.bacteria } else { all.animals };
        let library = match run {
            Some(seed) => all.runs.swap_remove(Rng::new(!seed, 7).below(all.runs.len())),
            None => all.usual,
        };
        Library { borders: all.borders, ..library }
    }

    /// RNA often starts later or ends earlier than annotated. Each transcript borrows this from one of the hundred real ones
    /// that are nearest in length, and its letters decide from which. Gives the place before which only a share of the
    /// molecules is there, this share, and the same for the end. Nothing is known of transcripts below 600 bases.
    fn border(&self, seq: &[u8]) -> Border {
        let (n, all) = (seq.len(), &self.borders);
        if n < 600 || all.len() < 100 {
            return Border { start: 0, before: 1.0, end: n, behind: 1.0 };
        }
        let near = all.partition_point(|x| x[0] < n as f32).saturating_sub(50).min(all.len() - 100);
        let pick = seq.iter().fold(0, |x, &b| mix(x ^ b as u64)) % 100;
        let [_, start, before, end, behind] = all[near + pick as usize].map(|x| x as f64);
        Border { start: start as usize, before, end: n.saturating_sub(end as usize), behind }
    }

    /// Fragments that a transcript of `n` bases offers. Longer ones offer more. All lengths of fragments count as often as
    /// they occur, for RSEM among all fragments, for Salmon and Kallisto among those that fit. So short transcripts give more
    /// reads for the same TPM by the rule of the latter. Each table is read by the rule that it was made with.
    fn offers(&self, n: usize, rsem: bool) -> f64 {
        let fit = &self.insert[..self.insert.len().min(n + 1)];
        let sum = |part: &[f32]| part.iter().map(|&w| w as f64).sum::<f64>();
        let places: f64 = fit.iter().enumerate().map(|(f, &w)| w as f64 * (n - f + 1) as f64).sum();
        places / sum(if rsem { &self.insert } else { fit }).max(f64::MIN_POSITIVE)
    }

    /// The same library with fragments of another mean length.
    pub fn stretch(&mut self, mean: f64) {
        let old = std::mem::take(&mut self.insert);
        let sum = |f: &dyn Fn(usize) -> f64| old.iter().enumerate().map(|(i, &w)| w as f64 * f(i)).sum::<f64>();
        let times = mean * sum(&|_| 1.0) / sum(&|i| i as f64);
        let at = |i: usize| old.get(i).map_or(0.0, |&w| w as f64);
        self.insert = (0..(old.len() as f64 * times).ceil() as usize)
            .map(|i| {
                let (place, part) = ((i as f64 / times) as usize, (i as f64 / times).fract());
                (at(place) * (1.0 - part) + at(place + 1) * part) as f32
            })
            .collect()
    }
}

/// See `Library::border`.
struct Border {
    start: usize,
    before: f64,
    end: usize,
    behind: f64,
}

impl Border {
    fn keeps(&self, from: usize, to: usize, rng: &mut Rng) -> bool {
        let chance = if from < self.start { self.before } else { 1.0 } * if to > self.end { self.behind } else { 1.0 };
        chance >= 1.0 || rng.unit() < chance
    }
}

/// Everything that fragments of RNA are drawn from.
pub struct Rna<'a> {
    pub transcripts: &'a Transcripts,
    pub library: Library,
    pub strand: Strand,
    pub genome: Genome<'a>,
    /// Running sum of the weights of fragment lengths.
    insert: Vec<f64>,
    borders: Vec<Border>,
}

impl<'a> Rna<'a> {
    pub fn new(transcripts: &'a Transcripts, library: Library, strand: Strand) -> Result<Self> {
        // Two transcripts of equal abundance give fragments in proportion to what they offer.
        let longest = transcripts.lengths.iter().max().map_or(0, |&n| n.min(library.insert.len()));
        let offers: Vec<f64> = (0..=longest).map(|n| library.offers(n, transcripts.rsem)).collect();
        let more = |n: usize| offers[n.min(longest)] + n.saturating_sub(longest) as f64;
        let genome = Genome::weighted(&transcripts.contigs, |i, n| transcripts.tpm[i] * more(n));
        if genome.places.is_empty() {
            return Err(Problem::new("The expressed transcripts are too short")
                .fact("Shortest fragment", format!("{} bases", offers.iter().position(|&x| x > 0.0).unwrap_or(longest)))
                .advice("Use longer transcripts.")
                .into());
        }
        let mut insert = Vec::with_capacity(library.insert.len());
        library.insert.iter().for_each(|&x| insert.push(insert.last().unwrap_or(&0.0) + x as f64));
        let borders = transcripts.contigs.iter().map(|c| library.border(&c.seq)).collect();
        Ok(Rna { transcripts, library, strand, genome, insert, borders })
    }

    /// Expressed transcripts that give no fragment, and their share of all molecules.
    pub fn left_out(&self) -> (usize, f64) {
        let mut out = self.transcripts.tpm.clone();
        let all: f64 = out.iter().sum();
        self.genome.places.iter().for_each(|p| out[p.key as usize] = 0.0);
        (out.iter().filter(|&&x| x > 0.0).count(), out.iter().sum::<f64>() / all)
    }

    /// A stretch of a transcript, and whether read one runs along it.
    pub fn fragment(&self, rng: &mut Rng) -> (&Place<'a>, usize, usize, bool) {
        let l = &self.library;
        let most = l.gc.iter().fold(0.0, |a: f32, &x| a.max(x)) as f64;
        let [ends, middle] = l.lumps.map(|x| x as f64);
        // No value of `normal` lies above 8.6.
        let highest = (8.6 * middle - middle * middle / 2.0).exp();
        let mut found = None;
        for _ in 0..10_000 {
            let place = self.genome.pick(rng);
            // Lengths in proportion to how many fragments of each fit into the transcript.
            let all = self.insert[place.len.min(self.insert.len() - 1)];
            let size = loop {
                let x = rng.unit() * all;
                let size = self.insert.partition_point(|&v| v <= x);
                if rng.unit() * (place.len as f64) < (place.len - size + 1) as f64 {
                    break size;
                }
            };
            let row = &l.places[SIZES.partition_point(|&n| n < place.len) * PARTS..][..PARTS];
            let sum: f64 = row.iter().map(|&w| w as f64).sum();
            let border = &self.borders[place.key as usize];
            let mut start = 0;
            // Missing ends move fragments within a transcript and take none away, so that it keeps its share of the reads.
            for _ in 0..50 {
                let mut x = rng.unit() * sum;
                let part = row.iter().position(|&w| {
                    x -= w as f64;
                    x < 0.0
                });
                let along = (part.unwrap_or(PARTS - 1) as f64 + rng.unit()) / PARTS as f64;
                start = place.start + ((along * (place.len - size + 1) as f64) as usize).min(place.len - size);
                if border.keeps(start, start + size, rng) {
                    break;
                }
            }
            let seq = &place.contig.seq;
            found = Some((place, start, size));
            // From quick to slow. Most are refused before the slow parts, which can only raise the weight so much.
            let x = rng.unit() * TOP[0];
            let mut weight = cuts::weight(&l.ends[0], seq, start, true) * cuts::weight(&l.ends[1], seq, start + size, false);
            if x >= weight * most * TOP[1] {
                continue;
            }
            weight *= l.gc[gc_percent(&seq[start..start + size]).unwrap_or(50)] as f64;
            let lumps = lump(seq, start, LUMPS[0], 1) + lump(seq, start + size, LUMPS[0], 2);
            let lumps = (ends * lumps - ends * ends).exp();
            if x >= weight * (lumps * highest).min(TOP[1]) {
                continue;
            }
            let lumps = lumps * (middle * lump(seq, start + size / 2, LUMPS[1], 3) - middle * middle / 2.0).exp();
            if x < weight * lumps.min(TOP[1]) {
                break;
            }
        }
        let (place, start, size) = found.expect("one draw at least");
        let forward = match self.strand {
            Strand::Forward => true,
            Strand::Reverse => false,
            Strand::Unstranded => rng.next() >> 63 == 0,
        };
        (place, start, size, forward)
    }

    /// Primers also stick to RNA where they do not quite fit, and the molecule keeps their letters. Gives their places.
    pub fn prime(&self, molecule: &mut [u8], rng: &mut Rng) -> Vec<usize> {
        let (n, mut places) = (molecule.len(), Vec::new());
        for (end, chances) in self.library.primers.iter().enumerate() {
            for (i, &chance) in chances.iter().enumerate().take(n) {
                if rng.unit() < chance as f64 {
                    let at = if end == 0 { i } else { n - 1 - i };
                    molecule[at] = b"ACGT"[(fasta::code(molecule[at]) + 1 + rng.below(3)) % 4];
                    places.push(at)
                }
            }
        }
        places
    }

    /// Writes where the bases from `a` to `b` of a transcript come from. `plus` reads run along it.
    pub fn origin(&self, out: &mut Vec<u8>, place: &Place, a: usize, b: usize, plus: bool) {
        let sign = |plus: bool| if plus { '+' } else { '-' };
        write!(out, " tx={}:{}-{b} strand={}", place.contig.name, a + 1, sign(plus)).unwrap();
        if let Some(o) = self.transcripts.origins.get(place.key as usize) {
            write!(out, " genomic={}:", o.contig).unwrap();
            for (i, (a, b)) in o.places(a, b).into_iter().enumerate() {
                write!(out, "{}{}-{b}", if i > 0 { "," } else { "" }, a + 1).unwrap()
            }
            write!(out, " gstrand={}", sign(plus == o.plus)).unwrap()
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn even(insert: std::ops::Range<usize>) -> Library {
        let mut w = vec![0.0; insert.end];
        w[insert].fill(1.0);
        Library {
            insert: w,
            gc: vec![1.0; 101],
            ends: std::array::from_fn(|_| vec![1.0; 4 * cuts::AROUND]),
            places: vec![1.0; PARTS * (SIZES.len() + 1)],
            lumps: [0.0; 2],
            primers: [Vec::new(), Vec::new()],
            borders: Vec::new(),
        }
    }

    fn some(sizes: &[usize], tpm: &[f64]) -> Transcripts {
        let mut rng = Rng::new(9, 0);
        let mut seq = |n: usize| (0..n).map(|_| b"ACGT"[rng.below(4)]).collect::<Vec<u8>>();
        let contigs = sizes.iter().enumerate().map(|(i, &n)| Contig::new(format!("t{i}"), seq(n))).collect();
        let (lengths, tpm) = (sizes.to_vec(), tpm.to_vec());
        Transcripts { contigs, lengths, tpm, rsem: false, genes: Vec::new(), origins: Vec::new(), operons: None }
    }

    #[test]
    fn transcripts_give_fragments_by_abundance_and_length() {
        // Fragments of 100 or 101 bases. The first two offer as many of them in all, the third none, and the last is not there.
        let t = some(&[1099, 2098, 60, 5000], &[200.0, 100.0, 50.0, 0.0]);
        let rna = Rna::new(&t, even(100..102), Strand::Unstranded).unwrap();
        assert_eq!(rna.left_out(), (1, 50.0 / 350.0));
        let (mut rng, mut seen, mut forward, mut starts) = (Rng::new(1, 1), [0f64; 4], 0, [0; 4]);
        const N: usize = 40_000;
        for _ in 0..N {
            let (place, start, size, plus) = rna.fragment(&mut rng);
            assert!((100..102).contains(&size) && start + size <= place.contig.seq.len());
            seen[place.key as usize] += 1.0;
            forward += plus as usize;
            if place.key == 1 {
                starts[start * 4 / (2098 - size + 1)] += 1
            }
        }
        // 999.5 and 1998.5 starts on average for each molecule.
        let share = 200.0 * 999.5 / (200.0 * 999.5 + 100.0 * 1998.5);
        assert!((seen[0] / N as f64 - share).abs() < 0.01 && seen[2] + seen[3] == 0.0, "{seen:?}");
        assert!((forward as f64 / N as f64 - 0.5).abs() < 0.01);
        assert!(starts.iter().all(|&n| (n as f64 * 4.0 / seen[1] - 1.0).abs() < 0.05), "{starts:?}");
    }

    #[test]
    fn short_transcripts_follow_the_rule_of_their_table() {
        let mut t = some(&[150, 2000], &[900.0, 100.0]);
        let mut share = |rsem| {
            t.rsem = rsem;
            let rna = Rna::new(&t, even(101..301), Strand::Forward).unwrap();
            let mut rng = Rng::new(3, 1);
            (0..40_000).filter(|_| rna.fragment(&mut rng).0.key == 0).count() as f64 / 40_000.0
        };
        // On average 25.5 places for the lengths that fit, which are 50 of 200, and 1800.5 on the long one.
        let wanted = |places: f64| 900.0 * places / (900.0 * places + 100.0 * 1800.5);
        let (salmon, rsem) = (share(false), share(true));
        assert!((salmon - wanted(25.5)).abs() < 0.01 && (rsem - wanted(25.5 / 4.0)).abs() < 0.01, "{salmon} {rsem}");
        // The columns tell the two apart.
        let path = std::env::temp_dir().join(format!("mimik-rule-{}", std::process::id()));
        for (head, rsem) in
            [("Name\tLength\tEffectiveLength\tTPM", false), ("transcript_id\tlength\teffective_length\tTPM", true)]
        {
            std::fs::write(&path, format!("{head}\na\t9\t8\t5\n")).unwrap();
            assert_eq!(abundance(&path, &[], &HashMap::from([("a".into(), 0)]), 1, &path, "").unwrap(), (vec![5.0], rsem));
        }
        std::fs::remove_file(&path).unwrap();
    }

    #[test]
    fn fragments_take_the_length_asked_for() {
        let t = some(&[5000], &[1.0]);
        for wanted in [60.0, 180.0, 1000.0] {
            let mut library = Library::new(None, false);
            library.stretch(wanted);
            let rna = Rna::new(&t, Library { insert: library.insert, ..even(0..1) }, Strand::Forward).unwrap();
            let mut rng = Rng::new(3, 1);
            let sizes: Vec<f64> = (0..20_000).map(|_| rna.fragment(&mut rng).2 as f64).collect();
            let mean = sizes.iter().sum::<f64>() / 2e4;
            let spread = (sizes.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / 2e4).sqrt() / mean;
            // Long ones have a little less room in the transcript.
            assert!((0.95..1.01).contains(&(mean / wanted)) && (0.3..0.5).contains(&spread), "{wanted} {mean} {spread}");
        }
    }

    #[test]
    fn habits_of_the_library_show_in_the_fragments() {
        let t = some(&[1500; 40], &[1.0; 40]);
        let mut library = even(200..201);
        // Twice as many start with G, thrice as many in the last part, and lumps are wide.
        library.ends[0][4 * 8..4 * 9].copy_from_slice(&[0.8, 0.8, 1.6, 0.8]);
        library.places[PARTS..2 * PARTS].copy_from_slice(&[[1.0; PARTS - 1].as_slice(), &[3.0]].concat());
        let spread = |library: Library| {
            let rna = Rna::new(&t, library, Strand::Reverse).unwrap();
            let (mut rng, mut g, mut last, mut windows) = (Rng::new(2, 1), 0.0, 0.0, vec![0f64; 40 * 13]);
            for _ in 0..100_000 {
                let (place, start, _, plus) = rna.fragment(&mut rng);
                assert!(!plus);
                g += (place.contig.seq[start] == b'G') as u32 as f64;
                last += (start * PARTS / 1301 == PARTS - 1) as u32 as f64;
                windows[place.key as usize * 13 + (start / 100).min(12)] += 1.0
            }
            let mean = windows.iter().sum::<f64>() / windows.len() as f64;
            let variance = windows.iter().map(|x| (x / mean - 1.0).powi(2)).sum::<f64>() / windows.len() as f64;
            (g / 1e5, last / 1e5, variance)
        };
        let (g, last, narrow) = spread(library.clone());
        assert!((g - 0.4).abs() < 0.03 && (last - 3.0 / 22.0).abs() < 0.02, "{g} {last}");
        library.lumps = [0.6, 0.0];
        let wide = spread(library).2;
        assert!(wide > 2.0 * narrow, "{narrow} {wide}");
    }

    #[test]
    fn missing_ends_move_fragments_within_the_transcript() {
        let t = some(&[2000, 1999], &[1.0; 2]);
        // Only a tenth of the molecules reaches the first 500 bases, and a fifth the last 400.
        let mut library = even(100..101);
        library.borders = vec![[1999.5, 500.0, 0.1, 400.0, 0.2]; 100];
        let mut rna = Rna::new(&t, library, Strand::Forward).unwrap();
        // The second transcript is whole.
        rna.borders[1] = Border { start: 0, before: 1.0, end: 1999, behind: 1.0 };
        let (mut rng, mut seen, mut first) = (Rng::new(5, 1), [0f64; 3], 0.0);
        for _ in 0..60_000 {
            let (place, start, ..) = rna.fragment(&mut rng);
            if place.key == 0 {
                first += 1.0;
                seen[(start >= 500) as usize + (start > 1500) as usize] += 1.0
            }
        }
        let level = seen[1] / 1001.0;
        assert!((first / 30_000.0 - 1.0f64).abs() < 0.02, "{first}");
        assert!((seen[0] / 500.0 / level - 0.1).abs() < 0.01 && (seen[2] / 400.0 / level - 0.2).abs() < 0.02, "{seen:?}");
    }

    #[test]
    fn primers_leave_wrong_letters_at_the_ends_only() {
        let t = some(&[1500], &[1.0]);
        let library = Library { primers: [vec![0.0, 0.1], vec![0.2, 0.0]], ..even(200..201) };
        let rna = Rna::new(&t, library, Strand::Reverse).unwrap();
        let (mut rng, mut seen, whole) = (Rng::new(4, 1), [0; 200], &t.contigs[0].seq[..200]);
        for _ in 0..20_000 {
            let mut molecule = whole.to_vec();
            let places = rna.prime(&mut molecule, &mut rng);
            assert_eq!((0..200).filter(|&i| molecule[i] != whole[i]).collect::<Vec<_>>(), places);
            places.iter().for_each(|&i| seen[i] += 1)
        }
        assert!((seen[1] - 2000i32).abs() < 200 && (seen[199] - 4000i32).abs() < 250, "{seen:?}");
        assert_eq!(seen.iter().sum::<i32>(), seen[1] + seen[199]);
    }

    #[test]
    fn lumps_belong_to_the_letters_and_not_to_the_transcript() {
        let t = some(&[3000, 200], &[1.0; 2]);
        let (a, b) = (&t.contigs[0].seq, &t.contigs[1].seq);
        // The same exon behind another one.
        let other = [&b[..], &a[1000..2000]].concat();
        for at in (100..900).step_by(37) {
            assert_eq!(lump(a, 1000 + at, 50, 1), lump(&other, 200 + at, 50, 1))
        }
        let all: Vec<f64> = (0..a.len()).step_by(60).map(|at| lump(a, at, 50, 1)).collect();
        let mean = all.iter().sum::<f64>() / all.len() as f64;
        let variance = all.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / all.len() as f64;
        assert!(mean.abs() < 0.4 && (0.5..1.6).contains(&variance), "{mean} {variance}");
    }

    #[test]
    fn transcripts_find_their_place_in_the_genome() {
        let o = |plus| Origin { contig: "c".into(), plus, exons: vec![(99, 199), (899, 999), (2000, 2010)] };
        // The example of the design, and the same on the other strand.
        assert_eq!(o(true).places(50, 150), [(149, 199), (899, 949)]);
        assert_eq!(o(true).places(0, 210), [(99, 199), (899, 999), (2000, 2010)]);
        assert_eq!(o(false).places(0, 5), [(2005, 2010)]);
        assert_eq!(o(false).places(5, 115), [(194, 199), (899, 999), (2000, 2005)]);
        assert_eq!(o(true).places(100, 200), [(899, 999)]);
    }

    #[test]
    fn built_in_libraries_are_sound() {
        for (run, bacteria) in [None].into_iter().chain((0..40).map(Some)).flat_map(|x| [(x, false), (x, true)]) {
            let l = Library::new(run, bacteria);
            assert!(
                l.gc.len() == 101
                    && l.places.len() == PARTS * (SIZES.len() + 1)
                    && l.ends.iter().all(|e| e.len() == 4 * cuts::AROUND)
            );
            let all = l.insert.iter().chain(&l.gc).chain(&l.places).chain(l.ends.iter().flatten()).chain(&l.lumps);
            assert!(l.primers.iter().all(|x| x.len() == 6 && x.iter().all(|x| (0.0..0.6).contains(x))));
            assert!(all.clone().all(|x| (0.0..1e6).contains(x)) && l.insert[0] == 0.0 && l.offers(300, true) > 0.0);
        }
    }
}
