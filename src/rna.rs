//! Bulk RNA. Transcripts and their abundance come from the user. How a library breaks transcripts into fragments was
//! learned from public runs and is the same for every machine, see `Library`.

use crate::engine::{Genome, Place};
use crate::fasta::{self, complement, gc_percent, Contig};
use crate::illumina::cuts;
use crate::problem::Problem;
use crate::rng::Rng;
use crate::Result;
use serde::{Deserialize, Serialize};
use std::collections::HashMap;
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

/// All transcripts of a job. Those that are not expressed keep their length and lose their bases.
pub struct Transcripts {
    pub contigs: Vec<Contig>,
    pub lengths: Vec<usize>,
    pub tpm: Vec<f64>,
    /// From an annotation only.
    pub genes: Vec<String>,
    origins: Vec<Origin>,
}

impl Transcripts {
    /// Reads the sequences of the transcripts themselves.
    pub fn listed(path: &Path, expression: &Path) -> Result<Self> {
        let contigs = fasta::named(path, "transcriptome")?;
        let mut names = HashMap::new();
        for (i, c) in contigs.iter().enumerate() {
            names.insert(c.name.clone(), i);
        }
        // GENCODE writes gene and other names behind the first bar.
        for (i, c) in contigs.iter().enumerate() {
            names.entry(short(&c.name).into()).or_insert(i);
        }
        let tpm = abundance(expression, &names, contigs.len(), path)?;
        let lengths = contigs.iter().map(|c| c.seq.len()).collect();
        Ok(Transcripts { contigs, lengths, tpm, genes: Vec::new(), origins: Vec::new() })
    }

    /// Puts transcripts together from the exons of an annotation.
    pub fn annotated(reference: &Path, annotation: &Path, expression: &Path) -> Result<Self> {
        let (mut ids, mut genes, mut origins, mut names) = (Vec::new(), Vec::new(), Vec::<Origin>::new(), HashMap::new());
        let (mut input, mut line, mut number) = (fasta::open(annotation, "annotation")?, String::new(), 0);
        let wrong = |number: usize, why: &str| {
            Problem::new("Cannot read the annotation")
                .file(annotation)
                .fact("Line", number)
                .cause(why)
                .advice("Use a GTF file, plain or gzip, with the transcript_id of every exon.")
        };
        while {
            line.clear();
            number += 1;
            input.read_line(&mut line).map_err(|e| wrong(number, &e.to_string()))? > 0
        } {
            if line.starts_with('#') || line.trim().is_empty() {
                continue;
            }
            let x: Vec<&str> = line.trim_end().split('\t').collect();
            let [contig, _, "exon", from, to, _, strand, _, about] = x[..] else {
                if x.len() != 9 {
                    return Err(wrong(number, "it does not have nine columns").into());
                }
                continue;
            };
            let Some(id) = tag(about, "transcript_id").filter(|x| !x.is_empty()) else {
                return Err(wrong(number, "the exon has no transcript_id. GFF3 files cannot be used").into());
            };
            let (Ok(from), Ok(to), true) = (from.parse::<usize>(), to.parse::<usize>(), ["+", "-"].contains(&strand)) else {
                return Err(wrong(number, "place or strand of the exon is invalid").into());
            };
            if from == 0 || to < from {
                return Err(wrong(number, "the exon ends before it starts").into());
            }
            let i = *names.entry(id.to_string()).or_insert_with(|| {
                ids.push(id.to_string());
                genes.push(tag(about, "gene_id").unwrap_or("").to_string());
                origins.push(Origin { contig: contig.into(), plus: strand == "+", exons: Vec::new() });
                ids.len() - 1
            });
            if origins[i].contig != contig || origins[i].plus != (strand == "+") {
                return Err(wrong(number, &format!("the exons of {id} lie on different sequences or strands")).into());
            }
            // Ensembl keeps the version apart, while the names in its FASTA files have it.
            if let (0, Some(v)) = (origins[i].exons.len(), tag(about, "transcript_version")) {
                names.entry(format!("{id}.{v}")).or_insert(i);
            }
            origins[i].exons.push((from - 1, to));
        }
        if ids.is_empty() {
            return Err(wrong(number - 1, "it holds no exon").into());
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
        let tpm = abundance(expression, &names, ids.len(), annotation)?;
        let genome = fasta::read(reference)?;
        let found: HashMap<&str, &Contig> = genome.iter().map(|c| (&c.name[..], c)).collect();
        let mut contigs = Vec::with_capacity(ids.len());
        for ((id, o), &tpm) in ids.into_iter().zip(&origins).zip(&tpm) {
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
        Ok(Transcripts { contigs, lengths: origins.iter().map(Origin::len).collect(), tpm, genes, origins })
    }

    pub fn expressed(&self) -> usize {
        self.tpm.iter().filter(|&&x| x > 0.0).count()
    }

    /// Table of the fragments that every transcript gave.
    pub fn counts(&self, counts: &[u64], out: &mut impl Write) -> std::io::Result<()> {
        let gene = |i: usize| self.genes.get(i).map_or(String::new(), |g| format!("\t{g}"));
        writeln!(out, "transcript_id{}\tlength\ttpm\tcount", if self.genes.is_empty() { "" } else { "\tgene_id" })?;
        for (i, c) in self.contigs.iter().enumerate() {
            let n = counts.get(i).unwrap_or(&0);
            writeln!(out, "{}{}\t{}\t{}\t{n}", c.name, gene(i), self.lengths[i], self.tpm[i])?
        }
        Ok(())
    }
}

/// Value of an attribute of a GTF line.
fn tag<'a>(about: &'a str, name: &str) -> Option<&'a str> {
    about.split(';').find_map(|x| x.trim().strip_prefix(name)?.strip_prefix(' ')).map(|x| x.trim().trim_matches('"'))
}

fn short(name: &str) -> &str {
    name.split('|').next().unwrap_or(name)
}

/// TPM of every transcript, from a table of Salmon, Kallisto, RSEM or the user. Those that the table lacks have none.
fn abundance(path: &Path, names: &HashMap<String, usize>, n: usize, transcripts: &Path) -> Result<Vec<f64>> {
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
    let (Some(id), Some(tpm)) = (column(&["Name", "target_id", "transcript_id"]), column(&["TPM", "tpm"])) else {
        let why = if head.contains(&"gene_id") {
            "it holds genes and not transcripts"
        } else {
            "its first line does not name the columns"
        };
        return Err(wrong(1, why.into()).into());
    };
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
            .advice("Use the transcripts that the table was made with, or take these rows out of it.")
            .into());
    }
    let out: Vec<f64> = out.into_iter().map(|x| x.unwrap_or(0.0)).collect();
    if out.iter().all(|&x| x == 0.0) {
        return Err(Problem::new("No transcript is expressed").file(path).advice("At least one TPM must be above 0.").into());
    }
    Ok(out)
}

/// Equal parts of a transcript that differ in how often fragments start there.
pub const PARTS: usize = 20;
/// Transcripts up to these lengths behave alike, and all longer ones.
pub const SIZES: [usize; 4] = [1000, 2000, 4000, 8000];
/// No fragment is this many times as frequent as the usual one.
const TOP: f64 = 16.0;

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
}

/// The usual library, and those of single runs.
#[derive(Serialize, Deserialize)]
struct Libraries {
    usual: Library,
    runs: Vec<Library>,
}

impl Library {
    /// The usual one, or with a seed that of a single run.
    pub fn new(run: Option<u64>) -> Self {
        let mut all: Libraries = serde_json::from_str(include_str!("rna.json")).expect("a sound file");
        match run {
            Some(seed) => all.runs.swap_remove(Rng::new(!seed, 7).below(all.runs.len())),
            None => all.usual,
        }
    }

    /// Fragments that a transcript of `n` bases offers. Longer ones offer more, and all count as often as their length occurs.
    fn offers(&self, n: usize) -> f64 {
        self.insert.iter().enumerate().take(n + 1).skip(1).map(|(f, &w)| w as f64 * (n - f + 1) as f64).sum::<f64>()
            / self.insert.iter().map(|&w| w as f64).sum::<f64>()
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
}

impl<'a> Rna<'a> {
    pub fn new(transcripts: &'a Transcripts, library: Library, strand: Strand) -> Result<Self> {
        // Two transcripts of equal abundance give fragments in proportion to what they offer.
        let longest = transcripts.lengths.iter().max().map_or(0, |&n| n.min(library.insert.len()));
        let offers: Vec<f64> = (0..=longest).map(|n| library.offers(n)).collect();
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
        Ok(Rna { transcripts, library, strand, genome, insert })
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
            let mut x = rng.unit() * row.iter().map(|&w| w as f64).sum::<f64>();
            let part = row.iter().position(|&w| {
                x -= w as f64;
                x < 0.0
            });
            let along = (part.unwrap_or(PARTS - 1) as f64 + rng.unit()) / PARTS as f64;
            let start = place.start + ((along * (place.len - size + 1) as f64) as usize).min(place.len - size);
            let seq = &place.contig.seq;
            found = Some((place, start, size));
            let weight = cuts::weight(&l.ends[0], seq, start, true)
                * cuts::weight(&l.ends[1], seq, start + size, false)
                * l.gc[gc_percent(&seq[start..start + size]).unwrap_or(50)] as f64;
            if rng.unit() * TOP < weight {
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
