//! Bulk RNA. Transcripts and their abundance come from the user. How a library breaks transcripts into fragments was
//! learned from public runs and is the same for every machine, see `Library`.

use crate::engine::{Genome, Place};
use crate::fasta::{self, complement, gc_percent, Contig};
use crate::illumina::cuts;
use crate::problem::Problem;
use crate::rng::Rng;
use crate::uneven::{mix, normal};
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
    /// Whether the TPM follow the rule of RSEM, see `Library::offers`.
    pub rsem: bool,
    /// From an annotation only.
    pub genes: Vec<String>,
    origins: Vec<Origin>,
}

impl Transcripts {
    /// Reads the sequences of the transcripts themselves.
    pub fn listed(path: &Path, expression: &Path) -> Result<Self> {
        let mut contigs = fasta::named(path, "transcriptome")?;
        let mut names = HashMap::new();
        for (i, c) in contigs.iter().enumerate() {
            names.insert(c.name.clone(), i);
        }
        // GENCODE writes gene and other names behind the first bar.
        for (i, c) in contigs.iter().enumerate() {
            names.entry(short(&c.name).into()).or_insert(i);
        }
        let (tpm, rsem) = abundance(expression, &names, contigs.len(), path)?;
        let lengths = contigs.iter().map(|c| c.seq.len()).collect();
        for (c, _) in contigs.iter_mut().zip(&tpm).filter(|x| *x.1 == 0.0) {
            *c = Contig::new(std::mem::take(&mut c.name), Vec::new())
        }
        Ok(Transcripts { contigs, lengths, tpm, rsem, genes: Vec::new(), origins: Vec::new() })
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
        let (tpm, rsem) = abundance(expression, &names, ids.len(), annotation)?;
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
        Ok(Transcripts { contigs, lengths: origins.iter().map(Origin::len).collect(), tpm, rsem, genes, origins })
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

/// TPM of every transcript, from a table of Salmon, Kallisto, RSEM or the user, and whether it is from RSEM. Transcripts
/// that the table lacks have none.
fn abundance(path: &Path, names: &HashMap<String, usize>, n: usize, transcripts: &Path) -> Result<(Vec<f64>, bool)> {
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
            .advice("Use the transcripts that the table was made with, or take these rows out of it.")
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
            let mut x = rng.unit() * row.iter().map(|&w| w as f64).sum::<f64>();
            let part = row.iter().position(|&w| {
                x -= w as f64;
                x < 0.0
            });
            let along = (part.unwrap_or(PARTS - 1) as f64 + rng.unit()) / PARTS as f64;
            let start = place.start + ((along * (place.len - size + 1) as f64) as usize).min(place.len - size);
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
        }
    }

    fn some(sizes: &[usize], tpm: &[f64]) -> Transcripts {
        let mut rng = Rng::new(9, 0);
        let mut seq = |n: usize| (0..n).map(|_| b"ACGT"[rng.below(4)]).collect::<Vec<u8>>();
        let contigs = sizes.iter().enumerate().map(|(i, &n)| Contig::new(format!("t{i}"), seq(n))).collect();
        let (lengths, tpm) = (sizes.to_vec(), tpm.to_vec());
        Transcripts { contigs, lengths, tpm, rsem: false, genes: Vec::new(), origins: Vec::new() }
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
            assert_eq!(abundance(&path, &HashMap::from([("a".into(), 0)]), 1, &path).unwrap(), (vec![5.0], rsem));
        }
        std::fs::remove_file(&path).unwrap();
    }

    #[test]
    fn fragments_take_the_length_asked_for() {
        let t = some(&[5000], &[1.0]);
        for wanted in [60.0, 180.0, 1000.0] {
            let mut library = Library::new(None);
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
        for run in [None].into_iter().chain((0..40).map(Some)) {
            let l = Library::new(run);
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
