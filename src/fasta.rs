use crate::problem::Problem;
use crate::Result;
use flate2::read::MultiGzDecoder;
use std::collections::HashSet;
use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::ops::Range;
use std::path::Path;

/// A reference sequence. Whatever a job has to know about its bases is found while the file is read, so that nobody has to
/// look at the whole genome again.
pub struct Contig {
    pub name: String,
    pub seq: Vec<u8>,
    /// Stretches of known bases, in order.
    pub known: Vec<Range<usize>>,
}

impl Contig {
    pub fn new(name: String, seq: Vec<u8>) -> Self {
        let mut known = Vec::new();
        note(&mut known, &seq, 0);
        Contig { name, seq, known }
    }

    /// Adds a line of the file.
    fn add(&mut self, line: &[u8]) {
        let at = self.seq.len();
        self.seq.extend(line.iter().map(|b| match b & 0xDF {
            b @ (b'A' | b'C' | b'G' | b'T') => b,
            _ => b'N',
        }));
        note(&mut self.known, &self.seq[at..], at);
    }

    pub fn longest(&self) -> usize {
        self.known.iter().map(|r| r.len()).max().unwrap_or(0)
    }

    /// Gaps of up to 50 bases that end before a known base, and the known bases.
    fn gaps(&self) -> (usize, usize) {
        let ends = std::iter::once(0).chain(self.known.iter().map(|k| k.end));
        (
            ends.zip(&self.known).filter(|(end, k)| (1..=50).contains(&(k.start - end))).count(),
            self.known.iter().map(|k| k.len()).sum(),
        )
    }
}

/// Notes the known bases of a piece that starts at `at`.
fn note(known: &mut Vec<Range<usize>>, piece: &[u8], at: usize) {
    let mut add = |r: Range<usize>| match known.last_mut() {
        _ if r.is_empty() => {}
        Some(last) if last.end == r.start => last.end = r.end,
        _ => known.push(r),
    };
    // Nearly every line has no unknown base. Looking at all of it is faster than stopping early.
    if !piece.iter().fold(false, |x, &b| x | (b == b'N')) {
        return add(at..at + piece.len());
    }
    let mut i = 0;
    for stretch in piece.split(|&b| b == b'N') {
        add(at + i..at + i + stretch.len());
        i += stretch.len() + 1;
    }
}

/// Opens a plain or gzip text. `what` is its option, with a blank or not.
pub fn open(path: &Path, what: &str) -> Result<Box<dyn BufRead>> {
    let mut magic = [0; 2];
    let (n, file) = File::open(path).and_then(|mut f| Ok((f.read(&mut magic)?, f))).map_err(|e| {
        let option = what.split(' ').next().unwrap_or(what);
        Problem::new(format!("Cannot open the {what}")).file(path).cause(e).advice(format!("Check the path given to --{option}."))
    })?;
    let file = std::io::Cursor::new(magic[..n].to_vec()).chain(file);
    Ok(if magic == [0x1f, 0x8b] {
        Box::new(BufReader::with_capacity(1 << 20, MultiGzDecoder::new(file)))
    } else {
        Box::new(BufReader::with_capacity(1 << 20, file))
    })
}

/// Plain or gzip FASTA, upper case, everything except ACGT stored as N.
pub fn read(path: &Path) -> Result<Vec<Contig>> {
    named(path, "reference")
}

/// The same, where `what` tells which file it is.
pub fn named(path: &Path, what: &str) -> Result<Vec<Contig>> {
    let damaged = |e: std::io::Error| {
        Problem::new(format!("Cannot read the {what}"))
            .file(path)
            .cause(e)
            .advice("The file seems damaged or cut short. Get a fresh copy.")
    };
    let mut input = open(path, what)?;
    let mut contigs: Vec<Contig> = Vec::new();
    let mut names = HashSet::new();
    let mut line = Vec::new();
    while {
        line.clear();
        input.read_until(b'\n', &mut line).map_err(damaged)? > 0
    } {
        while line.last().is_some_and(|b| b.is_ascii_whitespace()) {
            line.pop();
        }
        if line.first() == Some(&b'>') {
            let name = String::from_utf8_lossy(&line[1..]).split_whitespace().next().unwrap_or("").to_string();
            if name.is_empty() || !names.insert(name.clone()) {
                let (fault, advice) = if name.is_empty() {
                    ("has no name", "Write a name behind every '>'.")
                } else {
                    ("occurs twice", "Give every sequence a name of its own. Pass haplotypes as separate files.")
                };
                return Err(Problem::new(format!("A {what} sequence {fault}"))
                    .file(path)
                    .fact("Sequence", format!("number {}, '{name}'", contigs.len() + 1))
                    .advice(advice)
                    .into());
            }
            // Growing leaves up to as much room again unused.
            if let Some(c) = contigs.last_mut() {
                c.seq.shrink_to_fit()
            }
            contigs.push(Contig::new(name, Vec::new()));
        } else if let Some(c) = contigs.last_mut() {
            c.add(&line);
        } else if !line.is_empty() {
            return Err(Problem::new(format!("The {what} is not FASTA"))
                .file(path)
                .cause("it does not start with '>'")
                .advice("Use a FASTA file, plain or gzip.")
                .into());
        }
    }
    if contigs.iter().all(|c| c.seq.is_empty()) {
        return Err(Problem::new(format!("The {what} holds no sequence"))
            .file(path)
            .advice("Use a FASTA file with at least one sequence.")
            .into());
    }
    if let Some(c) = contigs.last_mut() {
        c.seq.shrink_to_fit()
    }
    Ok(contigs)
}

/// A0 C1 G2 T3, anything else 4.
#[inline]
pub fn code(b: u8) -> usize {
    const CODES: [u8; 256] = {
        let mut x = [4; 256];
        let mut i = 0;
        while i < 4 {
            x[b"ACGT"[i] as usize] = i as u8;
            i += 1
        }
        x
    };
    CODES[b as usize] as usize
}

#[inline]
pub fn complement(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        _ => b'N',
    }
}

/// Whether known variants are masked, as short stretches of N at least every 50,000 bases. Whatever else differs from
/// such a reference is an error, even when it recurs in many reads.
pub fn masks_variants(reference: &[Contig]) -> bool {
    let (short, known) = reference.iter().map(Contig::gaps).fold((0, 0), |x, g| (x.0 + g.0, x.1 + g.1));
    short >= 100 && short * 50_000 >= known
}

/// Length of the homopolymer containing each base.
pub fn runs(seq: &[u8], out: &mut Vec<u8>) {
    out.clear();
    let mut i = 0;
    while i < seq.len() {
        let n = seq[i..].iter().take_while(|&&b| b == seq[i]).count();
        out.resize(i + n, n.min(255) as u8);
        i += n;
    }
}

pub fn gc_percent(seq: &[u8]) -> Option<usize> {
    let (mut gc, mut n) = (0, 0);
    for &b in seq {
        gc += (b == b'G' || b == b'C') as usize;
        n += (b != b'N') as usize;
    }
    (n * 2 > seq.len()).then(|| (gc * 100 + n / 2) / n)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn known_stretches_are_found_across_lines() {
        let mut c = Contig::new("x".into(), Vec::new());
        for line in ["nnAC", "GT", "", "acRgt", "NN", "A"] {
            c.add(line.as_bytes())
        }
        assert_eq!((&c.seq[..], &c.known[..]), (&b"NNACGTACNGTNNA"[..], &[2..8, 9..11, 13..14][..]));
        assert_eq!(c.known, Contig::new("y".into(), c.seq.clone()).known);
        assert_eq!((c.longest(), c.gaps()), (6, (3, 9)));
    }

    #[test]
    fn masked_variants_are_recognised() {
        let genome = |gap: usize, every: usize| {
            let seq = (0..200).flat_map(|_| [vec![b'A'; every], vec![b'N'; gap]].concat()).collect();
            vec![Contig::new("x".into(), seq)]
        };
        assert!(masks_variants(&genome(11, 1000)));
        assert!(!masks_variants(&genome(1000, 1000))); // gaps in the assembly
        assert!(!masks_variants(&genome(11, 60_000)));
        assert!(!masks_variants(&genome(0, 1000)));
    }
}
