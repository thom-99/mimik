//! Primary alignments and the small statistics every trainer needs.

use crate::fasta::Contig;
use crate::model::About;
use crate::problem::Problem;
use crate::Result;
use noodles::bam;
use noodles::sam::alignment::record::{cigar::op::Kind, data::field::Value};
use std::collections::HashMap;
use std::path::Path;

pub const MAX_INSERT: usize = 3000;
/// Largest quality that FASTQ can hold.
pub const MAX_PHRED: u8 = 93;

/// One primary alignment. Sequence and quality keep the BAM's reference orientation.
#[derive(Default)]
pub struct Read {
    pub name: u64,
    pub contig: usize,
    pub start: usize,
    pub mapq: u8,
    pub reverse: bool,
    pub mate: usize,
    /// Faces its mate on the same sequence. The aligner's own proper flag rejects long fragments.
    pub inward: bool,
    pub template: i32,
    pub hard: bool,
    pub seq: Vec<u8>,
    pub qual: Vec<u8>,
    pub ops: Vec<(Kind, usize)>,
    pub fold: Option<Fold>,
}

/// A read that went on along the opposite strand after the end of its molecule. Common in nanopore data.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Fold {
    /// Length of the second part relative to the first.
    pub ratio: f32,
    /// Reference bases missed at the turn.
    pub skip: usize,
    /// Mean quality of the second part.
    pub quality: f64,
}

impl Read {
    /// Qualities of the bases between clipped ends.
    pub fn aligned(&self) -> &[u8] {
        let (a, b) = soft(&self.ops);
        &self.qual[a..self.qual.len() - b]
    }

    /// Reads a fold off the only other alignment, given as name, position, strand, CIGAR, ... in the SA tag.
    fn fold(&self, contig: &str, other: &str) -> Option<Fold> {
        let x: Vec<&str> = other.strip_suffix(';').unwrap_or(other).split(',').collect();
        if self.hard || x.len() != 6 || x[0] != contig || (x[2] == "-") == self.reverse {
            return None;
        }
        let (mut size, mut ops) = (0, Vec::new());
        for c in x[3].chars() {
            match c.to_digit(10) {
                Some(d) => size = usize::checked_mul(size, 10)?.checked_add(d as usize)?,
                None => ops.push((std::mem::take(&mut size), c)),
            }
        }
        let clip = |o: Option<&(usize, char)>| o.filter(|o| "SH".contains(o.1)).map_or(0, |o| o.0);
        let total = self.seq.len();
        // Read and reference intervals of both parts, the read in reading direction.
        let part = |reverse: bool, (a, b): (usize, usize), start: usize, size: usize| {
            let (a, b) = if reverse { (b, a) } else { (a, b) };
            (a, total.saturating_sub(b), start, start + size, reverse)
        };
        let start = x[1].parse::<usize>().ok()?.checked_sub(1)?;
        let size = ops.iter().filter(|o| "MDN=X".contains(o.1)).try_fold(0, |a: usize, o| a.checked_add(o.0))?;
        start.checked_add(size)?;
        let own = self.ops.iter().filter(|o| o.0.consumes_reference()).map(|o| o.1).sum();
        let mut parts = [
            part(self.reverse, soft(&self.ops), self.start, own),
            part(!self.reverse, (clip(ops.first()), clip(ops.last())), start, size),
        ];
        parts.sort_by_key(|p| p.0);
        let [one, two] = parts;
        if one.3.min(two.3) + 200 < one.2.max(two.2) || two.0 >= two.1 || one.1 <= one.0 {
            return None;
        }
        let skip = if one.4 { two.2.saturating_sub(one.2) } else { one.3.saturating_sub(two.3) };
        let quality = if self.reverse { &self.qual[total - two.1..total - two.0] } else { &self.qual[two.0..two.1] };
        Some(Fold {
            ratio: ((two.1 - two.0) as f32 / (one.1 - one.0) as f32).min(1.0),
            skip: skip.min(1000),
            quality: mean(quality),
        })
    }
}

/// Soft-clipped bases at both ends of an alignment.
fn soft(ops: &[(Kind, usize)]) -> (usize, usize) {
    let clip = |o: Option<&(Kind, usize)>| o.filter(|o| o.0 == Kind::SoftClip).map_or(0, |o| o.1);
    (clip(ops.first()), if ops.len() > 1 { clip(ops.last()) } else { 0 })
}

/// Shows every usable primary alignment to `visit`. Whatever could lead outside a read or its contig is refused here.
/// `seen` hears now and then how much of the file is done.
pub fn scan(
    path: &Path,
    reference: &[Contig],
    paired: bool,
    mut seen: impl FnMut(f64),
    mut visit: impl FnMut(&Read) -> Result<()>,
) -> Result<()> {
    let size = std::fs::metadata(path).map_or(1, |m| m.len()).max(1) as f64;
    let mut reader = bam::io::reader::Builder.build_from_path(path).map_err(|e| unopened(path, e))?;
    let header = reader.read_header().map_err(|e| unread(path, e))?;
    let known: HashMap<&str, usize> = reference.iter().enumerate().map(|(i, c)| (&c.name[..], i)).collect();
    let mut ids = Vec::new();
    for (name, info) in header.reference_sequences() {
        let name = name.to_string();
        let id = known.get(&name[..]).copied();
        if let Some(i) = id {
            let (want, got) = (usize::from(info.length()), reference[i].seq.len());
            if want != got {
                return Err(Problem::new("The reference does not match the BAM")
                    .fact("Sequence", &name)
                    .fact("In the BAM", format!("{want} bases"))
                    .fact("In the reference", format!("{got} bases"))
                    .advice("Use the FASTA that the reads were aligned to.")
                    .into());
            }
        }
        ids.push(id.ok_or(name));
    }
    let mut r = Read::default();
    let mut record = bam::Record::default();
    for n in 1.. {
        if reader.read_record(&mut record).map_err(|e| unread(path, e))? == 0 {
            break;
        }
        if n % 1024 == 0 {
            seen(reader.get_ref().virtual_position().compressed() as f64 / size)
        }
        let flags = record.flags();
        if flags.is_secondary() || flags.is_supplementary() || flags.is_duplicate() || flags.is_qc_fail() || flags.is_unmapped() {
            continue;
        }
        if flags.is_segmented() != paired {
            let (what, advice) = if paired {
                (
                    "The BAM contains single-end reads",
                    "Train on paired Illumina reads. For long reads give --platform pacbio or nanopore.",
                )
            } else {
                (
                    "The BAM contains paired reads, which long reads never are",
                    "Train on one kind of reads at a time. For Illumina give --platform illumina.",
                )
            };
            return Err(Problem::new(what).file(path).advice(advice).into());
        }
        let (Some(id), Some(start)) = (record.reference_sequence_id(), record.alignment_start()) else { continue };
        let damaged = |why: String| {
            Problem::new("The BAM is damaged")
                .file(path)
                .fact("Read", record.name().map_or("without a name".into(), |n| n.to_string()))
                .cause(why)
                .advice("Align the reads again or get a fresh copy.")
        };
        let id = id.map_err(|e| damaged(e.to_string()))?;
        r.contig = match ids.get(id) {
            Some(Ok(i)) => *i,
            Some(Err(name)) => {
                return Err(Problem::new("The reference lacks a sequence that reads align to")
                    .fact("Sequence", name)
                    .advice("Use the FASTA that the reads were aligned to.")
                    .into())
            }
            None => {
                return Err(
                    damaged(format!("it names reference sequence number {}, but the header lists {}", id + 1, ids.len())).into()
                )
            }
        };
        r.start = usize::from(start.map_err(|e| damaged(e.to_string()))?) - 1;
        // FNV-1a. Names only link mates and never reach the model.
        r.name = record
            .name()
            .map_or(0, |n| n.iter().fold(0xcbf2_9ce4_8422_2325, |h, &b| (h ^ b as u64).wrapping_mul(0x100_0000_01b3)));
        r.mapq = record.mapping_quality().map_or(0, |q| q.get());
        r.reverse = flags.is_reverse_complemented();
        r.mate = flags.is_last_segment() as usize;
        r.template = record.template_length();
        r.seq.clear();
        r.seq.extend(record.sequence().iter());
        r.qual.clear();
        r.qual.extend_from_slice(record.quality_scores().as_ref());
        let size = r.template.unsigned_abs() as usize;
        // Below one read length the mates overlap completely and the sign carries no orientation.
        r.inward = !flags.is_mate_unmapped()
            && r.reverse != flags.is_mate_reverse_complemented()
            && (1..=MAX_INSERT).contains(&size)
            && ((r.template > 0) != r.reverse || size <= r.seq.len());
        r.ops.clear();
        for op in record.cigar().iter() {
            let op = op?;
            if !op.is_empty() {
                r.ops.push((op.kind(), op.len()))
            }
        }
        // Reads that a primer trimmer clipped from end to end keep their place but hold nothing.
        if !r.ops.iter().any(|(k, _)| k.consumes_read() && k.consumes_reference()) {
            continue;
        }
        r.hard = r.ops.iter().any(|(k, _)| *k == Kind::HardClip);
        // The format marks missing qualities by 255.
        if r.qual.len() != r.seq.len() || r.seq.is_empty() || r.qual[0] == u8::MAX {
            return Err(Problem::new("The BAM has reads without base qualities")
                .file(path)
                .advice("Align reads from FASTQ, not FASTA. Mimik learns from the qualities.")
                .into());
        }
        if let Some(q) = r.qual.iter().find(|&&q| q > MAX_PHRED) {
            return Err(damaged(format!("it has a base quality of {q}, above {MAX_PHRED}")).into());
        }
        let sum = |uses: fn(&Kind) -> bool| r.ops.iter().filter(|(k, _)| uses(k)).map(|(_, n)| n).sum::<usize>();
        let (own, span) = (sum(|k| k.consumes_read()), sum(|k| k.consumes_reference()));
        if own != r.seq.len() {
            return Err(damaged(format!("its CIGAR describes {own} bases, but it has {}", r.seq.len())).into());
        }
        let size = reference[r.contig].seq.len();
        if r.start + span > size {
            return Err(damaged(format!("it aligns past the end of {}, which has {size} bases", reference[r.contig].name)).into());
        }
        r.fold = match record.data().get(b"SA") {
            Some(Ok(Value::String(other))) if !paired => r.fold(&reference[r.contig].name, &other.to_string()),
            _ => None,
        };
        visit(&r)?;
    }
    Ok(())
}

pub fn mean(q: &[u8]) -> f64 {
    q.iter().map(|&x| x as f64).sum::<f64>() / q.len() as f64
}

/// Edges that split a histogram of reads into `n` parts. The lowest parts are the smallest, because few very poor
/// reads hold a large part of all errors.
pub fn split(seen: &[u64], n: usize) -> Vec<usize> {
    let total: u64 = seen.iter().sum();
    let (mut sum, mut cuts) = (0, Vec::new());
    for (i, &x) in seen.iter().enumerate() {
        sum += x;
        while cuts.len() < n - 1 && sum as f64 > total as f64 * ((cuts.len() + 1) as f64 / n as f64).powi(2) {
            cuts.push(i)
        }
    }
    cuts
}

/// Part of `split` that holds a mean quality counted in steps of 1/64.
pub fn part(cuts: &[usize], mean: f64) -> usize {
    cuts.partition_point(|&c| (mean * 64.0) as usize > c)
}

pub fn normalise(row: &mut [f32]) {
    let total: f32 = row.iter().sum();
    if total > 0.0 {
        row.iter_mut().for_each(|x| *x /= total);
    }
}

fn unopened(path: &Path, e: std::io::Error) -> Problem {
    Problem::new("Cannot open the BAM").file(path).cause(e).advice("Check the path given to --bam.")
}

fn unread(path: &Path, e: std::io::Error) -> Problem {
    Problem::new("Cannot read the BAM")
        .file(path)
        .cause(e)
        .advice("It is no BAM file, or damaged. Check it with: samtools quickcheck")
}

/// Instrument, chemistry and basecaller as read groups give them. PacBio and Nanopore keep the last two in descriptions.
fn about(tags: &[(String, String)]) -> About {
    let every = |values: Vec<String>| {
        let mut all: Vec<String> = values.into_iter().filter(|x| !x.is_empty()).collect();
        all.sort();
        all.dedup();
        (!all.is_empty()).then(|| all.join(", "))
    };
    let tag = |name: &str| tags.iter().filter(|x| x.0 == name).map(|x| x.1.clone()).collect::<Vec<_>>();
    let part = |name: &str| {
        tag("DS")
            .iter()
            .filter_map(|d| d.split([';', ' ']).find_map(|x| x.strip_prefix(name)?.strip_prefix('=').map(String::from)))
            .collect::<Vec<_>>()
    };
    let kits = [("BINDINGKIT", "binding"), ("SEQUENCINGKIT", "sequencing")]
        .iter()
        .filter_map(|(tag, name)| every(part(tag)).map(|x| format!("{name} {x}")))
        .collect::<Vec<_>>();
    About {
        instrument: every(tag("PM")),
        chemistry: (!kits.is_empty()).then(|| kits.join(", ")),
        basecaller: every([part("basecall_model"), part("BASECALLERVERSION")].concat()),
        ..Default::default()
    }
}

/// What the header tells about the reads.
pub struct Info {
    pub about: About,
    /// Sequencing platform, or None when the read groups do not say.
    pub platform: Option<String>,
    pub sorted: bool,
    /// Bases of all reference sequences.
    pub genome: usize,
}

pub fn info(path: &Path) -> Result<Info> {
    let mut reader = bam::io::reader::Builder.build_from_path(path).map_err(|e| unopened(path, e))?;
    let header = reader.read_header().map_err(|e| unread(path, e))?;
    let sorted = header
        .header()
        .and_then(|h| h.other_fields().iter().find(|(tag, _)| tag.as_ref() == b"SO"))
        .is_some_and(|(_, v)| *v == "coordinate");
    let genome = header.reference_sequences().values().map(|x| usize::from(x.length())).sum();
    let mut found: Vec<String> = header
        .read_groups()
        .values()
        .filter_map(|g| {
            g.other_fields().iter().find(|(tag, _)| tag.as_ref() == b"PL").map(|(_, v)| match v.to_string().to_lowercase() {
                v if v == "ont" => "nanopore".into(),
                v => v,
            })
        })
        .collect();
    found.sort();
    found.dedup();
    if found.len() > 1 {
        return Err(Problem::new("The BAM mixes platforms")
            .file(path)
            .fact("Found", found.join(", "))
            .advice("Train on one platform at a time.")
            .into());
    }
    let tags: Vec<(String, String)> = header
        .read_groups()
        .values()
        .flat_map(|g| g.other_fields().iter().map(|(t, v)| (String::from_utf8_lossy(t.as_ref()).into_owned(), v.to_string())))
        .collect();
    Ok(Info { about: about(&tags), platform: found.pop(), sorted, genome })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn read_groups_describe_the_run() {
        let tags = |x: &[(&str, &str)]| about(&x.iter().map(|(a, b)| (a.to_string(), b.to_string())).collect::<Vec<_>>());
        let a = tags(&[
            ("PM", "REVIO"),
            ("DS", "READTYPE=CCS;BINDINGKIT=102-739-100;SEQUENCINGKIT=102-118-800;BASECALLERVERSION=5.0"),
            ("PM", "REVIO"),
            ("PU", "m1"),
        ]);
        assert_eq!(
            (a.instrument.as_deref(), a.chemistry.as_deref(), a.basecaller.as_deref()),
            (Some("REVIO"), Some("binding 102-739-100, sequencing 102-118-800"), Some("5.0"))
        );
        let a = tags(&[
            ("DS", "basecall_model=dna_r10.4.1_hac@v5.0.0 runid=7f"),
            ("DS", "runid=8 basecall_model=dna_r10.4.1_sup@v5.0.0"),
        ]);
        assert_eq!((a.instrument, a.basecaller.as_deref()), (None, Some("dna_r10.4.1_hac@v5.0.0, dna_r10.4.1_sup@v5.0.0")));
    }

    #[test]
    fn folds_are_read_off_the_other_alignment() {
        // 100 bases forward up to position 200, then the last 40 of them but 10 again in reverse.
        let qual = [vec![40; 100], vec![20; 40]].concat();
        let r = Read {
            start: 100,
            seq: vec![b'A'; 140],
            qual,
            ops: vec![(Kind::Match, 100), (Kind::SoftClip, 40)],
            ..Default::default()
        };
        let fold = Some(Fold { ratio: 0.4, skip: 10, quality: 20.0 });
        assert_eq!(r.fold("c", "c,151,-,40M100S,60,0;"), fold);
        assert_eq!(r.aligned(), &[40; 100]);
        // The same molecule from the other strand.
        let qual = [vec![20; 40], vec![40; 100]].concat();
        let r = Read {
            start: 100,
            reverse: true,
            seq: vec![b'A'; 140],
            qual,
            ops: vec![(Kind::SoftClip, 40), (Kind::Match, 100)],
            ..Default::default()
        };
        assert_eq!(r.fold("c", "c,111,+,100S40M,60,0;"), fold);
        // Another strand, place or number of parts is no fold.
        for other in [
            "c,111,-,100S40M,60,0;",
            "d,111,+,100S40M,60,0;",
            "c,900,+,100S40M,60,0;",
            "c,111,+,100S40M,60,0;c,1,+,100S40M,60,0;",
        ] {
            assert_eq!(r.fold("c", other), None);
        }
        // Numbers without end are no place either.
        assert_eq!(r.fold("c", "c,111,+,99999999999999999999999S40M,60,0;"), None);
        assert_eq!(r.fold("c", "c,18446744073709551615,+,100S40M,60,0;"), None);
    }

    #[test]
    fn splits_are_finer_at_the_bottom() {
        let seen = vec![1; 1000];
        assert_eq!(split(&seen, 4), [62, 250, 562]);
        assert_eq!((part(&[20], 20.0 / 64.0), part(&[20], 21.0 / 64.0)), (0, 1));
        // One value that holds everything leaves the lower parts empty.
        assert_eq!(split(&[0, 5], 3), [1, 1]);
    }
}
