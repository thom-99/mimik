//! The tool as a user runs it, on small synthetic data.

use mimik::fasta::complement;
use mimik::illumina::{entries, simulate::SLOTS, Illumina, ADAPTER, CLEAN, EXTRAS, FALLS, LEVELS, RUN, SPANS};
use mimik::model::{About, Model, Profile};
use mimik::net::Net;
use mimik::rng::Rng;
use std::fs;
use std::io::{Read, Write};
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

struct Dir(PathBuf);

impl Dir {
    fn new(name: &str) -> Self {
        let d = std::env::temp_dir().join(format!("mimik-{name}-{}", std::process::id()));
        let _ = fs::remove_dir_all(&d);
        fs::create_dir_all(&d).unwrap();
        Dir(d)
    }
    fn at(&self, name: &str) -> PathBuf {
        self.0.join(name)
    }
    fn names(&self) -> Vec<String> {
        let mut x: Vec<String> = fs::read_dir(&self.0).unwrap().map(|f| f.unwrap().file_name().into_string().unwrap()).collect();
        x.sort();
        x
    }
}

impl Drop for Dir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn mimik(dir: &Dir, args: &str) -> Output {
    Command::new(std::env::var("MIMIK").unwrap_or(env!("CARGO_BIN_EXE_mimik").into()))
        .args(args.split_whitespace())
        .current_dir(&dir.0)
        .output()
        .unwrap()
}

fn said(o: &Output) -> String {
    String::from_utf8_lossy(&o.stderr).into_owned()
}

fn genome(n: usize, seed: u64) -> Vec<u8> {
    let mut rng = Rng::new(seed, 0);
    (0..n).map(|_| b"ACGT"[rng.below(4)]).collect()
}

fn turned(seq: &[u8]) -> Vec<u8> {
    seq.iter().rev().map(|&b| complement(b)).collect()
}

/// A model that makes no errors and draws fragments of `sizes` with equal weight.
fn perfect(lengths: Vec<usize>, sizes: std::ops::Range<usize>) -> Illumina {
    let k = 3;
    let mut insert = vec![0.0; sizes.end];
    insert[sizes].fill(1.0);
    let mut clean = vec![0.0; 2 * LEVELS * CLEAN];
    clean.chunks_mut(CLEAN).for_each(|x| x[0] = 1.0);
    let mut fall = vec![0.0; 2 * LEVELS * (FALLS + 1)];
    fall.chunks_mut(FALLS + 1).for_each(|x| x[FALLS] = 1.0);
    Illumina {
        reads: 1,
        mean_identity: 1.0,
        adapter: ADAPTER.map(|a| a.to_vec()),
        net: Net::new(entries(lengths[0], k), EXTRAS, k, &mut Rng::new(1, 0)),
        lengths,
        insert,
        gc: vec![1.0; 101],
        uneven: [0.0; 3],
        site: Default::default(),
        lift: [1e-12; 2],
        tilt: vec![1.0; SLOTS * k],
        level: vec![1.0; SPANS * LEVELS * LEVELS],
        clean,
        fall,
        alphabet: vec![2, 23, 37],
        no_call: vec![0.0; k],
        ins: vec![0.0; RUN],
        del: vec![0.0; RUN],
        ins_size: vec![1.0],
        del_size: vec![1.0],
        flaws: Vec::new(),
        exact: false,
        own: Vec::new(),
        due: Vec::new(),
        last: Vec::new(),
        pairs: Vec::new(),
        suits: Vec::new(),
        cuts: Vec::new(),
        numbers: Vec::new(),
        dark: Vec::new(),
        copies: 0.0,
    }
}

fn save(dir: &Dir, name: &str, m: Illumina) {
    Model::new(Default::default(), Profile::Illumina(m)).save(&dir.at(name)).unwrap()
}

struct Record {
    name: String,
    start: usize,
    end: usize,
    plus: bool,
    seq: Vec<u8>,
    qual: Vec<u8>,
}

fn unzip(path: &Path) -> String {
    let mut text = String::new();
    flate2::read::MultiGzDecoder::new(fs::File::open(path).unwrap()).read_to_string(&mut text).unwrap();
    text
}

fn records(path: &Path) -> Vec<Record> {
    let text = unzip(path);
    let lines: Vec<&str> = text.lines().collect();
    lines
        .chunks(4)
        .map(|x| {
            let f: Vec<&str> = x[0].split(' ').collect();
            let (a, b) = f[2].rsplit_once(':').unwrap().1.split_once('-').unwrap();
            Record {
                name: f[0].into(),
                start: a.parse::<usize>().unwrap() - 1,
                end: b.parse().unwrap(),
                plus: f[3] == "strand=+",
                seq: x[1].into(),
                qual: x[3].into(),
            }
        })
        .collect()
}

/// The depth that the tool states after a run.
fn stated(o: &Output) -> f64 {
    let text = said(o);
    let line = text.lines().rfind(|l| l.contains("Coverage")).unwrap_or_else(|| panic!("{text}"));
    line.split_whitespace().last().unwrap().trim_end_matches(['x', '×']).parse().unwrap()
}

#[test]
fn reads_have_the_requested_length_and_origin() {
    let d = Dir::new("length");
    let g = genome(200_000, 1);
    fs::write(d.at("g.fa"), [b">c\n", &g[..], b"\n"].concat()).unwrap();
    save(&d, "m.mimik", perfect(vec![60, 59, 50], 200..300));
    for length in [60, 59, 50] {
        for threads in [1, 3] {
            let o = mimik(&d, &format!("dna --reference g.fa --model m.mimik --coverage 6x --read-length {length} --seed 7 --threads {threads} --output r{length}-{threads}"));
            assert!(o.status.success(), "{}", said(&o));
            let mates = ["R1", "R2"].map(|m| records(&d.at(&format!("r{length}-{threads}_{m}.fastq.gz"))));
            assert_eq!(mates[0].len(), mates[1].len());
            let mut bases = 0;
            for (one, two) in mates[0].iter().zip(&mates[1]) {
                assert_eq!((&one.name, one.plus), (&two.name, !two.plus));
                for r in [one, two] {
                    assert_eq!((r.seq.len(), r.qual.len(), r.end - r.start), (length, length, length));
                    let source = &g[r.start..r.end];
                    assert!(
                        r.seq == if r.plus { source.to_vec() } else { turned(source) },
                        "{} does not match its origin",
                        r.name
                    );
                    bases += r.seq.len();
                }
            }
            let depth = bases as f64 / g.len() as f64;
            assert!((depth - 6.0).abs() < 0.01 && (stated(&o) - depth).abs() < 0.006, "{length}: {depth} {}", said(&o));
        }
        for m in ["R1", "R2"] {
            assert!(
                unzip(&d.at(&format!("r{length}-1_{m}.fastq.gz"))) == unzip(&d.at(&format!("r{length}-3_{m}.fastq.gz"))),
                "threads change the reads"
            )
        }
    }
    // A length that was never learned gives the beginnings of the longest reads.
    let mut m = perfect(vec![60, 59, 50], 200..300);
    (m.lift, m.fall) = ([1.0; 2], vec![1.0; 2 * LEVELS * (FALLS + 1)]);
    save(&d, "wrong.mimik", m);
    for (n, coverage) in [(60, 6.0), (35, 3.5)] {
        assert!(mimik(
            &d,
            &format!("dna --reference g.fa --model wrong.mimik --coverage {coverage} --read-length {n} --seed 7 --output w{n}")
        )
        .status
        .success())
    }
    for m in ["R1", "R2"] {
        let [long, short] = [60, 35].map(|n| records(&d.at(&format!("w{n}_{m}.fastq.gz"))));
        assert_eq!(long.len(), short.len());
        assert!(long.iter().zip(&short).all(|(a, b)| a.seq[..35] == b.seq && a.qual[..35] == b.qual && b.end - b.start == 35));
        assert!(
            short.iter().any(|x| x.seq != if x.plus { g[x.start..x.end].to_vec() } else { turned(&g[x.start..x.end]) }),
            "no errors to compare"
        );
    }
    for n in [0, 61] {
        let o = mimik(&d, &format!("dna --reference g.fa --model m.mimik --coverage 1x --read-length {n} --output x"));
        assert!(
            !o.status.success() && said(&o).contains("Unsupported read length") && said(&o).contains("1 to 60 bp"),
            "{}",
            said(&o)
        );
    }
}

#[test]
fn single_ends_are_the_first_reads_of_twice_as_many_pairs() {
    let d = Dir::new("single");
    let g = genome(100_000, 4);
    fs::write(d.at("g.fa"), [b">c\n", &g[..], b"\n"].concat()).unwrap();
    // Some fragments are shorter than a read, some molecules are read twice.
    let mut m = perfect(vec![100], 60..300);
    m.copies = 0.2;
    save(&d, "m.mimik", m);
    for (name, more) in [
        ("pairs", "--coverage 40x"),
        ("one", "--coverage 20x --ends single --threads 1"),
        ("three", "--coverage 20x --ends single --threads 3"),
        ("short", "--coverage 40x --ends paired --read-length 70"),
        ("one-short", "--coverage 20x --ends single --read-length 70"),
    ] {
        let o = mimik(&d, &format!("dna --reference g.fa --model m.mimik --seed 7 --output {name} {more}"));
        assert!(o.status.success(), "{}", said(&o));
        assert!((stated(&o) - if name.starts_with("one") || name == "three" { 20.0 } else { 40.0 }).abs() < 0.5, "{}", said(&o));
        assert_eq!(said(&o).contains("Read pairs"), !more.contains("single"), "{}", said(&o));
        assert_eq!(d.at(&format!("{name}.fastq.gz")).exists(), more.contains("single"));
        assert_eq!(d.at(&format!("{name}_R2.fastq.gz")).exists(), !more.contains("single"));
    }
    let file = |name: &str| fs::read(d.at(&format!("{name}.fastq.gz"))).unwrap();
    assert!(file("one") == file("three") && file("one") == file("pairs_R1") && file("one-short") == file("short_R1"));
}

#[test]
fn copies_change_no_other_read() {
    let d = Dir::new("copies");
    let g = genome(20_000, 3);
    fs::write(d.at("g.fa"), [b">c\n", &g[..], b"\n"].concat()).unwrap();
    save(&d, "m.mimik", perfect(vec![60], 200..300));
    for (name, more) in
        [("plain", ""), ("copies", "--copies 0.3 --threads 1"), ("again", "--copies 0.3 --threads 3"), ("none", "--copies 0")]
    {
        let o = mimik(&d, &format!("dna --reference g.fa --model m.mimik --coverage 60x --seed 7 --output {name} {more}"));
        assert!(o.status.success(), "{}", said(&o));
    }
    let text = |name: &str| ["R1", "R2"].map(|m| unzip(&d.at(&format!("{name}_{m}.fastq.gz"))));
    assert!(text("copies") == text("again") && text("plain") == text("none"));
    let (plain, copies) = (text("plain"), text("copies"));
    for (plain, copies) in plain.iter().zip(&copies) {
        let [plain, copies] = [plain, copies].map(|x| x.lines().collect::<Vec<_>>());
        assert_eq!(plain.len(), copies.len());
        let (mut n, mut before) = (0, ("", ""));
        for (a, b) in plain.chunks(4).zip(copies.chunks(4)) {
            let (name, place) = b[0].split_once(' ').unwrap();
            match place.split_once(" copy=") {
                // A copy lies where the pair before it does, which may be a copy as well.
                Some((place, of)) => {
                    n += 1;
                    assert!(place == before.1 && (before.0[1..] == *of || copies.contains(&format!("@{of} {place}").as_str())))
                }
                None => assert_eq!(a, b),
            }
            before = (name, place.split_once(" copy=").map_or(place, |x| x.0));
        }
        assert!((n as f64 * 4.0 / plain.len() as f64 - 0.3).abs() < 0.03, "{n}");
    }
    let o = mimik(&d, "dna --reference g.fa --model m.mimik --coverage 1x --copies 1.5 --output x");
    assert!(!o.status.success() && said(&o).contains("share from 0 to 0.9"), "{}", said(&o));
}

#[test]
fn every_stretch_gets_its_depth() {
    let d = Dir::new("stretches");
    // Fragments may be shorter than a read, and must still not come from where reads do not fit.
    save(&d, "m.mimik", perfect(vec![50], 20..300));
    let sizes = [60_000, 40, 45, 60, 80, 120, 200, 5_000].map(|n| vec![n; (4_000 / n).max(1)]).concat();
    let (mut seq, mut at) = (Vec::new(), Vec::new());
    for (i, &n) in sizes.iter().enumerate() {
        at.push(seq.len()..seq.len() + n);
        seq.extend(genome(n, i as u64));
        seq.extend([b'N'; 7]);
    }
    fs::write(d.at("g.fa"), [b">c\n", &seq[..], b"\n"].concat()).unwrap();
    let o = mimik(&d, "dna --reference g.fa --model m.mimik --coverage 200x --seed 5 --output r");
    assert!(o.status.success() && (stated(&o) - 200.0).abs() < 2.0, "{}", said(&o));
    let mut bases = std::collections::BTreeMap::<usize, [usize; 2]>::new();
    at.iter().for_each(|r| bases.entry(r.len()).or_default()[1] += r.len());
    for m in ["R1", "R2"] {
        for x in records(&d.at(&format!("r_{m}.fastq.gz"))) {
            let r = at.iter().find(|r| r.start <= x.start && x.end <= r.end).expect("a read across a gap");
            bases.get_mut(&r.len()).unwrap()[0] += x.end - x.start;
        }
    }
    for (n, [read, all]) in bases {
        let depth = read as f64 / all as f64;
        assert!((depth - if n < 50 { 0.0 } else { 200.0 }).abs() < 20.0, "{depth:.1}x on stretches of {n} bases");
    }
}

#[test]
fn adapters_do_not_count_as_depth() {
    let d = Dir::new("adapter");
    let g = genome(100_000, 2);
    fs::write(d.at("g.fa"), [b">c\n", &g[..], b"\n"].concat()).unwrap();
    // Half of the fragments end before the read does.
    save(&d, "m.mimik", perfect(vec![100], 20..180));
    let o = mimik(&d, "dna --reference g.fa --model m.mimik --coverage 20x --seed 3 --output r");
    assert!(o.status.success(), "{}", said(&o));
    let all: Vec<Record> = ["R1", "R2"].iter().flat_map(|m| records(&d.at(&format!("r_{m}.fastq.gz")))).collect();
    let mut bases = 0;
    for (i, r) in all.iter().enumerate() {
        let n = r.end - r.start;
        let source = &g[r.start..r.end];
        let source = if r.plus { source.to_vec() } else { turned(source) };
        assert_eq!(r.seq[..n], source);
        let rest = (100 - n).min(12);
        assert_eq!(r.seq[n..n + rest], ADAPTER[(i >= all.len() / 2) as usize][..rest]);
        bases += n;
    }
    let depth = bases as f64 / g.len() as f64;
    assert!((stated(&o) - depth).abs() < 0.006, "{depth} {}", said(&o));
    assert!((depth - 20.0).abs() < 0.3, "asked for 20x, genomic bases give {depth:.2}x");
}

/// Depth of every contig and haplotype, by the origins that the reads state.
fn depths(d: &Dir, haplotypes: &[Vec<(&str, Vec<u8>)>]) -> Vec<Vec<f64>> {
    let mut bases: Vec<Vec<usize>> = haplotypes.iter().map(|h| vec![0; h.len()]).collect();
    for mate in ["R1", "R2"] {
        for line in unzip(&d.at(&format!("r_{mate}.fastq.gz"))).lines().step_by(4) {
            let f: Vec<&str> = line.split(' ').collect();
            let hap = f[1].trim_start_matches("hap=").parse::<usize>().unwrap() - 1;
            let (name, span) = f[2].trim_start_matches("ref=").rsplit_once(':').unwrap();
            let (a, b) = span.split_once('-').unwrap();
            let (a, b) = (a.parse::<usize>().unwrap() - 1, b.parse::<usize>().unwrap());
            let i = haplotypes[hap].iter().position(|c| c.0 == name).unwrap();
            assert!(!haplotypes[hap][i].1[a..b].contains(&b'N'), "{line}");
            bases[hap][i] += b - a;
        }
    }
    bases
        .iter()
        .zip(haplotypes)
        .map(|(b, h)| b.iter().zip(h).map(|(&b, c)| b as f64 / c.1.iter().filter(|&&x| x != b'N').count() as f64).collect())
        .collect()
}

fn fasta(contigs: &[(&str, Vec<u8>)]) -> Vec<u8> {
    contigs.iter().flat_map(|(n, s)| [b">", n.as_bytes(), b"\n", s, b"\n"].concat()).collect()
}

#[test]
fn fragmented_references_get_the_depth_asked_for() {
    let d = Dir::new("fragments");
    save(&d, "m.mimik", perfect(vec![50], 200..300));
    let gap = |n: usize| vec![b'N'; n];
    // Contigs shorter than any fragment, a gap in the middle, and dust that no read fits on.
    let one = || {
        let mut x = vec![("long", genome(60_000, 11)), ("gaps", [genome(30_000, 12), gap(5_000), genome(30_000, 13)].concat())];
        x.extend(["s1", "s2", "s3", "s4"].iter().enumerate().map(|(i, n)| (*n, genome(150, 20 + i as u64))));
        x
    };
    let dust: Vec<String> = (0..500).map(|i| format!("d{i}")).collect();
    let mut dusty = one();
    dusty.extend(dust.iter().enumerate().map(|(i, n)| (&n[..], genome(40, 100 + i as u64))));
    let other = vec![("long", genome(40_000, 14))];
    fs::write(d.at("a.fa"), fasta(&dusty)).unwrap();
    fs::write(d.at("b.fa"), fasta(&other)).unwrap();
    let o = mimik(&d, "dna --reference a.fa --model m.mimik --coverage 40x --seed 3 --output r --quiet");
    assert!(o.status.success(), "{}", said(&o));
    // 20,000 of 140,600 known bases, which is worth a warning even when quiet.
    assert!(said(&o).contains("500") && said(&o).contains("14.2%"), "{}", said(&o));
    let seen = depths(&d, &[dusty.clone()]);
    assert!(seen[0][..2].iter().all(|x| (x - 40.0).abs() < 1.5) && seen[0][6..].iter().all(|&x| x == 0.0), "{:?}", &seen[0][..7]);
    let small = seen[0][2..6].iter().sum::<f64>() / 4.0;
    // Whole contigs of 150 bases, read by 50 from either end. Their share of bases gives them as many pairs as 40x takes.
    assert!((small - 40.0).abs() < 8.0, "{small}");
    // Two haplotypes share the depth, and each lends what it has.
    let o = mimik(&d, "dna --reference a.fa b.fa --model m.mimik --coverage 40x --seed 3 --output r --overwrite");
    assert!(o.status.success(), "{}", said(&o));
    let total = |h: &[(&str, Vec<u8>)]| {
        h.iter().filter(|c| c.1.len() >= 50).map(|c| c.1.iter().filter(|&&b| b != b'N').count()).sum::<usize>() as f64
    };
    let (x, y) = (total(&dusty), total(&other));
    let seen = depths(&d, &[dusty, other]);
    let mean = (seen[0][0] * 60_000.0 + seen[0][1] * 60_000.0 + seen[1][0] * 40_000.0) / ((x + y) / 2.0);
    assert!((mean - 40.0).abs() < 1.0 && (stated(&o) - 40.0).abs() < 0.6, "{mean} {}", said(&o));
    fs::write(d.at("c.fa"), fasta(&[("d", genome(40, 1))])).unwrap();
    let o = mimik(&d, "dna --reference c.fa --model m.mimik --coverage 1x --output x");
    assert!(o.status.code() == Some(1) && said(&o).contains("50"), "{}", said(&o));
}

/// One raw BAM record. Lets tests write what no aligner should.
#[derive(Clone)]
struct Raw {
    id: i32,
    start: i32,
    flag: u16,
    ops: Vec<(u8, u32)>,
    size: i32,
    name: String,
    seq: Vec<u8>,
    qual: Vec<u8>,
}

const M: u8 = 0;
const S: u8 = 4;

fn bam(path: &Path, order: &str, platform: &str, contigs: &[(&str, usize)], reads: &[Raw]) {
    let mut out = noodles::bgzf::io::Writer::new(fs::File::create(path).unwrap());
    let mut text = format!("@HD\tVN:1.6\tSO:{order}\n");
    contigs.iter().for_each(|(n, l)| text += &format!("@SQ\tSN:{n}\tLN:{l}\n"));
    text += &format!("@RG\tID:1\tSM:s\tPL:{platform}\n");
    let mut x = b"BAM\x01".to_vec();
    x.extend((text.len() as u32).to_le_bytes());
    x.extend(text.as_bytes());
    x.extend((contigs.len() as u32).to_le_bytes());
    for (n, l) in contigs {
        x.extend((n.len() as u32 + 1).to_le_bytes());
        x.extend(n.as_bytes());
        x.push(0);
        x.extend((*l as u32).to_le_bytes());
    }
    out.write_all(&x).unwrap();
    for r in reads {
        x.clear();
        for v in [r.id, r.start] {
            x.extend(v.to_le_bytes())
        }
        x.extend([r.name.len() as u8 + 1, 60]);
        x.extend(4680u16.to_le_bytes());
        x.extend((r.ops.len() as u16).to_le_bytes());
        x.extend(r.flag.to_le_bytes());
        x.extend((r.seq.len() as u32).to_le_bytes());
        for v in [if r.flag & 1 > 0 { r.id } else { -1 }, if r.flag & 1 > 0 { r.start } else { -1 }, r.size] {
            x.extend(v.to_le_bytes())
        }
        x.extend(r.name.as_bytes());
        x.push(0);
        for (op, n) in &r.ops {
            x.extend((n << 4 | *op as u32).to_le_bytes())
        }
        let code = |b: Option<&u8>| b.map_or(0, |b| b"=ACMGRSVTWYHKDBN".iter().position(|x| x == b).unwrap() as u8);
        x.extend(r.seq.chunks(2).map(|c| code(c.first()) << 4 | code(c.get(1))));
        x.extend(&r.qual);
        out.write_all(&(x.len() as u32).to_le_bytes()).unwrap();
        out.write_all(&x).unwrap();
    }
    out.finish().unwrap();
}

/// Perfectly mapped reads of `size` bases with a wrong base now and then, over `span` of a contig.
fn long_reads(g: &[u8], id: i32, span: std::ops::Range<usize>, size: usize, step: usize, rng: &mut Rng) -> Vec<Raw> {
    (span.start..span.end - size)
        .step_by(step)
        .enumerate()
        .map(|(i, start)| {
            let mut seq = g[start..start + size].to_vec();
            let mut qual: Vec<u8> = (0..size).map(|_| 20 + 10 * rng.below(3) as u8).collect();
            for _ in 0..size / 100 {
                let p = rng.below(size);
                seq[p] = b"ACGT"[rng.below(4)];
                qual[p] = 10
            }
            Raw {
                id,
                start: start as i32,
                flag: 16 * (i as u16 % 2),
                ops: vec![(M, size as u32)],
                size: 0,
                name: format!("c{id}r{i}"),
                seq,
                qual,
            }
        })
        .collect()
}

#[test]
fn damaged_alignments_are_refused_with_a_reason() {
    let d = Dir::new("damaged");
    let g = genome(30_000, 3);
    fs::write(d.at("g.fa"), [b">c\n", &g[..], b"\n"].concat()).unwrap();
    let good = long_reads(&g, 0, 0..8_000, 300, 28, &mut Rng::new(1, 1));
    let run = |change: &dyn Fn(&mut Raw)| {
        let mut reads = good.clone();
        change(&mut reads[5]);
        bam(&d.at("x.bam"), "coordinate", "ONT", &[("c", g.len())], &reads);
        let long = mimik(&d, "train --reference g.fa --bam x.bam --output x.mimik --threads 1 --overwrite");
        reads.iter_mut().for_each(|r| r.flag |= 0x1 | 0x40);
        bam(&d.at("x.bam"), "coordinate", "ILLUMINA", &[("c", g.len())], &reads);
        let short = mimik(&d, "train --reference g.fa --bam x.bam --output x.mimik --threads 1 --overwrite");
        [long, short]
    };
    let cases: [(&dyn Fn(&mut Raw), &str); 6] = [
        (&|r| r.id = 4, "reference sequence number"),
        (&|r| r.ops = vec![(M, 350)], "CIGAR"),
        (&|r| r.ops = vec![(M, 250)], "CIGAR"),
        (&|r| r.start = 29_900, "past the end"),
        (&|r| r.qual.fill(255), "without base qualities"),
        (&|r| r.qual[3] = 120, "above 93"),
    ];
    for (change, reason) in cases {
        for o in run(change) {
            // 101 would be a crash.
            assert!(
                o.status.code() == Some(1) && said(&o).contains(reason),
                "expected '{reason}', got {:?}: {}",
                o.status.code(),
                said(&o)
            );
        }
    }
    assert!(d.names().iter().all(|n| !n.contains("mimik")), "{:?}", d.names());
}

#[test]
fn reads_that_show_nothing_change_nothing() {
    let d = Dir::new("nothing");
    let g = genome(30_000, 3);
    fs::write(d.at("g.fa"), [b">c\n", &g[..], b"\n"].concat()).unwrap();
    let mut rng = Rng::new(1, 1);
    let mut reads = long_reads(&g, 0, 0..8_000, 300, 5, &mut rng);
    // Clipped from end to end, without a CIGAR and with an empty step. Valid enough to be passed over.
    reads[5].ops = vec![(S, 300)];
    reads[6].ops.clear();
    reads[7].ops = vec![(M, 100), (1, 0), (M, 200)];
    // One read in ten lies alone, where nobody can tell its errors from variants.
    reads.extend(
        long_reads(&g, 0, 10_000..30_000, 300, 130, &mut rng).into_iter().map(|r| Raw { name: r.name.clone() + "x", ..r }),
    );
    bam(&d.at("x.bam"), "coordinate", "ONT", &[("c", g.len())], &reads);
    let o = mimik(&d, "train --reference g.fa --bam x.bam --output x.mimik --threads 2");
    assert!(o.status.success(), "{}", said(&o));
    let Profile::Nanopore(m) = Model::load(&d.at("x.mimik")).unwrap().profile else { panic!("wrong platform") };
    assert_eq!(m.reads as usize, reads.len() - 2);
    // Three bases of 300 were drawn anew, of which a quarter stayed as they were.
    assert!((m.mean_identity - 0.9925).abs() < 0.002, "{}", m.mean_identity);
    // It keeps the quality courses of real reads. Models of format 20 had none, longer stretches, and still work.
    assert!(m.stretch < 500 && m.courses.iter().any(|x| !x.is_empty()));
    // PacBio models do the same with a mean over more bases.
    bam(&d.at("p.bam"), "coordinate", "PACBIO", &[("c", g.len())], &reads);
    let o = mimik(&d, "train --reference g.fa --bam p.bam --output p.mimik --threads 2");
    assert!(o.status.success(), "{}", said(&o));
    let Profile::Pacbio(p) = Model::load(&d.at("p.mimik")).unwrap().profile else { panic!("wrong platform") };
    assert!(p.stretch == 100 && p.courses.iter().any(|x| !x.is_empty()));
    let mut text = String::new();
    flate2::read::GzDecoder::new(fs::File::open(d.at("x.mimik")).unwrap()).read_to_string(&mut text).unwrap();
    let with = |change: &dyn Fn(&mut serde_json::Value)| {
        let mut v: serde_json::Value = serde_json::from_str(&text).unwrap();
        change(&mut v);
        let mut out = flate2::write::GzEncoder::new(fs::File::create(d.at("y.mimik")).unwrap(), flate2::Compression::fast());
        out.write_all(v.to_string().as_bytes()).unwrap();
        out.finish().unwrap();
        Model::load(&d.at("y.mimik")).map_err(|e| e.to_string())
    };
    let old = with(&|v| {
        v["format"] = 20.into();
        let tables = v["profile"].as_object_mut().unwrap();
        tables.remove("stretch");
        tables.remove("courses");
    });
    let Profile::Nanopore(old) = old.unwrap().profile else { panic!("wrong platform") };
    assert!(old.stretch == 500 && old.courses.is_empty());
    let o = mimik(&d, "dna --reference g.fa --model y.mimik --coverage 1x --output y");
    assert!(o.status.success(), "{}", said(&o));
    // Even the lowest depth gives a file that can be read, with a word about it.
    save(&d, "s.mimik", perfect(vec![50], 100..200));
    for (model, files) in [("x", &["z.fastq.gz"][..]), ("s", &["z_R1.fastq.gz", "z_R2.fastq.gz"])] {
        let o = mimik(&d, &format!("dna --reference g.fa --model {model}.mimik --coverage 0.000001 --output z --quiet"));
        assert!(o.status.success() && said(&o).contains("instead of 0.000001"), "{}", said(&o));
        for f in files {
            assert_eq!(records(&d.at(f)).len(), 1)
        }
    }
    let cases: [&dyn Fn(&mut serde_json::Value); 5] = [
        &|v| v["format"] = 19.into(),
        &|v| v["format"] = 23.into(),
        &|v| v["profile"]["stretch"] = 0.into(),
        &|v| v["profile"]["courses"] = vec![vec![vec![1u8]]].into(), // not one list for each read group
        &|v| v["profile"]["courses"][3] = vec![vec![99u8]].into(),   // no such level
    ];
    for (i, change) in cases.iter().enumerate() {
        assert!(with(change).is_err(), "case {i}")
    }
}

#[test]
fn short_reads_are_learned_and_written() {
    let d = Dir::new("short");
    let g = genome(20_000, 3);
    fs::write(d.at("g.fa"), [b">c\n", &g[..], b"\n"].concat()).unwrap();
    let mut rng = Rng::new(1, 1);
    let mut reads = Vec::new();
    for i in 0..10_000 {
        let size = 150 + rng.below(100);
        let at = rng.below(g.len() - size);
        // Every third molecule is hard to see in the first half of either read. The second halves are as poor in reads
        // of their own.
        let dim = rng.below(3) == 0;
        for second in [false, true] {
            let late = rng.below(3) == 0;
            // The left end is read forwards. Every other pair has its first read there.
            let left = second == (i % 2 == 1);
            let start = if left { at } else { at + size - 60 };
            let source = g[start..start + 60].to_vec();
            let mut seq = if left { source } else { turned(&source) };
            let mut qual: Vec<u8> =
                (0..60).map(|c| if rng.below(10) < if [dim, late][c / 30] { 6 } else { 1 } { 25 } else { 37 }).collect();
            // The last letter is often that of the cycle before.
            if rng.below(10) < 3 {
                seq[59] = seq[58]
            }
            if !left {
                seq = turned(&seq);
                qual.reverse()
            }
            let flag = 0x1 | 0x2 | if second { 0x80 } else { 0x40 } | if left { 0x20 } else { 0x10 };
            reads.push(Raw {
                id: 0,
                start: start as i32,
                flag,
                ops: vec![(M, 60)],
                size: if left { size as i32 } else { -(size as i32) },
                name: format!("r{i}"),
                seq,
                qual,
            });
        }
    }
    reads.sort_by_key(|r| r.start);
    bam(&d.at("x.bam"), "coordinate", "ILLUMINA", &[("c", g.len())], &reads);
    let o = mimik(&d, "train --reference g.fa --bam x.bam --output x.mimik --threads 4");
    assert!(o.status.success(), "{}", said(&o));
    let o = mimik(&d, "dna --reference g.fa --model x.mimik --coverage 40x --seed 3 --output y");
    assert!(o.status.success(), "{}", said(&o));
    // A shorter read is the beginning of a long one, and does not end like it.
    let o = mimik(&d, "dna --reference g.fa --model x.mimik --coverage 39.3333333x --read-length 59 --seed 3 --output z");
    assert!(o.status.success(), "{}", said(&o));
    // Both reads of a pair are poor in the same place, and the end of a read says nothing about its beginning.
    let halves: Vec<Vec<[f64; 2]>> = ["R1", "R2"]
        .iter()
        .map(|m| {
            records(&d.at(&format!("y_{m}.fastq.gz")))
                .iter()
                .map(|r| [&r.qual[..30], &r.qual[30..]].map(|q| q.iter().map(|&x| x as f64).sum()))
                .collect()
        })
        .collect();
    let link = |a: &dyn Fn(usize) -> f64, b: &dyn Fn(usize) -> f64| {
        let n = halves[0].len();
        let mean = |x: &dyn Fn(usize) -> f64| (0..n).map(x).sum::<f64>() / n as f64;
        let (p, q) = (mean(a), mean(b));
        mean(&|i| (a(i) - p) * (b(i) - q)) / (mean(&|i| (a(i) - p).powi(2)) * mean(&|i| (b(i) - q).powi(2))).sqrt()
    };
    let (starts, within) = (link(&|i| halves[0][i][0], &|i| halves[1][i][0]), link(&|i| halves[1][i][0], &|i| halves[1][i][1]));
    assert!(starts > 0.5 && within.abs() < 0.25, "{starts} {within}");
    for m in ["R1", "R2"] {
        let reads = records(&d.at(&format!("y_{m}.fastq.gz")));
        let short = records(&d.at(&format!("z_{m}.fastq.gz")));
        assert!(
            short.len() == reads.len() && short.iter().zip(&reads).all(|(a, b)| a.seq == b.seq[..59] && a.qual == b.qual[..59])
        );
        let (mut last, mut copied, mut other) = (0, 0, 0);
        for r in &reads {
            let source = if r.plus { g[r.start..r.end].to_vec() } else { turned(&g[r.start..r.end]) };
            assert_eq!((source.len(), r.seq.len()), (60, 60));
            other += (0..59).filter(|&i| r.seq[i] != source[i]).count();
            if r.seq[59] != source[59] {
                last += 1;
                copied += (r.seq[59] == r.seq[58]) as usize
            }
        }
        // Three of ten copy, of which a quarter are right by chance. So few reads teach the copying in part; chance
        // would be a third.
        let share = last as f64 / reads.len() as f64;
        assert!((share - 0.225).abs() < 0.04 && copied as f64 > 0.6 * last as f64, "{m}: {share} {copied} of {last}");
        assert!(other < reads.len() / 50, "{m}: {other} errors elsewhere in {} reads", reads.len());
    }
    // A training can start from a model, also from one of reads that are a little longer.
    let mut cut: Vec<Raw> = reads
        .iter()
        .map(|r| {
            // The machine stopped a cycle earlier.
            let (n, back) = (r.seq.len() - 1, r.flag & 0x10 != 0);
            let kept = if back { 1..n + 1 } else { 0..n };
            Raw {
                start: r.start + back as i32,
                ops: vec![(M, n as u32)],
                seq: r.seq[kept.clone()].to_vec(),
                qual: r.qual[kept].to_vec(),
                name: r.name.clone(),
                ..*r
            }
        })
        .collect();
    cut.sort_by_key(|r| r.start);
    bam(&d.at("cut.bam"), "coordinate", "ILLUMINA", &[("c", g.len())], &cut);
    let o = mimik(&d, "train --reference g.fa --bam cut.bam --start x.mimik --output on.mimik --threads 4");
    assert!(o.status.success() && said(&o).contains("started from x"), "{}", said(&o));
    let on = Model::load(&d.at("on.mimik")).unwrap();
    assert_eq!(on.made.unwrap().start.as_deref(), Some("x"));
    let Profile::Illumina(on) = on.profile else { panic!("wrong platform") };
    assert_eq!((on.lengths[0], &on.alphabet[..]), (59, &[25, 37][..]));
    assert!(mimik(&d, "dna --reference g.fa --model on.mimik --coverage 5x --output on").status.success());
    // The model it started from is an input, so it is never replaced.
    let before = fs::read(d.at("x.mimik")).unwrap();
    assert!(!mimik(&d, "train --reference g.fa --bam cut.bam --start x.mimik --output x.mimik --overwrite").status.success());
    assert_eq!(fs::read(d.at("x.mimik")).unwrap(), before);
    // Models of other qualities are refused with a reason.
    save(&d, "other.mimik", perfect(vec![60], 100..200));
    let o = mimik(&d, "train --reference g.fa --bam cut.bam --start other.mimik --output no.mimik");
    assert!(
        !o.status.success() && said(&o).contains("its base qualities are not those of the reads") && !d.at("no.mimik").exists(),
        "{}",
        said(&o)
    );
}

#[test]
fn poor_reads_and_ends_of_adapters_look_as_learned() {
    let d = Dir::new("ends");
    let g = genome(20_000, 5);
    fs::write(d.at("g.fa"), [b">c\n", &g[..], b"\n"].concat()).unwrap();
    const LEN: usize = 80;
    let adapters = [b"AGATCGGAAGAGCACACGTCTGAA", b"AGATCGGAAGAGCGTCGTGTAGGG"];
    let mut rng = Rng::new(2, 1);
    let mut reads = Vec::new();
    for i in 0..10_000 {
        let size = 40 + rng.below(100);
        let at = rng.below(g.len() - size);
        for second in [false, true] {
            let (left, known) = (second == (i % 2 == 1), size.min(LEN));
            let start = if left { at } else { at + size - known };
            let mut seq = if left { g[start..start + known].to_vec() } else { turned(&g[start..start + known]) };
            let mut qual = vec![37; known];
            // Every tenth read has exactly five wrong letters, the others none.
            if rng.below(10) == 0 {
                let mut wrong = Vec::new();
                while wrong.len() < 5 {
                    let c = rng.below(known);
                    if !wrong.contains(&c) {
                        wrong.push(c)
                    }
                }
                for c in wrong {
                    seq[c] = loop {
                        let b = b"ACGT"[rng.below(4)];
                        if b != seq[c] {
                            break b;
                        }
                    };
                    qual[c] = 12
                }
            }
            // After the adapter the machine sees nothing, and four of ten letters are A.
            for t in 0..LEN - known {
                seq.push(if t < 24 {
                    adapters[second as usize][t]
                } else if rng.below(10) < 4 {
                    b'A'
                } else {
                    b"CGT"[rng.below(3)]
                });
                qual.push(if t < 24 { 37 } else { 12 });
            }
            let mut ops = vec![(M, known as u32)];
            if known < LEN {
                ops.push((S, (LEN - known) as u32))
            }
            if !left {
                seq = turned(&seq);
                qual.reverse();
                ops.reverse()
            }
            let flag = 0x1 | 0x2 | if second { 0x80 } else { 0x40 } | if left { 0x20 } else { 0x10 };
            reads.push(Raw {
                id: 0,
                start: start as i32,
                flag,
                ops,
                size: if left { size as i32 } else { -(size as i32) },
                name: format!("r{i}"),
                seq,
                qual,
            });
        }
    }
    reads.sort_by_key(|r| r.start);
    bam(&d.at("x.bam"), "coordinate", "ILLUMINA", &[("c", g.len())], &reads);
    let o = mimik(&d, "train --reference g.fa --bam x.bam --output x.mimik --threads 4");
    assert!(o.status.success(), "{}", said(&o));
    let o = mimik(&d, "dna --reference g.fa --model x.mimik --coverage 60x --seed 3 --output y");
    assert!(o.status.success(), "{}", said(&o));
    for (m, adapter) in ["R1", "R2"].iter().zip(adapters) {
        let (mut errors, mut dark, mut whole) = ([0usize; 81], [0usize; 2], 0);
        for r in records(&d.at(&format!("y_{m}.fastq.gz"))) {
            let source = if r.plus { g[r.start..r.end].to_vec() } else { turned(&g[r.start..r.end]) };
            let known = source.len().min(LEN);
            errors[(0..known).filter(|&i| r.seq[i] != source[i]).count()] += 1;
            if LEN - known >= 24 {
                whole += (r.seq[known..known + 24] == adapter[..]) as usize;
                for &b in &r.seq[known + 24..] {
                    dark[(b == b'A') as usize] += 1
                }
            }
        }
        let n = errors.iter().sum::<usize>() as f64;
        assert!((errors[5] as f64 / n - 0.1).abs() < 0.02 && errors[0] as f64 / n > 0.86, "{m}: {:?} of {n}", &errors[..10]);
        let share = dark[1] as f64 / (dark[0] + dark[1]) as f64;
        assert!((share - 0.4).abs() < 0.05 && whole > 0, "{m}: {share} A after {whole} whole adapters");
    }
}

#[test]
fn pairs_are_published_together_or_not_at_all() {
    let d = Dir::new("publish");
    fs::write(d.at("g.fa"), [b">c\n", &genome(20_000, 4)[..], b"\n"].concat()).unwrap();
    save(&d, "m.mimik", perfect(vec![50], 100..200));
    fs::write(d.at("r_R1.fastq.gz"), "old").unwrap();
    // The second destination cannot be replaced by a file.
    fs::create_dir(d.at("r_R2.fastq.gz")).unwrap();
    let run = "dna --reference g.fa --model m.mimik --coverage 2x --output r --overwrite";
    let o = mimik(&d, run);
    assert!(o.status.code() == Some(1) && said(&o).contains("r_R2.fastq.gz"), "{}", said(&o));
    assert_eq!(fs::read(d.at("r_R1.fastq.gz")).unwrap(), b"old", "one mate was replaced without the other");
    assert_eq!(d.names(), ["g.fa", "m.mimik", "r_R1.fastq.gz", "r_R2.fastq.gz"]);
    fs::remove_dir(d.at("r_R2.fastq.gz")).unwrap();
    assert!(mimik(&d, run).status.success());
    assert_eq!(records(&d.at("r_R1.fastq.gz")).len(), records(&d.at("r_R2.fastq.gz")).len());
    assert_eq!(d.names(), ["g.fa", "m.mimik", "r_R1.fastq.gz", "r_R2.fastq.gz"]);
}

#[test]
fn broken_models_are_refused() {
    let d = Dir::new("model");
    fs::write(d.at("g.fa"), [b">c\n", &genome(20_000, 5)[..], b"\n"].concat()).unwrap();
    save(&d, "good.mimik", perfect(vec![50, 40], 100..200));
    let text = {
        let mut t = String::new();
        flate2::read::GzDecoder::new(fs::File::open(d.at("good.mimik")).unwrap()).read_to_string(&mut t).unwrap();
        t
    };
    let changed = |change: &dyn Fn(&mut serde_json::Value)| {
        let mut v: serde_json::Value = serde_json::from_str(&text).unwrap();
        change(&mut v["profile"]);
        let mut out = flate2::write::GzEncoder::new(fs::File::create(d.at("bad.mimik")).unwrap(), flate2::Compression::fast());
        out.write_all(v.to_string().as_bytes()).unwrap();
        out.finish().unwrap();
        mimik(&d, "dna --reference g.fa --model bad.mimik --coverage 1x --output x --overwrite --seed 1")
    };
    assert!(changed(&|_| {}).status.success());
    let zero = |v: &mut serde_json::Value, name: &str, n: usize| {
        for i in 0..n {
            v[name][i] = 0.0.into()
        }
    };
    let cases: [&dyn Fn(&mut serde_json::Value); 11] = [
        &|v| v["alphabet"] = vec![2, 23, 200].into(), // no Phred value
        &|v| v["alphabet"] = vec![23, 2, 37].into(),  // out of order
        &|v| v["alphabet"] = vec![2, 37, 37].into(),  // repeated
        &|v| v["lengths"] = vec![50, 40, 40].into(),  // repeated length
        &|v| v["ins"][3] = 1.5.into(),                // no probability
        &|v| v["no_call"][0] = 2.0.into(),
        &|v| {
            v["ins"][3] = 0.7.into();
            v["del"][3] = 0.7.into()
        }, // more than certain together
        &|v| zero(v, "clean", CLEAN), // a level without error classes
        &|v| zero(v, "fall", FALLS + 1),
        &|v| zero(v, "level", LEVELS * LEVELS),
        &|v| v["net"]["weights"][7] = 1e30.into(), // overflows to no number at all
    ];
    // Training must not save such a model either.
    let bad = Illumina { alphabet: vec![2, 23, 200], ..perfect(vec![50], 100..200) };
    assert!(
        Model::new(Default::default(), Profile::Illumina(bad)).save(&d.at("never.mimik")).is_err()
            && !d.at("never.mimik").exists()
    );
    for (i, change) in cases.iter().enumerate() {
        let o = changed(change);
        assert!(
            o.status.code() == Some(1) && said(&o).contains("Cannot use this model"),
            "case {i}: {:?} {}",
            o.status.code(),
            said(&o)
        );
    }
    // Files that are no model at all. The last one is small and unpacks to more than a model can hold.
    let packed = |text: &mut dyn Read| {
        let mut out = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
        std::io::copy(text, &mut out).unwrap();
        out.finish().unwrap()
    };
    let good = packed(&mut text.as_bytes());
    let files: [(Vec<u8>, &str); 7] = [
        (b"not packed".to_vec(), "damaged"),
        (good[..good.len() / 2].to_vec(), "damaged"),
        (packed(&mut &b"[1, 2]"[..]), "not that of a model"),
        (packed(&mut &br#"{"format":20,"mimik":"x"}"#[..]), "profile"),
        (packed(&mut &br#"{"format":3,"profile":{"platform":"illumina","tables":1}}"#[..]), "format 3 is not supported"),
        (packed(&mut text.replace("illumina", "abacus").as_bytes()), "unknown platform abacus"),
        (packed(&mut std::io::repeat(b' ').take(300 << 20)), "unpacks to more"),
    ];
    for (bytes, why) in files {
        fs::write(d.at("bad.mimik"), bytes).unwrap();
        let o = mimik(&d, "dna --reference g.fa --model bad.mimik --coverage 1x --output x --overwrite --seed 1");
        assert!(
            o.status.code() == Some(1) && said(&o).contains("Cannot use this model") && said(&o).contains(why),
            "{why}: {}",
            said(&o)
        );
    }
}

#[test]
fn models_are_listed_and_described() {
    let d = Dir::new("catalog");
    let list = |args: &str, folder: &Path| {
        Command::new(env!("CARGO_BIN_EXE_mimik"))
            .args(args.split_whitespace())
            .current_dir(&d.0)
            .env("MIMIK_MODELS", folder)
            .output()
            .unwrap()
    };
    fs::create_dir(d.at("m")).unwrap();
    save(&d, "m/short.mimik", perfect(vec![60, 59, 50], 200..300));
    let about = About { instrument: Some("Test 1".into()), licence: Some("CC0".into()), ..Default::default() };
    Model::new(about, Profile::Illumina(perfect(vec![70], 100..200))).save(&d.at("m/told.mimik")).unwrap();
    fs::write(d.at("m/broken.mimik"), "x").unwrap();
    fs::write(d.at("m/notes.txt"), "x").unwrap();
    let out = |o: &Output| String::from_utf8(o.stdout.clone()).unwrap();
    let rows = |o: &Output| out(o).lines().map(|l| l.split_whitespace().collect::<Vec<_>>().join(" ")).collect::<Vec<_>>();
    let o = list("models", &d.at("m"));
    let seen = rows(&o);
    assert!(o.status.success() && o.stderr.is_empty() && seen[0] == "MODEL PLATFORM READ LENGTH MODE", "{seen:?}");
    for row in ["broken unreadable - -", "short Illumina up to 60 bp Paired", "told Illumina up to 70 bp Paired"] {
        assert!(seen.contains(&row.into()), "{row} {seen:?}")
    }
    // By name and by path. What nobody recorded is said to be unknown.
    let told = rows(&list("models --info told", &d.at("m")));
    assert!(
        [
            "Test 1",
            "Instrument Test 1",
            "Chemistry not recorded",
            "Licence CC0",
            "Read lengths up to 2 x 70 bp (choose with --read-length), learned from 70 bp",
            "Model format 22"
        ]
        .iter()
        .all(|x| told.contains(&x.to_string())),
        "{told:?}"
    );
    assert!(rows(&list("models --info m/short.mimik", &d.at("none"))).contains(&"Instrument not recorded".to_string()));
    // The same names serve a simulation, and the reads do not depend on how the model was given.
    fs::write(d.at("g.fa"), fasta(&[("c", genome(5_000, 5))])).unwrap();
    for (model, folder, name) in [("short", "m", "a"), ("m/short.mimik", "none", "b")] {
        let o = list(&format!("dna --reference g.fa --model {model} --coverage 2x --seed 1 --output {name}"), &d.at(folder));
        assert!(o.status.success(), "{}", said(&o));
    }
    assert_eq!(fs::read(d.at("a_R1.fastq.gz")).unwrap(), fs::read(d.at("b_R1.fastq.gz")).unwrap());
    for args in [
        "dna --reference g.fa --model nothing --coverage 2x --output c",
        "train --reference g.fa --bam no.bam --start nothing --output c.mimik",
    ] {
        let o = list(args, &d.at("m"));
        assert!(o.status.code() == Some(1) && said(&o).contains("Unknown model"), "{}", said(&o));
    }
    let o = list("models --info nothing", &d.at("m"));
    assert!(o.status.code() == Some(1) && said(&o).contains("Unknown model") && said(&o).contains("short, told"), "{}", said(&o));
}

#[test]
fn errors_name_the_cause_and_a_remedy() {
    let d = Dir::new("errors");
    fs::write(d.at("g.fa"), fasta(&[("c", genome(20_000, 5))])).unwrap();
    fs::write(d.at("twice.fa"), ">a\nACGT\n>a\nACGT\n").unwrap();
    fs::write(d.at("text.fa"), "hello\n").unwrap();
    fs::write(d.at("cut.fa.gz"), &[0x1f, 0x8b, 8, 0, 0][..]).unwrap();
    fs::write(d.at("taken_R1.fastq.gz"), "mine").unwrap();
    save(&d, "m.mimik", perfect(vec![50, 40], 100..200));
    let cases = [
        ("dna --reference g.fa --model m.mimik --coverage 1x --read-length 55 --output x", 1, "Error: Unsupported read length\n  Requested   55 bp\n  Model       m.mimik\n  Supported   1 to 50 bp\n  Choose a shorter length, omit --read-length for the longest, or use a model of longer reads.\n"),
        ("dna --reference no.fa --model m.mimik --coverage 1x --output x", 1, "Error: Cannot open the reference\n  File    no.fa\n  Cause   No such file or directory\n"),
        ("dna --reference twice.fa --model m.mimik --coverage 1x --output x", 1, "occurs twice"),
        ("dna --reference text.fa --model m.mimik --coverage 1x --output x", 1, "not FASTA"),
        ("dna --reference cut.fa.gz --model m.mimik --coverage 1x --output x", 1, "damaged"),
        ("dna --reference g.fa --model no.mimik --coverage 1x --output x", 1, "Error: Unknown model\n  Requested   no.mimik\n  Known"),
        ("dna --reference g.fa --model m.mimik --coverage 1x --output taken", 1, "replace it with --overwrite"),
        ("dna --reference g.fa --model m.mimik --coverage 1x --output none/x", 1, "in a folder that exists"),
        ("dna --reference g.fa --model m.mimik --coverage 1x --output x --memory 1M", 1, "Error: Not enough memory\n  Needed"),
        ("train --reference g.fa --bam g.fa --output x.mimik", 1, "samtools quickcheck"),
        ("train --reference g.fa --bam g.fa --output x.model", 1, "such as --output x.mimik"),
        ("dna --reference g.fa --model m.mimik --coverage none --output x", 2, "use a positive depth such as 30x"),
        ("dna --reference g.fa --model m.mimik --coverage 1x --output x --memory 12", 2, "such as 12G"),
        ("dna --reference g.fa", 2, "--model"),
    ];
    let before = d.names();
    for (args, code, text) in cases {
        let o = mimik(&d, args);
        assert!(
            o.status.code() == Some(code) && said(&o).contains(text) && !said(&o).contains("os error"),
            "{args}: {:?}\n{}",
            o.status.code(),
            said(&o)
        );
        assert_eq!(d.names(), before, "{args}");
    }
}

#[test]
fn output_suits_logs_and_scripts() {
    let d = Dir::new("quiet");
    fs::write(d.at("g.fa"), fasta(&[("c", genome(20_000, 5))])).unwrap();
    save(&d, "m.mimik", perfect(vec![50], 100..200));
    let run = "dna --reference g.fa --model m.mimik --coverage 5x --seed 1 --overwrite --output r";
    let o = mimik(&d, run);
    // No colours, no line that is drawn again, and nothing on standard output.
    assert!(
        o.status.success() && o.stdout.is_empty() && !said(&o).contains(['\r', '\x1b']) && said(&o).lines().count() < 25,
        "{}",
        said(&o)
    );
    assert!(
        ["Read pairs", "Total reads", "Mean identity", "Elapsed", "Seed"].iter().all(|x| said(&o).contains(x)),
        "{}",
        said(&o)
    );
    let reads = fs::read(d.at("r_R1.fastq.gz")).unwrap();
    let o = mimik(&d, &format!("{run} --quiet"));
    assert!(o.status.success() && o.stderr.is_empty() && o.stdout.is_empty(), "{}", said(&o));
    // A tight limit may take threads away but changes no read.
    let o = mimik(&d, &format!("{run} --memory 40M"));
    assert!(o.status.success() && fs::read(d.at("r_R1.fastq.gz")).unwrap() == reads, "{}", said(&o));
}

#[test]
fn every_seed_can_be_a_run_of_its_own() {
    let d = Dir::new("vary");
    fs::write(d.at("g.fa"), fasta(&[("c", genome(60_000, 1))])).unwrap();
    // Runs differ in the length of their fragments and in nothing else.
    let runs: Vec<Vec<f32>> = [-2.0, -1.0, 0.0, 1.0, 2.0]
        .map(|x| {
            let mut c = vec![0.0; 10];
            c[4] = x;
            c
        })
        .into();
    let write = |name: &str, runs: Vec<Vec<f32>>| {
        Model { runs, ..Model::new(Default::default(), Profile::Illumina(perfect(vec![50], 60..600))) }.save(&d.at(name))
    };
    write("old.mimik", Vec::new()).unwrap();
    write("runs.mimik", runs.clone()).unwrap();
    let reads = |args: &str| {
        let o = mimik(&d, &format!("dna --reference g.fa --coverage 12 --output x --overwrite {args}"));
        assert!(o.status.success(), "{}", said(&o));
        (unzip(&d.at("x_R1.fastq.gz")) + &unzip(&d.at("x_R2.fastq.gz")), said(&o))
    };
    // Mean length of the fragments of the last simulation.
    let fragment = || {
        let (one, two) = (records(&d.at("x_R1.fastq.gz")), records(&d.at("x_R2.fastq.gz")));
        one.iter().zip(&two).map(|(a, b)| (a.end.max(b.end) - a.start.min(b.start)) as f64).sum::<f64>() / one.len() as f64
    };
    // Without the option a model that knows its runs writes what it always did.
    let (usual, text) = reads("--model old.mimik --seed 5");
    assert_eq!(usual, reads("--model runs.mimik --seed 5").0);
    assert!(!text.contains("one of its own"));
    let (own, text) = reads("--model runs.mimik --seed 5 --vary-run --threads 1");
    assert!(own != usual && text.contains("one of its own"), "{text}");
    assert_eq!(own, reads("--model runs.mimik --seed 5 --vary-run --threads 4").0);
    // Average runs are alike and own ones are not.
    let spread = |more: &str| {
        let x: Vec<f64> = (1..9)
            .map(|seed| {
                reads(&format!("--model runs.mimik --seed {seed} {more}"));
                fragment()
            })
            .collect();
        x.iter().cloned().fold(0.0, f64::max) - x.iter().cloned().fold(f64::INFINITY, f64::min)
    };
    let (average, own) = (spread(""), spread("--vary-run"));
    assert!(own > 5.0 * average, "{own} {average}");
    // Too few runs, or none, are named with a remedy.
    write("few.mimik", runs[..3].to_vec()).unwrap();
    for (model, known) in [("few.mimik", "3"), ("old.mimik", "0")] {
        let o = mimik(&d, &format!("dna --reference g.fa --model {model} --coverage 1 --output y --vary-run"));
        let e = said(&o);
        assert!(
            !o.status.success()
                && e.contains("cannot vary the run")
                && e.contains("too few comparable runs")
                && e.contains("Leave out --vary-run"),
            "{e}"
        );
        assert!(e.lines().any(|l| l.contains("Runs known") && l.trim_end().ends_with(known)), "{e}");
    }
    assert!(!d.names().iter().any(|n| n.starts_with('y')));
    // Numbers that no run has are refused when the model is read or written.
    assert!(write("bad.mimik", vec![vec![0.0; 7]; 4]).is_err() && write("bad.mimik", vec![vec![f32::NAN; 10]; 4]).is_err());
    let info = |model: &str| String::from_utf8_lossy(&mimik(&d, &format!("models --info {model}")).stdout).into_owned();
    assert!(info("runs.mimik").contains("5 known") && info("few.mimik").contains("average run only"));
}

/// Transcripts of two genes on a genome of two sequences, as FASTA and as GTF, and what they express.
fn transcriptome(d: &Dir) -> [Vec<u8>; 4] {
    let (one, two) = (genome(9_000, 21), genome(6_000, 22));
    fs::write(d.at("g.fa"), [b">one\n", &one[..], b"\n>two x\n", &two, b"\n"].concat()).unwrap();
    let on = |seq: &[u8], exons: &[(usize, usize)]| exons.iter().flat_map(|&(a, b)| seq[a - 1..b].to_vec()).collect::<Vec<u8>>();
    let exons: [(&str, char, &[(usize, usize)]); 4] = [
        ("one", '+', &[(101, 400), (1001, 1050), (3001, 3900)]),
        ("one", '+', &[(101, 400), (3001, 3900)]),
        ("two", '-', &[(501, 1500), (2001, 2700)]),
        ("two", '-', &[(5001, 5020)]),
    ];
    let mut gtf = String::from("#!made for a test\n");
    let out = std::array::from_fn(|i| {
        let (name, strand, list) = exons[i];
        let about = format!("gene_id \"g{}\"; transcript_id \"t{i}\"; transcript_version \"3\";", i / 2);
        // Exons of the other strand come in the order of the transcript, as Ensembl writes them.
        let mut lines: Vec<String> =
            list.iter().map(|(a, b)| format!("{name}\tx\texon\t{a}\t{b}\t.\t{strand}\t.\t{about}\n")).collect();
        if strand == '-' {
            lines.reverse()
        }
        gtf += &format!(
            "{name}\tx\ttranscript\t{}\t{}\t.\t{strand}\t.\t{about}\n{}",
            list[0].0,
            list[list.len() - 1].1,
            lines.concat()
        );
        let seq = on(if name == "one" { &one } else { &two }, list);
        if strand == '+' {
            seq
        } else {
            turned(&seq)
        }
    });
    fs::write(d.at("g.gtf"), gtf).unwrap();
    let text: Vec<u8> = out.iter().enumerate().flat_map(|(i, s)| [format!(">t{i}\n").as_bytes(), s, b"\n"].concat()).collect();
    fs::write(d.at("t.fa"), text).unwrap();
    fs::write(
        d.at("quant.sf"),
        "Name\tLength\tEffectiveLength\tTPM\tNumReads\nt0\t1\t1\t600000\t1\nt2.3\t1\t1\t300000\t1\nt3\t1\t1\t100000\t1\n",
    )
    .unwrap();
    fs::write(d.at("own.tsv"), "transcript_id\tnote\ttpm\nt2\tx\t30\nt0\ty\t60\nt3\t\t10\n").unwrap();
    out
}

#[test]
fn both_routes_give_the_same_rna_reads_with_their_true_origin() {
    let d = Dir::new("rna");
    let transcripts = transcriptome(&d);
    save(&d, "m.mimik", perfect(vec![80], 200..300));
    let genomic = "--reference g.fa --annotation g.gtf --expression quant.sf --reads 3k";
    for (name, args) in [
        ("listed", "--transcriptome t.fa --expression own.tsv --reads 3000 --threads 1".into()),
        ("placed", format!("{genomic} --threads 3")),
        ("along", format!("{genomic} --strand forward")),
        ("either", format!("{genomic} --strand unstranded")),
        ("single", format!("{genomic} --ends single")),
        ("copied", format!("{genomic} --copies 0.3")),
        ("long", format!("{genomic} --fragment-length 400")),
    ] {
        let o = mimik(&d, &format!("rna {args} --model m.mimik --seed 7 --output {name}"));
        assert!(o.status.success(), "{}", said(&o));
        assert!(said(&o).contains("human and mouse"), "{}", said(&o));
    }
    let read = |name: &str| unzip(&d.at(&format!("{name}.fastq.gz"))).lines().map(String::from).collect::<Vec<_>>();
    let fasta = unzipped_fasta(&d.at("g.fa"));
    for r in ["R1", "R2"] {
        let (listed, placed) = (read(&format!("listed_{r}")), read(&format!("placed_{r}")));
        assert_eq!(placed.len(), 12_000);
        for (a, b) in listed.chunks(4).zip(placed.chunks(4)) {
            assert!(b[0].starts_with(&a[0]) && a[1..] == b[1..], "{} {}", a[0], b[0]);
        }
    }
    assert!(read("single") == read("placed_R1"));
    let (mut spliced, mut primed) = (0, 0);
    for (name, wanted) in
        [("placed_R1", "-"), ("placed_R2", "+"), ("along_R1", "+"), ("along_R2", "-"), ("either_R1", ""), ("copied_R1", "-")]
    {
        let mut strands = [0; 2];
        for x in read(name).chunks(4) {
            let part = |key: &str| x[0].split(' ').find_map(|w| w.strip_prefix(key)?.strip_prefix('=')).unwrap();
            let (id, span) = part("tx").split_once(':').unwrap();
            let (a, b) = span.split_once('-').unwrap();
            let plain = &transcripts[id[1..].parse::<usize>().unwrap()][a.parse::<usize>().unwrap() - 1..b.parse().unwrap()];
            let plus = part("strand") == "+";
            strands[plus as usize] += 1;
            assert!(wanted.is_empty() || part("strand") == wanted);
            let real = if plus { plain.to_vec() } else { turned(plain) };
            // Primers leave wrong letters within six bases of either end of a fragment, and nowhere else.
            let differ: Vec<usize> = (0..real.len()).filter(|&i| real[i] != x[1].as_bytes()[i]).collect();
            assert!(differ.iter().all(|&i| i < 6 || i + 6 >= real.len()), "{} {differ:?}", x[0]);
            primed += differ.contains(&0) as usize;
            let (contig, places) = part("genomic").split_once(':').unwrap();
            let there: Vec<u8> = places
                .split(',')
                .flat_map(|p| {
                    let (a, b) = p.split_once('-').unwrap();
                    fasta[contig][a.parse::<usize>().unwrap() - 1..b.parse().unwrap()].to_vec()
                })
                .collect();
            spliced += places.contains(',') as usize;
            assert_eq!(real, if part("gstrand") == "+" { there } else { turned(&there) }, "{}", x[0]);
        }
        if wanted.is_empty() {
            assert!(strands.iter().all(|&n| (1350..1650).contains(&n)), "{strands:?}")
        }
    }
    assert!(spliced > 500 && (250..650).contains(&primed), "{spliced} {primed}");
    // The table tells how many pairs every transcript gave. The one of 20 bases gives none.
    let table = fs::read_to_string(d.at("placed.counts.tsv")).unwrap();
    let rows: Vec<Vec<&str>> = table.lines().map(|l| l.split('\t').collect()).collect();
    assert_eq!(rows[0], ["transcript_id", "gene_id", "length", "tpm", "count"]);
    let named = |id: &str| read("placed_R1").iter().filter(|l| l.contains(&format!(" tx={id}:"))).count().to_string();
    assert_eq!(rows[1], ["t0", "g0", "1250", "600000", &named("t0")]);
    assert_eq!(rows[2], ["t1", "g0", "1200", "0", "0"]);
    assert_eq!(rows[3], ["t2", "g1", "1700", "300000", &named("t2")]);
    assert_eq!(rows[4], ["t3", "g1", "20", "100000", "0"]);
    assert!(read("copied_R1").iter().filter(|l| l.contains(" copy=read_")).count().abs_diff(900) < 120);
    // From the first base of read 2 to the last of read 1.
    let ends = |name: &str, last: bool| -> Vec<usize> {
        let span = |l: &String| l.split([':', ' ', '-']).nth(if last { 3 } else { 2 }).unwrap().parse().unwrap();
        read(name).iter().step_by(4).map(span).collect()
    };
    let (from, to) = (ends("long_R2", false), ends("long_R1", true));
    let mean = from.iter().zip(&to).map(|(a, b)| b + 1 - a).sum::<usize>() / 3000;
    assert!((360..410).contains(&mean), "{mean}");
}

#[test]
fn genes_of_bacteria_share_their_rna() {
    let d = Dir::new("bacteria");
    transcriptome(&d);
    save(&d, "m.mimik", perfect(vec![80], 100..200));
    // Two genes that overlap, one far away, one on the other strand, one that is silent, and one across the start of the circle.
    let genes = [(101, 1300, '+'), (1290, 2500, '+'), (4001, 5000, '+'), (5101, 6200, '-'), (6301, 7000, '+'), (8201, 9400, '-')];
    let write = |name: &str, line: &dyn Fn(usize, &str) -> String| {
        let one = |(i, &(a, b, s))| {
            format!("one\tx\tgene\t{a}\t{b}\t.\t{s}\t.\t{}\n", line(i, "gene"))
                + &format!("one\tx\tCDS\t{a}\t{}\t.\t{s}\t0\t{}\n", b - 3, line(i, "cds"))
        };
        let text: String = genes.iter().enumerate().map(one).collect();
        fs::write(d.at(name), format!("#a test\none\tx\tregion\t1\t9000\t.\t+\t.\tID=one\n{text}##FASTA\n>one\nACGT\n")).unwrap();
    };
    write("g.gtf", &|i, _| format!("gene_id \"b{i}\"; gene_name \"x\";"));
    write("g.gff", &|i, kind| format!("ID={kind}-{i};gene=x;locus_tag=b{i}"));
    fs::write(d.at("tpm.tsv"), "gene_id\ttpm\nb0\t100\nb1\t300\nb2\t200\nb3\t200\nb4\t0\nb5\t100\n").unwrap();
    for (name, more) in [("gtf", "--threads 1"), ("gff", "--threads 3")] {
        let inputs = format!("--reference g.fa --annotation g.{name} --bacteria --expression tpm.tsv");
        let o = mimik(&d, &format!("rna {inputs} --model m.mimik --reads 4000 --seed 7 {more} --output {name}"));
        assert!(o.status.success(), "{}", said(&o));
        for row in ["Library      bacteria", "5 genes above 0", "5, of which 1 carry several genes"] {
            assert!(said(&o).contains(row), "{row}: {}", said(&o));
        }
    }
    for file in ["R1.fastq.gz", "R2.fastq.gz", "counts.tsv"] {
        let same =
            |name: &str| fs::read(d.at(&format!("{name}{}{file}", if file.starts_with('R') { "_" } else { "." }))).unwrap();
        assert!(same("gtf") == same("gff"), "{file}");
    }
    let (fasta, read) = (unzipped_fasta(&d.at("g.fa")), |r: &str| unzip(&d.at(&format!("gtf_{r}.fastq.gz"))));
    let (first, second) = (read("R1"), read("R2"));
    let (mut counts, mut both, mut outside) = ([0; 6], 0, 0);
    for (x, y) in first.lines().collect::<Vec<_>>().chunks(4).zip(second.lines().collect::<Vec<_>>().chunks(4)) {
        let place = |x: &[&str]| -> (usize, usize) {
            let span = x[0].split("genomic=one:").nth(1).unwrap().split(' ').next().unwrap().split_once('-').unwrap();
            let (a, b) = (span.0.parse::<usize>().unwrap() - 1, span.1.parse().unwrap());
            let there = &fasta["one"][a..b];
            let real = if x[0].ends_with("gstrand=+") { there.to_vec() } else { turned(there) };
            // Primers may leave wrong letters at the ends.
            assert_eq!(real[6..real.len() - 6], x[1].as_bytes()[6..real.len() - 6], "{}", x[0]);
            (a, b)
        };
        let (p, q) = (place(x), place(y));
        let (a, b) = (p.0.min(q.0), p.1.max(q.1));
        // Read one runs against the gene.
        let plus = x[0].ends_with("gstrand=-");
        let on: Vec<usize> = (0..6).filter(|&i| genes[i].0 - 1 < b && a < genes[i].1 && (genes[i].2 == '+') == plus).collect();
        on.iter().for_each(|&i| counts[i] += 1);
        both += (on == [0, 1] && x[0].contains(" tx=b0..b1:")) as usize;
        outside += on.is_empty() as usize
    }
    assert!(both > 50 && outside < 200 && counts[4] == 0, "{both} {outside} {counts:?}");
    let table = fs::read_to_string(d.at("gtf.counts.tsv")).unwrap();
    let rows: Vec<Vec<&str>> = table.lines().map(|l| l.split('\t').collect()).collect();
    assert_eq!(rows[0], ["gene_id", "length", "tpm", "count"]);
    // The last gene ends where the sequence does.
    for (i, (length, tpm)) in
        [("1200", "100"), ("1211", "300"), ("1000", "200"), ("1100", "200"), ("700", "0"), ("800", "100")].iter().enumerate()
    {
        assert_eq!(rows[i + 1], [&format!("b{i}"), *length, *tpm, &counts[i].to_string()]);
    }
}

fn unzipped_fasta(path: &Path) -> std::collections::HashMap<String, Vec<u8>> {
    mimik::fasta::read(path).unwrap().into_iter().map(|c| (c.name, c.seq)).collect()
}

#[test]
fn rna_inputs_that_do_not_fit_are_refused() {
    let d = Dir::new("rna-wrong");
    transcriptome(&d);
    save(&d, "m.mimik", perfect(vec![80], 200..300));
    let write = |name: &str, text: &str| fs::write(d.at(name), text).unwrap();
    write("genes.tsv", "gene_id\ttranscript_id(s)\tTPM\ng\tt0\t1\n");
    write("unknown.tsv", "target_id\ttpm\nt0\t5\nt9\t5\nt8\t0\n");
    write("twice.tsv", "transcript_id\ttpm\nt0\t5\nt0\t5\n");
    write("negative.tsv", "transcript_id\ttpm\nt0\t-5\n");
    write("zero.tsv", "transcript_id\ttpm\nt0\t0\n");
    write("short.tsv", "transcript_id\ttpm\nt3\t7\n");
    write("far.gtf", "one\tx\texon\t8001\t9500\t.\t+\t.\ttranscript_id \"t0\";\n");
    write("other.gtf", "chr1\tx\texon\t1\t500\t.\t+\t.\ttranscript_id \"t0\";\n");
    write(
        "split.gtf",
        "one\tx\texon\t1\t500\t.\t+\t.\ttranscript_id \"t0\";\ntwo\tx\texon\t1\t500\t.\t+\t.\ttranscript_id \"t0\";\n",
    );
    write("genes.gff3", "one\tx\texon\t1\t500\t.\t+\t.\tID=e1;Parent=t0\n");
    write("t0.tsv", "transcript_id\ttpm\nt0\t5\n");
    write("bare.tsv", "gene_id\tcount\nt0\t5\n");
    let listed = |table: &str| format!("--transcriptome t.fa --expression {table} --reads 10");
    let placed = |gtf: &str| format!("--reference g.fa --annotation {gtf} --expression t0.tsv --reads 10");
    let table = |table: &str| format!("--reference g.fa --annotation g.gtf --expression {table} --reads 10");
    for (args, message) in [
        (listed("genes.tsv"), "it holds genes and not transcripts"),
        (table("genes.tsv"), "which only goes with --bacteria"),
        (table("bare.tsv") + " --bacteria", "its first line does not name the columns"),
        (table("unknown.tsv"), "For bacteria, add --bacteria"),
        (listed("unknown.tsv"), "1 of the expression table, such as t9"),
        (listed("twice.tsv"), "t0 occurs twice"),
        (listed("negative.tsv"), "the TPM of t0 is '-5'"),
        (listed("zero.tsv"), "No transcript is expressed"),
        (listed("short.tsv"), "The expressed transcripts are too short"),
        (listed("missing.tsv"), "Cannot open the expression table"),
        (placed("far.gtf"), "one has 9000 bases, but an exon ends at 9500"),
        (placed("other.gtf"), "it has no sequence chr1, but for example one"),
        (placed("split.gtf"), "the exons of t0 lie on different sequences or strands"),
        (placed("genes.gff3"), "GFF3 files cannot be used"),
        (placed("genes.gff3"), "For bacteria, add --bacteria"),
        (placed("genes.gff3 --bacteria"), "it names no gene"),
        (placed("far.gtf --bacteria"), "it names no gene"),
        (listed("t0.tsv") + " --bacteria", "cannot be used with"),
        ("--expression t0.tsv --reads 10".into(), "--transcriptome"),
        (listed("t0.tsv") + " --annotation g.gtf", "cannot be used with"),
        ("--reference g.fa --expression t0.tsv --reads 10".into(), "--annotation"),
        ("--transcriptome t.fa --expression t0.tsv --reads 1.5".into(), "use a whole number"),
    ] {
        let o = mimik(&d, &format!("rna {args} --model m.mimik --output x"));
        assert!(!o.status.success() && said(&o).contains(message), "{args}: {}", said(&o));
        assert!(!d.names().iter().any(|n| n.starts_with("x")), "{:?}", d.names());
    }
}
