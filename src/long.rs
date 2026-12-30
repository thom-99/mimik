//! Long reads with base qualities. Errors are counted per homopolymer run, because an extra or missing base
//! cannot be placed inside one and its risk depends on the length of the whole run. The network takes one tick per
//! run. It sees six bases on either side, what happened before and how good the read is overall.

use crate::adapter::Adapter;
use crate::align::align;
use crate::bam::{info, mean, normalise, part, scan, split, Read};
use crate::engine::{self, compress, Block, Genome, Out, Place, Totals};
use crate::fasta::{code, complement, gc_percent, masks_variants, Contig};
use crate::memory;
use crate::model::{alphabet, chances, drawable, nearest, untilted, Made, Profile};
use crate::net::{draw, wide, Data, Mark, Net, State, Tick, EXTRA, NONE, PAD, PARTS, ROWS, SKIP, WIDTH, steer};
use crate::repeat;
use crate::rng::{Alias, Rng};
use crate::site::{self, Agreement, Factors, SPREADS};
use crate::slips::{self, Loops, Slips, SLIP};
use crate::tiles::{Marks, Tile, Tiles, TILE};
use crate::uneven::{self, Middles};
use crate::problem::Problem;
use crate::{Effort, Report, Result};
use noodles::sam::alignment::record::cigar::op::Kind;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::collections::{HashMap, HashSet};
use std::fmt::Write;
use std::ops::Range;
use std::path::Path;

/// Quality drifts along a read. Its level is the mean over this many reference bases, for nanopore and for HiFi reads.
const SHORT: usize = 150;
const WIDE: usize = 500;
/// The level changes this many times on the way from one such mean to the next that shares no base with it. An odd number, so that a mean
/// lies around its place. With one change only, reads show steps at places that every read has in common.
const STEPS: usize = 5;
/// Models of format 20 do not say how long their stretches are.
fn first_stretch() -> usize { WIDE }
fn no_limit() -> f64 { 1.0 }
/// Short unaligned ends are the last bases of good reads, longer ones adapters or noise.
const FEW: usize = 12;
/// How often a read that promises too many errors is written again.
const TRIES: u64 = 20;
/// Most courses of real reads that a read group keeps.
const COURSES: usize = 300;
/// Stretches fall into levels of mean quality, whole reads into groups, see `split`.
const LEVELS: usize = 32;
pub const READS: usize = 16;
/// Equally large groups of read lengths. Longer HiFi molecules get fewer passes, short nanopore reads are worse.
const SPANS: usize = 8;
/// Longest run with a table row of its own.
const RUN: usize = 24;
const SIZES: usize = 10;
/// Length changes and foreign stretches from here on share one outcome and draw their size from a table.
const LARGE: usize = 3;
/// See `tag`.
const TAGS: usize = 43;
/// Places of a base in its run: distance from its first base, then from its last one.
const FROM_FIRST: usize = 12;
const FROM_LAST: usize = 4;
const PLACES: usize = FROM_FIRST * FROM_LAST;
/// Running means of the qualities over about this many bases, and the classes that they fall into.
const SPANS_BACK: [f32; 2] = [8.0, 32.0];
const RECENT: usize = 32;
/// Outcomes of the previous run, the last one for the start of a read.
const PAST: usize = 29;
/// Longest stretch of unrelated bases at a read end. Longer clips are structural variation or chimeras.
const RAGGED: usize = 100;
/// Clipped ends looked through for an adapter, at each end.
const CLIPS: usize = 50_000;
/// Most folded reads kept.
const FOLDS: usize = 5000;
const LENGTHS: usize = 200;
/// Numbers the network remembers.
const MEMORY: usize = 64;
/// Runs used to train the network and passes over them.
pub const SAMPLE: f64 = 48e6;
const ROUNDS: usize = 4;
/// Reads that tell how GC content changes the coverage.
const PLACED: f64 = 30_000.0;
/// Shortest pieces of reads that the network learns from, in runs, unless the read is shorter. Only large data needs this limit.
const LEAST: usize = 1000;
/// Runs of an unseen run that the network is judged by.
const UNSEEN: f64 = 6e6;
/// Bases written in each of so many rounds to correct the frequencies of outcomes.
const TRIALS: usize = 4_000_000;
/// Size of the pieces written for that and the part that only warms up the memory. The network settles over the first
/// thousand bases, after which it makes fewer errors.
const TRIAL: usize = 4000;
const WARM: usize = 1000;
const CORRECTIONS: usize = 8;

/// Lengths of runs whose errors are corrected separately, the last one for all longer runs.
const LONG: usize = 10;
/// Runs, wrong bases and foreign bases, whose qualities are corrected separately.
const ROLES: usize = 4;

/// First row of each feature in the tick table. Five triplets of bases come first.
const OWN: usize = 5 * 64;
const LAST: usize = OWN + 4 * (RUN + 1);
const LEVEL: usize = LAST + PAST;
const QUALITY: usize = LEVEL + LEVELS;

/// Most wrong bases beyond the first in one run.
const MORE: usize = 2;

/// First, inside or last base of a run.
fn third(at: usize, len: usize) -> usize { if at == 0 { 0 } else if at + 1 == len { 2 } else { 1 } }

const STANDS: usize = 27 * RUNS;

/// Cells of `Long::joint`: how near the last error is, whether the run is shorter, as long or longer, whether it holds a wrong base
/// and its foreign bases.
const NEAR: usize = 3;
const TOGETHER: usize = 3 * 2 * 3;

/// How near the last error is: in the run before, in the one before that or further away.
fn near(steps: &[Step], j: usize, reverse: bool) -> usize {
    let wrong = |by: usize| if reverse { steps.get(j + by) } else { j.checked_sub(by).map(|j| &steps[j]) }.is_some_and(|s| s.change() != 0 || s.sub.is_some() || s.foreign > 0);
    if wrong(1) { 1 } else if wrong(2) { 2 } else { 0 }
}

fn together(change: i32, wrong: bool, foreign: usize) -> usize {
    ((change.signum() + 1) as usize * 2 + wrong as usize) * 3 + foreign.min(2)
}

/// Row of `Long::stands` for a base called in a run, given with its neighbours in reading direction.
fn stand(called: u8, [before, base, after]: [u8; 3], len: usize) -> usize {
    let pair = match [before, base, after] { [b'C', b'G', _] => 1, [_, b'C', b'G'] => 2, _ => 0 };
    let like = if called == after { 0 } else if called == before { 1 } else { 2 };
    ((3 * pair + like) * RUNS + run_group(len)) * 3
}

fn run_group(n: usize) -> usize {
    match n { 0..=1 => 0, 2 => 1, 3..=4 => 2, 5..=7 => 3, _ => 4 }
}
const RUNS: usize = 5;

#[derive(Serialize, Deserialize)]
pub struct Long {
    pub reads: u64,
    pub mean_identity: f64,
    /// Read length range and weights in equal logarithmic steps.
    pub shortest: usize,
    pub longest: usize,
    pub lengths: Vec<f32>,
    /// Longest run seen often enough to learn from, by base. Longer ones behave like it.
    pub cap: [usize; 4],
    /// Weight of sizes from `LARGE` on, [longer or shorter][run group][size].
    pub size: Vec<f32>,
    /// Weight of foreign stretches from two bases on.
    pub foreign: Vec<f32>,
    /// Chance of unrelated bases at the start and end of a read, their number and qualities [previous quality][quality], first
    /// for ends shorter than `FEW` and then for longer ones. Older models hold one such table for both.
    pub ragged: Vec<f32>,
    pub ragged_size: Vec<f32>,
    pub ragged_quality: Vec<f32>,
    /// Adapters left at the start and end of reads, and long slips. Models made before 27 December 2026 have neither.
    #[serde(default)]
    pub adapters: [Adapter; 2],
    #[serde(default)]
    pub slips: Slips,
    /// Highest mean error that the qualities of a read may promise. Machines discard reads beyond a limit.
    #[serde(default = "no_limit")]
    pub worst: f64,
    /// Share of reads that fold back, and seen folds as relative length, bases missed at the turn and read group.
    pub fold: f32,
    pub folds: Vec<(f32, u16, u8)>,
    /// Share of reads made of two molecules that were joined by accident, and seen lengths of one against the other. Models made
    /// before 27 December 2026 have none.
    #[serde(default)]
    pub glue: f32,
    #[serde(default)]
    pub glued: Vec<f32>,
    /// Spread of coverage and of errors from place to place, see `uneven` and `site`.
    pub uneven: [f32; 3],
    pub site: [f32; SPREADS],
    /// How often molecules of each GC percent are read, see `uneven::recovery`. Models made before 27 December 2026 have none.
    #[serde(default)]
    pub gc: Vec<f32>,
    /// Edges of the length groups and the weight of each read group within them, [length group][read group].
    pub spans: Vec<usize>,
    pub groups: Vec<f32>,
    /// Length of a stretch in reference bases, and the levels of the stretches along real reads, by read group. Models before format 22
    /// took the mean of the stretch alone, later ones take that of `STEPS` stretches around it. To write reads it makes no difference.
    #[serde(default = "first_stretch")]
    pub stretch: usize,
    #[serde(default)]
    pub courses: Vec<Vec<Vec<u8>>>,
    /// Whether a course that is too long keeps its beginning and its end. Set by hand where a test showed that it helps.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub whole: bool,
    /// How often a repeat of two letters is read too short or too long by whole units, [class of length][change], see `repeat::pairs`.
    /// Without it the network alone decides, which goes from run to run and hardly ever changes whole units.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub pairs: Vec<f32>,
    /// Quality level of the next stretch, [read group][level before, last for the first stretch][level]. It serves
    /// groups without courses, and models of format 20, which have none.
    pub drift: Vec<f32>,
    pub alphabet: Vec<u8>,
    /// Factors that give written reads the error and quality frequencies of real ones, [run length][outcome] and
    /// [role][quality]. The second factor of the called bases is that of every wrong base.
    pub odds: Vec<f32>,
    pub tilt: Vec<f32>,
    pub net: Net<MEMORY>,
    /// Where a wrong base stands in its run, [no CG, CG at the start, CG at the end][like the next base, the one before or neither]
    /// [run group][first, inside, last], and the chance that one more base of the run is wrong, [run group]. Without them it stands
    /// next to the base it is like. A C before a G is often methylated, and nanopores misread it and its partner.
    #[serde(default)]
    pub stands: Vec<f32>,
    #[serde(default)]
    pub more: Vec<f32>,
    /// Factors for errors that come together in one run or follow each other, [near][shorter, as long or longer][wrong][foreign].
    /// Models made before 28 December 2026 have none.
    #[serde(default)]
    pub joint: Vec<f32>,
    /// Edges of the classes of the running means of qualities, [mean][edge]. Models made before 28 December 2026 have none.
    #[serde(default)]
    pub recent: Vec<f32>,
}

impl Long {
    pub fn check(&self) -> std::result::Result<(), &'static str> {
        let (k, shape) = (self.alphabet.len(), Shape::of(&self.net));
        let sizes = [
            (self.lengths.len(), LENGTHS), (self.size.len(), 2 * RUNS * SIZES), (self.foreign.len(), SIZES), (self.ragged.len(), 2),
            (self.ragged_size.len(), 2 * RAGGED), (self.drift.len(), READS * (LEVELS + 1) * LEVELS),
            (self.spans.len(), SPANS - 1), (self.groups.len(), SPANS * READS), (self.odds.len(), LONG * PARTS[3]), (self.tilt.len(), ROLES * k),
            (self.net.entries, shape.entries()), (self.net.extras, shape.extras()), (self.net.values, k),
        ];
        if !alphabet(&self.alphabet) {
            return Err("base qualities are invalid");
        }
        if sizes.iter().any(|(a, b)| a != b) || ![1, 2].map(|n| n * (k + 1) * k).contains(&self.ragged_quality.len()) || !self.net.check() {
            return Err("tables are incomplete");
        }
        if self.shortest == 0 || self.longest < self.shortest || self.longest > u32::MAX as usize || self.spans.windows(2).any(|x| x[0] > x[1]) {
            return Err("read lengths are invalid");
        }
        if self.uneven.iter().chain(&self.site).any(|x| !(0.0..=2.0).contains(x)) || self.cap.iter().any(|&c| c == 0 || c > RUN) || !chances(&self.ragged) {
            return Err("tables contain invalid values");
        }
        if ![0, 101].contains(&self.gc.len()) || !self.gc.iter().all(|x| (0.001..1000.0).contains(x)) {
            return Err("the effect of GC content is invalid");
        }
        let tables = [(&self.lengths, LENGTHS), (&self.size, SIZES), (&self.foreign, SIZES), (&self.ragged_size, RAGGED), (&self.ragged_quality, k), (&self.drift, LEVELS), (&self.groups, READS), (&self.tilt, k)];
        if !tables.iter().all(|(t, n)| drawable(t, *n)) || !self.odds.chunks(PARTS[3]).all(|x| PARTS.windows(2).all(|p| drawable(&x[p[0]..p[1]], PARTS[3]))) {
            return Err("a distribution is empty or invalid");
        }
        if !self.slips.check(k, READS) || !self.adapters.iter().all(|a| a.check()) || !(self.worst > 0.0 && self.worst <= 1.0) {
            return Err("slips, adapters or the quality limit are invalid");
        }
        if !(self.stands.is_empty() && self.more.is_empty()) && (self.stands.len() != STANDS || !drawable(&self.stands, 3) || self.more.len() != RUNS || !chances(&self.more)) {
            return Err("places of wrong bases are invalid");
        }
        if ![0, NEAR * TOGETHER].contains(&self.joint.len()) || !self.joint.iter().all(|x| (1e-6..1e6).contains(x)) {
            return Err("factors of errors are invalid");
        }
        if !self.pairs.is_empty() && (self.pairs.len() != repeat::PAIRS.len() * repeat::CHANGES || !drawable(&self.pairs, repeat::CHANGES)) {
            return Err("changes of repeats are invalid");
        }
        if self.recent.len() != if shape.more { 2 * (RECENT - 1) } else { 0 } || self.recent.chunks(RECENT - 1).any(|x| !x.is_sorted()) {
            return Err("classes of recent qualities are invalid");
        }
        if self.stretch == 0 || !(self.courses.is_empty() || self.courses.len() == READS)
            || self.courses.iter().flatten().any(|x| x.is_empty() || x.iter().any(|&l| l as usize >= LEVELS)) {
            return Err("quality courses are invalid");
        }
        if !(0.0..=1.0).contains(&self.fold) || (self.fold > 0.0 && self.folds.is_empty())
            || self.folds.iter().any(|f| !(0.0..=1.0).contains(&f.0) || f.2 as usize >= READS) {
            return Err("folded reads are invalid");
        }
        if !(0.0..=1.0).contains(&self.glue) || (self.glue > 0.0 && self.glued.is_empty()) || self.glued.iter().any(|x| !(0.0..=1000.0).contains(x)) {
            return Err("joined reads are invalid");
        }
        Ok(())
    }

    /// Read group below which this share of all reads of `length` lies.
    fn group(&self, length: usize, share: f32) -> usize {
        let mut left = share;
        let row = &self.groups[self.spans.partition_point(|&x| x <= length) * READS..][..READS];
        row.iter().position(|x| { left -= x; left < 0.0 }).unwrap_or(READS - 1)
    }

    /// A stretch of the reference that is shorter than this yields no read.
    pub fn needs(&self) -> usize { self.shortest.min(1000) }

    /// Mean, median and N50 of the read lengths.
    pub fn read_lengths(&self) -> [f64; 3] {
        let bins: Vec<(f64, f64)> = self.lengths.iter().enumerate().map(|(i, &x)| (self.length((i as f64 + 0.5) / LENGTHS as f64), x as f64)).collect();
        let half = |weight: &dyn Fn(&(f64, f64)) -> f64| {
            let mut left = bins.iter().map(weight).sum::<f64>() / 2.0;
            bins.iter().find(|x| { left -= weight(x); left <= 0.0 }).map_or(0.0, |x| x.0)
        };
        let mean = bins.iter().map(|x| x.0 * x.1).sum::<f64>() / bins.iter().map(|x| x.1).sum::<f64>();
        [mean, half(&|x| x.1), half(&|x| x.0 * x.1)]
    }

    fn length(&self, u: f64) -> f64 {
        self.shortest as f64 * (self.longest as f64 / self.shortest as f64).powf(u)
    }

    /// Mean length of molecules that are cut to the length of the stretch they come from.
    pub fn yields(&self) -> impl Fn(usize) -> f64 {
        let edges: Vec<f64> = (0..=LENGTHS).map(|i| self.length(i as f64 / LENGTHS as f64)).collect();
        // Lengths are spread evenly in the logarithm within a bin.
        let below = |from: f64, to: f64| if to > from { (to - from) / (to / from).ln() } else { from };
        let bins: Vec<[f64; 4]> = edges.windows(2).zip(&self.lengths).map(|(e, &w)| [e[0], e[1], w as f64, below(e[0], e[1])]).collect();
        let all: f64 = bins.iter().map(|x| x[2]).sum();
        move |stretch| {
            let n = stretch as f64;
            bins.iter().map(|&[from, to, w, mean]| w * if n >= to { mean } else if n <= from { n } else {
                let share = (n / from).ln() / (to / from).ln();
                share * below(from, n) + (1.0 - share) * n
            }).sum::<f64>() / all
        }
    }
}

/// Sizes of ragged ends: exact up to 50 bases, then in steps of 10% up to about 5,000.
fn ragged_edge(i: usize) -> usize {
    if i < RAGGED / 2 { i + 1 } else { ((RAGGED / 2 + 1) as f64 * 1.1f64.powi((i - RAGGED / 2) as i32)) as usize }
}

/// The stretch of `size` bases that holds a base, by its distance from the start of a molecule of `len` bases.
fn stretch(distance: usize, len: usize, size: usize) -> usize {
    (distance / size).min(stretches(len, size) - 1)
}

fn stretches(len: usize, size: usize) -> usize {
    ((len + size / 2) / size).max(1)
}

/// Levels of `need` stretches from the courses of real reads: a random part of one that is long enough, or several
/// end to end. Courses far longer than needed are avoided, as long reads may differ from short ones. Real reads begin and end
/// poorly, so a `whole` course keeps both ends and loses a part between them, where the levels on both sides are most alike.
fn follow(courses: &[Vec<u8>], need: usize, whole: bool, rng: &mut Rng, out: &mut Vec<usize>) {
    while out.len() < need && !courses.is_empty() {
        let left = need - out.len();
        let miss = |n: usize| if n >= left { n - left } else { 2 * (left - n) };
        let mut best = &courses[rng.below(courses.len())];
        for _ in 0..20 {
            if (left..=left * 2 + 4).contains(&best.len()) { break }
            let other = &courses[rng.below(courses.len())];
            if miss(other.len()) < miss(best.len()) { best = other }
        }
        let long = best.len().saturating_sub(left);
        // The first of the best places counts, from a random one on.
        let step = |at: usize| if at == 0 || at == left { u8::MAX } else { best[at - 1].abs_diff(best[at + long]) };
        let (at, from) = if whole && long > 0 {
            let turn = rng.below(left + 1);
            let at = (0..=left).map(|i| (turn + i) % (left + 1)).min_by_key(|&at| step(at)).unwrap();
            (at, at + long)
        } else {
            (0, rng.below(long + 1))
        };
        out.extend(best[..at].iter().chain(best[from..].iter().take(left - at)).map(|&x| x as usize));
    }
}

/// Table rows for the run `at..at + len` in reading direction. Missing neighbours count as a base that differs from the
/// run, as one that equals it would belong to it.
fn context(seq: &[u8], at: usize, len: usize, reverse: bool, cap: &[usize; 4]) -> [u16; 6] {
    if !reverse && at >= 6 && at + len + 6 <= seq.len() {
        // The usual case, without a check for every neighbour.
        let (b, a) = (&seq[at - 6..at], &seq[at + len..at + len + 6]);
        let three = |x: [u8; 3]| x.iter().fold(0, |x, &b| x * 4 + code(b).min(3));
        let own = code(seq[at]).min(3);
        return [
            three([b[3], b[4], b[5]]), 64 + three([b[0], b[1], b[2]]), 128 + three([a[0], a[1], a[2]]), 192 + three([a[3], a[4], a[5]]),
            256 + three([b[5], seq[at], a[0]]), OWN + own * (RUN + 1) + len.min(cap[own]),
        ].map(|x| x as u16);
    }
    let turn = |b: u8| code(if reverse { complement(b) } else { b }).min(3);
    let own = turn(seq[at]);
    let base = |p: Option<usize>| p.and_then(|p| seq.get(p)).map_or((own + 1) % 4, |&b| turn(b));
    // Neighbours by distance, before and after the run as it is read.
    let side = |j: usize, before: bool| base(if before != reverse { at.checked_sub(j) } else { Some(at + len - 1 + j) });
    let three = |j: [usize; 3], before: bool| j.iter().fold(0, |x, &j| x * 4 + side(j, before));
    [
        three([3, 2, 1], true), 64 + three([6, 5, 4], true), 128 + three([1, 2, 3], false), 192 + three([4, 5, 6], false),
        256 + (side(1, true) * 4 + own) * 4 + side(1, false), OWN + own * (RUN + 1) + len.min(cap[own]),
    ].map(|x| x as u16)
}

/// Combines the outcome of one run into a table row for the next.
fn past(change: i32, sub: bool, foreign: bool) -> usize {
    (change.clamp(-(LARGE as i32), LARGE as i32) + LARGE as i32) as usize * 4 + 2 * sub as usize + foreign as usize
}

fn rows(context: [u16; 6], past: usize, level: usize, before: &Before, repeat: u8, recent: [usize; 2], shape: Shape) -> [u16; ROWS] {
    let mut out = [NONE; ROWS];
    out[..6].copy_from_slice(&context);
    out[6] = (LAST + past) as u16;
    out[7] = (LEVEL + level) as u16;
    out[8] = (QUALITY + before.last) as u16;
    out[9] = if shape.more { (QUALITY + shape.values + 1 + before.first) as u16 } else { out[8] };
    let own = QUALITY + 2 * (shape.values + 1);
    if shape.more { out[10..13].copy_from_slice(&[own + repeat as usize, own + repeat::KINDS + recent[0], own + repeat::KINDS + RECENT + 1 + recent[1]].map(|x| x as u16)) }
    out
}

/// Qualities that the next one depends on: the last two, that of the first base of the last run and running means. The first base of
/// a run holds the doubt about its length, and all later ones follow it.
#[derive(Clone, Copy)]
struct Before { last: usize, second: usize, first: usize, means: [f32; 2], bases: f32 }

impl Before {
    /// At the start of a molecule.
    fn none(values: usize) -> Self { Before { last: values, second: values, first: values, means: [0.0; 2], bases: 0.0 } }

    /// After base `at` of a run got this quality, which stands for `value`.
    fn then(&mut self, at: usize, quality: usize, value: u8) {
        self.second = std::mem::replace(&mut self.last, quality);
        if at == 0 { self.first = quality }
        self.bases += 1.0;
        for (mean, span) in self.means.iter_mut().zip(SPANS_BACK) { *mean += (value as f32 - *mean) / self.bases.min(span) }
    }

    /// The running means as whole numbers, which stand in the training data until their classes are known.
    fn raw(&self) -> [u16; 2] {
        if self.bases == 0.0 { [START; 2] } else { self.means.map(|x| (x * FINE) as u16) }
    }

    /// Classes of the running means, the last one before the first base.
    fn recent(&self, edges: &[f32]) -> [usize; 2] {
        if edges.is_empty() { return [RECENT; 2] }
        let raw = self.raw();
        std::array::from_fn(|i| class(raw[i], &edges[i * (RECENT - 1)..][..RECENT - 1]))
    }
}

const START: u16 = 60_000;
const FINE: f32 = 600.0;

fn class(raw: u16, edges: &[f32]) -> usize {
    if raw == START { RECENT } else { edges.partition_point(|&x| x <= raw as f32) }
}

/// Edges that part the running means of all ticks into equally large classes.
fn edges(data: &Data) -> Vec<f32> {
    let step = data.ticks.len().div_ceil(1 << 20);
    [11, 12].into_iter().flat_map(|row| {
        let mut all: Vec<u16> = data.ticks.iter().step_by(step).map(|t| t.rows[row]).filter(|&x| x != START).collect();
        all.sort_unstable();
        (1..RECENT).map(|i| all.get(i * all.len() / RECENT).copied().unwrap_or(0) as f32).collect::<Vec<_>>()
    }).collect()
}

/// Puts the classes of the running means in their place.
fn classify(data: &mut Data, edges: &[f32], shape: Shape) {
    let own = QUALITY + 2 * (shape.values + 1) + repeat::KINDS;
    for t in &mut data.ticks {
        for i in 0..2 { t.rows[11 + i] = (own + i * (RECENT + 1) + class(t.rows[11 + i], &edges[i * (RECENT - 1)..][..RECENT - 1])) as u16 }
    }
}

/// Inputs of a network: the number of quality values and whether it sees the quality of the first base of a run, the places
/// within runs and the repeats around them. Models made before 28 December 2026 see none of these.
#[derive(Clone, Copy)]
struct Shape { values: usize, more: bool }

impl Shape {
    fn of<const H: usize>(net: &Net<H>) -> Self { Shape { values: net.values, more: net.extras > TAGS + net.values + 1 } }
    fn entries(self) -> usize { QUALITY + self.values + 1 + if self.more { self.values + 1 + repeat::KINDS + 2 * (RECENT + 1) } else { 0 } }
    fn extras(self) -> usize { TAGS + self.values + 1 + if self.more { 2 * self.values + 1 + PLACES } else { 0 } }
}

/// What one read shows for one reference run.
#[derive(Default, Clone)]
pub struct Step {
    pub start: usize,
    pub len: usize,
    pub base: u8,
    pub gained: usize,
    pub lost: usize,
    /// First substitution as (position, called base), and how many there are.
    pub sub: Option<(usize, u8)>,
    pub subs: usize,
    pub foreign: usize,
    /// Long slips, which the network does not learn: a loop after this run as (query index, size), a deletion that starts in
    /// this run by its size, and whether this run lost bases to one.
    pub stuck: Option<(usize, usize)>,
    pub jump: usize,
    pub jumped: bool,
    /// A garbled stretch that starts in this run, as (query index, bases read, reference bases). Its runs count as lost to a slip.
    pub garbled: Option<(usize, usize, usize)>,
}

impl Step {
    fn change(&self) -> i32 {
        self.gained as i32 - self.lost as i32
    }

    /// The three outcomes of the network, with bases turned to the read by `turn`.
    fn outcome(&self, turn: impl Fn(u8) -> u8) -> [u8; 3] {
        let most = LARGE as i32;
        [(self.change().clamp(-most, most) + most) as u8, turn(self.sub.map_or(self.base, |(_, b)| b)), self.foreign.min(2) as u8]
    }
}

/// Role of one read base.
#[derive(Clone, Copy, PartialEq)]
pub enum Role { Run, Slip, Sub, Foreign }

/// Whether a wrong base repeats the base next to it, as when two neighbouring runs change length at once. Such errors
/// often have high qualities, all other wrong bases rarely do. `at` is its place in a run of `n` bases.
fn slips(base: u8, before: Option<&u8>, after: Option<&u8>, at: usize, n: usize) -> bool {
    at == 0 && before == Some(&base) || at + 1 == n && after == Some(&base)
}

/// Splits an alignment into reference runs. `bases` gives (query index, step, role) for every aligned read base.
pub fn walk(r: &Read, seq: &[u8], steps: &mut Vec<Step>, bases: &mut Vec<(usize, usize, Role)>) {
    steps.clear();
    bases.clear();
    let end = r.start + r.ops.iter().filter(|(k, _)| k.consumes_reference()).map(|(_, n)| n).sum::<usize>();
    if end > seq.len() {
        return;
    }
    let mut p = r.start;
    while p < end {
        let len = seq[p..end].iter().take_while(|&&b| b == seq[p]).count();
        steps.push(Step { start: p, len, base: seq[p], ..Default::default() });
        p += len;
    }
    let (mut p, mut i, mut s) = (r.start, 0, 0);
    let forward = |p: usize, s: &mut usize, steps: &[Step]| {
        while *s + 1 < steps.len() && p >= steps[*s].start + steps[*s].len {
            *s += 1;
        }
    };
    for &(kind, n) in &r.ops {
        match kind {
            Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => for j in 0..n {
                forward(p + j, &mut s, steps);
                let b = r.seq[i + j];
                let same = b == steps[s].base;
                if !same {
                    steps[s].sub.get_or_insert((p + j, b));
                    steps[s].subs += 1;
                }
                let Step { start, len, .. } = steps[s];
                let slip = !same && slips(b, start.checked_sub(1).and_then(|x| seq.get(x)), seq.get(start + len), p + j - start, len);
                bases.push((i + j, s, if same { Role::Run } else if slip { Role::Slip } else { Role::Sub }));
            },
            Kind::Insertion => {
                forward(p, &mut s, steps);
                let extra = &r.seq[i..i + n];
                // Aligners place an extra base at either edge of its run.
                let own = |s: usize| extra.iter().all(|&b| b == steps[s].base);
                let at = if own(s) { Some(s) } else if s > 0 && steps[s].start == p && own(s - 1) { Some(s - 1) } else { None };
                // Foreign bases belong to the run read before them, which is how they are written.
                let from = at.unwrap_or(if s > 0 && steps[s].start == p && !r.reverse { s - 1 } else { s });
                // Long runs may well be read much longer or shorter. Anything else of that size is a slip.
                if n >= SLIP && (at.is_none() || steps[from].len < SLIP) {
                    steps[from].stuck = Some((i, n));
                    i += n;
                    continue;
                }
                if at.is_some() { steps[from].gained += n } else { steps[from].foreign += n }
                bases.extend((i..i + n).map(|q| (q, from, if at.is_some() { Role::Run } else { Role::Foreign })));
            }
            Kind::Deletion => {
                forward(p, &mut s, steps);
                let slip = n >= SLIP && p + n > steps[s].start + steps[s].len;
                if slip { steps[s].jump = n }
                for j in 0..n {
                    forward(p + j, &mut s, steps);
                    if slip { steps[s].jumped = true } else { steps[s].lost += 1 }
                }
            }
            _ => {}
        }
        if kind.consumes_reference() { p += n }
        if kind.consumes_read() { i += n }
    }
    garbled(steps, bases);
}

/// Letters that have nothing to do with the reference still agree with half of it once they are aligned. A stretch of at least
/// `WIDE_MESS` columns counts as garbled when this share of them are errors.
const WIDE_MESS: usize = 50;
const MESS: f64 = 0.46;

fn garbled(steps: &mut [Step], bases: &[(usize, usize, Role)]) {
    // One long run that is read much shorter is no garbled stretch, and masked places tell nothing about the read.
    let size = |s: &Step| if s.jumped || code(s.base) > 3 { (0, 0) } else { (s.len + s.gained + s.foreign, (s.gained + s.lost).min(5) + s.foreign + s.subs) };
    let (mut found, mut from, mut columns, mut errors) = (Vec::<(usize, usize)>::new(), 0, 0, 0);
    for j in 0..steps.len() {
        let x = size(&steps[j]);
        (columns, errors) = (columns + x.0, errors + x.1);
        while columns - size(&steps[from]).0 >= WIDE_MESS {
            let x = size(&steps[from]);
            (columns, errors, from) = (columns - x.0, errors - x.1, from + 1);
        }
        if columns >= WIDE_MESS && errors as f64 >= MESS * columns as f64 {
            match found.last_mut() { Some(last) if last.1 + 1 >= from => last.1 = j, _ => found.push((from, j)) }
        }
    }
    for (mut a, mut b) in found {
        while a < b && size(&steps[a]).1 == 0 { a += 1 }
        while b > a && size(&steps[b]).1 == 0 { b -= 1 }
        let (low, high) = bases.iter().filter(|x| (a..=b).contains(&x.1)).fold((usize::MAX, 0), |x, y| (x.0.min(y.0), x.1.max(y.0 + 1)));
        if low >= high { continue }
        let span = steps[b].start + steps[b].len - steps[a].start;
        for s in &mut steps[a..=b] { (s.jumped, s.jump, s.stuck) = (true, 0, None) }
        steps[a].garbled = Some((low, high - low, span));
    }
}

/// What the quality of a read base depends on. The first base of a run carries the doubt about its length, so it
/// is kept by length. Later bases follow their position. `n` counts the bases read for a run of `len`.
fn tag(role: Role, len: usize, at: usize, n: usize, wrong: bool) -> usize {
    match role {
        Role::Slip => 40,
        Role::Sub => 41,
        Role::Foreign => 42,
        Role::Run if at == 0 => 2 * (match len { 0..=8 => len.max(1) - 1, 9..=10 => 8, 11..=13 => 9, _ => 10 }) + wrong as usize,
        Role::Run => {
            let position = if at + 1 >= n { 2 } else { (at > 2) as usize };
            22 + (match len { 0..=4 => 0, 5..=7 => 1, _ => 2 } * 3 + position) * 2 + wrong as usize
        }
    }
}

/// Runs, slips, other wrong bases and foreign bases by their tag.
fn tag_role(tag: usize) -> usize {
    tag.saturating_sub(39)
}

/// Stretch of a step in reading direction.
fn place(steps: &[Step], j: usize, reverse: bool, size: usize) -> usize {
    let (a, b) = (steps[0].start, steps[steps.len() - 1].start + steps[steps.len() - 1].len);
    stretch(if reverse { b - steps[j].start - steps[j].len } else { steps[j].start - a }, b - a, size)
}

/// Mean quality around every stretch in reading direction, from `STEPS` stretches or those of them that the read has. Without a base
/// there it repeats the one before.
fn means_of(r: &Read, steps: &[Step], bases: &[(usize, usize, Role)], size: usize) -> Vec<f64> {
    let last = &steps[steps.len() - 1];
    let mut sum = vec![(0.0, 0.0); stretches(last.start + last.len - steps[0].start, size)];
    // Garbled stretches are written apart, so they must not lower the level of the bases around them.
    for &(q, j, _) in bases.iter().filter(|x| !steps[x.1].jumped) {
        let x = &mut sum[place(steps, j, r.reverse, size)];
        *x = (x.0 + r.qual[q] as f64, x.1 + 1.0);
    }
    let mut before = 0.0;
    (0..sum.len()).map(|i| {
        let near = &sum[i.saturating_sub(STEPS / 2)..(i + STEPS / 2 + 1).min(sum.len())];
        let (all, n) = near.iter().fold((0.0, 0.0), |x, y| (x.0 + y.0, x.1 + y.1));
        if n > 0.0 { before = all / n }
        before
    }).collect()
}

/// A random piece with this share of `n` places. Pieces of all reads represent the few poor ones, which hold a large
/// part of all errors, far better than a sample of whole reads. A piece shorter than `least` is left out or prolonged to that
/// length, or to the whole read. With `ends` its middle is drawn from all places and then moved inwards, so that the ends of reads
/// teach about half as much as other places. Otherwise its start is drawn, and it hardly ever holds an end. The former is better
/// for PacBio and no better for nanopore, see benchmark/STAIRCASE.md.
fn piece(n: usize, share: f64, least: usize, ends: bool, rng: &mut Rng) -> Range<usize> {
    let least = least.min(n);
    let short = n as f64 * share < least as f64;
    if short && rng.unit() * least as f64 >= n as f64 * share { return 0..0 }
    let size = if short { least } else { ((n as f64 * share + rng.unit()) as usize).min(n) };
    let start = if ends { rng.below(n).saturating_sub(size / 2).min(n - size) } else { rng.below(n - size + 1) };
    start..start + size
}

/// Adds the steps `wanted` of a walked alignment to the training data, all in reading direction. The levels come with
/// the length of their stretches.
#[allow(clippy::too_many_arguments)]
fn collect(r: &Read, seq: &[u8], steps: &[Step], bases: &[(usize, usize, Role)], known: &[bool],
           index: &[usize; 94], shape: Shape, levels: (&[usize], usize), cap: &[usize; 4], wanted: Range<usize>, out: &mut Data) {
    out.starts.push(out.ticks.len() as u32);
    // As the molecule shows them, in reading direction.
    let source = steps[0].start..steps[steps.len() - 1].start + steps[steps.len() - 1].len;
    let (mut own, mut repeats) = (seq[source.clone()].to_vec(), Vec::new());
    if r.reverse { flip(&mut own) }
    repeat::mark(&own, false, &mut repeats);
    let turn = |b: u8| code(if r.reverse { complement(b) } else { b }).min(3) as u8;
    let base = |j: usize| bases[if r.reverse { bases.len() - 1 - j } else { j }];
    let (mut at, mut gone, mut qualities, mut before) = (0, false, Before::none(shape.values), PAST - 1);
    for i in 0..wanted.end {
        let j = if r.reverse { steps.len() - 1 - i } else { i };
        let s = &steps[j];
        let begin = at;
        while at < bases.len() && base(at).1 == j { at += 1 }
        let context = context(seq, s.start, s.len, r.reverse, cap);
        let inside = i >= wanted.start;
        if inside {
            let mut rows = rows(context, before, levels.0[place(steps, j, r.reverse, levels.1)], &qualities, repeats[if r.reverse { source.end - s.start - s.len } else { s.start - source.start }], [0; 2], shape);
            rows[11..13].copy_from_slice(&qualities.raw());
            out.ticks.push(Tick { rows, outcome: s.outcome(turn), known: known[j], at: out.marks.len() as u32 });
            out.sites.push(site::note(site::key(seq, s.start, s.len, r.reverse), code(if r.reverse { complement(s.base) } else { s.base })));
        }
        let own = (begin..at).filter(|&x| base(x).2 != Role::Foreign).count();
        let mut k = 0;
        for x in begin..at {
            let (q, _, role) = base(x);
            let value = index[(r.qual[q] as usize).min(93)];
            let tag = tag(role, s.len, k, own, s.change() != 0 || (gone && k == 0));
            if inside { out.marks.push(Mark { extra: extra(tag, k, own, &qualities, shape), value: if known[j] { value as u8 } else { SKIP } }) }
            qualities.then(x - begin, value, r.qual[q].min(93));
            k += (role != Role::Foreign) as usize;
        }
        gone = begin == at;
        before = past(s.change(), s.sub.is_some(), s.foreign > 0);
    }
}

/// Table rows of base `at` of a run that shows `n` bases, foreign ones not counted.
fn extra(tag: usize, at: usize, n: usize, before: &Before, shape: Shape) -> [u16; EXTRA] {
    let mut out = [tag as u16, (TAGS + before.last) as u16, NONE, NONE, NONE];
    if shape.more {
        let places = TAGS + shape.values + 1;
        out[2] = (places + at.min(FROM_FIRST - 1) * FROM_LAST + n.saturating_sub(at + 1).min(FROM_LAST - 1)) as u16;
        // The base right after the first one sees its quality as the last one.
        if at > 1 { out[3] = (places + PLACES + before.first) as u16 }
        out[4] = (places + PLACES + shape.values + before.second) as u16;
    }
    out
}

/// Evenly spaced entries when there are more than `most`.
/// Relative lengths of the second molecules, from long good clips with their places. A sample that differs from the reference
/// clips many reads at one place, joined molecules only one. A handful says nothing.
fn joined(clips: &[((usize, usize), f32)]) -> Vec<f32> {
    let single = slips::lonely(&clips.iter().map(|x| x.0).collect::<Vec<_>>());
    let out: Vec<f32> = clips.iter().zip(single).filter(|x| x.1).map(|x| x.0.1).collect();
    if out.len() < 5 { Vec::new() } else { out }
}

fn thin<T>(all: Vec<T>, most: usize) -> Vec<T> {
    let step = all.len().div_ceil(most).max(1);
    all.into_iter().step_by(step).collect()
}

/// Rare moves borrow from all moves of their own read group, which keeps poor reads poor along their whole length.
fn smooth(drift: &mut [f32]) {
    for group in drift.chunks_mut((LEVELS + 1) * LEVELS) {
        let mut all = vec![0.01 / LEVELS as f32; LEVELS];
        group.iter().enumerate().for_each(|(i, x)| all[i % LEVELS] += x);
        normalise(&mut all);
        group.iter_mut().enumerate().for_each(|(i, x)| *x += 2.0 * all[i % LEVELS]);
        group.chunks_mut(LEVELS).for_each(normalise);
    }
}

/// Mean quality of the aligned bases, without loops.
fn usual(r: &Read) -> f64 {
    let long = |o: &(Kind, usize)| o.0 == Kind::Insertion && o.1 >= SLIP;
    if !r.ops.iter().any(long) { return mean(r.aligned()) }
    let (mut at, mut sum, mut n) = (0, 0.0, 0.0);
    for o in &r.ops {
        if !o.0.consumes_read() { continue }
        if o.0 != Kind::SoftClip && !long(o) {
            sum += r.qual[at..at + o.1].iter().map(|&q| q as f64).sum::<f64>();
            n += o.1 as f64;
        }
        at += o.1;
    }
    sum / f64::max(n, 1.0)
}

/// Mean error that qualities promise.
fn promised(qual: impl Iterator<Item = u8>) -> f64 {
    let chance: [f64; 94] = std::array::from_fn(|q| 10f64.powf(q as f64 / -10.0));
    let (mut sum, mut n) = (0.0, 0.0);
    for q in qual { (sum, n) = (sum + chance[(q as usize).min(93)], n + 1.0) }
    sum / f64::max(n, 1.0)
}

fn usable(r: &Read) -> bool {
    r.mapq >= 20 && !r.hard && r.seq.len() >= 100
}

/// Depth and one difference on each strand. Long runs also count the more accurate half of the reads.
type Allele = (i64, [u32; 2], [u32; 2]);

/// What reads show on neighbouring bases: changes of depth by [forward, reverse] for all reads, then for the better ones, and
/// the length and differences of runs by their first base.
struct Pile { depth: Vec<[i32; 4]>, found: HashMap<u32, (usize, Vec<Allele>)> }

/// Memory of one entry of `found`.
const FOUND: usize = 200;

impl Tile for Pile {
    fn new() -> Self { Pile { depth: vec![[0; 4]; TILE], found: HashMap::new() } }
    fn bytes(&self) -> usize { size_of::<[i32; 4]>() * TILE + FOUND * self.found.len() }
}

/// Whether the sample itself differs here. Variants appear on both strands, while errors that recur at one place
/// mostly do so on one. Long runs fail often, so there only the more accurate reads decide.
fn variant(len: usize, all: [u32; 2], best: [u32; 2], alleles: &[Allele]) -> bool {
    let long = len > 4;
    let depth = if long { best } else { all };
    alleles.iter().any(|a| {
        let n = if long { a.2 } else { a.1 };
        n[0] + n[1] >= 3 && (0..2).all(|s| n[s] as f64 >= if long { 0.3 } else { 0.2 } * depth[s].max(1) as f64)
    })
}

fn allele(s: &Step) -> Option<i64> {
    if let Some((_, n)) = s.stuck {
        Some(-1000 - n as i64)
    } else if s.jumped {
        Some(-100)
    } else if let Some((p, b)) = s.sub {
        Some(1000 + ((p - s.start) * 4 + code(b).min(3)) as i64)
    } else if s.foreign > 0 {
        Some(-1000 - s.foreign as i64)
    } else {
        (s.change() != 0).then(|| (s.change() as i64).clamp(-99, 99))
    }
}

pub fn train(bam: &Path, reference: &[Contig], effort: &Effort, report: Report) -> Result<(Long, Made)> {
    let (guided, budget) = (effort.guided, SAMPLE * effort.budget);
    let stretch = if guided { SHORT } else { WIDE } / STEPS;
    // Pass one finds read lengths, qualities and the read quality that marks the better 60%.
    let mut means = vec![0u64; 94 * 64];
    let mut lengths: Vec<u32> = Vec::new();
    let mut used = [0u64; 94];
    let (mut aligned, mut worst) = (0f64, 0f64);
    scan(bam, reference, false, |x| report("Checking alignments", x), |r| {
        if r.hard { return Ok(()) }
        lengths.push(r.seq.len() as u32);
        if usable(r) {
            aligned += r.seq.len() as f64;
            means[(usual(r) * 64.0) as usize] += 1;
            worst = worst.max(promised(r.qual.iter().copied()));
            r.qual.iter().for_each(|&q| used[(q as usize).min(93)] += 1);
        }
        Ok(())
    })?;
    let total: u64 = means.iter().sum();
    if total < 200 {
        return Err(Problem::new("Too few reads to learn from").file(bam).fact("Usable", format!("{total} long reads")).fact("Needed", 200).advice("Use a BAM with more primary alignments of mapping quality 20 or more.").into());
    }
    let start = match crate::model::start(effort, if guided { "nanopore" } else { "pacbio" }, &used)? { Some(Profile::Nanopore(m) | Profile::Pacbio(m)) => Some(m), _ => None };
    let alphabet: Vec<u8> = start.as_ref().map_or_else(|| (0..94).filter(|&q| used[q as usize] > 0).collect(), |m| m.alphabet.clone());
    if alphabet.len() < 3 {
        return Err(Problem::new("The base qualities carry no information").file(bam).fact("Different values", alphabet.len()).advice("Use reads with real base qualities. PacBio CLR reads have none.").into());
    }
    memory::compare(2 * TRIALS, size_of::<(u32, u8)>())?;
    let index = nearest(&alphabet);
    let mut below = 0;
    let bar = means.iter().position(|&n| { below += n; below as f64 > 0.4 * total as f64 }).unwrap_or(0);
    let better = |r: &Read| (usual(r) * 64.0) as usize > bar;

    // Pass two collects every difference to find variants, and the places that are covered well enough to judge.
    let mut local = vec![0u64; 94 * 64];
    let masked = masks_variants(reference);
    let doubles: Vec<Vec<(usize, usize)>> = reference.iter().map(|c| repeat::pairs(&c.seq)).collect();
    let (mut variants, mut covered, mut depth) = (HashSet::new(), Marks::new(reference), [0i32; 4]);
    let sample = (1.4 * budget).min(aligned) as usize;
    let mut tiles = Tiles::<Pile>::new(reference, info(bam)?.sorted, memory::plan(reference, sample)?);
    let mut judge = |c: usize, i: usize, t: Option<&Pile>| {
        if t.is_none() && depth[0] + depth[1] < 8 { return }
        for j in 0..TILE {
            if let Some(t) = t { for (d, x) in depth.iter_mut().zip(t.depth[j]) { *d += x } }
            if depth[0] + depth[1] >= 8 && depth[0].min(depth[1]) >= 3 { covered.set(reference, c, i * TILE + j) }
            let d = |i: usize| [depth[i] as u32, depth[i + 1] as u32];
            if let Some((len, list)) = t.and_then(|t| t.found.get(&(j as u32))) {
                if variant(*len, d(0), d(2), list) { variants.insert((c, i * TILE + j)); }
            }
        }
    };
    let (mut steps, mut bases) = (Vec::new(), Vec::new());
    scan(bam, reference, false, |x| report("Identifying informative positions", x), |r| {
        if !usable(r) { return Ok(()) }
        let (good, strand) = (better(r), r.reverse as usize);
        let seq = &reference[r.contig].seq;
        walk(r, seq, &mut steps, &mut bases);
        let Some(last) = steps.last() else { return Ok(()) };
        means_of(r, &steps, &bases, stretch).iter().for_each(|x| local[(x * 64.0) as usize] += 1);
        tiles.arrive(reference, r.contig, r.start, &mut judge)?;
        for (place, change) in [(r.start, 1), (last.start + last.len, -1)] {
            let d = &mut tiles.at(r.contig, place).depth[place % TILE];
            d[strand] += change;
            if good { d[2 + strand] += change }
        }
        for s in &steps {
            if let Some(a) = allele(s) {
                // Where known variants are masked, nobody has to look for them, but for repeats, as masks tell little about those.
                let near = || { let d = &doubles[r.contig]; d.get(d.partition_point(|x| x.1 + 2 < s.start)).is_some_and(|x| x.0 <= s.start + s.len + 2) };
                if masked && !near() { continue }
                let found = &mut tiles.at(r.contig, s.start).found;
                let before = found.len();
                let list = &mut found.entry((s.start % TILE) as u32).or_insert_with(|| (s.len, Vec::new())).1;
                let i = list.iter().position(|x| x.0 == a).unwrap_or_else(|| { list.push((a, [0; 2], [0; 2])); list.len() - 1 });
                list[i].1[strand] += 1;
                list[i].2[strand] += good as u32;
                let new = found.len() - before;
                tiles.spent += FOUND * new;
            }
        }
        Ok(())
    })?;
    tiles.finish(&mut judge);

    // Pass three keeps a random part of the reads for the network and measures the rest from all of them.
    let (k, shape) = (alphabet.len(), Shape { values: alphabet.len(), more: true });
    let (groups, cuts) = (split(&means, READS), split(&local, LEVELS));
    let mut drift = vec![0f32; READS * (LEVELS + 1) * LEVELS];
    lengths.sort_unstable();
    let spans: Vec<usize> = (1..SPANS).map(|i| lengths[i * lengths.len() / SPANS] as usize).collect();
    let mut quality = vec![0.1f32; SPANS * READS];
    let keep = (budget * 1.35 / aligned).min(1.0);
    // The more data, the smaller the share of every read. Before the usual piece gets too short, fewer reads give one.
    let least = if keep * aligned / 1.35 < LEAST as f64 * total as f64 { LEAST } else { 0 };
    let mut rng = Rng::new(effort.seed, 0);
    let mut data = Data::with_room(sample);
    let mut lengths_seen = [[0u64; RUN + 1]; 4];
    let (mut size, mut foreign) = (vec![0f32; 2 * RUNS * SIZES], vec![0f32; SIZES]);
    let (mut ragged, mut ragged_seen, mut ragged_size, mut ragged_quality) = ([0f32; 2], 0f32, vec![0f32; 2 * RAGGED], vec![0f32; 2 * (k + 1) * k]);
    let (mut stands, mut more) = (vec![0f32; STANDS], [(0f32, 0f32); RUNS]);
    let (mut clips, mut slips) = ([Vec::new(), Vec::new()], slips::Seen::default());
    let (mut folds, mut glued) = (Vec::new(), Vec::new());
    let mut courses = vec![Vec::new(); READS];
    let mut trials: Vec<(Vec<u8>, usize, usize)> = Vec::new();
    // By how much reads show repeats of two letters longer.
    let mut doubled: HashMap<(u32, u32), Vec<i32>> = HashMap::new();
    let mut middles = Middles::new(reference);
    let (mut placed, some, mut lot) = (Vec::new(), PLACED / total as f64, Rng::new(effort.seed, 2));
    let (mut identity, mut informative, mut reads, mut real) = (0.0, 0u64, 0u64, Counts::new(k));
    scan(bam, reference, false, |x| report("Collecting read statistics", x), |r| {
        if !usable(r) { return Ok(()) }
        let seq = &reference[r.contig].seq;
        walk(r, seq, &mut steps, &mut bases);
        if steps.len() < 3 { return Ok(()) }
        reads += 1;
        let ends = steps.len() - 1;
        middles.add(reference, r.contig, (steps[0].start + steps[ends].start) / 2);
        if lot.unit() < some { placed.push((r.contig as u32, steps[0].start as u32, (steps[ends].start + steps[ends].len) as u32)) }
        // Partial runs at read ends, thinly covered sites and the neighbours of unknown bases teach nothing.
        let known = |j: usize| {
            let s = &steps[j];
            let open = j > 0 && j < ends && covered.get(r.contig, s.start)
                && [j - 1, j, j + 1].iter().all(|&i| code(steps[i].base) < 4);
            open && ![j - 1, j, j + 1].iter().any(|&i| variants.contains(&(r.contig, steps[i].start)))
        };
        let mut known: Vec<bool> = (0..steps.len()).map(known).collect();
        // A repeat that changed by whole units belongs to a table of its own, or to the sample.
        repeat::changes(&r.ops, r.start, &doubles[r.contig], |i, change| {
            doubled.entry((r.contig as u32, i as u32)).or_default().push(change);
            if change == 0 || change % 2 != 0 { return }
            let (from, to) = doubles[r.contig][i];
            for j in steps.partition_point(|s| s.start + s.len < from)..steps.partition_point(|s| s.start <= to) { known[j] = false }
        });
        let group = part(&groups, usual(r));
        for (j, s) in steps.iter().enumerate() {
            if !known[j] { continue }
            slips.over(s.len, group);
            if s.jump > 0 { slips.jump(r.contig, s.start, s.jump) }
            if let Some((q, n)) = s.stuck {
                let (mut loop_, mut quality) = (r.seq[q..q + n].to_vec(), r.qual[q..q + n].iter().map(|&q| index[(q as usize).min(93)] as u8).collect::<Vec<_>>());
                if r.reverse { flip(&mut loop_); quality.reverse() }
                slips.stuck(r.contig, s.start, loop_, quality);
            }
            if let Some((q, n, span)) = s.garbled {
                let mut quality: Vec<u8> = r.qual[q..q + n].iter().map(|&q| index[(q as usize).min(93)] as u8).collect();
                if r.reverse { quality.reverse() }
                slips.garbled(r.contig, s.start, group, span, quality);
            }
            // What is left of a run after a long deletion says nothing about its usual errors.
            known[j] = !s.jumped;
        }
        // Few reads hold many of the errors, so all reads count here.
        for &(q, _, role) in bases.iter().filter(|x| known[x.1]) { real.qualities[role as usize * k + index[(r.qual[q] as usize).min(93)]] += 1 }
        let (mut good, mut bad) = (0.0, 0.0);
        for (j, s) in steps.iter().enumerate() {
            if !known[j] { continue }
            real.add(s.len, s.outcome(|b| code(b).min(3) as u8), s.sub.is_some(), near(&steps, j, r.reverse));
            lengths_seen[code(if r.reverse { complement(s.base) } else { s.base })][s.len.min(RUN)] += 1;
            let n = s.change().unsigned_abs() as usize;
            if n >= LARGE { size[((s.change() < 0) as usize * RUNS + run_group(s.len)) * SIZES + (n - LARGE).min(SIZES - 1)] += 1.0 }
            if s.foreign >= 2 { foreign[(s.foreign - 2).min(SIZES - 1)] += 1.0 }
            if let (Some((place, b)), 2.., 0) = (s.sub, s.len, s.change()) {
                let (before, after) = (steps[j - 1].base, steps[j + 1].base);
                let at = if r.reverse { s.start + s.len - 1 - place } else { place - s.start };
                let run = if r.reverse { [after, s.base, before].map(complement) } else { [before, s.base, after] };
                if s.subs == 1 { stands[stand(if r.reverse { complement(b) } else { b }, run, s.len) + third(at, s.len)] += 1.0 }
                let (most, also) = (s.len.min(1 + MORE), s.subs.min(1 + MORE) - 1);
                let x = &mut more[run_group(s.len)];
                *x = (x.0 + also as f32, x.1 + also as f32 + (also + 1 < most) as u8 as f32);
            }
            let wrong = s.sub.is_some() as u8 as f64;
            good += (s.len as f64 - s.change().min(0).unsigned_abs() as f64 - wrong).max(0.0);
            bad += s.change().unsigned_abs() as f64 + s.foreign as f64 + wrong;
        }
        bad += steps.iter().map(|s| s.jump + s.stuck.map_or(0, |x| x.1)).sum::<usize>() as f64;
        if good + bad > 0.0 {
            identity += good / (good + bad);
            informative += 1;
        }
        let levels: Vec<usize> = means_of(r, &steps, &bases, stretch).iter().map(|&x| part(&cuts, x)).collect();
        let mut before = LEVELS;
        quality[spans.partition_point(|&x| x <= r.seq.len()) * READS + group] += 1.0;
        for &level in &levels {
            drift[(group * (LEVELS + 1) + before) * LEVELS + level] += 1.0;
            before = level;
        }
        courses[group].push(levels.iter().map(|&x| x as u8).collect());
        let wanted = piece(steps.len(), keep, least, !guided, &mut rng);
        if !wanted.is_empty() { collect(r, seq, &steps, &bases, &known, &index, shape, (&levels, stretch), &[RUN; 4], wanted, &mut data) }
        let source = &seq[steps[0].start..steps[ends].start + steps[ends].len];
        let size = source.len().min(TRIAL);
        let start = rng.below(source.len() - size + 1);
        let wanted = start..start + size;
        if rng.unit() < source.len() as f64 / size as f64 * TRIALS as f64 / aligned {
            // Unknown bases become random ones.
            let from = if r.reverse { source.len() - wanted.end } else { wanted.start };
            let mut t: Vec<u8> = source[wanted].iter().map(|&b| if code(b) > 3 { b"ACGT"[rng.below(4)] } else { b }).collect();
            if r.reverse { t = t.iter().rev().map(|&b| complement(b)).collect() }
            trials.push((t, from, source.len()));
        }
        if let Some(f) = r.fold { folds.push((f.ratio, f.skip as u16, part(&groups, f.quality) as u8)) }
        // An alignment that stops at the edge of the reference clips good bases.
        if r.fold.is_none() && r.start >= 200 && steps[ends].start + 200 < seq.len() {
            ragged_seen += 1.0;
            let (n, usual) = (r.ops.len(), mean(r.aligned()));
            for (at, (kind, size)) in [(0, r.ops[0]), (1, r.ops[n - 1])] {
                if kind != Kind::SoftClip { continue }
                let clip = if at == 0 { &r.qual[..size] } else { &r.qual[r.qual.len() - size..] };
                if size >= 200 && mean(clip) >= 0.75 * usual {
                    let place = if at == 0 { steps[0].start } else { steps[ends].start };
                    glued.push(((r.contig, place), size as f32 / (r.qual.len() - size).max(1) as f32));
                }
                if size >= ragged_edge(RAGGED) { continue }
                // Other long clips of good bases come from a sample that differs from the reference.
                if size <= 100 || mean(clip) < usual / 2.0 {
                    let end = at ^ r.reverse as usize;
                    ragged[end] += 1.0;
                    if size <= 100 && clips[end].len() < CLIPS {
                        let mut clip = if at == 0 { r.seq[..size].to_vec() } else { r.seq[r.seq.len() - size..].to_vec() };
                        if r.reverse { flip(&mut clip) }
                        clips[end].push(clip);
                    }
                    ragged_size[end * RAGGED + (1..RAGGED).find(|&i| size < ragged_edge(i)).unwrap_or(RAGGED) - 1] += 1.0;
                    let mut before = k;
                    for i in 0..size {
                        let value = index[(clip[if r.reverse { size - 1 - i } else { i }] as usize).min(93)];
                        ragged_quality[((size >= FEW) as usize * (k + 1) + before) * k + value] += 1.0;
                        before = value;
                    }
                }
            }
        }
        Ok(())
    })?;
    if data.ticks.iter().filter(|t| t.known).count() < 300_000 {
        return Err(Problem::new("Too little sequence is covered well enough").file(bam).fact("Needed", "8x, to tell errors from variants").advice("Use a deeper BAM, or cut it down to a region that is covered 8x or more.").into());
    }
    // A row needs about 300 runs to be learned.
    let cap = lengths_seen.map(|n| (1..=RUN).rev().find(|&l| n[l..].iter().sum::<u64>() >= 300).unwrap_or(1));
    for t in &mut data.ticks {
        let own = t.rows[5] as usize - OWN;
        t.rows[5] = (OWN + own / (RUN + 1) * (RUN + 1) + (own % (RUN + 1)).min(cap[own / (RUN + 1)])) as u16;
    }
    let recent = edges(&data);
    classify(&mut data, &recent, shape);
    data.close();
    let mut made = Made::of(&data, effort);
    let net = Net::train(&data, start.map(|m| m.net.with_rows(shape.entries(), shape.extras(), |i| i)), effort.seed, shape.entries(), shape.extras(), k, ROUNDS, |share, loss| {
        report("Training model", share);
        if let (Some(loss), true) = (loss, std::env::var_os("MIMIK_LOSS").is_some()) { eprintln!("trained {share:.2} errors {:.5} qualities {:.5}", loss[0], loss[1]) }
    });
    if let Some(bam) = &effort.unseen {
        let mut all = 0.0;
        scan(bam, reference, false, |_| {}, |r| { if usable(r) { all += r.seq.len() as f64 } Ok(()) })?;
        let mut unseen = Data::default();
        scan(bam, reference, false, |x| report("Judging the network", x), |r| {
            if !usable(r) { return Ok(()) }
            let seq = &reference[r.contig].seq;
            walk(r, seq, &mut steps, &mut bases);
            let n = steps.len();
            let known: Vec<bool> = (0..n).map(|j| j > 0 && j + 1 < n && steps[j - 1..=j + 1].iter().all(|s| code(s.base) < 4)).collect();
            let levels: Vec<usize> = means_of(r, &steps, &bases, stretch).iter().map(|&x| part(&cuts, x)).collect();
            let wanted = piece(n, (UNSEEN * 1.35 / all).min(1.0), LEAST, !guided, &mut rng);
            if !wanted.is_empty() { collect(r, seq, &steps, &bases, &known, &index, shape, (&levels, stretch), &cap, wanted, &mut unseen) }
            Ok(())
        })?;
        classify(&mut unseen, &recent, shape);
        unseen.close();
        made.unseen = Some(net.test(&unseen));
    }
    for row in size.chunks_mut(SIZES).chain([&mut foreign[..]]) {
        row.iter_mut().enumerate().for_each(|(i, x)| *x += 1.0 / (i + 1).pow(2) as f32);
        normalise(row);
    }

    // A few made-up errors, one in every third, stand in where hardly any were seen.
    stands.iter_mut().for_each(|x| *x += 1.0);
    stands.chunks_mut(3).for_each(normalise);
    smooth(&mut drift);
    ragged_quality.iter_mut().for_each(|x| *x += 0.01);
    ragged_quality.chunks_mut(k).for_each(normalise);
    for row in ragged_size.chunks_mut(RAGGED) { row[0] += 1.0; normalise(row) }
    // The outermost 0.1% are dropped. They would stretch the range for a handful of reads.
    let edge = lengths.len() / 1000;
    let kept = &lengths[edge..lengths.len() - edge];
    let (shortest, longest) = (kept[0].max(1) as usize, kept[kept.len() - 1] as usize + 1);
    let mut histogram = vec![0f32; LENGTHS];
    for &n in kept {
        let x = (n as f64 / shortest as f64).ln() / (longest as f64 / shortest as f64).ln();
        histogram[((x * LENGTHS as f64) as usize).min(LENGTHS - 1)] += 1.0;
    }
    normalise(&mut histogram);
    let glued = joined(&glued);
    let gc = uneven::recovery(&placed, reference);
    let mut model = Long {
        glue: glued.len() as f32 / ragged_seen.max(1.0), glued: thin(glued, FOLDS),
        reads, mean_identity: identity / informative.max(1) as f64, shortest, longest, lengths: histogram, cap, size, foreign,
        stretch, courses: courses.into_iter().map(|x| thin(x, COURSES)).collect(), whole: false, pairs: Vec::new(),
        joint: vec![1.0; NEAR * TOGETHER], recent, stands, more: more.iter().map(|x| x.0 / x.1.max(1.0)).collect(),
        adapters: clips.map(|x| Adapter::find(&x)), slips: noticed(slips.learn(k, READS), effort.seed), worst: (worst * 1.0001).min(1.0),
        ragged: ragged.iter().map(|x| x / ragged_seen.max(1.0)).collect(), ragged_size, ragged_quality, drift, odds: vec![1.0; LONG * PARTS[3]], tilt: untilted(&alphabet, &used, ROLES), alphabet, net,
        fold: folds.len() as f32 / reads.max(1) as f32, folds: thin(folds, FOLDS),
        site: [0.0; SPREADS], uneven: uneven::learn(&middles, reference, &gc, lengths[lengths.len() / 2] as usize), gc, spans, groups: { quality.chunks_mut(READS).for_each(normalise); quality },
    };
    let agreement = Agreement::real(&data);
    // The comparison needs room of its own.
    drop(data);
    let trials_at: Vec<u32> = trials.iter().scan(0, |at, x| { *at += x.0.len() as u32; Some(*at - x.0.len() as u32) }).collect();
    for round in 0..CORRECTIONS {
        report("Comparing with real reads", round as f64 / CORRECTIONS as f64);
        let t = Tables::new(&model);
        // Every piece is written twice, which shows how often two reads agree.
        let written = trials.par_chunks(BLOCK / 2).enumerate().map(|(i, trials)| {
            let pens = trials.iter().chain(trials).enumerate().map(|(j, (template, from, length))| {
                // Poor reads are few and hold many errors, so groups are spread evenly instead of drawn.
                let share = ((i * BLOCK + j) as f64 * 0.618_033_988_749_895).fract() as f32;
                let part = Part { template: template.clone(), from: *from, length: *length, group: Some(model.group(*length, share)), ends: [true; 2] };
                Pen { path: Some(Vec::with_capacity(template.len() + 1)), ..Pen::new(vec![part], Rng::new(effort.seed.wrapping_add(1), (i * BLOCK + j) as u64)) }
            }).collect();
            let mut counts = Counts::new(k);
            for (j, pen) in write(&model, &t, pens).into_iter().enumerate() {
                let j = j % trials.len();
                counts.read(&trials[j].0, Read { seq: pen.seq, qual: pen.qual, ..Default::default() }, &pen.path.unwrap(), &index, trials_at[i * BLOCK / 2 + j], if trials[j].1 > 0 { WARM } else { 0 }, j % 2 == 1);
            }
            counts
        }).reduce(|| Counts::new(k), Counts::merge);
        if std::env::var_os("MIMIK_LOSS").is_some() { eprintln!("real {}\nwritten {}", real.show(&model.alphabet), written.show(&model.alphabet)) }
        correct(&mut model.odds, &mut model.joint, &mut model.tilt, &real, &written);
        agreement.correct(&Agreement::of(written.readings), 0.5, &mut model.site);
    }
    // Only now, as the counts above leave these changes out.
    let mut doubled: Vec<_> = doubled.into_iter().collect();
    doubled.sort_unstable_by_key(|x| x.0);
    model.pairs = repeat::habit(doubled.into_iter().map(|((c, i), all)| { let (a, b) = doubles[c as usize][i as usize]; (b - a, all) }));
    report("Comparing with real reads", 1.0);
    Ok((model, made))
}

/// Reads written together. A read has its own random numbers and does not depend on the others.
const BLOCK: usize = 128;
/// Memory that a thread needs for every base of a block, measured with all platforms.
const EACH: usize = 8;

pub struct Job<'a> {
    pub model: &'a Long,
    pub genome: &'a Genome<'a>,
    pub coverage: f64,
    pub seed: u64,
}

/// Letters made up at random sometimes look like the reference, and such stretches were not counted. Some more have to be written
/// for as many to be seen.
fn noticed(mut s: Slips, seed: u64) -> Slips {
    if s.garbles.is_empty() { return s }
    const TRIED: usize = 400;
    let mut rng = Rng::new(seed, 0x6a7b);
    let seen = (0..TRIED).filter(|_| {
        let (n, span) = s.garbles[rng.below(s.garbles.len())];
        let (n, span, edge) = (n as usize, span as usize, 200);
        let mut letters = |n: usize| (0..n).map(|_| b"ACGT"[rng.below(4)]).collect::<Vec<u8>>();
        let (template, middle) = (letters(edge + span + edge), letters(n));
        let read = [&template[..edge], &middle, &template[edge + span..]].concat();
        let path: Vec<usize> = (0..=template.len()).map(|i| if i < edge { i } else if i < edge + span { edge + (i - edge) * n / span } else { i + n - span }).collect();
        let r = Read { ops: align(&template, &read, &path), qual: vec![0; read.len()], seq: read, ..Default::default() };
        let (mut steps, mut bases) = (Vec::new(), Vec::new());
        walk(&r, &template, &mut steps, &mut bases);
        steps.iter().any(|s| s.garbled.is_some())
    }).count();
    let more = TRIED as f32 / seen.max(TRIED / 10) as f32;
    s.garbled.iter_mut().for_each(|x| *x = (*x * more).min(0.009));
    s
}

struct Tables {
    size: Alias,
    foreign: Alias,
    ragged_size: Alias,
    ragged_quality: Alias,
    drift: Alias,
    groups: Alias,
    site: Factors,
    loops: Option<Loops>,
    noise: Option<Alias>,
    pairs: Option<Alias>,
    /// Chance to read a molecule by its GC percent. Empty without an effect.
    gc: Vec<f64>,
}

impl Tables {
    /// Chance to read these bases.
    fn read(&self, m: &Long, place: &Place, start: usize, n: usize) -> f64 {
        let gc = if self.gc.is_empty() { 1.0 } else { self.gc[gc_percent(&place.contig.seq[start..start + n]).unwrap_or(50)] };
        gc * uneven::keep(&m.uneven, place.key, start + n / 2)
    }

    fn new(m: &Long) -> Self {
        Tables {
            size: Alias::new(&m.size, SIZES),
            foreign: Alias::new(&m.foreign, SIZES),
            ragged_size: Alias::new(&m.ragged_size, RAGGED),
            ragged_quality: Alias::new(&m.ragged_quality, m.alphabet.len()),
            drift: Alias::new(&m.drift, LEVELS),
            groups: Alias::new(&m.groups, READS),
            site: Factors::new(&m.site),
            loops: Loops::new(&m.slips, m.alphabet.len()),
            gc: m.gc.iter().map(|x| (x / m.gc.iter().fold(0f32, |a, &b| a.max(b))) as f64).collect(),
            noise: (!m.slips.garbled.is_empty()).then(|| Alias::new(&m.slips.noise, m.alphabet.len())),
            pairs: (!m.pairs.is_empty()).then(|| Alias::new(&m.pairs, repeat::CHANGES)),
        }
    }
}

pub fn run(job: &Job, out: &mut [Out], progress: impl FnMut(f64)) -> Result<Totals> {
    let m = job.model;
    let t = Tables::new(m);
    let places = job.genome;
    // Choosing every molecule first fixes the exact depth independently of threads.
    let lengths = Alias::new(&m.lengths, LENGTHS);
    // One read is the least that can be written, however low the depth.
    let target = ((job.coverage * job.genome.size).round() as u64).max(1);
    let mut rng = Rng::new(job.seed, u64::MAX);
    let (mut plan, mut sum) = (Vec::new(), 0u64);
    while sum < target {
        let place = places.index(&mut rng);
        let n = m.length((lengths.sample(0, &mut rng) as f64 + rng.unit()) / LENGTHS as f64) as usize;
        let n = n.clamp(1, places.places[place].len);
        // The last read is kept when that brings the total closer.
        if sum + n as u64 / 2 > target && !plan.is_empty() { break }
        sum += n as u64;
        plan.push((place as u32, n as u32));
    }
    let ends = blocks(plan.iter().map(|x| x.1), sum);
    let starts = |b: usize| if b == 0 { 0 } else { ends[b - 1] };
    let largest = (0..ends.len()).map(|b| plan[starts(b)..ends[b]].iter().map(|x| x.1 as usize).sum::<usize>()).max().unwrap_or(0);
    let (threads, room) = memory::share(EACH * largest + (1 << 20))?;
    engine::run(ends.len() as u64, threads, room, out, progress, |b| {
        let first = starts(b as usize);
        block(m, &t, places, first, &plan[first..ends[b as usize]], job.seed)
    })
}

/// Where blocks of reads end. Small jobs get small blocks, or threads run out of work before the end. A block has some reads
/// at least, as they are written side by side. The sizes must not depend on the number of threads, as the compressed file would.
fn blocks(reads: impl Iterator<Item = u32>, bases: u64) -> Vec<usize> {
    let (mut ends, mut n, mut sum) = (Vec::new(), 0, 0);
    let mut last = 0;
    for x in reads {
        n += 1;
        sum += x as u64;
        if n - last == BLOCK || n - last >= BLOCK / 2 && sum >= bases / 256 {
            ends.push(n);
            (last, sum) = (n, 0);
        }
    }
    if last < n { ends.push(n) }
    ends
}

fn block(m: &Long, t: &Tables, places: &Genome, first: usize, plan: &[(u32, u32)], seed: u64) -> Block {
    let start = |i: usize| {
        let (place, n) = plan[i];
        let mut rng = Rng::new(seed, (first + i) as u64);
        let (place, total) = (&places.places[place as usize], n as usize);
        let fold = (rng.unit() < m.fold as f64).then(|| m.folds[rng.below(m.folds.len())]);
        let glued = (fold.is_none() && m.glue > 0.0 && rng.unit() < m.glue as f64).then(|| m.glued[rng.below(m.glued.len())]);
        let mut n = fold.map(|f| f.0).or(glued).map_or(total, |ratio| ((total as f64 / (1.0 + ratio as f64)) as usize).max(1));
        // Either molecule may come first.
        if glued.is_some() && n < total && rng.below(2) == 0 { n = total - n }
        let whole = &place.contig.seq;
        let start = place.accepted(n, &mut rng, |s| t.read(m, place, s, n));
        let forward = rng.next() >> 63 == 0;
        let mut template = whole[start..start + n].to_vec();
        if !forward { flip(&mut template) }
        let sign = |forward: bool| if forward { "+" } else { "-" };
        let mut head = format!("@read_{} hap={} ref={}:{}-{}", first + i + 1, place.hap, place.contig.name, start + 1, start + n);
        let mut strand = sign(forward).to_string();
        let mut parts = Vec::new();
        // A read that folds back repeats the end of its molecule along the other strand.
        if let Some((part, group)) = fold.map(|f| (turn(n, total - n, f.1 as usize), f.2 as usize)).filter(|b| !b.0.is_empty()) {
            let (a, b) = if forward { (start + part.start, start + part.end) } else { (start + n - part.end, start + n - part.start) };
            write!(head, ",{}:{}-{}", place.contig.name, a + 1, b).unwrap();
            strand = format!("{strand},{}", sign(!forward));
            let mut back = template[part].to_vec();
            flip(&mut back);
            parts.push(Part { from: 0, length: back.len(), group: Some(group), ends: [false, true], template: back });
        }
        let mut group = None;
        if glued.is_some() && n < total {
            // The header names one haplotype, so both molecules come from it.
            let other = (0..100).map(|_| &places.places[places.index(&mut rng)]).find(|x| x.hap == place.hap).unwrap_or(place);
            let size = (total - n).min(other.len);
            let start = other.accepted(size, &mut rng, |s| t.read(m, other, s, size));
            let forward = rng.below(2) == 0;
            let mut more = other.contig.seq[start..start + size].to_vec();
            if !forward { flip(&mut more) }
            write!(head, ",{}:{}-{}", other.contig.name, start + 1, start + size).unwrap();
            strand = format!("{strand},{}", sign(forward));
            // The same pore or well reads both, equally well.
            group = Some(t.groups.sample(m.spans.partition_point(|&x| x <= total), &mut rng));
            parts.push(Part { from: 0, length: size, group, ends: [false, true], template: more });
        }
        parts.push(Part { from: 0, length: n, group, ends: [true, parts.is_empty()], template });
        (format!("{head} strand={strand}\n"), parts, rng)
    };
    let (heads, pens): (Vec<_>, _) = (0..plan.len()).map(start).map(|(head, parts, rng)| (head, Pen::new(parts, rng))).unzip();
    let mut done = write(m, t, pens);
    // The machine never gave out reads this poor. They are written again from the same molecule and with the same read group.
    for again in 1..=TRIES {
        let poor: Vec<usize> = (0..done.len()).filter(|&i| m.worst < 1.0 && promised(done[i].qual.iter().map(|q| q - 33)) > m.worst).collect();
        if poor.is_empty() { break }
        let pens = poor.iter().map(|&i| {
            let (_, mut parts, mut rng) = start(i);
            let part = parts.last_mut().unwrap();
            part.group = Some(t.groups.sample(m.spans.partition_point(|&x| x <= part.length), &mut rng.clone()));
            Pen::new(parts, Rng::new(rng.next(), again))
        }).collect();
        for (i, pen) in poor.iter().zip(write(m, t, pens)) { done[*i] = pen }
    }
    let mut text = Vec::new();
    let mut totals = Totals::default();
    for (pen, head) in done.iter().zip(&heads) {
        for part in [head.as_bytes(), &pen.seq, b"\n+\n", &pen.qual, b"\n"] { text.extend_from_slice(part) }
        totals.read(pen.genomic, pen.right, pen.aligned);
        totals.lengths.push(pen.seq.len() as u32);
    }
    Ok((vec![compress(text)], totals))
}

fn flip(seq: &mut [u8]) {
    seq.reverse();
    seq.iter_mut().for_each(|b| *b = complement(*b));
}

/// The part of a molecule of `n` bases that a fold reads again, `size` bases long and `skip` before the end.
fn turn(n: usize, size: usize, skip: usize) -> Range<usize> {
    let end = n.saturating_sub(skip);
    end.saturating_sub(size)..end
}

/// How often each error occurred by run length, and each quality by role.
struct Counts { errors: Vec<u64>, joint: Vec<u64>, qualities: Vec<u64>, readings: Vec<(u32, u8)> }

impl Counts {
    fn new(values: usize) -> Self { Counts { errors: vec![0; LONG * PARTS[3]], joint: vec![0; NEAR * TOGETHER], qualities: vec![0; ROLES * values], readings: Vec::new() } }

    fn merge(mut self, other: Counts) -> Counts {
        self.errors.iter_mut().zip(other.errors).for_each(|(a, b)| *a += b);
        self.joint.iter_mut().zip(other.joint).for_each(|(a, b)| *a += b);
        self.qualities.iter_mut().zip(other.qualities).for_each(|(a, b)| *a += b);
        self.readings.extend(other.readings);
        self
    }

    fn add(&mut self, len: usize, outcome: [u8; 3], wrong: bool, near: usize) {
        self.joint[near * TOGETHER + together(outcome[0] as i32 - LARGE as i32, wrong, outcome[2] as usize)] += 1;
        let row = &mut self.errors[(len.clamp(1, LONG) - 1) * PARTS[3]..][..PARTS[3]];
        for (i, x) in [outcome[0], wrong as u8, outcome[2]].into_iter().enumerate() { row[PARTS[i] + x as usize] += 1 }
    }

    /// Adds a written read the way an aligner reports it. Neighbouring errors may then look like other, simpler ones. Aligners
    /// put gaps as far left as they can, which is late in a read of the reverse strand, so half of the reads are turned to
    /// that strand (`back`).
    #[allow(clippy::too_many_arguments)]
    fn read(&mut self, template: &[u8], mut r: Read, path: &[usize], index: &[usize; 94], from: u32, warm: usize, back: bool) {
        let (first, end, n) = (path[0], path[template.len()], template.len());
        r.seq = r.seq[first..end].to_vec();
        r.qual = r.qual[first..end].to_vec();
        r.reverse = back;
        let (mut template, mut path) = (template.to_vec(), path.iter().map(|x| x - first).collect::<Vec<_>>());
        if back {
            flip(&mut template);
            flip(&mut r.seq);
            r.qual.reverse();
            path = path.iter().rev().map(|x| end - first - x).collect();
        }
        r.ops = align(&template, &r.seq, &path);
        let (mut steps, mut bases) = (Vec::new(), Vec::new());
        walk(&r, &template, &mut steps, &mut bases);
        let turn = |b: u8| if back { complement(b) } else { b };
        // Place in the read.
        let start = |s: &Step| if back { n - s.start - s.len } else { s.start };
        for (j, s) in steps.iter().enumerate().filter(|(_, s)| start(s) >= warm && !s.jumped) {
            let outcome = s.outcome(|b| code(turn(b)) as u8);
            self.add(s.len, outcome, s.sub.is_some(), near(&steps, j, back));
            self.readings.push((from + start(s) as u32, site::errors(outcome, code(turn(s.base)))));
        }
        let values = self.qualities.len() / ROLES;
        for (q, _, role) in bases.into_iter().filter(|x| start(&steps[x.1]) >= warm && !steps[x.1].jumped) { self.qualities[role as usize * values + index[(r.qual[q] - 33) as usize]] += 1 }
    }

    /// Share of runs that shorten, by length, and quality of right, wrong and foreign bases with their share from 40 on.
    fn show(&self, alphabet: &[u8]) -> String {
        let shorter: Vec<String> = self.errors.chunks(PARTS[3]).map(|x| format!("{:.4}", x[..LARGE].iter().sum::<u64>() as f64 / x[..PARTS[1]].iter().sum::<u64>().max(1) as f64)).collect();
        let quality: Vec<String> = self.qualities.chunks(alphabet.len()).map(|x| {
            let (n, sum, high) = x.iter().zip(alphabet).fold((0, 0.0, 0), |a, (&n, &q)| (a.0 + n, a.1 + n as f64 * q as f64, a.2 + n * (q >= 40) as u64));
            format!("{n} at {:.2}, {:.4} high", sum / n.max(1) as f64, high as f64 / n.max(1) as f64)
        }).collect();
        let part = |i: usize| self.errors.chunks(PARTS[3]).map(|x| x[i]).sum::<u64>() as f64 / self.errors.chunks(PARTS[3]).map(|x| x[..PARTS[1]].iter().sum::<u64>()).sum::<u64>().max(1) as f64;
        let change: Vec<String> = (0..PARTS[3]).map(|i| format!("{:.2e}", part(i))).collect();
        let runs = self.joint.iter().sum::<u64>().max(1) as f64;
        let joint: Vec<String> = self.joint.iter().map(|&x| format!("{:.0}", 1e6 * x as f64 / runs)).collect();
        format!("shorter {} | {} | outcomes {} | together {}", shorter.join(" "), quality.join(" | "), change.join(" "), joint.join(" "))
    }
}

/// Moves the factors half way towards the real frequencies.
fn correct(odds: &mut [f32], joint: &mut [f32], tilt: &mut [f32], real: &Counts, written: &Counts) {
    for ((joint, real), written) in joint.chunks_mut(TOGETHER).zip(real.joint.chunks(TOGETHER)).zip(written.joint.chunks(TOGETHER)) { steer(joint, real, written) }
    for (i, odds) in odds.chunks_mut(PARTS[3]).enumerate() {
        for part in 0..3 {
            let r = i * PARTS[3] + PARTS[part]..i * PARTS[3] + PARTS[part + 1];
            steer(&mut odds[PARTS[part]..PARTS[part + 1]], &real.errors[r.clone()], &written.errors[r]);
        }
    }
    let k = tilt.len() / ROLES;
    for (i, tilt) in tilt.chunks_mut(k).enumerate() { steer(tilt, &real.qualities[i * k..][..k], &written.qualities[i * k..][..k]) }
}

/// A base that belongs to neither neighbour. One that did would only lengthen a run.
fn stranger(before: u8, after: u8, rng: &mut Rng) -> u8 {
    loop {
        let b = b"ACGT"[rng.below(4)];
        if b != before && b != after { return b }
    }
}

/// A template that is all or part of a read.
struct Part {
    template: Vec<u8>,
    /// Where the template starts in the whole read and the length of that. Quality differs between start and middle.
    from: usize,
    length: usize,
    /// Read group, drawn by length when not given.
    group: Option<usize>,
    /// Whether the start and end may be ragged.
    ends: [bool; 2],
}

/// One read while it is written.
struct Pen {
    rng: Rng,
    /// What is left to write, the next part last.
    parts: Vec<Part>,
    seq: Vec<u8>,
    qual: Vec<u8>,
    /// Read position of every template base and the end, where wanted.
    path: Option<Vec<usize>>,
    /// Matching bases, aligned columns and read bases that stand on a template base.
    right: usize,
    aligned: usize,
    genomic: usize,
    /// Quality level of each stretch of the current part, the place in its template and what was written last.
    levels: Vec<usize>,
    repeats: Vec<u8>,
    /// Repeats of two letters still to come, the next one last, and how many units of the current one have to be written once more.
    pairs: Vec<(usize, usize)>,
    again: usize,
    at: usize,
    last: Before,
    before: usize,
    gone: bool,
    /// Whether the last run and the one before hold errors.
    near: [usize; 2],
    /// Length of the run at that place.
    run: usize,
    /// Where in the template the next loop, the next jump and the next garbled stretch come, and how often one does.
    stuck: usize,
    jump: usize,
    garble: usize,
    garbled: f32,
}

/// What one lane writes for the current run.
#[derive(Clone, Copy, Default)]
struct Plan { len: usize, n: usize, foreign: usize, wrong: usize, call: usize, next: u8, also: [Option<(usize, usize)>; MORE] }

impl Pen {
    fn new(parts: Vec<Part>, rng: Rng) -> Self {
        let n = parts.iter().map(|p| p.template.len()).sum::<usize>();
        Pen { rng, parts, seq: Vec::with_capacity(n + n / 8), qual: Vec::with_capacity(n + n / 8), path: None, right: 0, aligned: 0, genomic: 0,
            levels: Vec::new(), repeats: Vec::new(), pairs: Vec::new(), again: 0, at: 0, last: Before::none(0), before: 0, gone: false, near: [0; 2], run: 0, stuck: usize::MAX, jump: usize::MAX, garble: usize::MAX, garbled: 0.0 }
    }

    /// Prepares the next part.
    fn begin(&mut self, m: &Long, t: &Tables) {
        let part = &self.parts[self.parts.len() - 1];
        let span = m.spans.partition_point(|&x| x <= part.length);
        let (group, mut level) = (part.group.unwrap_or_else(|| t.groups.sample(span, &mut self.rng)), LEVELS);
        self.levels.clear();
        repeat::mark(&part.template, false, &mut self.repeats);
        if t.pairs.is_some() {
            self.pairs = repeat::pairs(&part.template);
            self.pairs.reverse();
        }
        let need = stretches(part.length, m.stretch);
        if let Some(courses) = m.courses.get(group) { follow(courses, need, m.whole, &mut self.rng, &mut self.levels) }
        for _ in self.levels.len()..need {
            level = t.drift.sample(group * (LEVELS + 1) + level, &mut self.rng);
            self.levels.push(level);
        }
        (self.at, self.last, self.before, self.gone, self.near) = (0, Before::none(m.alphabet.len()), PAST - 1, false, [0; 2]);
        (self.stuck, self.jump) = (slips::wait(m.slips.stuck, &mut self.rng), slips::wait(m.slips.lost, &mut self.rng));
        self.garbled = *m.slips.garbled.get(group).unwrap_or(&0.0);
        self.garble = slips::wait(self.garbled, &mut self.rng);
        self.ragged(m, t, 0);
    }

    fn ragged(&mut self, m: &Long, t: &Tables, end: usize) {
        if !self.parts[self.parts.len() - 1].ends[end] || self.rng.unit() >= m.ragged[end] as f64 { return }
        let mut prev = m.alphabet.len();
        let i = t.ragged_size.sample(end, &mut self.rng);
        let n = ragged_edge(i) + self.rng.below(ragged_edge(i + 1) - ragged_edge(i));
        let k = m.alphabet.len();
        let table = if n >= FEW && m.ragged_quality.len() > (k + 1) * k { k + 1 } else { 0 };
        let adapter = &m.adapters[end];
        for _ in 0..n {
            prev = t.ragged_quality.sample(table + prev, &mut self.rng);
            if adapter.share <= 0.0 { self.seq.push(b"ACGT"[self.rng.below(4)]) }
            self.qual.push(m.alphabet[prev] + 33);
        }
        if adapter.share > 0.0 { adapter.write(n, end == 0, &mut self.rng, &mut self.seq) }
    }

    /// Ends finished parts and starts the next. False when the read is complete.
    fn ready(&mut self, m: &Long, t: &Tables) -> bool {
        if let Some(path) = &mut self.path { path.push(self.seq.len()) }
        self.ragged(m, t, 1);
        self.parts.pop();
        if self.parts.is_empty() { return false }
        self.begin(m, t);
        true
    }

    fn rows(&mut self, m: &Long) -> [u16; ROWS] {
        let part = &self.parts[self.parts.len() - 1];
        let (template, p) = (&part.template, self.at);
        self.run = template[p..].iter().take_while(|&&b| b == template[p]).count();
        rows(context(template, p, self.run, false, &m.cap), self.before, self.levels[stretch(part.from + p, part.length, m.stretch)], &self.last, self.repeats[p], self.last.recent(&m.recent), Shape::of(&m.net))
    }

    /// Draws the errors of the current run.
    fn plan(&mut self, m: &Long, t: &Tables, odds: &mut [f32; PAD]) -> Plan {
        let template = &self.parts[self.parts.len() - 1].template;
        let (p, len, rng) = (self.at, self.run, &mut self.rng);
        let base = template[p];
        let factors = &m.odds[(len.min(LONG) - 1) * PARTS[3]..][..PARTS[3]];
        for i in (0..PARTS[1]).chain(PARTS[2]..PARTS[3]) { odds[i] *= factors[i] }
        for b in 0..4 { odds[PARTS[1] + b] *= factors[PARTS[1] + (b != code(base)) as usize] }
        t.site.apply(site::key(template, p, len, false), code(base), odds);
        let part = |i: usize, rng: &mut Rng| draw(&odds[PARTS[i]..PARTS[i + 1]], rng);
        let (change, call, mut foreign);
        if m.joint.is_empty() {
            change = part(0, rng) as i32 - LARGE as i32;
            call = part(1, rng);
            foreign = part(2, rng);
        } else {
            let factors = &m.joint[match self.near { [1, _] => 1, [_, 1] => 2, _ => 0 } * TOGETHER..][..TOGETHER];
            let own = PARTS[1] + code(base).min(3);
            let calls = [odds[own], odds[PARTS[1]..PARTS[2]].iter().sum::<f32>() - odds[own]];
            // Weight of a wrong base and of foreign ones, given what happens to the length.
            let rest: [[f32; 6]; 3] = std::array::from_fn(|c| std::array::from_fn(|i| factors[c * 6 + i] * calls[i / 3].max(0.0) * odds[PARTS[2] + i % 3]));
            let sums = rest.map(|x| x.iter().sum::<f32>());
            let lengths: [f32; PARTS[1]] = std::array::from_fn(|i| odds[i] * sums[(i > LARGE) as usize + (i >= LARGE) as usize]);
            change = draw(&lengths, rng) as i32 - LARGE as i32;
            let both = draw(&rest[(change.signum() + 1) as usize], rng);
            foreign = both % 3;
            call = if both < 3 { own - PARTS[1] } else { odds[own] = 0.0; draw(&odds[PARTS[1]..PARTS[2]], rng) };
        }
        let mut size = change.unsigned_abs() as usize;
        if size == LARGE { size += t.size.sample((change < 0) as usize * RUNS + run_group(len), rng) }
        if foreign == 2 { foreign += t.foreign.sample(0, rng) }
        let n = if change < 0 { len.saturating_sub(size) } else { len + size };
        let next = *template.get(p + len).unwrap_or(&b'N');
        let mut also = [None; MORE];
        // A base like a neighbour often stands next to it.
        let wrong = if !m.stands.is_empty() && n > 0 && call != code(base) {
            let before = if p > 0 { template[p - 1] } else { b'N' };
            let row = &m.stands[stand(b"ACGT"[call], [before, base, next], len)..][..3];
            // Runs of two have no inside.
            let row = [row[0], if n > 2 { row[1] } else { 0.0 }, row[2]];
            let first = match if n == 1 { 0 } else { draw(&row, rng) } { 0 => 0, 1 => 1 + rng.below(n - 2), _ => n - 1 };
            for i in 0..MORE.min(n - 1) {
                if rng.unit() >= m.more[run_group(len)] as f64 { break }
                let at = rng.below(n);
                if at != first && !also.iter().flatten().any(|x: &(usize, usize)| x.0 == at) { also[i] = Some((at, (code(base) + 1 + rng.below(3)) % 4)) }
            }
            first
        } else if n == 0 || call == code(base) { usize::MAX } else if call == code(next) { n - 1 } else if p > 0 && call == code(template[p - 1]) { 0 } else { rng.below(n) };
        self.aligned += len.max(n) + foreign;
        self.genomic += len.min(n);
        self.right += len.min(n) - (wrong < len.min(n)) as usize - also.iter().flatten().filter(|x| x.0 < len.min(n)).count();
        if let Some(path) = &mut self.path { path.extend((0..len).map(|i| self.seq.len() + i.min(n))) }
        Plan { len, n, foreign, wrong, call, next, also }
    }

    /// Writes base `j` of the current run and returns its row for the quality.
    fn call(&mut self, plan: &Plan, j: usize, shape: Shape) -> [u16; EXTRA] {
        let template = &self.parts[self.parts.len() - 1].template;
        let base = template[self.at];
        let Plan { len, n, foreign, wrong, call, next, also } = *plan;
        let other = if j == wrong { Some(call) } else { also.iter().flatten().find(|x| x.0 == j).map(|x| x.1) };
        let (role, letter) = if j >= n {
            (Role::Foreign, stranger(if j == n { base } else { b'N' }, if j + 1 == n + foreign { next } else { b'N' }, &mut self.rng))
        } else if let Some(call) = other {
            let slip = slips(b"ACGT"[call], self.at.checked_sub(1).map(|x| &template[x]), Some(&next), j, n);
            (if slip { Role::Slip } else { Role::Sub }, b"ACGT"[call])
        } else { (Role::Run, base) };
        self.seq.push(letter);
        extra(tag(role, len, j, n, n != len || (self.gone && j == 0)), j.min(n), n, &self.last, shape)
    }

    /// Moves on to the next run. False at the end of the part.
    fn advance(&mut self, m: &Long, t: &Tables, plan: &Plan) -> bool {
        self.gone = plan.n + plan.foreign == 0;
        self.before = past(plan.n as i32 - plan.len as i32, plan.wrong != usize::MAX, plan.foreign > 0);
        self.near = [(plan.n != plan.len || plan.wrong != usize::MAX || plan.foreign > 0) as usize, self.near[0]];
        self.at += plan.len;
        let template = &self.parts[self.parts.len() - 1].template;
        if self.at >= self.stuck && self.at < template.len() {
            if let Some(loops) = &t.loops { self.aligned += loops.write(&m.slips, &m.alphabet, &mut self.rng, &mut self.seq, &mut self.qual) }
            self.stuck = self.at.saturating_add(slips::wait(m.slips.stuck, &mut self.rng));
        }
        let (mut skip, mut written) = (0, 0);
        if self.at >= self.jump && self.at < template.len() {
            skip = m.slips.jumps[self.rng.below(m.slips.jumps.len())] as usize;
        } else if let (Some(noise), true) = (&t.noise, self.at >= self.garble && self.at < template.len()) {
            (written, skip) = slips::garble(&m.slips, noise, &m.alphabet, &mut self.rng, &mut self.seq, &mut self.qual);
        }
        if skip > 0 {
            let from = self.at;
            self.at = (from + skip).min(template.len() - 1);
            // The next run is read from its start.
            while self.at < template.len() && template[self.at] == template[self.at - 1] { self.at += 1 }
            let gone = self.at - from;
            self.aligned += gone.max(written);
            let start = self.seq.len() - written;
            if let Some(path) = &mut self.path { path.extend((0..gone).map(|i| start + i * written / gone.max(1))) }
            if from >= self.jump { self.jump = self.at.saturating_add(slips::wait(m.slips.lost, &mut self.rng)) }
            else { self.garble = self.at.saturating_add(slips::wait(self.garbled, &mut self.rng)) }
        }
        if let Some(changes) = &t.pairs { self.stutter(changes) }
        self.at < self.parts[self.parts.len() - 1].template.len()
    }
}

impl Pen {
    /// After the first unit of a repeat of two letters its next ones may be left out, or that unit is written again.
    fn stutter(&mut self, changes: &Alias) {
        while self.pairs.last().is_some_and(|x| x.1 < self.at + 2) { self.pairs.pop(); self.again = 0 }
        let Some(&(start, end)) = self.pairs.last() else { return };
        if self.at != start + 2 { return }
        if self.again == 0 {
            let change = changes.sample(repeat::class(end - start), &mut self.rng) as i32 - repeat::MOST as i32;
            if change <= 0 {
                self.pairs.pop();
                let gone = (2 * change.unsigned_abs() as usize).min((end - self.at) / 2 * 2);
                if gone == 0 { return }
                if let Some(path) = &mut self.path { path.extend(std::iter::repeat_n(self.seq.len(), gone)) }
                self.at += gone;
                self.aligned += gone;
                (self.gone, self.before, self.near[0]) = (true, past(-1, false, false), 1);
                return;
            }
            self.again = change as usize + 1;
        }
        self.again -= 1;
        if self.again == 0 { self.pairs.pop(); return }
        // The letters written so far become the extra ones, which match nothing.
        if let Some(path) = &mut self.path { path.truncate(path.len() - 2) }
        self.at = start;
        (self.genomic, self.right) = (self.genomic.saturating_sub(2), self.right.saturating_sub(2));
    }
}

/// Writes reads side by side, the longest first, and returns them in their order.
fn write(m: &Long, t: &Tables, pens: Vec<Pen>) -> Vec<Pen> {
    let (values, shape) = (m.alphabet.len(), Shape::of(&m.net));
    let mut waiting: Vec<(usize, Pen)> = pens.into_iter().enumerate().collect();
    waiting.sort_by_key(|(_, p)| p.parts.iter().map(|x| x.template.len()).sum::<usize>());
    let (mut done, mut lanes): (Vec<(usize, Pen)>, Vec<(usize, Pen)>) = (Vec::new(), Vec::new());
    let mut state = State::default();
    let (mut odds, mut weights) = ([[0f32; PAD]; WIDTH], vec![0f32; WIDTH * wide(values)]);
    let (mut rows, mut plans, mut next) = (Vec::with_capacity(WIDTH), [Plan::default(); WIDTH], Vec::with_capacity(WIDTH));
    loop {
        while lanes.len() < WIDTH {
            let Some(mut pen) = waiting.pop() else { break };
            pen.1.begin(m, t);
            state.clear(lanes.len());
            lanes.push(pen);
        }
        if lanes.is_empty() { break }
        rows.clear();
        rows.extend(lanes.iter_mut().map(|(_, pen)| pen.rows(m)));
        m.net.tick(&rows, &mut state);
        m.net.errors(&rows, &state, &mut odds);
        for (((_, pen), odds), plan) in lanes.iter_mut().zip(&mut odds).zip(&mut plans) { *plan = pen.plan(m, t, odds) }
        // Every quality depends on the one before, so runs are written base by base.
        for j in 0.. {
            next.clear();
            for (i, ((_, pen), plan)) in lanes.iter_mut().zip(&plans).enumerate() {
                if j < plan.n + plan.foreign { next.push((i, pen.call(plan, j, shape))) }
            }
            if next.is_empty() { break }
            m.net.quality(&next, &state, &mut weights);
            for (&(i, extra), weights) in next.iter().zip(weights.chunks_exact_mut(wide(values))) {
                let pen = &mut lanes[i].1;
                let role = tag_role(extra[0] as usize);
                for (w, f) in weights.iter_mut().zip(&m.tilt[role * values..][..values]) { *w *= f }
                let value = draw(&weights[..values], &mut pen.rng);
                pen.last.then(j, value, m.alphabet[value]);
                pen.qual.push(m.alphabet[value] + 33);
            }
        }
        for i in (0..lanes.len()).rev() {
            if lanes[i].1.advance(m, t, &plans[i]) { continue }
            if lanes[i].1.ready(m, t) { state.clear(i); continue }
            state.shift(lanes.len() - 1, i);
            done.push(lanes.swap_remove(i));
        }
    }
    done.sort_by_key(|x| x.0);
    done.into_iter().map(|x| x.1).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn read(start: usize, seq: &[u8], ops: Vec<(Kind, usize)>) -> Read {
        Read { start, seq: seq.to_vec(), qual: vec![30; seq.len()], ops, ..Default::default() }
    }

    #[test]
    fn walk_assigns_extra_and_missing_bases_to_runs() {
        let reference = b"CGAAAATCG";
        let (mut steps, mut bases) = (Vec::new(), Vec::new());
        // One extra A, placed at either edge of the run by different aligners.
        for at in [2, 6] {
            let r = read(0, b"CGAAAAATCG", vec![(Kind::Match, at), (Kind::Insertion, 1), (Kind::Match, 9 - at)]);
            walk(&r, reference, &mut steps, &mut bases);
            assert_eq!(steps.iter().map(|s| s.change()).collect::<Vec<_>>(), [0, 0, 1, 0, 0, 0]);
            assert_eq!(bases.len(), 10);
        }
        let r = read(0, b"CGAATCG", vec![(Kind::Match, 2), (Kind::Deletion, 2), (Kind::Match, 5)]);
        walk(&r, reference, &mut steps, &mut bases);
        assert_eq!((steps[2].change(), steps[2].len), (-2, 4));
        // A foreign base belongs to the run read before it.
        let mut r = read(0, b"CGAAAACTCG", vec![(Kind::Match, 6), (Kind::Insertion, 1), (Kind::Match, 3)]);
        for (reverse, i) in [(false, 2), (true, 3)] {
            r.reverse = reverse;
            walk(&r, reference, &mut steps, &mut bases);
            assert_eq!(steps.iter().map(|s| (s.foreign, s.change())).collect::<Vec<_>>(), (0..6).map(|j| ((i == j) as usize, 0)).collect::<Vec<_>>());
        }
    }

    #[test]
    fn wrong_bases_are_told_apart_by_place_and_neighbours() {
        assert_eq!([third(0, 5), third(3, 5), third(4, 5), third(1, 2)], [0, 1, 2, 2]);
        // Like the next base, like the one before and neither, in runs of 2 and of 6.
        assert_eq!([stand(b'C', *b"GAC", 2), stand(b'G', *b"GAC", 2), stand(b'T', *b"GAC", 6)], [3, 3 * (RUNS + 1), 3 * (2 * RUNS + 3)]);
        // A CG at the start of the run or at its end.
        assert_eq!([stand(b'A', *b"CGA", 2), stand(b'T', *b"ACG", 2)], [3 * (3 * RUNS + 1), 3 * (8 * RUNS + 1)]);
        assert_eq!(stand(b'T', *b"ACG", 100) + 3, STANDS);
        let (mut steps, mut bases) = (Vec::new(), Vec::new());
        walk(&read(0, b"CGATAACG", vec![(Kind::Match, 8)]), b"CGAAAACG", &mut steps, &mut bases);
        assert_eq!((steps[2].sub, steps[2].subs), (Some((3, b'T')), 1));
        walk(&read(0, b"CGATGACG", vec![(Kind::Match, 8)]), b"CGAAAACG", &mut steps, &mut bases);
        assert_eq!((steps[2].sub, steps[2].subs), (Some((3, b'T')), 2));
    }

    #[test]
    fn joined_molecules_are_told_from_differences_of_the_sample() {
        let mut clips: Vec<_> = (0..6).map(|i| ((0, 10_000 * i), 0.1 * i as f32)).collect();
        assert_eq!(joined(&clips).len(), 6);
        // Three reads that break at one place carry a variant.
        clips.extend([((0, 5000), 0.5), ((0, 5010), 0.6), ((0, 5020), 0.7), ((1, 5010), 0.9)]);
        assert_eq!(joined(&clips), [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.9]);
        assert!(joined(&clips[..4]).is_empty());
    }

    #[test]
    fn garbled_stretches_are_found_and_kept_from_the_network() {
        let mut rng = Rng::new(8, 0);
        let mut letters = |n: usize| (0..n).map(|_| b"ACGT"[rng.below(4)]).collect::<Vec<u8>>();
        let (template, other) = (letters(900), letters(150));
        let mut seq = template.clone();
        seq[400..550].copy_from_slice(&other);
        let (mut steps, mut bases) = (Vec::new(), Vec::new());
        // Three quarters of the letters differ where nothing is shifted.
        walk(&read(0, &seq, vec![(Kind::Match, 900)]), &template, &mut steps, &mut bases);
        let all: Vec<_> = steps.iter().filter_map(|s| s.garbled).collect();
        assert!(all.len() == 1 && all[0].0.abs_diff(400) < 12 && all[0].1.abs_diff(150) < 20 && all[0].1 == all[0].2, "{all:?}");
        assert!(steps.iter().filter(|s| s.jumped).all(|s| s.start + s.len > 385 && s.start < 565));
        // Errors as they usually come are none, not even in a long run that is read far too short.
        for i in (0..900).step_by(5) { seq[i] = if template[i] == b'A' { b'C' } else { b'A' } }
        seq[400..550].copy_from_slice(&template[400..550]);
        walk(&read(0, &seq, vec![(Kind::Match, 900)]), &template, &mut steps, &mut bases);
        assert!(steps.iter().all(|s| s.garbled.is_none() && !s.jumped));
        let long = [&template[..100], &[b'A'; 60][..], &template[100..200]].concat();
        let short = [&template[..100], &[b'A'; 25][..], &template[100..200]].concat();
        walk(&read(0, &short, vec![(Kind::Match, 100), (Kind::Deletion, 35), (Kind::Match, 125)]), &long, &mut steps, &mut bases);
        assert!(steps.iter().all(|s| s.garbled.is_none()));
        // Every base differs from a masked one, which says nothing.
        let mut masked = template.clone();
        for i in (300..600).filter(|i| i % 5 < 3) { masked[i] = b'N' }
        walk(&read(0, &template, vec![(Kind::Match, 900)]), &masked, &mut steps, &mut bases);
        assert!(steps.iter().all(|s| s.garbled.is_none() && !s.jumped));
        // Most stretches of made-up letters are recognised, so few have to be added.
        let s = noticed(Slips { garbled: vec![1e-5; READS], garbles: vec![(60, 60)], ..Default::default() }, 1);
        assert!((1e-5..4e-5).contains(&s.garbled[0]), "{}", s.garbled[0]);
    }

    #[test]
    fn long_slips_are_kept_from_the_network() {
        let reference = b"CGAAAATCGTACGATTAGCATGCA";
        let (mut steps, mut bases) = (Vec::new(), Vec::new());
        let loop_ = b"TGTGTGTGTGTGTG";
        let seq = [&reference[..7], loop_, &reference[7..]].concat();
        for reverse in [false, true] {
            let r = Read { reverse, ..read(0, &seq, vec![(Kind::Match, 7), (Kind::Insertion, 14), (Kind::Match, 17)]) };
            walk(&r, reference, &mut steps, &mut bases);
            assert_eq!(steps.iter().filter_map(|s| s.stuck).collect::<Vec<_>>(), [(7, 14)]);
            assert!(bases.len() == reference.len() && steps.iter().all(|s| s.foreign == 0 && s.change() == 0));
            assert!(allele(steps.iter().find(|s| s.stuck.is_some()).unwrap()).is_some());
        }
        let r = read(0, &[&reference[..5], &reference[18..]].concat(), vec![(Kind::Match, 5), (Kind::Deletion, 13), (Kind::Match, 6)]);
        walk(&r, reference, &mut steps, &mut bases);
        assert_eq!(steps.iter().map(|s| s.jump).filter(|&n| n > 0).collect::<Vec<_>>(), [13]);
        // The run it starts in lost only its last base, yet every run it touched is marked.
        assert_eq!(steps.iter().filter(|s| s.jumped).map(|s| s.len).sum::<usize>(), 13 + 3);
        assert!(steps.iter().all(|s| s.lost == 0) && steps.iter().filter(|s| s.jumped).all(|s| allele(s) == Some(-100)));
        // A long run that is read far too long or too short remains one run.
        let run = [b"C".as_slice(), &[b'A'; 30], b"G"].concat();
        walk(&read(0, &[b"C".as_slice(), &[b'A'; 45], b"G"].concat(), vec![(Kind::Match, 1), (Kind::Insertion, 15), (Kind::Match, 31)]), &run, &mut steps, &mut bases);
        assert_eq!((steps[1].change(), steps[1].stuck), (15, None));
        walk(&read(0, &[b"C".as_slice(), &[b'A'; 15], b"G"].concat(), vec![(Kind::Match, 1), (Kind::Deletion, 15), (Kind::Match, 16)]), &run, &mut steps, &mut bases);
        assert_eq!((steps[1].change(), steps[1].jump), (-15, 0));
    }

    #[test]
    fn loops_do_not_change_the_usual_quality_of_a_read() {
        let mut r = read(0, &[b'A'; 40], vec![(Kind::SoftClip, 5), (Kind::Match, 10), (Kind::Insertion, 15), (Kind::Match, 10)]);
        r.qual = (0..40).map(|i| if i < 5 { 90 } else if (15..30).contains(&i) { 2 } else { 20 }).collect();
        assert_eq!(usual(&r), 20.0);
        r.ops = vec![(Kind::SoftClip, 5), (Kind::Match, 35)];
        assert_eq!(usual(&r), mean(r.aligned()));
        assert!((promised([10, 20].into_iter()) - 0.055).abs() < 1e-12);
    }

    #[test]
    fn slips_repeat_the_neighbour_on_their_side() {
        let role = |seq: &[u8]| {
            let (mut steps, mut bases) = (Vec::new(), Vec::new());
            walk(&read(0, seq, vec![(Kind::Match, 7)]), b"CGAAATC", &mut steps, &mut bases);
            bases.into_iter().map(|x| x.2).find(|&x| x != Role::Run).unwrap()
        };
        assert!(role(b"CGGAATC") == Role::Slip && role(b"CGAATTC") == Role::Slip);
        assert!(role(b"CGAGATC") == Role::Sub && role(b"CGTAATC") == Role::Sub && role(b"CGAACTC") == Role::Sub);
    }

    #[test]
    fn repeats_change_by_whole_units_and_the_path_follows() {
        let written = |template: &[u8], change: i32| {
            let mut one = vec![0f32; repeat::PAIRS.len() * repeat::CHANGES];
            one.chunks_mut(repeat::CHANGES).for_each(|x| x[(change + repeat::MOST as i32) as usize] = 1.0);
            let part = Part { template: template.to_vec(), from: 0, length: template.len(), group: None, ends: [false; 2] };
            let mut pen = Pen { path: Some(Vec::new()), ..Pen::new(vec![part], Rng::new(1, 0)) };
            pen.pairs = repeat::pairs(template);
            pen.pairs.reverse();
            let table = Alias::new(&one, repeat::CHANGES);
            while pen.at < template.len() {
                let n = template[pen.at..].iter().take_while(|&&b| b == template[pen.at]).count();
                let from = pen.seq.len();
                pen.path.as_mut().unwrap().extend(from..from + n);
                pen.seq.extend_from_slice(&template[pen.at..pen.at + n]);
                pen.at += n;
                pen.stutter(&table);
            }
            let path = pen.path.unwrap();
            assert!(path.len() == template.len() && path.is_sorted() && pen.at == template.len());
            (String::from_utf8(pen.seq).unwrap(), path)
        };
        let template = b"GGCACACACACATTGTGTGTGTGGA";
        assert_eq!(written(template, 0).0.as_bytes(), template);
        assert_eq!(written(template, 1).0, "GGCACACACACACATTGTGTGTGTGTGGA");
        assert_eq!(written(template, 3).0, "GGCACACACACACACACATTGTGTGTGTGTGTGTGGA");
        assert_eq!(written(template, -2).0, "GGCACACATTGTGTGGA");
        // The first unit always stays.
        assert_eq!(written(template, -8).0, "GGCATTGGA");
        // The base after an added unit stands two later.
        let (seq, path) = written(template, 1);
        assert!((0..template.len()).all(|i| seq.as_bytes()[path[i]] == template[i]));
    }

    #[test]
    fn small_jobs_get_small_blocks() {
        let ends = |n: usize, size: u32| blocks(std::iter::repeat_n(size, n), n as u64 * size as u64);
        assert_eq!(ends(1, 100), [1]);
        assert_eq!(ends(200, 100), [64, 128, 192, 200]);
        assert_eq!(ends(128 * 300, 100)[..2], [128, 256]); // more would only fill memory
        // One very long read ends its block as soon as there are enough others.
        let mixed: Vec<u32> = (0..300).map(|i| if i == 3 { 1_000_000 } else { 10 }).collect();
        assert_eq!(blocks(mixed.iter().copied(), mixed.iter().map(|&x| x as u64).sum()), [64, 192, 300]);
    }

    #[test]
    fn variants_need_both_strands() {
        let deep = |n| [n; 2];
        assert!(!variant(1, deep(15), deep(8), &[(1000, [1, 1], [0, 1])]));
        assert!(variant(1, deep(15), deep(8), &[(1000, [7, 7], [4, 3])]));
        // An error that recurs on one strand only is kept as an error.
        assert!(!variant(1, deep(15), deep(8), &[(1000, [12, 1], [6, 0])]));
        // Many scattered errors in a long run are not a variant when the accurate reads agree.
        assert!(!variant(12, deep(15), deep(8), &[(-1, [6, 5], [2, 1]), (1, [3, 3], [1, 0])]));
        assert!(variant(12, deep(15), deep(8), &[(-1, [6, 7], [4, 4])]));
    }

    #[test]
    fn context_follows_reading_direction() {
        let forward = b"ACGTTTCAG";
        let back: Vec<u8> = forward.iter().rev().map(|&b| complement(b)).collect();
        assert_eq!(context(forward, 3, 3, false, &[RUN; 4]), context(&back, 3, 3, true, &[RUN; 4]));
        assert_ne!(context(forward, 3, 3, false, &[RUN; 4]), context(&back, 3, 3, false, &[RUN; 4]));
        let long = b"GATTACACCCTGCATGCA";
        let back: Vec<u8> = long.iter().rev().map(|&b| complement(b)).collect();
        assert_eq!(context(long, 7, 3, false, &[RUN; 4]), context(&back, 8, 3, true, &[RUN; 4]));
        // Beyond the ends no neighbour equals the run, which training could never show.
        for (seq, at) in [(b"AAC", 0), (b"CAA", 1)] {
            let own = context(seq, at, 2, false, &[RUN; 4])[4] as usize - 256;
            assert!(own / 16 != own / 4 % 4 && own % 4 != own / 4 % 4);
        }
    }

    #[test]
    fn foreign_bases_differ_from_their_neighbours() {
        let mut rng = Rng::new(1, 0);
        let mut seen = HashSet::new();
        for _ in 0..200 { seen.insert(stranger(b'A', b'T', &mut rng)); }
        assert_eq!(seen, HashSet::from([b'C', b'G']));
        for _ in 0..200 { seen.insert(stranger(b'N', b'N', &mut rng)); }
        assert_eq!(seen.len(), 4);
    }

    #[test]
    fn poor_groups_stay_poor() {
        let mut drift = vec![0f32; READS * (LEVELS + 1) * LEVELS];
        // The first group was seen on level 0 only, all others on the top level.
        for g in 0..READS { drift[g * (LEVELS + 1) * LEVELS + LEVELS * LEVELS + if g == 0 { 0 } else { LEVELS - 1 }] = 5.0 }
        smooth(&mut drift);
        let row = |g: usize, before: usize| &drift[(g * (LEVELS + 1) + before) * LEVELS..][..LEVELS];
        assert!(row(0, 3)[0] > 0.99 && row(1, 3)[LEVELS - 1] > 0.99);
        assert!((row(0, 0).iter().sum::<f32>() - 1.0).abs() < 1e-5);
    }

    #[test]
    fn errors_are_counted_as_an_aligner_sees_them() {
        // A lost T and a foreign G in the same place are one wrong base.
        let mut counts = Counts::new(1);
        counts.read(b"ACATCACA", Read { seq: b"ACAGCACA".to_vec(), qual: vec![40; 8], ..Default::default() }, &[0, 1, 2, 3, 4, 5, 6, 7, 8], &[0; 94], 0, 0, false);
        assert_eq!((counts.errors[LARGE], &counts.errors[PARTS[1]..PARTS[1] + 2], counts.errors[PARTS[2]]), (8, &[7, 1][..], 8));
        assert_eq!(counts.qualities, [7, 0, 1, 0]);
    }

    #[test]
    fn corrections_reach_real_frequencies_in_every_situation() {
        let k = 4;
        let (mut real, mut odds, mut tilt) = (Counts::new(k), vec![1f32; LONG * PARTS[3]], vec![1f32; ROLES * k]);
        real.errors.iter_mut().enumerate().for_each(|(i, x)| *x = 1000 + (i * i * 37 % 5000) as u64);
        real.qualities = vec![100, 200, 300, 400, 4000, 3000, 2000, 1000, 1000, 1000, 1000, 1000, 0, 0, 0, 0];
        // A writer that prefers low outcomes, times the factors.
        let write = |f: &[f32], cuts: &[usize]| -> Vec<u64> {
            f.chunks(cuts[cuts.len() - 1]).flat_map(|f| cuts.windows(2).flat_map(|c| {
                let w: Vec<f32> = f[c[0]..c[1]].iter().enumerate().map(|(i, f)| f / (i + 1) as f32).collect();
                let sum: f32 = w.iter().sum();
                w.iter().map(|w| (1e6 * w / sum) as u64).collect::<Vec<_>>()
            }).collect::<Vec<_>>()).collect()
        };
        for _ in 0..12 {
            let written = Counts { errors: write(&odds, &PARTS), qualities: write(&tilt, &[0, k]), ..Counts::new(k) };
            correct(&mut odds, &mut [], &mut tilt, &real, &written);
        }
        let q = write(&tilt, &[0, k]);
        assert!((0..8).all(|i| (q[i] as f64 / 1e6 - real.qualities[i] as f64 / [1e3, 1e4][i / 4]).abs() < 0.002), "{q:?}");
        // Nothing was seen of the last role, so it stays as it was.
        assert_eq!(tilt[12..], [1.0; 4]);
        let e = write(&odds, &PARTS);
        let sum = real.errors[14..21].iter().sum::<u64>() as f64;
        assert!((e[16] as f64 / 1e6 - real.errors[16] as f64 / sum).abs() < 0.002);
    }

    #[test]
    fn folds_repeat_the_end_and_ragged_sizes_do_not_overlap() {
        assert_eq!((turn(100, 30, 10), turn(100, 100, 10), turn(5, 3, 9).len()), (60..90, 0..90, 0));
        assert!((0..RAGGED).all(|i| ragged_edge(i) < ragged_edge(i + 1)));
        assert_eq!((ragged_edge(0), ragged_edge(RAGGED / 2)), (1, RAGGED / 2 + 1));
        assert_eq!(thin(vec![(0.5, 1, 2); 2 * FOLDS + 1], FOLDS).len(), (2 * FOLDS + 1).div_ceil(3));
    }

    #[test]
    fn pieces_have_the_right_share() {
        let mut rng = Rng::new(6, 0);
        let all: Vec<_> = (0..20_000).map(|_| piece(7, 0.2, 0, true, &mut rng)).collect();
        assert!(all.iter().all(|x| x.end <= 7));
        assert!((all.iter().map(|x| x.len()).sum::<usize>() as f64 / 20_000.0 - 1.4).abs() < 0.02);
        assert_eq!(piece(7, 1.0, 0, true, &mut rng), 0..7);
        // With a limit, fewer reads give longer pieces and the share of all places stays. Long reads are cut as before.
        for (n, share, sizes) in [(5000, 0.01, [0, 400]), (300, 0.01, [0, 300]), (50_000, 0.01, [500, 501])] {
            let all: Vec<_> = (0..200_000).map(|_| piece(n, share, 400, false, &mut rng).len()).collect();
            assert!(all.iter().all(|x| sizes.contains(x)), "{n}");
            assert!((all.iter().sum::<usize>() as f64 / 200_000.0 / (n as f64 * share) - 1.0).abs() < 0.03, "{n}");
        }
        // Both ends are part of the lessons, and no place counts more than one and a half times.
        let mut seen = vec![0.0; 1000];
        for _ in 0..200_000 { piece(1000, 0.1, 0, true, &mut rng).for_each(|i| seen[i] += 1.0 / 20_000.0) }
        assert!([0, 999].iter().all(|&i: &usize| (seen[i] - 0.5f64).abs() < 0.03) && (seen[500] - 1.0).abs() < 0.03 && seen.iter().all(|&x| x < 1.6), "{:?}", [seen[0], seen[50], seen[99], seen[500], seen[999]]);
    }

    #[test]
    fn written_reads_count_alike_on_both_strands() {
        let mut rng = Rng::new(12, 0);
        let template: Vec<u8> = (0..400).map(|_| b"ACGT"[rng.below(4)]).collect();
        let index: [usize; 94] = std::array::from_fn(|i| i / 47);
        let count = |seq: &[u8], path: &[usize], back: bool| {
            let mut c = Counts::new(2);
            let qual = (0..seq.len()).map(|i| if i % 3 == 0 { 33 } else { 33 + 60 }).collect();
            c.read(&template, Read { seq: seq.to_vec(), qual, ..Default::default() }, path, &index, 7, 100, back);
            c.readings.sort_unstable();
            c
        };
        // Single wrong bases, far from each other.
        let mut seq = template.clone();
        for i in (20..400).step_by(40) { seq[i] = if seq[i] == b'A' { b'C' } else { b'A' } }
        let path: Vec<usize> = (0..=400).collect();
        let (a, b) = (count(&seq, &path, false), count(&seq, &path, true));
        assert!(a.errors == b.errors && a.joint == b.joint && a.qualities == b.qualities && a.readings == b.readings);
        assert!(a.errors.iter().any(|&x| x > 0) && a.qualities.iter().sum::<u64>() > 250 && a.readings[0].0 >= 107);
        assert_eq!(a.joint.iter().sum::<u64>(), a.readings.len() as u64);
    }

    #[test]
    fn errors_that_come_together_have_a_cell_of_their_own() {
        let mut steps = vec![Step { len: 1, base: b'A', ..Default::default() }; 6];
        steps[2].foreign = 1;
        assert_eq!((0..6).map(|j| near(&steps, j, false)).collect::<Vec<_>>(), [0, 0, 0, 1, 2, 0]);
        assert_eq!((0..6).map(|j| near(&steps, j, true)).collect::<Vec<_>>(), [2, 1, 0, 0, 0, 0]);
        let mut cells: Vec<usize> = [-3, 0, 1].iter().flat_map(|&c| [false, true].into_iter().flat_map(move |w| (0..3).map(move |f| together(c, w, f)))).collect();
        assert!(cells.is_sorted() && cells.last() == Some(&(TOGETHER - 1)) && together(1, true, 9) == TOGETHER - 1);
        cells.dedup();
        assert_eq!(cells.len(), TOGETHER);
    }

    #[test]
    fn running_means_fall_into_even_classes() {
        let mut data = Data::default();
        for i in 0..3200u32 { data.ticks.push(Tick { rows: std::array::from_fn(|r| if r < 11 { 0 } else { (i * 10 + r as u32) as u16 }), outcome: [0; 3], known: true, at: 0 }) }
        data.ticks[0].rows[11] = START;
        let shape = Shape { values: 4, more: true };
        let edges = edges(&data);
        classify(&mut data, &edges, shape);
        let own = QUALITY + 10 + repeat::KINDS;
        let mut seen = [0; RECENT + 1];
        for t in &data.ticks { seen[t.rows[11] as usize - own] += 1; assert!((own + RECENT + 1..shape.entries()).contains(&(t.rows[12] as usize))) }
        assert!(seen[RECENT] == 1 && seen[..RECENT].iter().all(|n| (98..=102).contains(n)), "{seen:?}");
        // While a read is written the same means give the same classes.
        let mut before = Before::none(4);
        assert_eq!(before.recent(&edges), [RECENT; 2]);
        before.then(0, 1, 30);
        before.then(1, 2, 20);
        assert_eq!((before.means, before.last, before.second, before.first), ([25.0; 2], 2, 1, 1));
        assert_eq!(before.recent(&edges)[0], class((25.0 * FINE) as u16, &edges[..RECENT - 1]));
    }

    #[test]
    fn stretches_follow_reading_direction() {
        assert_eq!((stretches(10, 500), stretches(740, 500), stretches(760, 500), stretch(999, 740, 500), stretch(600, 1300, 500)), (1, 1, 2, 0, 1));
        let genome: Vec<u8> = (0..1000).map(|i| b"ACGT"[i % 4]).collect();
        let mut r = read(0, &genome, vec![(Kind::Match, 1000)]);
        r.qual = (0..1000).map(|i| if i < 3 * SHORT { 10 } else { 30 }).collect();
        let (mut steps, mut bases) = (Vec::new(), Vec::new());
        walk(&r, &genome, &mut steps, &mut bases);
        // Five stretches of 150 bases lie around every place, fewer at the ends of the read. The seventh has 100 bases.
        let means = means_of(&r, &steps, &bases, SHORT);
        // Poor bases and all bases around each of them.
        let wanted = [(450, 450), (450, 600), (450, 750), (300, 750), (150, 700), (0, 550), (0, 400)].map(|(poor, all)| 30.0 - 20.0 * poor as f64 / all as f64);
        assert!(means.len() == 7 && means.iter().zip(wanted).all(|(a, b)| (a - b).abs() < 1e-9), "{means:?}");
        // Read backwards, the good bases come first, and quality falls without a jump.
        r.reverse = true;
        let back = means_of(&r, &steps, &bases, SHORT);
        assert!(back[0] == 30.0 && back[6] == 10.0 && back.windows(2).all(|x| x[0] >= x[1] && x[0] - x[1] < 6.0), "{back:?}");
    }

    /// The fault that this mends: windows of the size of a stretch varied more where they began with one. It shows in the levels already.
    #[test]
    fn levels_do_not_change_in_common_steps() {
        let (mut rng, long) = (Rng::new(3, 0), 12 * WIDE);
        let genome: Vec<u8> = (0..long).map(|i| b"ACGT"[i % 4]).collect();
        let swing = |size: usize, own: bool, rng: &mut Rng| {
            let (mut steps, mut bases) = (Vec::new(), Vec::new());
            let mut sums = [0.0; 2];
            for _ in 0..60 {
                let mut r = read(0, &genome, vec![(Kind::Match, long)]);
                // Quality changes at places of its own.
                let (mut q, mut left) = (20, 0);
                r.qual = (0..long).map(|_| { if left == 0 { (q, left) = (10 + rng.below(30) as u8, 1 + rng.below(1000)) } left -= 1; q }).collect();
                walk(&r, &genome, &mut steps, &mut bases);
                let means = if own { r.qual.chunks(size).map(|x| x.iter().map(|&q| q as f64).sum::<f64>() / size as f64).collect() } else { means_of(&r, &steps, &bases, size) };
                let level: Vec<f64> = (0..long).map(|i| means[stretch(i, long, size)]).collect();
                for (sum, from) in sums.iter_mut().zip([0, WIDE / 2]) {
                    let w: Vec<f64> = level[from..].chunks_exact(WIDE).map(|x| x.iter().sum::<f64>() / WIDE as f64).collect();
                    *sum += w.windows(2).map(|x| (x[1] - x[0]).powi(2)).sum::<f64>() / (w.len() - 1) as f64;
                }
            }
            (sums[0] - sums[1]) / (sums[0] + sums[1])
        };
        let (steps, smooth) = (swing(WIDE, true, &mut rng), swing(WIDE / STEPS, false, &mut rng));
        assert!(steps > 0.2 && smooth.abs() < 0.05, "{steps} {smooth}");
    }

    #[test]
    fn levels_follow_the_courses_of_real_reads() {
        let mut rng = Rng::new(8, 0);
        let rising: Vec<u8> = (0..12).collect();
        let levels = |courses: &[Vec<u8>], need: usize, whole: bool, rng: &mut Rng| { let mut out = Vec::new(); follow(courses, need, whole, rng, &mut out); out };
        // A part of a longer course keeps its order, and every part is used.
        let mut starts = HashSet::new();
        for _ in 0..200 {
            let x = levels(std::slice::from_ref(&rising), 10, false, &mut rng);
            assert!(x.len() == 10 && x.windows(2).all(|w| w[1] == w[0] + 1));
            starts.insert(x[0]);
        }
        assert_eq!(starts, HashSet::from([0, 1, 2]));
        // A whole one keeps its beginning and its end, and what is left out lies between places that are alike.
        let hill: Vec<u8> = vec![0, 5, 9, 9, 9, 9, 9, 9, 6, 1];
        for need in 5..=10 {
            let x = levels(std::slice::from_ref(&hill), need, true, &mut rng);
            assert!(x.len() == need && x[..3] == [0, 5, 9] && x[need - 2..] == [6, 1], "{x:?}");
        }
        // Where all places are equally good, each of them is used. A single stretch is the first or the last one.
        let left_out: HashSet<usize> = (0..300).map(|_| levels(std::slice::from_ref(&rising), 10, true, &mut rng).windows(2).position(|w| w[1] == w[0] + 3).unwrap()).collect();
        assert_eq!(left_out, (0..9).collect());
        assert_eq!((0..50).map(|_| levels(std::slice::from_ref(&rising), 1, true, &mut rng)[0]).collect::<HashSet<_>>(), HashSet::from([0, 11]));
        // Short courses are put end to end, and one that fits is preferred.
        for whole in [false, true] {
            let joined = levels(&[vec![1, 2]], 5, whole, &mut rng);
            assert!(joined[..4] == [1, 2, 1, 2] && joined.len() == 5);
            let fits = (0..200).filter(|_| levels(&[vec![7; 2], rising[..6].to_vec()], 6, whole, &mut rng) == [0, 1, 2, 3, 4, 5]).count();
            assert!(fits > 195);
        }
        // Without courses the table of moves decides.
        assert!(levels(&[], 5, false, &mut rng).is_empty());
    }

    /// A read written by the model must teach exactly what the model was told when it wrote it.
    #[test]
    fn training_and_writing_see_the_same_rows() {
        let reference = b"GATTTCAGGACCATG";
        let (mut steps, mut bases) = (Vec::new(), Vec::new());
        let index: [usize; 94] = std::array::from_fn(|q| (q / 10).min(3));
        let shape = Shape { values: 4, more: true };
        // One T lost, the C after it read as G and a foreign C after the next A, on either strand.
        let mut seen = Vec::new();
        for reverse in [false, true] {
            let mut r = read(0, b"GATTGACGGACCATG", vec![(Kind::Match, 2), (Kind::Deletion, 1), (Kind::Match, 4), (Kind::Insertion, 1), (Kind::Match, 8)]);
            let mut genome = reference.to_vec();
            if reverse {
                genome = genome.iter().rev().map(|&b| complement(b)).collect();
                r = read(0, b"CATGGTCCGTCAATC", vec![(Kind::Match, 8), (Kind::Insertion, 1), (Kind::Match, 4), (Kind::Deletion, 1), (Kind::Match, 2)]);
                r.reverse = true;
            }
            walk(&r, &genome, &mut steps, &mut bases);
            let mut d = Data::default();
            collect(&r, &genome, &steps, &bases, &vec![true; steps.len()], &index, shape, (&[7], WIDE), &[RUN; 4], 0..steps.len(), &mut d);
            seen.push((d.ticks.iter().map(|t| (t.rows, t.outcome, t.at)).collect::<Vec<_>>(), d.marks.iter().map(|m| (m.extra, m.value)).collect::<Vec<_>>()));
        }
        assert_eq!(seen[0], seen[1]);
        // A piece shows the same rows as the whole read.
        let r = read(0, b"GATTGACGGACCATG", vec![(Kind::Match, 2), (Kind::Deletion, 1), (Kind::Match, 4), (Kind::Insertion, 1), (Kind::Match, 8)]);
        walk(&r, reference, &mut steps, &mut bases);
        let mut d = Data::default();
        collect(&r, reference, &steps, &bases, &vec![true; steps.len()], &index, shape, (&[7], WIDE), &[RUN; 4], 2..5, &mut d);
        assert_eq!(d.ticks.iter().map(|t| (t.rows, t.outcome)).collect::<Vec<_>>(), seen[0].0[2..5].iter().map(|t| (t.0, t.1)).collect::<Vec<_>>());
        assert_eq!(d.marks.len() as u32, seen[0].0[5].2 - seen[0].0[2].2);
        assert_eq!(seen[0].0[2].1, [2, 3, 0]); // T run one shorter
        assert_eq!(seen[0].0[4].1, [3, 0, 1]); // A and the foreign base after it
        assert_eq!(seen[0].0[3].1, [3, 2, 0]); // C called G
        assert_eq!(seen[0].0[3].0[6] as usize, LAST + past(-1, false, false));
        assert_eq!(seen[0].0[0].0[..11], rows(context(reference, 0, 1, false, &[RUN; 4]), PAST - 1, 7, &Before::none(4), repeat::NONE, [0; 2], shape)[..11]);
    }
}
