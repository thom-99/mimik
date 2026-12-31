use super::cuts::{self, Cuts};
use super::flaws::{Clear, Half, Shared};
use super::simulate::{agreement, ending, slot, Ends, SLOTS};
use super::suits::{self, Known};
use super::{
    clean, course, entries, extend, extra, group, reach, rows, span, trios, Call, Illumina, ADAPTER, BEYOND, CLASS, CLEAN,
    COUNTED, COURSE, CYCLES, EXTRAS, FALLEN, FALLS, GRADES, GROUPS, LEVELS, PAIR, REACH, ROOM, RUN, SEGMENTS, SPANS, STATES,
};
use crate::bam::{info, mean, normalise, part, scan, split, Read, MAX_INSERT};
use crate::fasta::{code, complement, gc_percent, masks_variants, runs, Contig};
use crate::memory;
use crate::model::{nearest, untilted, Made};
use crate::net::{steer, Data, Mark, Net, Tick, WIDTH};
use crate::problem::Problem;
use crate::repeat;
use crate::rng::Rng;
use crate::site::{self, Agreement, SPREADS};
use crate::tiles::{Marks, Tile, Tiles, TILE};
use crate::uneven::{self, Middles};
use crate::{Effort, Report, Result};
use noodles::sam::alignment::record::cigar::op::Kind;
use std::collections::HashMap;
use std::path::Path;

const MIN_DEPTH: u16 = 10;
/// Most pairs whose course is kept.
const PAIRS: usize = 32_768;
/// Cycles used to train the network and passes over them.
pub const SAMPLE: f64 = 12e6;
const ROUNDS: usize = 5;
/// Rounds that compare written reads with real ones.
const CORRECTIONS: usize = 8;
/// Shortest clip that counts as a collapse.
const SHORT: usize = 10;
/// Longest adapter learned.
const TAIL: usize = 120;

/// Differences or depth on each strand at one reference base.
type Site = [u16; 2];

/// Depth and differences of neighbouring bases.
struct Pile(Vec<[Site; 2]>);

impl Tile for Pile {
    fn new() -> Self {
        Pile(vec![[[0; 2]; 2]; TILE])
    }
    fn bytes(&self) -> usize {
        size_of::<[Site; 2]>() * TILE
    }
}

/// Whether the sample itself differs here. Variants appear on both strands, while errors that recur at one place
/// mostly do so on one.
fn variant(depth: Site, alt: Site) -> bool {
    alt[0].saturating_add(alt[1]) >= 3 && (0..2).all(|s| alt[s] as f64 >= 0.2 * depth[s].max(1) as f64)
}

/// Eligible for learning errors.
fn reliable(r: &Read) -> bool {
    r.inward && r.mapq >= 30 && !r.hard
}

/// Turns reads into cycles that the network learns from.
struct Lesson<'a> {
    reference: &'a [Contig],
    adapter: &'a [Vec<u8>; 2],
    /// Whether the machine had nothing to read beyond the adapter.
    dark: [bool; 2],
    /// Letters there, [mate][distance from the adapter][letter].
    beyond: Vec<f32>,
    /// Reads by their number of errors.
    numbers: [f32; COUNTED + 1],
    /// Whether adapter trimming spoiled the last cycle of a mate.
    cut: [bool; 2],
    cycles: usize,
    values: usize,
    index: [usize; 94],
    template: Vec<u8>,
    trio: Vec<u8>,
    repeat: Vec<u8>,
    path: Vec<Cycle>,
    /// Errors of reads with one and two, [mate][one, two][cycle].
    few: Vec<f64>,
    ends: Ends,
}

impl Lesson<'_> {
    /// Adds all cycles of a read of this level. From `wrong_end` on it resembles the reference no more, and at `fallen`
    /// it collapses. `excluded` names places that cannot be judged. Counts qualities like `Illumina::tilt`. Returns how
    /// much of the read its fragment fills, see `reach`, and the class of that part by its errors, where enough of it
    /// is known.
    #[allow(clippy::too_many_arguments)]
    fn add(
        &mut self,
        r: &Read,
        level: usize,
        way: &[u8],
        wrong_end: usize,
        fallen: usize,
        excluded: impl Fn(usize) -> bool,
        data: &mut Data,
        seen: &mut [u64],
    ) -> Option<(usize, usize)> {
        let (seq, len, k) = (&self.reference[r.contig].seq, r.seq.len(), self.values);
        origin(r, seq, &mut self.template);
        let real = self.template.len();
        let dark = if self.dark[r.mate] { self.template.len() + self.adapter[r.mate].len() } else { usize::MAX };
        extend(&mut self.template, &self.adapter[r.mate], len);
        follow(r, &mut self.path);
        let mut fallen = fallen;
        let end = self.template.len();
        for (t, s) in self.path.iter().enumerate().filter(|(_, s)| (dark..end.max(dark)).contains(&s.at)) {
            // Whatever the machine writes in the dark is what it was to write.
            fallen = fallen.min(t);
            let b = if r.reverse { complement(r.seq[len - 1 - t]) } else { r.seq[t] };
            if code(b) < 4 {
                self.beyond[(r.mate * BEYOND + (s.at - dark).min(BEYOND - 1)) * 4 + code(b)] += 1.0;
                self.template[s.at] = b;
            }
        }
        trios(&self.template, &mut self.trio);
        repeat::mark(&self.template, true, &mut self.repeat);
        data.starts.push(data.ticks.len() as u32);
        let (mut last, mut before, mut base) = ([k; 2], Call::Right, 4);
        let (begin, mut wrong, mut checked, mut all) = (data.ticks.len(), Vec::new(), 0, 0);
        let at0 = first_base(r);
        for (t, s) in self.path.iter().enumerate() {
            let i = if r.reverse { len - 1 - t } else { t };
            let q = self.index[r.qual[i] as usize];
            let b = code(if r.reverse { complement(r.seq[i]) } else { r.seq[i] });
            let due = code(*self.template.get(s.at).unwrap_or(&b'A'));
            let site = if r.reverse { at0 - s.at as isize } else { at0 + s.at as isize };
            // Clipped ends count only where they still resemble the reference.
            let known = !(self.cut[r.mate] && t + 1 == self.cycles && due == code(self.adapter[r.mate][0]))
                && reliable(r)
                && s.kind != Call::Extra
                && b < 4
                && due < 4
                && (!s.clipped || t >= wrong_end)
                && site > 0
                && (site as usize) + 1 < seq.len()
                && !excluded(site as usize);
            let call = if s.kind == Call::Extra {
                Call::Extra
            } else if b < 4 && due < 4 && b != due {
                Call::Wrong
            } else {
                s.kind
            };
            if s.at < real && t < fallen {
                all += 1;
                checked += known as usize;
                if known && call == Call::Wrong {
                    wrong.push(t)
                }
            }
            if known {
                seen[slot(t >= fallen, call == Call::Wrong) * k + q] += 1
            }
            if known && t + 1 == self.cycles {
                self.ends[r.mate][ending(b, base, due)] += 1
            }
            base = b;
            data.ticks.push(Tick {
                rows: rows(
                    &self.trio,
                    s.at,
                    t,
                    r.mate,
                    level,
                    way,
                    if t < fallen { CLEAN } else { FALLEN },
                    last,
                    before,
                    self.cycles,
                    k,
                    Some(self.repeat.get(s.at).copied().unwrap_or(repeat::NONE)),
                ),
                outcome: [3, b.min(3) as u8, 0],
                known,
                at: data.marks.len() as u32,
            });
            data.sites.push(site::note(site::key(&self.template, s.at, 1, false), due));
            data.marks.push(Mark { extra: extra(call, b % 4), value: q as u8 });
            last = [q, last[0]];
            before = call;
        }
        let reach = reach(real, self.cycles);
        (all > 0 && checked * 10 >= all * 9).then(|| {
            // The network learns from whole reads when errors come. Where the fragment ends sooner, they are due sooner.
            if reach == 0 {
                // The class is the last row and was written as unknown.
                data.ticks[begin..]
                    .iter_mut()
                    .zip(course(&wrong, fallen))
                    .for_each(|(t, class)| t.rows[CLASS] = (t.rows[CLASS] as usize + class - CLEAN) as u16);
                if let Some(x) = self.numbers.get_mut(wrong.len()) {
                    *x += 1.0
                }
                if let Some(g) = group(wrong.len()) {
                    wrong.iter().for_each(|t| self.few[(GROUPS * r.mate + g) * self.cycles + t] += 1.0)
                }
            }
            (reach, clean(wrong.len()))
        })
    }
}

/// Turns counts like `Illumina::clean` into shares. Levels with few reads borrow from all levels, and these from whole reads.
fn spread(classes: &mut [f32]) {
    let sums = |rows: &[f32]| (0..CLEAN).map(|c| rows.iter().skip(c).step_by(CLEAN).sum::<f32>()).collect::<Vec<_>>();
    let mut whole: Vec<Vec<f32>> = classes.chunks(LEVELS * CLEAN).take(2).map(sums).collect();
    whole.iter_mut().for_each(|x| {
        x.iter_mut().for_each(|x| *x += 0.1);
        normalise(x)
    });
    for (i, rows) in classes.chunks_mut(LEVELS * CLEAN).enumerate() {
        let mut usual = sums(rows);
        usual.iter_mut().zip(&whole[i % 2]).for_each(|(x, w)| *x += 20.0 * w);
        normalise(&mut usual);
        let weight = if i < 2 { 1.0 } else { 20.0 };
        for row in rows.chunks_mut(CLEAN) {
            row.iter_mut().zip(&usual).for_each(|(x, u)| *x += weight * u);
            normalise(row);
        }
    }
}

/// Cycle at which a read collapses, or its length. Shorter clips are single errors near the end.
fn falls_at(wrong_end: usize, len: usize) -> usize {
    if wrong_end + SHORT <= len {
        wrong_end
    } else {
        len
    }
}

pub fn train(bam: &Path, reference: &[Contig], effort: &Effort, report: Report) -> Result<(Illumina, Made)> {
    let budget = SAMPLE * effort.budget;
    // Pass one finds read lengths, quality levels and sites that look like variants.
    let mut lengths: HashMap<usize, u64> = HashMap::new();
    // Called bases in the middle and at the end of reads by mate and length.
    let mut called: HashMap<(usize, usize), [[u64; 5]; 2]> = HashMap::new();
    let mut means = [vec![0u64; 100 * 64], vec![0u64; 100 * 64]];
    // Of every part of either read, so that each has grades of its own.
    let mut segments = vec![vec![0u64; 100 * 64]; 2 * SEGMENTS];
    let mut used = [0u64; 94];
    // First and last base covered on every contig, and the bases that are covered well and free of variants.
    let mut spans = vec![(usize::MAX, 0); reference.len()];
    let mut good = Marks::new(reference);
    let masked = masks_variants(reference);
    let sample = (1.1 * budget) as usize;
    let room = memory::plan(reference, sample.min(memory::most_bases(bam)))?;
    let mut tiles = Tiles::<Pile>::new(reference, info(bam)?.sorted, room);
    let mut judge = |c: usize, i: usize, t: Option<&Pile>| {
        for (j, &[d, a]) in t.iter().flat_map(|t| t.0.iter().enumerate()) {
            if d[0].saturating_add(d[1]) >= MIN_DEPTH && !variant(d, a) {
                good.set(reference, c, i * TILE + j)
            }
        }
    };
    let mut tails = [vec![[0u32; 4]; TAIL], vec![[0u32; 4]; TAIL]];
    scan(
        bam,
        reference,
        true,
        |x| report("Checking alignments", x),
        |r| {
            if !r.hard {
                *lengths.entry(r.seq.len()).or_default() += 1;
                let seen = called.entry((r.mate, r.seq.len())).or_default();
                for (at, seen) in [r.seq.len() / 2, r.seq.len().saturating_sub(1)].into_iter().zip(seen) {
                    seen[called_base(r, at)] += 1
                }
                means[r.mate][(mean(&r.qual) * 64.0) as usize] += 1;
                for (h, x) in segments[r.mate * SEGMENTS..].iter_mut().zip(segment_means(r, r.seq.len())) {
                    h[(x * 64.0) as usize] += 1
                }
                r.qual.iter().for_each(|&q| used[q as usize] += 1);
            }
            if !reliable(r) {
                return Ok(());
            }
            tail(r, &mut tails[r.mate]);
            // Where known variants are masked, no base has to be judged.
            if !masked {
                tiles.arrive(reference, r.contig, r.start, &mut judge)?
            }
            let seq = &reference[r.contig].seq;
            let (mut p, mut i, s, span) = (r.start, 0, r.reverse as usize, &mut spans[r.contig]);
            for &(kind, n) in &r.ops {
                let aligned = kind.consumes_read() && kind.consumes_reference();
                if aligned {
                    *span = (span.0.min(p), span.1.max(p + n))
                }
                let mut j = 0;
                while !masked && j < n && (aligned || matches!(kind, Kind::Insertion | Kind::Deletion)) {
                    let end = if kind == Kind::Insertion { n } else { n.min(j + TILE - (p + j) % TILE) };
                    let pile = &mut tiles.at(r.contig, if kind == Kind::Insertion { p } else { p + j }).0;
                    let mut count = |which: usize, p: usize| {
                        let x = &mut pile[p % TILE][which][s];
                        *x = x.saturating_add(1)
                    };
                    match kind {
                        Kind::Insertion => count(1, p),
                        Kind::Deletion => (j..end).for_each(|j| count(1, p + j)),
                        _ => {
                            for j in j..end {
                                count(0, p + j);
                                if r.seq[i + j] != seq[p + j] && r.seq[i + j] != b'N' {
                                    count(1, p + j)
                                }
                            }
                        }
                    }
                    j = end;
                }
                if kind.consumes_reference() {
                    p += n
                }
                if kind.consumes_read() {
                    i += n
                }
            }
            Ok(())
        },
    )?;
    tiles.finish(&mut judge);
    let total: u64 = lengths.values().sum();
    if total < 2000 {
        return Err(Problem::new("Too few reads to learn from")
            .file(bam)
            .fact("Usable", format!("{total} reads"))
            .fact("Needed", "2,000")
            .advice("Use a BAM with more primary alignments.")
            .into());
    }
    let mut supported: Vec<usize> = lengths.iter().filter(|(_, &n)| n * 100 >= total).map(|(&l, _)| l).collect();
    supported.sort_by(|a, b| b.cmp(a));
    if supported.is_empty() || supported[0] > CYCLES || supported.last().unwrap() * 10 < supported[0] * 9 {
        return Err(Problem::new("These reads do not look like untrimmed Illumina reads")
            .file(bam)
            .cause("their lengths vary too much or are too long")
            .advice("Train on reads that were not trimmed.")
            .into());
    }
    let cycles = supported[0];
    memory::compare(super::simulate::AGREE * WIDTH * cycles, size_of::<(u32, u32, u8)>())?;
    let found = [0, 1].map(|m| consensus(&tails[m]).unwrap_or((ADAPTER[m].to_vec(), false)));
    let dark = [found[0].1, found[1].1];
    let adapter = found.map(|x| x.0);
    let cut = [0, 1].map(|m| called.get(&(m, cycles)).is_some_and(|x| trimmed(x, code(adapter[m][0]))));

    let start = match crate::model::start(effort, "illumina", &used)? {
        Some(crate::model::Profile::Illumina(m)) => Some(m),
        _ => None,
    };
    // One run tells too little about these, so they stay those of the first model.
    let (copies, traps) = start.as_ref().map_or_else(Default::default, |m| (m.copies, m.traps.clone()));
    let alphabet: Vec<u8> =
        start.as_ref().map_or_else(|| (0..94).filter(|&q| used[q as usize] > 0).collect(), |m| m.alphabet.clone());
    let sure = super::flaws::good(&used);
    let k = alphabet.len();
    let index = nearest(&alphabet);
    let cuts = means.map(|h| split(&h, LEVELS));
    let class = |r: &Read| part(&cuts[r.mate], mean(&r.qual));
    let steps: Vec<_> = segments.iter().map(|h| split(h, GRADES)).collect();
    // Where a read collapses and how good each part of it is.
    let way_of = |r: &Read, fallen: usize| -> [u8; COURSE] {
        let grades = segment_means(r, cycles);
        let place = if fallen < r.seq.len() { fallen * FALLS / r.seq.len() } else { FALLS };
        std::array::from_fn(|i| if i == 0 { place as u8 } else { part(&steps[r.mate * SEGMENTS + i - 1], grades[i - 1]) as u8 })
    };

    let excluded = |c: usize, p: usize| {
        let bad = |p: usize| !good.get(c, p);
        !masked && (bad(p) || (p > 0 && bad(p - 1)) || bad((p + 1).min(reference[c].seq.len() - 1)))
    };

    let keep = budget / (total as f64 * cycles as f64);
    let (mut rng, mut choice) = (Rng::new(effort.seed, 0), Rng::new(effort.seed, 1));
    let mut data = Data::with_room(sample.min(total as usize * cycles));
    let mut lesson = Lesson {
        reference,
        adapter: &adapter,
        cut,
        dark,
        beyond: vec![0.0; 8 * BEYOND],
        numbers: [0.1; COUNTED + 1],
        cycles,
        values: k,
        index,
        template: Vec::new(),
        trio: Vec::new(),
        repeat: Vec::new(),
        path: Vec::new(),
        few: vec![0.0; 2 * GROUPS * cycles],
        ends: Ends::default(),
    };
    let mut classes = vec![0f32; REACH * 2 * LEVELS * CLEAN];
    let mut seen = vec![0u64; SLOTS * k];
    let mut fall = vec![0f32; 2 * LEVELS * (FALLS + 1)];
    let (mut known, mut complete): (Vec<Known>, usize) = (Vec::new(), 0);
    let (mut n_base, mut n_n) = (vec![0u64; k], vec![0u64; k]);
    let (mut ins, mut del, mut chance) = (vec![0f64; RUN], vec![0f64; RUN], vec![0f64; RUN]);
    let (mut ins_size, mut del_size) = (vec![0f32; 50], vec![0f32; 50]);
    let mut insert = vec![0f32; MAX_INSERT + 1];
    let mut gc = vec![0f64; 101];
    let (mut middles, mut cuts) = (Middles::new(reference), Cuts::default());
    let mut pair = vec![0f32; SPANS * LEVELS * LEVELS];
    // A small count keeps every pair of levels possible.
    let mut pooled = vec![0.01f32; LEVELS * LEVELS];
    // Mate, level and course of reads whose partner has not come yet, and whether it is certain where they collapse.
    let mut waiting: HashMap<u64, (u8, u8, [u8; COURSE], bool)> = HashMap::new();
    // Mates that overlap show which errors were in the molecule.
    let (mut halves, mut shared, mut clear): (HashMap<u64, Half>, _, _) = (HashMap::new(), Shared::default(), Clear::default());
    // Wrong bases and all, by mate and quality.
    let mut rates = vec![[0u64; 2]; 2 * 94];
    let mut run: Vec<u8> = Vec::new();
    let mut reads = 0u64;
    let (mut identity, mut informative) = (0.0, 0u64);
    scan(
        bam,
        reference,
        true,
        |x| report("Collecting read statistics", x),
        |r| {
            if r.hard || !supported.contains(&r.seq.len()) {
                return Ok(());
            }
            reads += 1;
            let (len, c) = (r.seq.len(), class(r));
            let seq = &reference[r.contig].seq;
            let wrong_end = collapsed(r, seq);
            let fallen = falls_at(wrong_end, len);
            let way = way_of(r, if reliable(r) { fallen } else { len });
            if reliable(r) {
                fall[(r.mate * LEVELS + c) * (FALLS + 1) + way[0] as usize] += 1.0
            }
            match waiting.remove(&r.name) {
                Some((mate, other, way_back, certain)) if mate as usize != r.mate => {
                    let (a, b) = if mate == 0 { (other as usize, c) } else { (c, other as usize) };
                    let ways = if mate == 0 { [way_back, way] } else { [way, way_back] };
                    let mut both = [a as u8; PAIR];
                    both[1] = b as u8;
                    both[2..].copy_from_slice(ways.as_flattened());
                    // Every pair has the same chance to be kept.
                    let size = r.template.unsigned_abs() as usize;
                    let from = if r.reverse { (r.start + aligned(r)).checked_sub(size) } else { Some(r.start) };
                    if let Some(molecule) =
                        from.and_then(|a| seq.get(a..a + size)).filter(|_| certain && reliable(r) && size <= MAX_INSERT)
                    {
                        let at = if complete < PAIRS { complete } else { choice.below(complete + 1) };
                        complete += 1;
                        if at < PAIRS {
                            let x = Known {
                                pair: both,
                                contig: r.contig as u32,
                                letters: suits::letters(molecule, (r.mate == 0) != r.reverse, cycles),
                            };
                            if at < known.len() {
                                known[at] = x
                            } else {
                                known.push(x)
                            }
                        }
                    }
                    pooled[a * LEVELS + b] += 1.0;
                    if r.inward {
                        let at = span(r.template.unsigned_abs() as usize);
                        pair[(at * LEVELS + a) * LEVELS + b] += 1.0;
                    }
                }
                _ => {
                    waiting.insert(r.name, (r.mate as u8, c as u8, way, reliable(r)));
                }
            }
            for (&q, &b) in r.qual.iter().zip(&r.seq) {
                n_base[index[q as usize]] += 1;
                n_n[index[q as usize]] += (b == b'N') as u64;
            }
            if rng.unit() < keep {
                if let Some((reach, class)) =
                    lesson.add(r, c, &way, wrong_end, fallen, |p| excluded(r.contig, p), &mut data, &mut seen)
                {
                    classes[((2 * reach + r.mate) * LEVELS + c) * CLEAN + class] += 1.0;
                }
            }
            if !reliable(r) {
                return Ok(());
            }
            // Homopolymer lengths under the read. Those that reach beyond this stretch are long enough for the last group.
            let from = r.start.saturating_sub(RUN);
            let aligned = aligned(r);
            runs(&seq[from..(r.start + aligned + RUN).min(seq.len())], &mut run);
            // The aligner may have cut wrong letters off the beginning of a read. Then it is not known where the molecule began.
            let first = if r.reverse { r.ops.last() } else { r.ops.first() };
            if first.is_some_and(|(k, _)| k.consumes_reference()) && choice.unit() < cuts::MOST / total as f64 {
                cuts.add(seq, if r.reverse { r.start + aligned } else { r.start }, !r.reverse, &mut choice)
            }
            let size = r.template.unsigned_abs() as usize;
            if r.template > 0 && fragment(r).is_some() && size <= MAX_INSERT && r.start + size <= seq.len() {
                insert[size] += 1.0;
                middles.add(reference, r.contig, r.start + size / 2);
                if let Some(g) = gc_percent(&seq[r.start..r.start + size]) {
                    gc[g] += 1.0;
                }
            }
            let mut half = Half { from: r.start, good: vec![false; aligned], wrong: Vec::new() };
            let (mut p, mut i, mut good, mut bad) = (r.start, 0, 0u64, 0u64);
            for &(kind, n) in &r.ops {
                match kind {
                    Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                        for j in 0..n {
                            let (at, b) = (p + j, r.seq[i + j]);
                            if at == 0 || at + 1 >= seq.len() || b == b'N' || excluded(r.contig, at) {
                                continue;
                            }
                            if code(seq[at]) > 3 {
                                continue;
                            }
                            chance[(run[at - from] as usize).min(RUN - 1)] += 1.0;
                            if b == seq[at] {
                                good += 1
                            } else {
                                bad += 1
                            }
                            let rate = &mut rates[r.mate * 94 + r.qual[i + j] as usize];
                            *rate = [rate[0] + (b != seq[at]) as u64, rate[1] + 1];
                            if r.qual[i + j] >= sure {
                                half.good[at - r.start] = true;
                                if b != seq[at] {
                                    half.wrong.push((at, b))
                                }
                            }
                        }
                    }
                    Kind::Insertion | Kind::Deletion if p > 0 && p < seq.len() && n <= 50 => {
                        // An indel that touches a masked base may be the variant itself.
                        let last = if kind == Kind::Deletion { p + n } else { p };
                        let masked = seq[p - 1..=last.min(seq.len() - 1)].iter().any(|&b| code(b) > 3);
                        if !masked && !excluded(r.contig, p) && !excluded(r.contig, p - 1) {
                            let h = (run[p - from] as usize).min(RUN - 1);
                            if kind == Kind::Insertion {
                                ins[h] += 1.0;
                                ins_size[n - 1] += 1.0;
                            } else {
                                del[h] += 1.0;
                                del_size[n - 1] += 1.0;
                            }
                            bad += n as u64;
                        }
                    }
                    _ => {}
                }
                if kind.consumes_reference() {
                    p += n
                }
                if kind.consumes_read() {
                    i += n
                }
            }
            clear.add(half.wrong.len(), half.good.iter().filter(|&&x| x).count());
            if r.inward && size < 2 * len {
                match halves.remove(&r.name) {
                    Some(other) => shared
                        .compare(r.contig, &other, &half, |p| Some(code(seq[p])).filter(|&x| x < 4 && !excluded(r.contig, p))),
                    None => {
                        halves.insert(r.name, half);
                    }
                }
            }
            if good + bad > 0 {
                identity += good as f64 / (good + bad) as f64;
                informative += 1;
            }
            Ok(())
        },
    )?;
    if chance.iter().sum::<f64>() < 1e6 {
        return Err(Problem::new("Too little sequence is covered well enough")
            .file(bam)
            .fact("Needed", format!("1 million bases of reads in places of {MIN_DEPTH}x or more, to tell errors from variants"))
            .advice("Use a deeper BAM, or cut it down to a region that is covered well.")
            .into());
    }
    if insert.iter().sum::<f32>() < 1000.0 {
        return Err(Problem::new("Too few read pairs to learn fragment lengths")
            .file(bam)
            .fact("Needed", "1,000 pairs that face each other")
            .advice("Use a BAM of paired reads with more complete pairs.")
            .into());
    }

    data.close();
    let mut few = std::mem::replace(&mut lesson.few, vec![0.0; 2 * GROUPS * cycles]);
    let (numbers, mut beyond) = (lesson.numbers.to_vec(), std::mem::take(&mut lesson.beyond));
    let dark = if beyond.iter().sum::<f32>() < 1000.0 {
        Vec::new()
    } else {
        beyond.iter_mut().for_each(|x| *x += 1.0);
        beyond.chunks_mut(4).for_each(normalise);
        beyond
    };
    let ends = lesson.ends;
    let made = Made::of(&data, effort);
    let net = Net::train(
        &data,
        start.map(|m| super::adapted(&m, cycles)),
        effort.seed,
        entries(cycles, k) + STATES + super::MORE,
        EXTRAS,
        k,
        ROUNDS,
        |share| report("Training model", share),
    );
    let mut flaws = shared.learn(&clear);
    super::flaws::limit(&mut flaws, &rates);
    let own = {
        let flawed = 1.0 - (-flaws.iter().map(|&x| x as f64).sum::<f64>() / 4.0 * cycles as f64).exp();
        few.chunks_mut(GROUPS * cycles)
            .zip(classes.chunks(LEVELS * CLEAN))
            .flat_map(|(few, classes)| {
                let reads = [0, 1, 2].map(|k| classes.iter().skip(k).step_by(CLEAN).map(|&x| x as f64).sum());
                let (one, two) = few[..2 * cycles].split_at_mut(cycles);
                let mut out = super::flaws::own([one, two], reads, flawed);
                out.resize(GROUPS * cycles, 1.0);
                out
            })
            .collect()
    };
    let due = few
        .chunks(cycles)
        .flat_map(|x| {
            // One error more, spread over the read, keeps every place possible.
            let mut left = x.iter().sum::<f64>() + 1.0;
            let all = left;
            x.iter()
                .map(move |n| {
                    let now = left / all;
                    left -= n + 1.0 / cycles as f64;
                    now as f32
                })
                .collect::<Vec<_>>()
        })
        .collect();
    spread(&mut classes);
    let mut falls = vec![0f32; FALLS + 1];
    fall.chunks(FALLS + 1).for_each(|x| falls.iter_mut().zip(x).for_each(|(a, b)| *a += b));
    normalise(&mut falls);
    for row in fall.chunks_mut(FALLS + 1) {
        row.iter_mut().zip(&falls).for_each(|(x, p)| *x += 20.0 * p);
        normalise(row);
    }
    let suits = suits::learn(&known);
    let mut pairs: Vec<[u8; PAIR]> = known.into_iter().map(|x| x.pair).collect();
    pairs.sort_unstable();
    let gc = recovery(&gc, &insert, reference, &spans);
    let usual =
        insert.iter().enumerate().map(|(i, x)| i as f64 * *x as f64).sum::<f64>() / insert.iter().map(|&x| x as f64).sum::<f64>();
    let uneven = uneven::learn(&middles, reference, &gc, usual as usize);
    ins_size[0] += 1.0;
    del_size[0] += 1.0;
    [&mut insert, &mut pooled, &mut ins_size, &mut del_size].into_iter().for_each(|t| normalise(t));
    // Rare fragment lengths fall back to the levels of all pairs.
    for row in pair.chunks_mut(LEVELS * LEVELS) {
        row.iter_mut().zip(&pooled).for_each(|(x, p)| *x += 50.0 * p);
        normalise(row);
    }
    if pairs.is_empty() {
        return Err(Problem::new("No complete read pairs")
            .file(bam)
            .advice("Use a BAM that holds both mates of each pair.")
            .into());
    }
    let mut model = Illumina {
        reads,
        mean_identity: identity / informative.max(1) as f64,
        adapter,
        lengths: supported,
        insert,
        gc,
        uneven,
        site: [0.0; SPREADS],
        lift: [1.0; 2],
        tilt: untilted(&alphabet, &used, SLOTS),
        level: pair,
        clean: classes,
        fall,
        no_call: n_base.iter().zip(&n_n).map(|(&n, &x)| x as f32 / n.max(1) as f32).collect(),
        alphabet,
        net,
        ins: by_run(&ins, &chance),
        del: by_run(&del, &chance),
        ins_size,
        del_size,
        flaws,
        exact: true,
        pairs: pairs.into_flattened(),
        suits,
        numbers,
        dark,
        cuts: cuts.learn(),
        own,
        due,
        last: vec![1.0; 4],
        copies,
        traps,
    };
    let real = Agreement::real(&data);
    // The comparison needs room of its own.
    drop(data);
    for round in 0..CORRECTIONS {
        report("Comparing with real reads", round as f64 / CORRECTIONS as f64);
        // More steps would chase a target that bases of low quality, which are often wrong anyway, cannot reach.
        let (written, drawn) = agreement(&model, reference, effort.seed.wrapping_add(2), round == 0);
        if let Some(written) = written {
            real.correct(&written, 1.0, &mut model.site)
        }
        adjust(&mut model.lift, &mut model.tilt, &seen, &drawn.bases);
        for ((f, a), b) in model.own.chunks_mut(cycles).zip(few.chunks(cycles)).zip(drawn.few.chunks(cycles)) {
            super::flaws::place(f, a, b);
        }
        for ((f, a), b) in model.last.chunks_mut(2).zip(&ends).zip(&drawn.ends) {
            let mut odds = [1.0, f[0], f[1]];
            steer(&mut odds, a, b);
            f.copy_from_slice(&[odds[1] / odds[0], odds[2] / odds[0]]);
        }
    }
    report("Comparing with real reads", 1.0);
    Ok((model, made))
}

/// Moves the factors towards as many wrong bases, and qualities of right and wrong ones, as real reads have. Factors change the
/// errors of the machine only, so the flaws of molecules that were written are taken off the real errors first.
fn adjust(lift: &mut [f32; 2], tilt: &mut [f32], real: &[u64], written: &[u64]) {
    let k = tilt.len() / SLOTS;
    let mut real = real.to_vec();
    for part in 0..2 {
        let (rows, flaws) = (slot(part == 1, false) * k..(slot(part == 1, true) + 1) * k, &written[(SLOTS + part) * k..][..k]);
        let share = real[rows.clone()].iter().sum::<u64>() as f64
            / (written[rows.clone()].iter().sum::<u64>() + flaws.iter().sum::<u64>()).max(1) as f64;
        for (x, f) in real[rows][k..].iter_mut().zip(flaws) {
            *x = x.saturating_sub((*f as f64 * share).round() as u64)
        }
    }
    let real = &real[..];
    for (s, tilt) in tilt.chunks_mut(k).enumerate() {
        steer(tilt, &real[s * k..][..k], &written[s * k..][..k])
    }
    for (part, lift) in lift.iter_mut().enumerate() {
        let sums = |x: &[u64]| [slot(part == 1, false), slot(part == 1, true)].map(|s| x[s * k..][..k].iter().sum::<u64>());
        let mut odds = [1.0, *lift];
        steer(&mut odds, &sums(real), &sums(written));
        *lift = odds[1] / odds[0];
    }
}

/// Counts the bases a read shows after the end of its fragment.
fn tail(r: &Read, seen: &mut [[u32; 4]]) {
    let (size, len) = (r.template.unsigned_abs() as usize, r.seq.len());
    let start = if r.reverse { r.ops.last() } else { r.ops.first() };
    if size >= len || start.is_some_and(|o| o.0 == Kind::SoftClip) {
        return;
    }
    for (t, count) in (size..len).zip(seen) {
        let b = code(if r.reverse { complement(r.seq[len - 1 - t]) } else { r.seq[t] });
        if b < 4 {
            count[b] += 1
        }
    }
}

/// The most common base at every place seen in enough reads, or None when even the start of an adapter is unclear.
/// Where the machine has nothing more to read, no base is as common as in the adapter. This tells whether such places
/// were seen, and they are left out.
fn consensus(seen: &[[u32; 4]]) -> Option<(Vec<u8>, bool)> {
    let enough = seen.iter().take_while(|n| n.iter().sum::<u32>() >= 20);
    let best: Vec<(u32, u8, bool)> = enough
        .map(|n| {
            let (i, &x) = n.iter().enumerate().max_by_key(|x| (x.1, 3 - x.0)).unwrap();
            (x, b"ACGT"[i], x * 2 > n.iter().sum())
        })
        .collect();
    (best.len() >= 12 && best[..12].iter().all(|b| b.2)).then(|| {
        let share: Vec<f64> = best.iter().zip(seen).map(|(b, n)| b.0 as f64 / n.iter().sum::<u32>() as f64).collect();
        let clear = 0.8 * share[..12].iter().sum::<f64>() / 12.0;
        let end = share.iter().rposition(|&s| s >= clear).unwrap_or(0) + 1;
        let dark = end >= 12 && end + 5 <= best.len();
        (best[..if dark { end } else { best.len() }].iter().map(|b| b.1).collect(), dark)
    })
}

/// First cycle of a clipped read end of low quality that still resembles the reference, or the length of the read. Other
/// clips are adapters or structural variation. Three quarters of the bases differ by chance.
fn collapsed(r: &Read, reference: &[u8]) -> usize {
    let sound = r.seq.len();
    let aligned = aligned(r);
    let (kind, n) = if r.reverse { r.ops[0] } else { r.ops[r.ops.len() - 1] };
    if kind != Kind::SoftClip {
        return sound;
    }
    let (i, p) = if r.reverse { (0, r.start.checked_sub(n)) } else { (r.seq.len() - n, Some(r.start + aligned)) };
    let Some(source) = p.and_then(|p| reference.get(p..p + n)) else { return sound };
    // Masked bases say nothing.
    let known = source.iter().zip(&r.seq[i..]).filter(|(&a, _)| code(a) < 4);
    let (all, wrong) = known.fold((0, 0), |x, (a, b)| (x.0 + 1, x.1 + (a != b) as usize));
    if mean(&r.qual[i..i + n]) < 27.0 && (n < SHORT || wrong as f64 <= 0.7 * all as f64) {
        sound - n
    } else {
        sound
    }
}

/// One cycle: the template base that was due, counted from the first cycle, and what the alignment did there.
#[derive(Debug, PartialEq)]
struct Cycle {
    at: usize,
    kind: Call,
    clipped: bool,
}

fn follow(r: &Read, out: &mut Vec<Cycle>) {
    out.clear();
    let (mut at, mut kind) = (0, Call::Right);
    let mut visit = |&(op, n): &(Kind, usize)| match op {
        Kind::Deletion | Kind::Skip => {
            at += n;
            kind = Call::AfterGap
        }
        Kind::Insertion => out.extend((0..n).map(|_| Cycle { at, kind: Call::Extra, clipped: false })),
        _ if op.consumes_read() => {
            for _ in 0..n {
                out.push(Cycle { at, kind, clipped: op == Kind::SoftClip });
                kind = Call::Right;
                at += 1;
            }
        }
        _ => {}
    };
    if r.reverse {
        r.ops.iter().rev().for_each(&mut visit)
    } else {
        r.ops.iter().for_each(&mut visit)
    }
}

/// Reference position under the first cycle. A clipped start is extended without gaps.
fn first_base(r: &Read) -> isize {
    let clip = |op: Option<&(Kind, usize)>| op.map_or(0, |&(k, n)| if k == Kind::SoftClip { n } else { 0 });
    if r.reverse {
        let aligned = aligned(r);
        (r.start + aligned + clip(r.ops.last())) as isize - 1
    } else {
        r.start as isize - clip(r.ops.first()) as isize
    }
}

/// Bases of the reference under a read.
fn aligned(r: &Read) -> usize {
    r.ops.iter().filter(|(k, _)| k.consumes_reference()).map(|(_, n)| n).sum()
}

/// Bases from the first cycle to the end of the fragment, if that is known. Aligners count from the first aligned base of the
/// mate, so the fragment of a mate with a clipped start seems to end too early, and a read may go on along the reference.
fn fragment(r: &Read) -> Option<usize> {
    let size = r.template.unsigned_abs() as usize;
    let aligned = aligned(r);
    let start = if r.reverse { r.ops.last() } else { r.ops.first() }.map_or(0, |&(k, n)| if k == Kind::SoftClip { n } else { 0 });
    // Some bases of an adapter resemble the reference by chance.
    (r.inward && aligned <= size + super::flaws::EDGE).then_some(start + size)
}

/// What the molecule offers from the first cycle on. It ends with the fragment.
fn origin(r: &Read, reference: &[u8], out: &mut Vec<u8>) {
    let first = first_base(r);
    let n = (r.seq.len() + ROOM).min(fragment(r).unwrap_or(usize::MAX));
    let base = |p: isize| usize::try_from(p).ok().and_then(|p| reference.get(p)).copied().unwrap_or(b'N');
    out.clear();
    out.extend((0..n as isize).map(|j| if r.reverse { complement(base(first - j)) } else { base(first + j) }));
}

/// Mean quality of every part of a read. A read that is shorter than others lacks some of the last one.
fn segment_means(r: &Read, cycles: usize) -> [f64; SEGMENTS] {
    let n = r.qual.len();
    std::array::from_fn(|i| {
        // The cycles that `rows` counts to this part.
        let [a, b] = [i, i + 1].map(|i| (i * cycles).div_ceil(SEGMENTS).min(n));
        if a == b {
            mean(&r.qual)
        } else {
            mean(if r.reverse { &r.qual[n - b..n - a] } else { &r.qual[a..b] })
        }
    })
}

/// Base called at a cycle, 4 for none.
fn called_base(r: &Read, cycle: usize) -> usize {
    let b = r.seq.get(if r.reverse { r.seq.len().wrapping_sub(1 + cycle) } else { cycle }).map_or(b'N', |&b| {
        if r.reverse {
            complement(b)
        } else {
            b
        }
    });
    code(b)
}

/// Whether reads were cut where they seem to enter the adapter. Many programs do so for a single base. Reads of full length
/// then never end in the first base of the adapter, and wherever it was due the last base looks wrong.
fn trimmed([middle, end]: &[[u64; 5]; 2], first: usize) -> bool {
    let share = |x: &[u64; 5]| x[first] as f64 / x.iter().sum::<u64>().max(1) as f64;
    middle.iter().sum::<u64>() >= 1000 && share(end) < 0.1 * share(middle)
}

/// Indels per base by homopolymer length. Rates grow with length, so each length borrows from an exponential trend
/// through all of them and not from the shorter ones, until it has about five events of its own. The trend is not
/// followed beyond what was seen.
fn by_run(events: &[f64], chance: &[f64]) -> Vec<f32> {
    let (seen, bases) = (events[1..].iter().sum::<f64>(), chance[1..].iter().sum::<f64>());
    if seen == 0.0 || bases == 0.0 {
        return vec![0.0; events.len()];
    }
    // Poisson regression by Newton's method, held back a little so that a handful of events makes no steep slope.
    const HOLD: f64 = 4.0;
    let (mut level, mut slope) = ((seen / bases).ln(), 0.0);
    for _ in 0..50 {
        let (mut g, mut h) = ([0.0, -HOLD * slope], [0.0, 0.0, HOLD]);
        for (i, (&e, &c)) in events.iter().zip(chance).enumerate().skip(1) {
            let (x, m) = (i as f64, c * (level + slope * i as f64).exp());
            (g[0], g[1]) = (g[0] + e - m, g[1] + (e - m) * x);
            (h[0], h[1], h[2]) = (h[0] + m, h[1] + m * x, h[2] + m * x * x);
        }
        let det = h[0] * h[2] - h[1] * h[1];
        let (a, b) = ((g[0] * h[2] - g[1] * h[1]) / det, (g[1] * h[0] - g[0] * h[1]) / det);
        let step = 1f64.min(1.0 / a.abs().max(b.abs()).max(1e-9));
        (level, slope) = (level + a * step, slope + b * step);
    }
    let last = chance.iter().rposition(|&c| c >= 1000.0).unwrap_or(1).max(1);
    let mut out: Vec<f32> = events
        .iter()
        .zip(chance)
        .enumerate()
        .map(|(i, (e, c))| {
            let usual = (level + slope * i.clamp(1, last) as f64).exp();
            ((e + 5.0) / (c + 5.0 / usual)).min(0.5) as f32
        })
        .collect();
    out[0] = out[1];
    out
}

/// Observed fragment GC relative to fragments placed evenly on the covered reference.
fn recovery(observed: &[f64], insert: &[f32], reference: &[Contig], covered: &[(usize, usize)]) -> Vec<f32> {
    let mut cum: Vec<f64> = Vec::new();
    insert.iter().for_each(|&x| cum.push(cum.last().unwrap_or(&0.0) + x as f64));
    // Restrict to the covered span, because a training BAM can hold one region of a genome.
    let spans: Vec<(usize, usize, usize)> =
        covered.iter().enumerate().filter(|(_, s)| s.0 < s.1).map(|(c, s)| (c, s.0, s.1)).collect();
    let total: usize = spans.iter().map(|s| s.2 - s.1).sum();
    let mut expected = vec![0f64; 101];
    let mut rng = Rng::new(1, 0);
    for _ in 0..400_000 {
        let mut x = rng.below(total);
        let &(c, a, b) = spans
            .iter()
            .find(|s| {
                let n = s.2 - s.1;
                if x < n {
                    true
                } else {
                    x -= n;
                    false
                }
            })
            .unwrap();
        let u = rng.unit() * cum[cum.len() - 1];
        let size = cum.partition_point(|&v| v <= u);
        if a + x + size <= b {
            if let Some(g) = gc_percent(&reference[c].seq[a + x..a + x + size]) {
                expected[g] += 1.0;
            }
        }
    }
    let (o, e): (f64, f64) = (observed.iter().sum(), expected.iter().sum());
    let raw: Vec<f64> = (0..101)
        .map(|g| {
            let (lo, hi) = (g.max(2) - 2, (g + 2).min(100));
            let (a, b): (f64, f64) = (observed[lo..=hi].iter().sum::<f64>() / o, expected[lo..=hi].iter().sum::<f64>() / e);
            // 200 expected fragments pull sparse bins towards no bias.
            (a * o + 200.0) / (b * o + 200.0)
        })
        .collect();
    raw.into_iter().map(|x| x.clamp(0.02, 5.0) as f32).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn adapters_are_learned_from_short_fragments() {
        let mut seen = vec![[0; 4]; TAIL];
        // Fragments of 10 bases read for 30 cycles. The aligner clips what follows.
        let (genome, adapter) = (b"GATTACAGAT", b"CTGTCTCTTATACACATCTC");
        let forward: Vec<u8> = [&genome[..], adapter].concat();
        let backward: Vec<u8> = forward.iter().rev().map(|&b| complement(b)).collect();
        let ops = [(Kind::Match, 10), (Kind::SoftClip, 20)];
        let one = Read { template: 10, inward: true, seq: forward, ops: ops.to_vec(), ..Default::default() };
        let two =
            Read { template: -10, reverse: true, seq: backward, ops: ops.iter().rev().copied().collect(), ..Default::default() };
        for _ in 0..9 {
            tail(&one, &mut seen);
            tail(&two, &mut seen)
        }
        assert_eq!(consensus(&seen), None);
        tail(&one, &mut seen);
        tail(&two, &mut seen);
        assert_eq!(consensus(&seen).unwrap(), (adapter.to_vec(), false));
        // Beyond an adapter of 14 bases the machine writes A three times out of eight, which is no adapter.
        let clear = |b: usize| {
            let mut n = [1; 4];
            n[b] = 97;
            n
        };
        let mut places: Vec<[u32; 4]> = b"AGATCGGAAGAGCA".iter().map(|&b| clear(code(b))).collect();
        assert_eq!(consensus(&places).unwrap(), (b"AGATCGGAAGAGCA".to_vec(), false));
        places.extend([[75, 10, 5, 10], [60, 15, 10, 15], [40, 20, 20, 20], [38, 20, 21, 21], [37, 21, 21, 21]]);
        assert_eq!(consensus(&places).unwrap(), (b"AGATCGGAAGAGCA".to_vec(), true));
        // Other machines write G where they see nothing, as surely as the adapter.
        places.truncate(14);
        places.extend([clear(2); 9]);
        assert_eq!(consensus(&places).unwrap(), (b"AGATCGGAAGAGCAGGGGGGGGG".to_vec(), false));
        // A long fragment adds nothing, and bases without a majority are no adapter.
        tail(&Read { template: 30, ..one }, &mut seen);
        assert_eq!(seen[0].iter().sum::<u32>(), 20);
        assert_eq!(consensus(&[[10; 4]; 20]), None);
    }

    #[test]
    fn trimming_of_single_bases_is_noticed() {
        let middle = [300, 200, 200, 300, 0];
        assert!(trimmed(&[middle, [2, 300, 250, 440, 8]], 0));
        assert!(!trimmed(&[middle, [250, 250, 220, 280, 0]], 0));
        assert!(!trimmed(&[[3, 2, 2, 3, 0], [0, 4, 3, 3, 0]], 0)); // too few reads to tell
        let r = Read { seq: b"ACGGT".to_vec(), ..Default::default() };
        assert_eq!([0, 2, 4, 5].map(|i| called_base(&r, i)), [0, 2, 3, 4]);
        assert_eq!(
            [0, 4, 5].map(|i| called_base(&Read { reverse: true, seq: r.seq.clone(), ..Default::default() }, i)),
            [0, 3, 4]
        );
    }

    #[test]
    fn origin_follows_the_read_on_both_strands() {
        let genome = b"ACGTTGCAAC";
        let mut out = Vec::new();
        let mut r =
            Read { start: 2, seq: b"CGTA".to_vec(), ops: vec![(Kind::SoftClip, 1), (Kind::Match, 3)], ..Default::default() };
        origin(&r, genome, &mut out);
        assert_eq!(out[..10], *b"CGTTGCAACN");
        r.reverse = true;
        r.start = 4;
        r.ops.reverse();
        // Bases 4 to 6 align and one more is clipped on the right, where a reverse read begins.
        origin(&r, genome, &mut out);
        assert_eq!((first_base(&r), &out[..8]), (7, &b"TGCAACGT"[..]));
        // Mates that face each other end with the fragment.
        (r.inward, r.template) = (true, -3);
        origin(&r, genome, &mut out);
        assert_eq!(out, b"TGCA"); // aligners do not count the clipped base
                                  // A read that aligns far beyond its fragment tells that the start of the mate was clipped.
        let genome = b"ACGTTGCAACGTACGGTACC".repeat(2);
        let r = |template| Read {
            start: 0,
            inward: true,
            template,
            seq: genome[..20].to_vec(),
            ops: vec![(Kind::Match, 20)],
            ..Default::default()
        };
        assert_eq!([15, 14].map(|n| fragment(&r(n))), [Some(15), None]);
        origin(&r(14), &genome, &mut out);
        assert_eq!(out[..40], genome[..]);
    }

    #[test]
    fn cycles_follow_gaps_in_reading_direction() {
        let ops = vec![
            (Kind::SoftClip, 1),
            (Kind::Match, 2),
            (Kind::Insertion, 1),
            (Kind::Match, 1),
            (Kind::Deletion, 2),
            (Kind::Match, 1),
        ];
        let mut r = Read { ops, ..Default::default() };
        let mut out = Vec::new();
        let short = |x: &[Cycle]| x.iter().map(|c| (c.at, c.kind, c.clipped)).collect::<Vec<_>>();
        follow(&r, &mut out);
        assert_eq!(
            short(&out),
            [
                (0, Call::Right, true),
                (1, Call::Right, false),
                (2, Call::Right, false),
                (3, Call::Extra, false),
                (3, Call::Right, false),
                (6, Call::AfterGap, false)
            ]
        );
        r.reverse = true;
        follow(&r, &mut out);
        assert_eq!(
            short(&out),
            [
                (0, Call::Right, false),
                (3, Call::AfterGap, false),
                (4, Call::Extra, false),
                (4, Call::Right, false),
                (5, Call::Right, false),
                (6, Call::Right, true)
            ]
        );
    }

    #[test]
    fn adjusted_reads_hold_real_errors_at_each_quality() {
        // Two qualities of right and wrong bases, before and after a collapse. Nothing has collapsed in the real reads.
        let real = [900, 9000, 80, 20, 0, 0, 0, 0];
        // Molecules bring 14 of the 20 wrong bases of good quality, which no factor can change.
        let flaws = [1_000, 14_000, 0, 0];
        let (mut lift, mut tilt) = ([1.0; 2], vec![1.0; 8]);
        let write = |lift: &[f32; 2], tilt: &[f32]| -> Vec<u64> {
            (0..2)
                .flat_map(|part| {
                    let wrong = 0.004 * lift[part] / (0.996 + 0.004 * lift[part]);
                    [(1.0 - wrong, 0), (wrong, 1)].into_iter().flat_map(move |(share, w)| {
                        let t = &tilt[4 * part + 2 * w..][..2];
                        [t[0], t[1]].map(|x| (1e7 * share * x / (t[0] + t[1])) as u64)
                    })
                })
                .chain(flaws)
                .collect()
        };
        for _ in 0..12 {
            let written = write(&lift, &tilt);
            adjust(&mut lift, &mut tilt, &real, &written)
        }
        let written = write(&lift, &tilt);
        for (i, a) in real.iter().enumerate().take(4) {
            let b = written[i] + if i > 1 { flaws[i - 2] } else { 0 };
            assert!((*a as f64 * 1000.0 / b as f64 - 1.0).abs() < 0.01, "{a} {b}");
        }
        assert_eq!((lift[1], &tilt[4..]), (1.0, &[1.0; 4][..]));
    }

    #[test]
    fn collapsed_ends_resemble_the_reference() {
        let genome = b"ACGTACGTACGTNNNNNNACGTAC";
        let mut r = Read {
            start: 0,
            seq: b"ACGTTTCTACTTGGGGGGACGTAC".to_vec(),
            qual: vec![10; 24],
            ops: vec![(Kind::Match, 4), (Kind::SoftClip, 20)],
            ..Default::default()
        };
        assert_eq!(collapsed(&r, genome), 4); // 4 of 14 known bases are wrong
        r.qual = vec![30; 24];
        assert_eq!(collapsed(&r, genome), 24);
        (r.qual, r.seq) = (vec![10; 24], b"ACGTGTACGTACCCCCCCGTACGT".to_vec());
        assert_eq!(collapsed(&r, genome), 24);
    }

    #[test]
    fn rare_kinds_of_reads_borrow_from_common_ones() {
        let mut x = vec![0f32; REACH * 2 * LEVELS * CLEAN];
        let at = |reach: usize, mate: usize, level: usize| ((2 * reach + mate) * LEVELS + level) * CLEAN;
        // Whole reads of mate 1 have an error in every other case, at level 3 never. Short fragments have been seen once.
        (x[at(0, 0, 5)], x[at(0, 0, 5) + 1], x[at(0, 0, 3)]) = (30_000.0, 40_000.0, 10_000.0);
        (x[at(2, 0, 4)], x[at(3, 0, 4)]) = (1.0, 2_000_000.0);
        spread(&mut x);
        assert!(x.chunks(CLEAN).all(|row| (row.iter().sum::<f32>() - 1.0).abs() < 1e-5));
        let one = |reach, level| x[at(reach, 0, level) + 1];
        assert!((one(0, 5) - 4.0 / 7.0).abs() < 1e-3 && one(0, 3) < 1e-3 && (one(0, 9) - 0.5).abs() < 1e-3);
        assert!((one(2, 9) - 0.5 * 20.0 / 21.0).abs() < 1e-2 && one(3, 4) < 1e-4 && one(3, 9) < 1e-4);
    }

    #[test]
    fn variants_need_both_strands() {
        assert!(variant([10, 10], [5, 4]));
        assert!(!variant([10, 10], [9, 0])); // an error that recurs on one strand
        assert!(!variant([10, 0], [5, 0]));
        assert!(!variant([4, 4], [1, 1]));
    }

    #[test]
    fn run_rates_grow_with_length() {
        // As NovaSeq shows them: few events, but at a hundred times the rate in long runs.
        let chance = [0.0, 8e6, 4e6, 2e6, 9e5, 4e5, 1.2e5, 5e4, 2e4, 1e4, 7e3, 4e3, 3e3, 2e3, 1e3, 200.0];
        let events = [0.0, 25.0, 22.0, 15.0, 10.0, 2.0, 2.0, 1.0, 1.0, 1.0, 0.0, 0.0, 1.0, 2.0, 0.0, 0.0];
        let r = by_run(&events, &chance);
        let expected = |from: usize| (from..16).map(|i| r[i] as f64 * chance[i]).sum::<f64>();
        assert!((expected(1) - 82.0).abs() < 8.0 && (3.0..9.0).contains(&expected(7)), "{} {}", expected(1), expected(7));
        assert!(r[13] > 50.0 * r[1] && r.windows(2).skip(1).filter(|x| x[1] < 0.8 * x[0]).count() == 0);
        // Beyond what was seen nothing is made up, and lengths with many events keep their own rate.
        assert!(r[15] < 1.5 * r[14]);
        let r = by_run(&[0.0, 1000.0, 100_000.0, 0.0], &[0.0, 1e8, 1e8, 10.0]);
        assert!((r[2] / 1e-3 - 1.0).abs() < 0.03 && r[3] > 5e-4 && r[3] < 2e-3, "{r:?}");
        assert!(by_run(&[0.0; 4], &[0.0, 1e8, 1e8, 1e3]).iter().all(|x| *x == 0.0));
        assert!(by_run(&[0.0, 0.0, 3.0, 0.0], &[0.0, 0.0, 1e6, 0.0]).iter().all(|x| x.is_finite()));
    }

    #[test]
    fn gc_ignores_unknown_bases() {
        assert_eq!(gc_percent(b"GGAANN"), Some(50));
        assert_eq!(gc_percent(b"GNNN"), None);
    }
}
