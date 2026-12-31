use super::{
    cuts, extend, extra, flaws, span, suits, traps, trios, Call, Illumina, BEYOND, CLEAN, COURSE, FALLEN, FALLS, LEVELS, PAIR,
    ROOM, RUN,
};
use crate::engine::{self, compress, Block, Genome, Out, Totals};
use crate::fasta::{code, complement, gc_percent, runs, Contig};
use crate::memory;
use crate::net::{draw, wide, State, PAD, PARTS, WIDTH};
use crate::problem::Problem;
use crate::repeat;
use crate::rng::{Alias, Rng};
use crate::site::{self, Agreement, Factors};
use crate::uneven;
use crate::Result;
use rayon::prelude::*;
use std::io::Write;

/// Pairs written by one task. A pair has its own random numbers and does not depend on the others.
const BLOCK: u64 = 4096;
const BASES: [u8; 4] = *b"ACGT";

/// Sampling tables derived from a model.
struct Tables {
    insert: Vec<f64>,
    /// Mean chance of a flaw per base.
    flaw: f64,
    gc: Vec<f32>,
    /// Level of read one by fragment length group, then of read two given both.
    one: Alias,
    two: Alias,
    clean: Alias,
    fall: Alias,
    /// Where the pairs of the same two levels lie in `Illumina::pairs`.
    pairs: Vec<(u32, u32)>,
    ins_size: Alias,
    del_size: Alias,
    no_call: Vec<u32>,
    ins: Vec<u32>,
    del: Vec<u32>,
    site: Factors,
    traps: Option<traps::Traps>,
}

/// Where the pairs of any two levels lie. Two levels that no pair had together take the nearest ones that some had.
fn alike(pairs: &[u8]) -> Vec<(u32, u32)> {
    let mut out = vec![(0u32, 0u32); if pairs.is_empty() { 0 } else { LEVELS * LEVELS }];
    let mut had = Vec::new();
    for (i, x) in pairs.chunks(PAIR).enumerate() {
        let at = x[0] as usize * LEVELS + x[1] as usize;
        if out[at].1 == 0 {
            out[at].0 = i as u32;
            had.push(at)
        }
        out[at].1 = i as u32 + 1;
    }
    for at in 0..out.len() {
        // The level of the first read counts more, and between equals the lower one is taken.
        if out[at].1 == 0 {
            out[at] = out[*had
                .iter()
                .min_by_key(|&&x| (3 * (x / LEVELS).abs_diff(at / LEVELS) + (x % LEVELS).abs_diff(at % LEVELS), x))
                .unwrap()]
        }
    }
    out
}

impl Tables {
    fn new(m: &Illumina) -> Self {
        let mut insert = Vec::with_capacity(m.insert.len());
        m.insert.iter().for_each(|&x| insert.push(insert.last().unwrap_or(&0.0) + x as f64));
        let top = m.gc.iter().cloned().fold(0.0, f32::max);
        Tables {
            insert,
            flaw: m.flaws.iter().map(|&x| x as f64).sum::<f64>() / 4.0,
            gc: m.gc.iter().map(|x| x / top).collect(),
            one: Alias::new(&m.level.chunks(LEVELS).map(|x| x.iter().sum()).collect::<Vec<f32>>(), LEVELS),
            two: Alias::new(&m.level, LEVELS),
            clean: Alias::new(&m.clean, CLEAN),
            fall: Alias::new(&m.fall, FALLS + 1),
            pairs: alike(&m.pairs),
            ins_size: Alias::new(&m.ins_size, m.ins_size.len()),
            del_size: Alias::new(&m.del_size, m.del_size.len()),
            no_call: threshold(&m.no_call),
            ins: threshold(&m.ins),
            del: threshold(&m.del),
            site: Factors::new(&m.site),
            traps: traps::Traps::new(&m.traps),
        }
    }

    /// Levels of both reads of a molecule.
    fn levels(&self, size: usize, rng: &mut Rng) -> [usize; 2] {
        let one = self.one.sample(span(size), rng);
        [one, self.two.sample(span(size) * LEVELS + one, rng)]
    }

    /// A real pair with these levels, or one of others that suits the letters of the molecule better.
    fn pair<'a>(
        &self,
        m: &'a Illumina,
        mut levels: [usize; 2],
        molecule: &[u8],
        forward: bool,
        rng: &mut Rng,
    ) -> Option<&'a [u8]> {
        if self.pairs.is_empty() {
            return None;
        }
        let pull = suits::pull(&m.suits, &suits::letters(molecule, forward, m.lengths[0]));
        let (mut out, mut sum) = (None, 0.0);
        for i in 0..suits::TRIES {
            if i > 0 {
                levels = self.levels(molecule.len(), rng)
            }
            let (from, to) = self.pairs[levels[0] * LEVELS + levels[1]];
            let pair = &m.pairs[(from as usize + rng.below((to - from) as usize)) * PAIR..][..PAIR];
            let weight = suits::weight(&m.suits, &pull, pair);
            sum += weight;
            if out.is_none() || rng.unit() * sum < weight {
                out = Some(pair)
            }
        }
        out
    }

    /// Share of reads that meet a flaw of their molecule.
    fn flawed(&self, length: usize) -> f64 {
        1.0 - (-self.flaw * length as f64).exp()
    }

    /// Draws the length of a fragment.
    fn fragment(&self, rng: &mut Rng) -> usize {
        let x = rng.unit() * self.insert[self.insert.len() - 1];
        self.insert.partition_point(|&v| v <= x)
    }

    /// Draws a length of up to `most` bases, if fragments can be that short.
    fn shorter(&self, most: usize, rng: &mut Rng) -> Option<usize> {
        let all = *self.insert.get(most)?;
        let x = rng.unit() * all;
        (all > self.insert[0]).then(|| self.insert.partition_point(|&v| v <= x).max(1))
    }
}

fn threshold(p: &[f32]) -> Vec<u32> {
    p.iter().map(|&x| (x as f64 * u32::MAX as f64) as u32).collect()
}

pub struct Job<'a> {
    pub model: &'a Illumina,
    pub genome: &'a Genome<'a>,
    pub coverage: f64,
    /// Cycles per mate, at most as many as the model learned.
    pub length: usize,
    /// Ends of a fragment that are read: two for pairs, or only the first.
    pub ends: usize,
    pub seed: u64,
}

/// Genomic bases that a mate of `length` cycles shows on average, by the length of the stretch that fragments come from.
/// A shorter fragment leaves cycles to the adapter. The last entry holds for all longer stretches.
pub fn yields(insert: &[f32], length: usize) -> Vec<f64> {
    let (mut sum, mut all) = (0.0, 0.0);
    insert
        .iter()
        .enumerate()
        .map(|(i, &x)| {
            if i > 0 {
                sum += i.min(length) as f64 * x as f64;
                all += x as f64
            }
            // Where no fragment fits, the whole stretch is one.
            if all > 0.0 {
                sum / all
            } else {
                i.min(length) as f64
            }
        })
        .collect()
}

/// Fragments that give this depth, where each of their `ends` shows `bases` genomic bases on average.
fn fragments(size: f64, coverage: f64, ends: usize, bases: f64) -> u64 {
    (coverage * size / (ends as f64 * bases)).round().max(1.0) as u64
}

pub fn run(job: &Job, out: &mut [Out], progress: impl FnMut(f64)) -> Result<Totals> {
    let m = job.model;
    let tables = Tables::new(m);
    let total = fragments(job.genome.share, job.coverage, job.ends, *yields(&m.insert, job.length).last().unwrap());
    // Small jobs need small blocks, or threads run out of work before the end. The size must not depend on the number of
    // threads, as the compressed files would.
    let size = (total / 256).clamp(BLOCK / 16, BLOCK);
    // Reads with names, sequence and quality, as text and packed, in buffers that grow by doubling.
    let (threads, room) = memory::share(size as usize * job.ends * (2 * job.length + 80) * 3 + (1 << 20))?;
    engine::run(total.div_ceil(size), threads, room, out, progress, |b| {
        let first = b * size;
        block(job, &tables, first, size.min(total - first))
    })
}

fn block(job: &Job, t: &Tables, first: u64, n: u64) -> Block {
    let mut text = vec![Vec::new(); job.ends];
    let mut totals = Totals::default();
    let mut mates: Vec<Mate> = (0..WIDTH).map(|_| Mate::default()).collect();
    let (mut origins, mut wrong) = (Vec::new(), Vec::new());
    let ids: Vec<u64> = (first..first + n).collect();
    for ids in ids.chunks(WIDTH / job.ends) {
        origins.clear();
        for (&id, mates) in ids.iter().zip(mates.chunks_mut(job.ends)) {
            // A copy takes the molecule of the pair before it, with its faults, and is read anew.
            let mut first = id;
            while traps::copied(job.seed, first, job.model.copies) {
                first -= 1
            }
            let mut rng = Rng::new(job.seed, first);
            let (place, start, size) = fragment(job, t, &mut rng)?;
            let source = &place.contig.seq[start..start + size];
            // Either strand can carry read one.
            let forward = rng.next() >> 63 == 0;
            let mut levels = t.levels(size, &mut rng);
            let source = &flaws::molecule(source, &job.model.flaws, &mut rng, &mut wrong)[..];
            if first != id {
                rng = Rng::new(!job.seed, id);
                levels = t.levels(size, &mut rng);
            }
            let pair = t.pair(job.model, levels, source, forward, &mut rng);
            for (mate, x) in mates.iter_mut().enumerate() {
                let plus = forward == (mate == 0);
                x.begin(
                    job.model,
                    t,
                    job.length,
                    mate,
                    levels[mate],
                    pair,
                    source,
                    plus,
                    flaws::along(&wrong, size, plus),
                    Rng::new(rng.next(), mate as u64),
                );
                origins.push((id, first, place, start, size, plus));
            }
        }
        sequence(job.model, t, job.length, &mut mates[..job.ends * ids.len()]);
        for (i, (x, &(id, first, place, start, size, plus))) in mates.iter().zip(&origins).enumerate() {
            let used = x.at.min(x.real);
            let (a, b) = if plus { (start, start + used) } else { (start + size - used, start + size) };
            let o = &mut text[i % job.ends];
            write!(
                o,
                "@read_{} hap={} ref={}:{}-{} strand={}",
                id + 1,
                place.hap,
                place.contig.name,
                a + 1,
                b,
                if plus { '+' } else { '-' }
            )
            .unwrap();
            if first != id {
                write!(o, " copy=read_{}", first + 1).unwrap()
            }
            o.push(b'\n');
            for part in [&x.seq[..], b"\n+\n", &x.qual, b"\n"] {
                o.extend_from_slice(part)
            }
            totals.read(x.genomic, x.right, x.aligned);
        }
    }
    Ok((text.into_iter().map(compress).collect(), totals))
}

fn fragment<'a>(job: &Job<'a>, t: &Tables, rng: &mut Rng) -> std::result::Result<(&'a engine::Place<'a>, usize, usize), Problem> {
    for _ in 0..100_000 {
        let place = job.genome.pick(rng);
        let mut size = t.fragment(rng);
        if size == 0 {
            continue;
        }
        // A short stretch supplies the fragments that fit, or itself as a whole. Otherwise its share would go to longer ones.
        if size > place.len {
            size = t.shorter(place.len, rng).unwrap_or(place.len)
        }
        let start = place.anywhere(size, rng);
        // Cheaper than looking at the sequence, so it comes first.
        if rng.unit() >= uneven::keep(&job.model.uneven, place.key, start + size / 2) {
            continue;
        }
        let (whole, cuts) = (&place.contig.seq, &job.model.cuts);
        if !cuts.is_empty() && rng.unit() >= cuts::keep(cuts, whole, start, true) * cuts::keep(cuts, whole, start + size, false) {
            continue;
        }
        let seq = &whole[start..start + size];
        if rng.unit() < t.gc[gc_percent(seq).unwrap_or(50)] as f64 {
            return Ok((place, start, size));
        }
    }
    Err(Problem::new("Found no place for a fragment")
        .cause("the reference is too fragmented, or its GC content too far from that of the training data")
        .advice("Use another reference, or a model trained on a similar genome."))
}

/// One read while it is written.
struct Mate {
    rng: Rng,
    mate: usize,
    level: usize,
    course: [u8; COURSE],
    class: usize,
    /// Whether the class follows the errors.
    exact: bool,
    /// Where the template goes on beyond the adapter.
    dark: usize,
    /// Cycle after the last one that the class speaks of. Errors still to come are due before. Models made before 28
    /// December 2026 have none.
    end: usize,
    /// Row of `Illumina::own`, for reads with one or two errors of the machine.
    own: Option<usize>,
    /// Share of such errors that would come after `end`.
    beyond: f32,
    /// First cycle after a collapse.
    fall: usize,
    /// What the molecule offers, the length of the homopolymer at each place and the bases before the adapter.
    template: Vec<u8>,
    trio: Vec<u8>,
    /// Repeats around every base, where the network sees them.
    repeat: Vec<u8>,
    run: Vec<u8>,
    real: usize,
    seq: Vec<u8>,
    qual: Vec<u8>,
    /// Template bases used, the last two qualities, what happened to the last base and extra bases still to write.
    at: usize,
    last: [usize; 2],
    call: Call,
    inserted: usize,
    /// Matching bases, aligned columns and read bases that stand on a reference base.
    right: usize,
    aligned: usize,
    genomic: usize,
    /// Places of the template where the molecule differs from the reference, and what stands there.
    flaws: Vec<(usize, u8)>,
    /// Names of the places of the template, see `site::key`, and those that trap this read, with the wrong base.
    keys: Vec<Option<u64>>,
    caught: Vec<(usize, usize)>,
    /// Whether the last base was called in a trap.
    trapped: bool,
    /// Errors by place in the template and cycle, where wanted.
    drawn: Option<Vec<(u32, u32, u8)>>,
}

impl Default for Mate {
    fn default() -> Self {
        Mate {
            rng: Rng::new(0, 0),
            mate: 0,
            level: 0,
            course: [0; COURSE],
            class: 0,
            exact: false,
            dark: usize::MAX,
            end: usize::MAX,
            own: None,
            beyond: 0.0,
            fall: 0,
            template: Vec::new(),
            trio: Vec::new(),
            repeat: Vec::new(),
            run: Vec::new(),
            real: 0,
            seq: Vec::new(),
            qual: Vec::new(),
            at: 0,
            last: [0; 2],
            call: Call::Right,
            inserted: 0,
            right: 0,
            aligned: 0,
            genomic: 0,
            flaws: Vec::new(),
            keys: Vec::new(),
            caught: Vec::new(),
            trapped: false,
            drawn: None,
        }
    }
}

impl Mate {
    #[allow(clippy::too_many_arguments)]
    fn begin(
        &mut self,
        m: &Illumina,
        t: &Tables,
        length: usize,
        mate: usize,
        level: usize,
        pair: Option<&[u8]>,
        source: &[u8],
        plus: bool,
        flaws: Vec<(usize, u8)>,
        mut rng: Rng,
    ) {
        let k = m.alphabet.len();
        let (mut keys, mut caught) = (std::mem::take(&mut self.keys), std::mem::take(&mut self.caught));
        let (mut template, mut trio, mut repeat, mut run, mut seq, mut qual) = (
            std::mem::take(&mut self.template),
            std::mem::take(&mut self.trio),
            std::mem::take(&mut self.repeat),
            std::mem::take(&mut self.run),
            std::mem::take(&mut self.seq),
            std::mem::take(&mut self.qual),
        );
        template.clear();
        let real = source.len().min(length + ROOM);
        if plus {
            template.extend_from_slice(&source[..real])
        } else {
            template.extend(source.iter().rev().take(real).map(|&b| complement(b)))
        }
        let dark = if m.dark.is_empty() { usize::MAX } else { real + m.adapter[mate].len() };
        extend(&mut template, &m.adapter[mate], length);
        for i in dark.min(template.len())..template.len() {
            template[i] = BASES[draw(&m.dark[(mate * BEYOND + (i - dark).min(BEYOND - 1)) * 4..][..4], &mut rng)]
        }
        trios(&template, &mut trio);
        if m.repeats() {
            repeat::mark(&template, true, &mut repeat)
        }
        runs(&template, &mut run);
        seq.clear();
        qual.clear();
        let course: [u8; COURSE] = pair.map_or([0; COURSE], |x| x[2 + mate * COURSE..][..COURSE].try_into().unwrap());
        let level = pair.map_or(level, |x| x[mate] as usize);
        // A shorter read is the beginning of a longest one, which may collapse later and still lack an error. Models made before
        // 28 December 2026 take the lengths they learned for whole reads.
        let whole = if !m.repeats() && m.lengths.contains(&length) { length } else { m.lengths[0] };
        let row = if m.repeats() { super::reach(source.len(), whole) * 2 * LEVELS } else { 0 } + mate * LEVELS + level;
        let mut class = t.clean.sample(row, &mut rng);
        if !m.flaws.is_empty() {
            class = flaws::rest(
                class,
                flaws.iter().filter(|x| x.0 < length).count(),
                [m.clean[row * CLEAN], m.clean[row * CLEAN + 1]],
                t.flawed(length),
                &mut rng,
            )
        }
        keys.clear();
        keys.extend((0..real.min(length)).map(|i| site::key(&template, i, 1, false)));
        caught.clear();
        if let Some(traps) = &t.traps {
            // Numbers of its own, so that other reads stay as they are.
            let mut rng = Rng::new(!rng.clone().next(), 1);
            caught.extend(keys.iter().enumerate().filter_map(|(i, k)| {
                let right = code(template[i]);
                let (wrong, strength) = if right < 4 { traps.at((*k)?, right)? } else { return None };
                (rng.unit() < strength).then_some((i, wrong))
            }));
            // Those that hold no more than the faults of their molecule count as reads without errors by now, see `flaws::rest`.
            let (none, one, flawed) = (m.clean[row * CLEAN], m.clean[row * CLEAN + 1], t.flawed(length) as f32);
            class = traps::class(
                class,
                caught.len(),
                [none, (one - none * flawed / (1.0 - flawed)).max(0.0)],
                traps.catch(length),
                &mut rng,
            );
        }
        // Of the numbers that a class holds, one is drawn and then written exactly.
        let errors = match class {
            3 | 4 if m.repeats() => {
                let (from, to) = ((1 << (class - 2)) + 1, 1 << (class - 1));
                let n = from + draw(&m.numbers[from..=to], &mut rng) - flaws.len().min(2);
                class = super::counted(n);
                n
            }
            _ => {
                if class < 3 {
                    class
                } else {
                    usize::MAX
                }
            }
        };
        let part = if pair.is_some() { course[0] as usize } else { t.fall.sample(row, &mut rng) };
        let fall =
            if part < FALLS { ((part as f64 + rng.unit()) * whole as f64 / FALLS as f64) as usize } else { usize::MAX }.min(dark);
        let own = if m.own.is_empty() {
            None
        } else {
            super::group(errors).filter(|&g| g < m.groups()).map(|g| (m.groups() * mate + g) * m.lengths[0])
        };
        let end = if m.repeats() { whole.min(fall).min(source.len()) } else { usize::MAX };
        let beyond = if end < whole { own.map_or(0.0, |row| m.due[row + end]) } else { 0.0 };
        *self = Mate {
            rng,
            mate,
            level,
            course,
            class,
            exact: m.exact,
            dark,
            end,
            own,
            beyond,
            fall,
            template,
            trio,
            repeat,
            run,
            real,
            seq,
            qual,
            flaws,
            keys,
            caught,
            last: [k; 2],
            drawn: self.drawn.take(),
            ..Mate::default()
        };
    }

    /// Starts or passes an indel before this cycle. True after a deletion.
    fn indel(&mut self, t: &Tables) -> bool {
        if self.inserted > 0 || self.at >= self.real {
            return false;
        }
        let (r, event) = ((self.run[self.at] as usize).min(RUN - 1), (self.rng.next() >> 32) as u32);
        if event < t.ins[r] {
            self.inserted = t.ins_size.sample(0, &mut self.rng) + 1;
        } else if event > u32::MAX - t.del[r] {
            let n = (t.del_size.sample(0, &mut self.rng) + 1).min(self.real - self.at);
            self.at += n;
            self.aligned += n;
            return true;
        }
        false
    }

    /// Calls the base of this cycle.
    fn base(&mut self, gap: bool, odds: &[f32]) -> u8 {
        // Bases past the prepared template are dark cycles.
        let truth = *self.template.get(self.at).unwrap_or(&b'A');
        if self.inserted > 0 {
            self.inserted -= 1;
            self.aligned += 1;
            self.call = Call::Extra;
            // Inside a homopolymer the extra base repeats it.
            return if self.run[self.at.min(self.run.len() - 1)] >= 4 { truth } else { BASES[self.rng.below(4)] };
        }
        let base = BASES[draw(odds, &mut self.rng)];
        // The machine reads what the molecule holds. Whether that is right depends on the reference.
        let real = self.flaws.iter().find(|x| x.0 == self.at).map_or(truth, |x| x.1);
        if let Some(x) = &mut self.drawn {
            if self.at < self.real {
                x.push((self.at as u32, self.seq.len() as u32, site::errors([3, code(base) as u8, 0], code(real))))
            }
        }
        self.call = if base != truth {
            Call::Wrong
        } else if gap {
            Call::AfterGap
        } else {
            Call::Right
        };
        if self.exact && self.call == Call::Wrong {
            self.class = super::next(self.class)
        }
        if self.at < self.real {
            self.aligned += 1;
            self.genomic += 1;
            self.right += (base == real) as usize;
        }
        self.at += 1;
        base
    }
}

/// Writes `length` cycles of some reads side by side. The tables count cycles of the longest reads.
fn sequence(m: &Illumina, t: &Tables, length: usize, mates: &mut [Mate]) {
    let (k, repeats) = (m.alphabet.len(), m.repeats());
    let (mut state, mut odds, mut weights) = (State::default(), [[0f32; PAD]; WIDTH], vec![0f32; WIDTH * wide(k)]);
    let (mut rows, mut next, mut gaps) = (Vec::with_capacity(WIDTH), Vec::with_capacity(WIDTH), [false; WIDTH]);
    for cycle in 0..length {
        rows.clear();
        for (x, gap) in mates.iter_mut().zip(&mut gaps) {
            *gap = cycle > 0 && x.indel(t);
            rows.push(super::rows(
                &x.trio,
                x.at,
                cycle,
                x.mate,
                x.level,
                &x.course,
                if cycle < x.fall { x.class } else { FALLEN },
                x.last,
                x.call,
                m.lengths[0],
                k,
                repeats.then(|| x.repeat.get(x.at).copied().unwrap_or(repeat::NONE)),
            ));
        }
        m.net.tick(&rows, &mut state);
        m.net.errors(&rows, &state, &mut odds);
        next.clear();
        for (i, (x, gap)) in mates.iter_mut().zip(gaps).enumerate() {
            if x.inserted == 0 && x.at < x.real {
                // Few reads lose so many bases that they go beyond.
                let key = x.keys.get(x.at).copied().unwrap_or_else(|| site::key(&x.template, x.at, 1, false));
                t.site.apply(key, code(x.template[x.at]), &mut odds[i]);
            }
            let odds = &mut odds[i][PARTS[1]..PARTS[2]];
            let (truth, lift) = (
                code(*x.template.get(x.at).unwrap_or(&b'A')),
                m.lift[(cycle >= x.fall) as usize]
                    * x.own.map_or(1.0, |row| {
                        m.own[row + cycle]
                            * if x.beyond > 0.0 && cycle < x.end {
                                let due = m.due[row + cycle];
                                due / (due - x.beyond)
                            } else {
                                1.0
                            }
                    }),
            );
            for (b, w) in odds.iter_mut().enumerate() {
                if b != truth {
                    *w *= lift
                }
            }
            if cycle > 0 && cycle + 1 == m.lengths[0] && !m.last.is_empty() {
                let before = code(x.seq[cycle - 1]);
                for (b, w) in odds.iter_mut().enumerate() {
                    if b != truth {
                        *w *= m.last[2 * x.mate + (b != before) as usize]
                    }
                }
            }
            if repeats && cycle < x.fall && x.at < x.real {
                // Neither one error more than the read was to get, nor one less. Those that traps still hold for it are
                // among them.
                let ahead = x.caught.iter().filter(|c| c.0 >= x.at).count();
                match super::owed(x.class) {
                    Some(n) if n <= ahead => {
                        for (b, w) in odds.iter_mut().enumerate() {
                            if b != truth {
                                *w = 0.0
                            }
                        }
                    }
                    Some(n) if cycle + n >= x.end => odds[truth] = 0.0,
                    _ => (),
                }
            }
            let trap = x.caught.iter().find(|c| x.inserted == 0 && c.0 == x.at);
            x.trapped = trap.is_some();
            if let Some(&(_, wrong)) = trap {
                for (b, w) in odds.iter_mut().enumerate() {
                    *w = (b == wrong) as u8 as f32
                }
            }
            if x.at >= x.dark {
                for (b, w) in odds.iter_mut().enumerate() {
                    *w = (b == truth) as u8 as f32
                }
            }
            let base = x.base(gap, odds);
            x.seq.push(base);
            next.push((i, extra(x.call, code(base))));
        }
        m.net.quality(&next, &state, &mut weights);
        for (x, weights) in mates.iter_mut().zip(weights.chunks_exact_mut(wide(k))) {
            if x.call != Call::Extra {
                let row = slot(cycle >= x.fall, x.call == Call::Wrong) * k;
                weights.iter_mut().zip(&m.tilt[row..row + k]).for_each(|(w, f)| *w *= f);
            }
            if let Some(traps) = t.traps.as_ref().filter(|_| x.trapped) {
                weights[..k].copy_from_slice(&traps.quality)
            }
            let q = draw(&weights[..k], &mut x.rng);
            x.last = [q, x.last[0]];
            x.qual.push(m.alphabet[q] + 33);
            if t.no_call[q] > 0 && (x.rng.next() as u32) < t.no_call[q] {
                x.seq[cycle] = b'N'
            }
        }
    }
}

/// Rows of `Illumina::tilt`.
pub const SLOTS: usize = 4;
pub fn slot(fallen: bool, wrong: bool) -> usize {
    2 * fallen as usize + wrong as usize
}
/// Rows of the counts of `agreement`.
pub const COUNTS: usize = SLOTS + 2;

/// Places read `WIDTH` times each to see how often reads agree.
pub const AGREE: usize = 16_000;

/// What the last cycle shows, [mate][the right base, the base before again, another one].
pub type Ends = [[u64; 3]; 2];
pub fn ending(base: usize, before: usize, due: usize) -> usize {
    if base == due {
        0
    } else if base == before {
        1
    } else {
        2
    }
}

/// What a model writes. Bases like `Illumina::tilt`, and in two more rows, before and after the fall, those that show a
/// flaw of the molecule. Errors of the machine like `Illumina::own`, and last cycles.
pub struct Written {
    pub bases: Vec<u64>,
    pub few: Vec<f64>,
    pub ends: Ends,
}

/// How often readings of one place agree on an error, from many places of the reference. Reads start at different bases,
/// as errors gather at late cycles. The agreement is left out unless `wanted`, as sorting all readings takes time and memory.
pub fn agreement(m: &Illumina, reference: &[Contig], seed: u64, wanted: bool) -> (Option<Agreement>, Written) {
    let (t, length) = (Tables::new(m), m.lengths[0]);
    let total: usize = reference.iter().map(|c| c.seq.len()).sum();
    let k = m.alphabet.len();
    let values: [usize; 256] = std::array::from_fn(|x| m.alphabet.iter().position(|q| *q as usize + 33 == x).unwrap_or(0));
    let parts = (0..AGREE).into_par_iter().map(|i| {
        let (mut rng, mut mates, mut starts, mut wrong) = (Rng::new(seed, i as u64), Vec::new(), Vec::new(), Vec::new());
        let mut x = rng.below(total);
        let seq = &reference
            .iter()
            .find(|c| {
                let n = c.seq.len();
                if x < n {
                    true
                } else {
                    x -= n;
                    false
                }
            })
            .unwrap()
            .seq;
        let (mate, plus) = (rng.below(2), rng.below(2) == 0);
        for _ in 0..WIDTH {
            // The first base read, then the fragment that reaches from it in reading direction.
            let (first, size) = (x + rng.below(length), t.fragment(&mut rng));
            let from = if plus { Some(first) } else { (first + 1).checked_sub(size) };
            let Some(source) = from.and_then(|a| seq.get(a..a + size)).filter(|s| !s.contains(&b'N')) else { continue };
            let levels = t.levels(size, &mut rng);
            let pair = t.pair(m, levels, source, plus == (mate == 0), &mut rng);
            let mut read = Mate { drawn: Some(Vec::new()), ..Mate::default() };
            let source = &flaws::molecule(source, &m.flaws, &mut rng, &mut wrong)[..];
            read.begin(
                m,
                &t,
                length,
                mate,
                levels[mate],
                pair,
                source,
                plus,
                flaws::along(&wrong, size, plus),
                Rng::new(rng.next(), 0),
            );
            mates.push(read);
            starts.push(first - x);
        }
        sequence(m, &t, length, &mut mates);
        // Reverse reads run towards lower places.
        let reach = length + ROOM;
        let from = i as u32 * 4 * reach as u32;
        let (mut readings, mut seen) =
            (Vec::new(), Written { bases: vec![0; COUNTS * k], few: vec![0.0; m.own.len()], ends: Ends::default() });
        for (read, first) in mates.iter().zip(starts) {
            for &(at, cycle, errors) in read.drawn.as_ref().unwrap() {
                let t = cycle as usize;
                let (fallen, flawed) = (t >= read.fall, read.flaws.iter().any(|x| x.0 == at as usize));
                let row = if flawed { SLOTS + fallen as usize } else { slot(fallen, errors > 0) };
                seen.bases[row * k + values[read.qual[t] as usize]] += 1;
                if let (Some(row), true) = (read.own, errors > 0 && !fallen && read.real >= length) {
                    seen.few[row + t] += 1.0
                }
                let [base, before] = [t, t.max(1) - 1].map(|t| code(read.seq[t]));
                if t + 1 == length && !flawed && base < 4 {
                    seen.ends[read.mate][ending(base, before, code(read.template[at as usize]))] += 1
                }
                let place = if plus { reach + first + at as usize } else { reach + first - at as usize };
                if wanted {
                    readings.push((from + place as u32, errors))
                }
            }
        }
        (readings, seen)
    });
    let none = || (Vec::new(), Written { bases: vec![0; COUNTS * k], few: vec![0.0; m.own.len()], ends: Ends::default() });
    let (readings, seen) = parts.reduce(none, |mut a, b| {
        a.0.extend(b.0);
        a.1.bases.iter_mut().zip(b.1.bases).for_each(|(a, b)| *a += b);
        a.1.few.iter_mut().zip(b.1.few).for_each(|(a, b)| *a += b);
        a.1.ends.iter_mut().flatten().zip(b.1.ends.into_iter().flatten()).for_each(|(a, b)| *a += b);
        a
    });
    (wanted.then(|| Agreement::of(readings)), seen)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn levels_that_never_met_take_the_nearest_pair() {
        assert!(alike(&[]).is_empty());
        // Three pairs of levels 2 and 5, one of 2 and 9, and one of 7 and 5.
        let pairs: Vec<u8> = [[2, 5], [2, 5], [2, 5], [2, 9], [7, 5]]
            .iter()
            .flat_map(|x| {
                let mut p = [0; PAIR];
                p[..2].copy_from_slice(x);
                p
            })
            .collect();
        let at = alike(&pairs);
        let find = |a: usize, b: usize| at[a * LEVELS + b];
        assert_eq!([find(2, 5), find(2, 9), find(7, 5)], [(0, 3), (3, 4), (4, 5)]);
        // The first read decides more than the second, and halfway the lower level is taken.
        assert_eq!(
            [find(3, 8), find(6, 9), find(2, 7), find(0, 0), find(LEVELS - 1, LEVELS - 1)],
            [(3, 4), (4, 5), (0, 3), (0, 3), (4, 5)]
        );
        assert!(at.iter().all(|(a, b)| a < b));
    }

    #[test]
    fn short_fragments_yield_fewer_genomic_bases() {
        // Fragments of 50 and 150 bases in equal number. Length zero cannot occur.
        let mut insert = vec![0.0; 151];
        (insert[0], insert[50], insert[150]) = (5.0, 1.0, 1.0);
        assert_eq!([100, 40, 200].map(|n| *yields(&insert, n).last().unwrap()), [75.0, 40.0, 100.0]);
        // A stretch of 60 bases gives only the shorter ones, one of 30 bases itself.
        assert_eq!([30, 60, 149].map(|n| yields(&insert, 100)[n]), [30.0, 50.0, 50.0]);
    }
}
