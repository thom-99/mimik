mod cuts;
pub mod flaws;
pub mod simulate;
mod suits;
pub mod train;
pub mod traps;

use crate::fasta::code;
use crate::model::{alphabet, chances, drawable};
use crate::net::{Net, EXTRA, NONE, ROWS};
use crate::repeat::KINDS;
use crate::site::SPREADS;
use serde::{Deserialize, Serialize};

/// Numbers the network remembers. Twice as many did not help.
pub const MEMORY: usize = 32;
/// Reads fall into levels of mean quality, see `split`.
pub const LEVELS: usize = 32;
/// Reads differ in their number of errors far more than their qualities tell. Classes hold 0, 1, 2, 3 to 4, 5 to 8, 9 to
/// 16 and so on, the last one more than 128 errors.
pub const CLEAN: usize = 10;
pub fn clean(errors: usize) -> usize {
    if errors < 3 {
        errors
    } else {
        ((errors - 1).ilog2() as usize + 2).min(CLEAN - 1)
    }
}

/// Reads with few errors get exactly as many. For one or two the classes mean that all their errors are still to come, and three
/// states tell what was written: the only error, the first of two, both.
pub const STATES: usize = 3;
const DONE: [usize; STATES] = [FALLEN + 1, FALLEN + 2, FALLEN + 3];
/// Models made since 28 December 2026 count up to so many. States for three errors and more tell how many of them are
/// still to come. Reads with even more keep one class, as they would run out of cycles before the last one was written.
pub const COUNTED: usize = 8;
const LEFT: usize = FALLEN + 1 + STATES;
/// Reads whose errors are counted by their number: one, two, three to four, five to eight.
pub const GROUPS: usize = 4;
pub fn group(errors: usize) -> Option<usize> {
    (1..=COUNTED).contains(&errors).then(|| clean(errors) - 1)
}

/// Reads by how much of them their fragment fills: all, or up to one, two, three and four quarters. What follows is adapter, and
/// the few bases before it are read much better than those of whole reads.
pub const REACH: usize = 5;
pub fn reach(fragment: usize, cycles: usize) -> usize {
    if fragment >= cycles {
        0
    } else {
        1 + 4 * fragment / cycles
    }
}

/// Class of a read before its first cycle, if its errors are counted one by one.
pub fn counted(errors: usize) -> usize {
    if (3..=COUNTED).contains(&errors) {
        LEFT + errors
    } else {
        clean(errors)
    }
}

/// Class of a read after one more error.
pub fn next(class: usize) -> usize {
    match class {
        1 => DONE[0],
        2 => DONE[1],
        x if x == DONE[1] => DONE[2],
        x if x > LEFT => x - 1,
        x => x,
    }
}

/// Errors still to come in a read of this class, where they are counted.
pub fn owed(class: usize) -> Option<usize> {
    match class {
        0..=2 => Some(class),
        x if x == DONE[0] || x == DONE[2] => Some(0),
        x if x == DONE[1] => Some(1),
        x => x.checked_sub(LEFT),
    }
}

/// Class at each cycle of a read. `wrong` lists the cycles with an error, in order.
pub fn course(wrong: &[usize], cycles: usize) -> Vec<usize> {
    let (mut class, mut left) = (counted(wrong.len()), wrong.iter().peekable());
    (0..cycles)
        .map(|t| {
            while left.next_if(|&&w| w < t).is_some() {
                class = next(class)
            }
            class
        })
        .collect()
}

/// Fragment length groups of 100 bases. Long fragments sequence worse.
pub const SPANS: usize = 16;
/// Some reads collapse at one cycle and stay poor to their end. Rows of that part carry this class instead.
pub const FALLEN: usize = CLEAN + 1;
/// Where that happens, in equal parts of the read. The last entry means nowhere.
pub const FALLS: usize = 32;
/// Letters beyond an adapter are told apart up to this distance.
pub const BEYOND: usize = 32;
/// Homopolymer lengths are pooled from here on.
pub const RUN: usize = 16;
/// Longest reads.
pub const CYCLES: usize = 1000;

/// Paired Illumina model. Flat tables are indexed left to right as documented.
#[derive(Serialize, Deserialize)]
pub struct Illumina {
    pub reads: u64,
    pub mean_identity: f64,
    /// Bases each mate reads when the fragment ends before the read does.
    pub adapter: [Vec<u8>; 2],
    /// Supported cycles per mate, native length first.
    pub lengths: Vec<usize>,
    /// Weight by fragment length in bases, including fragments shorter than a read.
    pub insert: Vec<f32>,
    /// Relative recovery by fragment GC percent.
    pub gc: Vec<f32>,
    /// Spread of coverage and of errors from place to place, see `uneven` and `site`.
    pub uneven: [f32; 3],
    pub site: [f32; SPREADS],
    /// Factors for the odds of a wrong base, [collapsed], and for the qualities, [collapsed][wrong][quality]. With them written
    /// reads hold as many errors at each quality as real ones, whatever the network missed.
    pub lift: [f32; 2],
    pub tilt: Vec<f32>,
    /// Joint weight of both mates' quality level, [fragment length group][level 1][level 2].
    pub level: Vec<f32>,
    /// Class of a read by its number of errors, [reach][mate][level][class]. Models made before 28 December 2026 have
    /// one for all.
    pub clean: Vec<f32>,
    /// Where a read collapses, [mate][level][part of the read].
    pub fall: Vec<f32>,
    pub alphabet: Vec<u8>,
    /// Writes called bases and qualities, one tick per cycle.
    pub net: Net<MEMORY>,
    /// Probability of N by quality.
    pub no_call: Vec<f32>,
    /// Events per template base by homopolymer length.
    pub ins: Vec<f32>,
    pub del: Vec<f32>,
    /// Weight by event size, starting at one.
    pub ins_size: Vec<f32>,
    pub del_size: Vec<f32>,
    /// Chance that a base of the molecule itself is another one, [base][other]. Empty where nothing could be learned, and in
    /// models made before 27 December 2026.
    #[serde(default)]
    pub flaws: Vec<f32>,
    /// Whether reads with one or two errors get exactly as many, see `STATES`. In models made before 27 December 2026
    /// they often get one more or less.
    #[serde(default)]
    pub exact: bool,
    /// Factors for the odds of a wrong base in reads with one and two errors, [mate][one, two][cycle], see `flaws::own`.
    #[serde(default)]
    pub own: Vec<f32>,
    /// Some real pairs in the order of their levels, `PAIR` numbers each.
    #[serde(default)]
    pub pairs: Vec<u8>,
    /// Share of the errors that `own` speaks of which come at this cycle or later. Shorter fragments get theirs sooner.
    #[serde(default)]
    pub due: Vec<f32>,
    /// How many reads have 0, 1, 2 ... errors, up to `COUNTED`.
    #[serde(default)]
    pub numbers: Vec<f32>,
    /// Beyond an adapter the machine has nothing to read, and writes any letters, [mate][distance from the
    /// adapter][letter]. Empty where no read went that far.
    #[serde(default)]
    pub dark: Vec<f32>,
    /// Which pairs suit the letters of a molecule, see `suits`.
    #[serde(default)]
    pub suits: Vec<f32>,
    /// Letters around the ends of molecules, see `cuts`.
    #[serde(default)]
    pub cuts: Vec<f32>,
    /// Factors for the odds of a wrong base in the last cycle, [mate][the base before again, another one].
    #[serde(default)]
    pub last: Vec<f32>,
    /// Share of pairs that are copies of another molecule, and places that catch many reads, see `traps`. Empty in
    /// models made before 31 December 2026.
    #[serde(default)]
    pub copies: f32,
    #[serde(default)]
    pub traps: Vec<f32>,
}

pub fn span(fragment: usize) -> usize {
    (fragment / 100).min(SPANS - 1)
}

/// TruSeq adapters, for data with too few short fragments to learn from. The last base repeats.
pub const ADAPTER: [&[u8]; 2] = [b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCA", b"AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTA"];

/// What happened to a base before its quality is drawn.
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Call {
    Right,
    Wrong,
    Extra,
    AfterGap,
}

/// Quality table: the event, then the called base.
pub const EXTRAS: usize = 4 + 4;
pub fn extra(call: Call, base: usize) -> [u16; EXTRA] {
    [call as u16, 4 + base as u16, NONE, NONE, NONE]
}

const CYCLE: usize = 5 * 64;
/// Rows for the last cycle, by mate and the three bases around the one that is due. No later cycle helps the machine to correct
/// it, so it often shows the base before.
pub const LAST: usize = 2 * 64;
/// Many reads begin well and end badly, and both reads of a pair are good and poor at the same cycles, as they come
/// from one spot. So a model keeps the rough course of some real pairs, a grade of quality for each of these parts of a
/// read, and written pairs follow them.
pub const SEGMENTS: usize = 8;
pub const GRADES: usize = 16;
/// What is kept of a pair: the levels of both reads, then for each the part of the read where it collapses and the grades.
pub const PAIR: usize = 2 + 2 * COURSE;
pub const COURSE: usize = 1 + SEGMENTS;
/// Rows that models have since 28 December 2026.
pub const MORE: usize = COUNTED + 1 + KINDS + LAST + 4 * SEGMENTS * GRADES;
/// The row of a tick that tells the class of the read.
const CLASS: usize = 9;

/// Size of the tick table for this many cycles and quality values.
pub fn entries(cycles: usize, values: usize) -> usize {
    CYCLE + 2 * cycles + 5 * (values + 1) + 2 * LEVELS + CLEAN + 2
}

/// The network of a model for reads of another length. Models made before 28 December 2026 lack some rows.
pub fn adapted(m: &Illumina, cycles: usize) -> Net<MEMORY> {
    m.net.with_rows(entries(cycles, m.alphabet.len()) + STATES + MORE, EXTRAS, |i| same_row(i, cycles, m.lengths[0]))
}

/// The row for reads of `had` cycles that means the same as row `i` for reads of `cycles`. Every cycle keeps its row,
/// and the last one that of the last.
fn same_row(i: usize, cycles: usize, had: usize) -> usize {
    if i < CYCLE {
        return i;
    }
    if i >= CYCLE + 2 * cycles {
        return i - 2 * cycles + 2 * had;
    }
    let (mate, cycle) = ((i - CYCLE) / cycles, (i - CYCLE) % cycles);
    CYCLE + mate * had + if cycle + 1 == cycles { had - 1 } else { cycle.min(had - 1) }
}

/// Every three neighbouring bases of a template as one number, starting `BEFORE` bases ahead of it. Unknown ones count as A.
pub fn trios(template: &[u8], out: &mut Vec<u8>) {
    out.clear();
    let mut x = 0;
    let bases = template.iter().map(|&b| code(b) as u8 % 4).chain([0; 2]);
    out.resize(BEFORE - 2, 0);
    out.extend(bases.map(|b| {
        x = (x * 4 + b) % 64;
        x
    }));
}
const BEFORE: usize = 8;

/// Table rows of one cycle. `trio` comes from `trios` of what the molecule offers from the first cycle on and `at` is
/// the base that is due. `class` is `CLEAN` where the errors of a read are not known and `FALLEN` once it has
/// collapsed. `last` gives the two previous qualities with `values` for none, `call` what happened in the cycle before.
#[allow(clippy::too_many_arguments)]
pub fn rows(
    trio: &[u8],
    at: usize,
    cycle: usize,
    mate: usize,
    level: usize,
    course: &[u8],
    class: usize,
    last: [usize; 2],
    call: Call,
    cycles: usize,
    values: usize,
    repeat: Option<u8>,
) -> [u16; ROWS] {
    let three = |j: usize| trio.get(at + j).map_or(0, |&x| x as usize);
    let quality = CYCLE + 2 * cycles;
    // The grade of this part of the read and of the next one.
    let segment = cycle * SEGMENTS / cycles;
    let repeats = entries(cycles, values) + STATES + COUNTED + 1;
    let graded = repeats + KINDS + LAST + (mate * SEGMENTS + segment) * GRADES;
    [
        three(BEFORE - 2),
        64 + three(BEFORE - 5),
        128 + three(0),
        192 + three(BEFORE + 1),
        256 + three(BEFORE - 1),
        CYCLE + mate * cycles + cycle,
        quality + call as usize * (values + 1) + last[0],
        quality + 4 * (values + 1) + last[1],
        quality + 5 * (values + 1) + mate * LEVELS + level,
        quality + 5 * (values + 1) + 2 * LEVELS + class,
        // Models made before 28 December 2026 see no repeats.
        repeat.map_or(NONE as usize, |x| repeats + x as usize),
        // Rows that are missing have to come last.
        if repeat.is_some() { graded + course[1 + segment] as usize } else { NONE as usize },
        if repeat.is_some() {
            graded + 2 * SEGMENTS * GRADES + course[(2 + segment).min(SEGMENTS)] as usize
        } else {
            NONE as usize
        },
        if repeat.is_some() && cycle + 1 == cycles { repeats + KINDS + mate * 64 + three(BEFORE - 1) } else { NONE as usize },
    ]
    .map(|x| x as u16)
}

/// Extends a template by the adapter and whatever the instrument reports after it.
pub fn extend(template: &mut Vec<u8>, adapter: &[u8], cycles: usize) {
    template.extend_from_slice(adapter);
    if template.len() < cycles + ROOM {
        template.resize(cycles + ROOM, adapter[adapter.len() - 1])
    }
}
/// Template kept beyond the last cycle for deletions and for the bases ahead.
pub const ROOM: usize = 60;

impl Illumina {
    /// Whether the network has the rows of `MORE`.
    pub fn repeats(&self) -> bool {
        self.exact && self.lengths.first().is_some_and(|&l| self.net.entries > entries(l, self.alphabet.len()) + STATES)
    }

    /// How many of `GROUPS` the model tells apart.
    pub fn groups(&self) -> usize {
        if self.repeats() {
            GROUPS
        } else {
            2
        }
    }

    pub fn check(&self) -> std::result::Result<(), &'static str> {
        let k = self.alphabet.len();
        if !alphabet(&self.alphabet) {
            return Err("base qualities are invalid");
        }
        if !self.lengths.first().is_some_and(|&l| l <= CYCLES)
            || self.lengths.contains(&0)
            || self.lengths.windows(2).any(|x| x[0] <= x[1])
        {
            return Err("read lengths are invalid");
        }
        let sizes = [
            (self.gc.len(), 101),
            (self.level.len(), SPANS * LEVELS * LEVELS),
            (
                self.net.entries,
                entries(self.lengths[0], k)
                    + if self.repeats() {
                        STATES + MORE
                    } else if self.exact {
                        STATES
                    } else {
                        0
                    },
            ),
            (self.net.extras, EXTRAS),
            (self.net.values, k),
            (self.clean.len(), if self.repeats() { REACH } else { 1 } * 2 * LEVELS * CLEAN),
            (self.fall.len(), 2 * LEVELS * (FALLS + 1)),
            (self.no_call.len(), k),
            (self.ins.len(), RUN),
            (self.del.len(), RUN),
        ];
        if self.adapter.iter().any(|a| a.is_empty() || a.iter().any(|b| !b"ACGT".contains(b))) {
            return Err("adapters are invalid");
        }
        if sizes.iter().any(|(a, b)| a != b) || !self.net.check() {
            return Err("tables are incomplete");
        }
        if ![&self.no_call, &self.ins, &self.del].iter().all(|t| chances(t))
            || self.ins.iter().zip(&self.del).any(|(a, b)| a + b > 1.0)
        {
            return Err("chances are invalid");
        }
        if !(self.own.is_empty() || self.own.len() == 2 * self.groups() * self.lengths[0])
            || self.own.iter().any(|x| !x.is_finite() || *x < 0.0)
        {
            return Err("places of errors are invalid");
        }
        if !(self.last.is_empty() || self.last.len() == 4) || self.last.iter().any(|x| !x.is_finite() || *x <= 0.0) {
            return Err("the last cycle is invalid");
        }
        let sound = |x: &[f32]| {
            x.len() == traps::TABLE + k
                && x.iter().all(|x| (0.0..=1e6).contains(x))
                && x[..16].chunks(4).all(|x| x.iter().sum::<f32>() <= 0.1)
                && [&x[16..traps::TABLE], &x[traps::TABLE..]].iter().all(|x| x.iter().sum::<f32>() > 0.0)
        };
        if !(0.0..=0.9).contains(&self.copies) || !(self.traps.is_empty() || sound(&self.traps)) {
            return Err("copies or traps are invalid");
        }
        let sound = |x: &[u8]| {
            x[..2].iter().all(|&l| (l as usize) < LEVELS)
                && x[2..].chunks(COURSE).all(|x| x[0] as usize <= FALLS && x[1..].iter().all(|&g| (g as usize) < GRADES))
        };
        if self.pairs.is_empty() == self.repeats()
            || !self.pairs.len().is_multiple_of(PAIR)
            || !self.pairs.chunks(PAIR).all(sound)
            || !self.pairs.chunks(PAIR).is_sorted_by_key(|x| (x[0], x[1]))
        {
            return Err("courses of pairs are invalid");
        }
        if self.due.len() != if self.repeats() { self.own.len() } else { 0 }
            || self.due.iter().any(|x| !(x.is_finite() && *x > 0.0))
        {
            return Err("places of errors are invalid");
        }
        if self.numbers.len() != if self.repeats() { COUNTED + 1 } else { 0 }
            || self.numbers.iter().any(|x| !x.is_finite() || *x <= 0.0)
        {
            return Err("numbers of errors are invalid");
        }
        if !(self.dark.is_empty() || self.repeats() && self.dark.len() == 8 * BEYOND && drawable(&self.dark, 4)) {
            return Err("letters beyond adapters are invalid");
        }
        if self.suits.len() != if self.repeats() { suits::SIZE } else { 0 } || !suits::check(&self.suits) {
            return Err("what suits the letters is invalid");
        }
        if self.cuts.len() != if self.repeats() { 4 * cuts::AROUND } else { 0 } || !cuts::check(&self.cuts) {
            return Err("letters around cuts are invalid");
        }
        if !flaws::check(&self.flaws) {
            return Err("flaws of molecules are invalid");
        }
        if self.uneven.iter().chain(&self.site).any(|x| !(0.0..=2.0).contains(x)) {
            return Err("unevenness is invalid");
        }
        if self.tilt.len() != simulate::SLOTS * self.alphabet.len()
            || self.lift.iter().chain(&self.tilt).any(|x| !x.is_finite() || *x <= 0.0)
        {
            return Err("calibration is invalid");
        }
        let whole = |t: &[f32]| !t.is_empty() && drawable(t, t.len());
        if self.insert.len() < 2
            || ![&self.insert[1..], &self.gc, &self.ins_size, &self.del_size].iter().all(|t| whole(t))
            || self.ins_size.len().max(self.del_size.len()) > 256
            || !drawable(&self.level, LEVELS * LEVELS)
            || !drawable(&self.clean, CLEAN)
            || !drawable(&self.fall, FALLS + 1)
        {
            return Err("a distribution is empty or invalid");
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_class_tells_which_errors_were_written() {
        assert_eq!(course(&[1, 3], 6), [2, 2, DONE[1], DONE[1], DONE[2], DONE[2]]);
        assert_eq!(course(&[0], 3), [1, DONE[0], DONE[0]]);
        assert_eq!(course(&[], 3), [0; 3]);
        assert_eq!(course(&[0, 2, 5], 7), [3, 2, 2, 1, 1, 1, 0].map(|left| LEFT + left));
        assert_eq!(course(&[0, 1, 2, 3, 4, 5, 6, 7, 8], 9), [clean(9); 9]);
        assert_eq!([0, 1, 2, 3, 4, 5, 8, 9].map(group), [None, Some(0), Some(1), Some(2), Some(2), Some(3), Some(3), None]);
        // At every cycle the class tells how many errors are still to come, unless there are too many to count.
        for wrong in [&[][..], &[2], &[5], &[1, 4], &[3, 5], &[4, 5], &[1, 2, 5], &[0, 1, 2]] {
            let left: Vec<_> = (0..6).map(|t| Some(wrong.iter().filter(|&&w| w >= t).count())).collect();
            assert_eq!(course(wrong, 6).into_iter().map(owed).collect::<Vec<_>>(), left, "{wrong:?}");
        }
        assert_eq!([3, clean(9), CLEAN - 1, CLEAN, FALLEN].map(owed), [None; 5]);
        // No state of a read with few errors looks like that of another one, and each has a row of its own.
        assert_eq!(
            rows(&[0; 40], 0, 0, 0, 0, &[0; COURSE], DONE[2], [0; 2], Call::Right, 10, 4, None)[CLASS] as usize,
            entries(10, 4) + STATES - 1
        );
    }

    #[test]
    fn reads_are_grouped_by_how_far_their_fragment_reaches() {
        assert_eq!([900, 300, 299, 225, 224, 150, 75, 74, 1].map(|n| reach(n, 300)), [0, 0, 4, 4, 3, 3, 2, 1, 1]);
        assert!((1..70).all(|n| reach(n, 60) < REACH));
    }

    #[test]
    fn rows_mean_the_same_at_another_read_length() {
        for (cycles, had) in [(20, 30), (30, 20), (25, 25)] {
            let row = |mate: usize, cycle: usize, cycles: usize| {
                rows(&[0; 80], 0, cycle, mate, 3, &[0; COURSE], 1, [2, 1], Call::Right, cycles, 4, None)
            };
            for (mate, cycle, there) in
                [(0, 0, 0), (1, 0, 0), (0, 7, 7), (1, 18, 18), (0, cycles - 1, had - 1), (1, cycles - 1, had - 1)]
            {
                let same: Vec<u16> =
                    row(mate, cycle, cycles)[..=CLASS].iter().map(|&i| same_row(i as usize, cycles, had) as u16).collect();
                assert_eq!(same, row(mate, there, had)[..=CLASS], "{cycles} {had} {mate} {cycle}");
            }
            assert_eq!(same_row(entries(cycles, 4) + STATES + MORE - 1, cycles, had), entries(had, 4) + STATES + MORE - 1);
        }
        // A cycle that the other model never saw is like its last one.
        assert_eq!(same_row(CYCLE + 25, 30, 20), CYCLE + 19);
    }

    #[test]
    fn rows_stay_inside_their_tables() {
        let mut t = b"TTTT".to_vec();
        extend(&mut t, ADAPTER[1], 20);
        assert_eq!((&t[4..8], t[t.len() - 1], t.len()), (&b"AGAT"[..], b'A', 20 + ROOM));
        let mut trio = Vec::new();
        trios(b"ACGT", &mut trio);
        assert_eq!(trio, [0, 0, 0, 0, 0, 0, 0, 1, 6, 27, 44, 48]); // ..., AAA, AAC, ACG, CGT, GTA, TAA
        trios(&t, &mut trio);
        let t = trio.clone();
        assert_eq!(
            rows(&t, 0, 0, 0, 0, &[0; COURSE], 0, [5, 5], Call::Right, 20, 5, None),
            [3, 64, 128, 192 + 63, 256 + 15, 320, 365, 389, 390, 454, NONE, NONE, NONE, NONE]
        );
        assert_eq!(
            rows(&t, 0, 0, 0, 0, &[0; COURSE], 0, [5, 5], Call::Right, 20, 5, Some(3))[CLASS + 1..],
            [3, KINDS + LAST, KINDS + LAST + 2 * SEGMENTS * GRADES]
                .map(|x| (entries(20, 5) + STATES + COUNTED + 1 + x) as u16)
                .into_iter()
                .chain([NONE])
                .collect::<Vec<_>>()
        );
        assert_eq!(
            rows(&t, 0, 99, 1, LEVELS - 1, &[GRADES as u8 - 1; COURSE], 0, [5, 5], Call::Right, 100, 5, Some(3))[CLASS + 3]
                as usize,
            entries(100, 5) + STATES + MORE - 1
        );
        // The last cycle has rows of its own, here for A, C and G of the second mate.
        trios(&[b"AAAAAAAAAAAAAAAAAA".as_slice(), b"ACGTACGT"].concat(), &mut trio);
        assert_eq!(
            rows(&trio, 19, 19, 1, 0, &[0; COURSE], 0, [5, 5], Call::Right, 20, 5, Some(3))[CLASS + 4] as usize,
            entries(20, 5) + STATES + COUNTED + 1 + KINDS + 64 + 6
        );
        let top = rows(&t, 19, 19, 1, LEVELS - 1, &[GRADES as u8 - 1; COURSE], FALLEN, [5, 5], Call::AfterGap, 20, 5, None);
        assert_eq!((top[5], top[6], top[7], top[9] as usize), (359, 383, 389, entries(20, 5) - 1));
        // After a deletion the bases move on while the cycle does not.
        assert_eq!(rows(&t, 1, 0, 0, 0, &[0; COURSE], 0, [5, 5], Call::Right, 20, 5, None)[3], 192 + 60);
    }

    #[test]
    fn error_classes_double() {
        assert_eq!(
            [0, 1, 2, 3, 4, 5, 8, 9, 16, 17, 32, 33, 64, 65, 500].map(clean),
            [0, 1, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 9]
        );
    }
}
