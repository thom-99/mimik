//! Rare long slips of long-read machines. A machine that gets stuck writes a few letters over and over, up to thousands of
//! bases, and sometimes many bases are missing at once. Or a stretch comes out garbled, as letters of low quality that have
//! nothing to do with the molecule. The network goes from run to run and can write none of this. One such slip may hold more
//! errors than the rest of its read.

use crate::fasta::code;
use crate::model::drawable;
use crate::rng::{Alias, Rng};
use serde::{Deserialize, Serialize};

/// Insertions of foreign bases and deletions count as slips from this size on. Shorter ones belong to the network.
pub const SLIP: usize = 12;
/// Most seen loops and jumps that a model keeps, and the longest it believes.
const KEPT: usize = 500;
const LONGEST: usize = 20_000;
/// Longest group of letters that a loop repeats.
const PERIODS: usize = 8;
/// Slips closer to each other than this in different reads show the sample and not the machine.
const NEAR: usize = 100;

#[derive(Serialize, Deserialize, Default)]
#[serde(default)]
pub struct Slips {
    /// Chance per reference base to get stuck. Seen loops as size, letters that repeat and share of bases that keep to that.
    pub stuck: f32,
    pub loops: Vec<(u32, u8, f32)>,
    /// Weight of each letter, and of qualities, [previous quality][quality].
    pub letters: Vec<f32>,
    pub quality: Vec<f32>,
    /// Chance per reference base to lose many at once, and how many.
    pub lost: f32,
    pub jumps: Vec<u32>,
    /// Chance per reference base that a stretch gets garbled, for each group of reads. Poor reads have hundreds of times as many.
    /// Seen ones as bases read and bases of the reference, and the weight of their qualities, [previous quality][quality].
    pub garbled: Vec<f32>,
    pub garbles: Vec<(u32, u32)>,
    pub noise: Vec<f32>,
}

impl Slips {
    /// Whether everything is there for `k` quality values and this many groups of reads. Models without slips are empty.
    pub fn check(&self, k: usize, groups: usize) -> bool {
        let size = |n: u32| (1..=LONGEST).contains(&(n as usize));
        let (stuck, lost) = (self.stuck > 0.0, self.lost > 0.0);
        [self.stuck, self.lost].iter().chain(&self.garbled).all(|x| (0.0..0.01).contains(x))
            && (self.garbled.is_empty()
                || self.garbled.len() == groups
                    && !self.garbles.is_empty()
                    && self.noise.len() == (k + 1) * k
                    && drawable(&self.noise, k))
            && self.garbles.iter().all(|x| x.0 as usize <= LONGEST && size(x.1))
            && (!stuck
                || !self.loops.is_empty()
                    && self.letters.len() == 4
                    && drawable(&self.letters, 4)
                    && self.quality.len() == (k + 1) * k
                    && drawable(&self.quality, k))
            && (!lost || !self.jumps.is_empty())
            && self.loops.iter().all(|x| size(x.0) && (1..=PERIODS).contains(&(x.1 as usize)) && (0.0..=1.0).contains(&x.2))
            && self.jumps.iter().all(|&n| size(n))
    }
}

/// Bases until something with this chance per base happens. Without a chance no random number is spent.
pub fn wait(chance: f32, rng: &mut Rng) -> usize {
    if chance > 0.0 {
        (-(1.0 - rng.unit()).ln() / chance as f64) as usize
    } else {
        usize::MAX
    }
}

/// Writes one garbled stretch and returns how many bases of the reference it takes the place of.
pub fn garble(s: &Slips, noise: &Alias, alphabet: &[u8], rng: &mut Rng, seq: &mut Vec<u8>, qual: &mut Vec<u8>) -> (usize, usize) {
    let (n, span) = s.garbles[rng.below(s.garbles.len())];
    let mut before = alphabet.len();
    for _ in 0..n {
        seq.push(b"ACGT"[rng.below(4)]);
        before = noise.sample(before, rng);
        qual.push(alphabet[before] + 33);
    }
    (n as usize, span as usize)
}

/// Tables of a model that has loops.
pub struct Loops {
    letters: Alias,
    quality: Alias,
}

impl Loops {
    pub fn new(s: &Slips, k: usize) -> Option<Self> {
        (s.stuck > 0.0).then(|| Loops { letters: Alias::new(&s.letters, 4), quality: Alias::new(&s.quality, k) })
    }

    /// Writes one loop and returns its size.
    pub fn write(&self, s: &Slips, alphabet: &[u8], rng: &mut Rng, seq: &mut Vec<u8>, qual: &mut Vec<u8>) -> usize {
        let (n, period, loyal) = s.loops[rng.below(s.loops.len())];
        let (from, mut before) = (seq.len(), alphabet.len());
        // A letter drawn anew is the right one now and then.
        let chance: f32 = s.letters.iter().map(|x| x * x).sum::<f32>() / s.letters.iter().sum::<f32>().powi(2);
        let copy = ((loyal - chance) / (1.0 - chance)).clamp(0.0, 1.0) as f64;
        for i in 0..n as usize {
            let old = i >= period as usize && rng.unit() < copy;
            seq.push(if old { seq[from + i - period as usize] } else { b"ACGT"[self.letters.sample(0, rng)] });
            before = self.quality.sample(before, rng);
            qual.push(alphabet[before] + 33);
        }
        n as usize
    }
}

/// How many letters a stretch repeats and the share of its bases that equal the one so many before.
fn habit(seq: &[u8]) -> (u8, f32) {
    let same = |k: usize| seq.iter().zip(&seq[k..]).filter(|(a, b)| a == b).count() as f32 / (seq.len() - k) as f32;
    (1..=PERIODS.min(seq.len() - 1)).map(|k| (k as u8, same(k))).fold((1, 0.0), |best, x| if x.1 > best.1 { x } else { best })
}

/// Slips in real reads with their places.
#[derive(Default)]
pub struct Seen {
    loops: Vec<Loop>,
    jumps: Vec<(usize, usize, usize)>,
    garbles: Vec<Garble>,
    bases: u64,
    by_group: Vec<u64>,
}

struct Garble {
    contig: usize,
    place: usize,
    group: usize,
    span: usize,
    qual: Vec<u8>,
}

struct Loop {
    contig: usize,
    place: usize,
    seq: Vec<u8>,
    qual: Vec<u8>,
}

impl Seen {
    /// Reference bases where a slip would have been noticed.
    pub fn over(&mut self, bases: usize, group: usize) {
        self.bases += bases as u64;
        if self.by_group.len() <= group {
            self.by_group.resize(group + 1, 0)
        }
        self.by_group[group] += bases as u64;
    }
    /// A stretch of `span` reference bases that was read as something else, with the numbers of its qualities in
    /// reading direction.
    pub fn garbled(&mut self, contig: usize, place: usize, group: usize, span: usize, qual: Vec<u8>) {
        self.garbles.push(Garble { contig, place, group, span, qual })
    }
    pub fn jump(&mut self, contig: usize, place: usize, size: usize) {
        self.jumps.push((contig, place, size))
    }
    /// Bases in reading direction, with the numbers of their qualities.
    pub fn stuck(&mut self, contig: usize, place: usize, seq: Vec<u8>, qual: Vec<u8>) {
        self.loops.push(Loop { contig, place, seq, qual })
    }

    pub fn learn(mut self, k: usize, groups: usize) -> Slips {
        let places: Vec<_> = self.loops.iter().map(|x| (x.contig, x.place)).collect();
        let mut single = lonely(&places).into_iter();
        self.loops.retain(|x| single.next().unwrap() && x.seq.len() <= LONGEST);
        let places: Vec<_> = self.jumps.iter().map(|x| (x.0, x.1)).collect();
        let mut single = lonely(&places).into_iter();
        self.jumps.retain(|x| single.next().unwrap() && x.2 <= LONGEST);
        // A handful of events says neither how often they occur nor how long they are.
        if self.loops.len() < 5 {
            self.loops.clear()
        }
        if self.jumps.len() < 5 {
            self.jumps.clear()
        }
        let share = |n: usize| (n as f64 / self.bases.max(1) as f64).min(0.009) as f32;
        let mut s = Slips {
            stuck: share(self.loops.len()),
            lost: share(self.jumps.len()),
            jumps: thin(self.jumps.iter().map(|x| x.2 as u32).collect()),
            ..Default::default()
        };
        let places: Vec<_> = self.garbles.iter().map(|x| (x.contig, x.place)).collect();
        let mut single = lonely(&places).into_iter();
        self.garbles.retain(|x| single.next().unwrap() && x.span.max(x.qual.len()) <= LONGEST);
        if self.garbles.len() >= 5 {
            self.by_group.resize(groups, 0);
            let mut seen = vec![0usize; groups];
            s.noise = vec![0.01; (k + 1) * k];
            for x in &self.garbles {
                seen[x.group] += 1;
                x.qual.iter().fold(k, |before, &q| {
                    s.noise[before * k + q as usize] += 1.0;
                    q as usize
                });
            }
            s.garbled =
                seen.iter().zip(&self.by_group).map(|(&n, &all)| (n as f64 / all.max(1) as f64).min(0.009) as f32).collect();
            s.garbles = thin(self.garbles.iter().map(|x| (x.qual.len() as u32, x.span as u32)).collect());
        }
        if self.loops.is_empty() {
            return s;
        }
        (s.letters, s.quality) = (vec![0.01; 4], vec![0.01; (k + 1) * k]);
        for x in &self.loops {
            // Every loop counts the same, or one of thousands of bases would decide the letters.
            for &b in x.seq.iter().filter(|&&b| code(b) < 4) {
                s.letters[code(b)] += 1.0 / x.seq.len() as f32
            }
            let mut before = k;
            for &q in &x.qual {
                s.quality[before * k + q as usize] += 1.0;
                before = q as usize;
            }
        }
        s.loops = thin(
            self.loops
                .iter()
                .map(|x| {
                    let (period, loyal) = habit(&x.seq);
                    (x.seq.len() as u32, period, loyal)
                })
                .collect(),
        );
        s
    }
}

/// Whether no other place is near.
pub fn lonely(places: &[(usize, usize)]) -> Vec<bool> {
    let mut order: Vec<usize> = (0..places.len()).collect();
    order.sort_by_key(|&i| places[i]);
    let near = |a: usize, b: usize| places[a].0 == places[b].0 && places[a].1.abs_diff(places[b].1) < NEAR;
    let mut out = vec![true; places.len()];
    for w in order.windows(2) {
        if near(w[0], w[1]) {
            (out[w[0]], out[w[1]]) = (false, false)
        }
    }
    out
}

fn thin<T>(all: Vec<T>) -> Vec<T> {
    let step = all.len().div_ceil(KEPT).max(1);
    all.into_iter().step_by(step).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn loops_are_learned_and_written_with_their_habit() {
        assert_eq!((habit(b"TGTGTGTGTGTG"), habit(b"AAAAAAAAAAAA"), habit(b"GGAATGGAATGGAAT").0), ((2, 1.0), (1, 1.0), 5));
        let mut seen = Seen::default();
        seen.over(1_000_000, 0);
        for i in 0..40 {
            seen.stuck(0, i * 1000, b"TG".repeat(50), vec![(i % 2) as u8; 100])
        }
        // Two reads that show the same at one place tell of the sample.
        for i in 0..2 {
            seen.stuck(1, 500 + i, b"C".repeat(3000), vec![0; 3000])
        }
        for i in 0..20 {
            seen.jump(0, i * 1000, 30 + i)
        }
        let s = seen.learn(2, 1);
        assert!(s.check(2, 1) && !s.check(3, 1));
        assert!(
            (s.stuck - 4e-5).abs() < 1e-8
                && (s.lost - 2e-5).abs() < 1e-8
                && s.loops.iter().all(|x| *x == (100, 2, 1.0))
                && s.jumps.len() == 20
        );
        assert!(s.letters[2] > 19.0 && s.letters[1] < 0.02);
        let (mut rng, mut seq, mut qual) = (Rng::new(3, 0), b"CC".to_vec(), b"##".to_vec());
        let t = Loops::new(&s, 2).unwrap();
        assert_eq!(t.write(&s, &[3, 9], &mut rng, &mut seq, &mut qual), 100);
        assert!(seq.len() == 102 && qual.len() == 102 && (4..102).all(|i| seq[i] == seq[i - 2]));
        // Qualities stay as they were, as in every loop that was seen.
        assert!(qual[2..].windows(2).filter(|x| x[0] != x[1]).count() < 5);
    }

    #[test]
    fn garbled_stretches_belong_to_poor_reads() {
        let mut seen = Seen::default();
        seen.over(1_000_000, 0);
        seen.over(10_000_000, 2);
        for i in 0..50 {
            seen.garbled(0, i * 1000, 0, 60, vec![1; 40])
        }
        for i in 0..5 {
            seen.garbled(1, i * 1000, 2, 60, vec![1; 40])
        }
        // Two reads at one place show that the sample differs there.
        for i in 0..2 {
            seen.garbled(2, i, 2, 900, vec![0; 900])
        }
        let s = seen.learn(2, 4);
        assert!(s.check(2, 4) && !s.check(2, 5) && s.garbles.iter().all(|&x| x == (40, 60)));
        for (x, y) in s.garbled.iter().zip([5e-5, 0.0, 5e-7, 0.0]) {
            assert!((x - y).abs() < 1e-9)
        }
        let (mut rng, mut seq, mut qual) = (Rng::new(3, 0), Vec::new(), Vec::new());
        assert_eq!(garble(&s, &Alias::new(&s.noise, 2), &[3, 9], &mut rng, &mut seq, &mut qual), (40, 60));
        assert!(seq.len() == 40 && qual.iter().filter(|&&q| q == 9 + 33).count() > 35);
    }

    #[test]
    fn slips_come_as_often_as_learned() {
        let mut rng = Rng::new(5, 0);
        let mean = (0..20_000).map(|_| wait(1e-3, &mut rng) as f64).sum::<f64>() / 20_000.0;
        assert!((mean - 1000.0).abs() < 25.0, "{mean}");
        // Models without slips draw the same numbers as before.
        let mut other = Rng::new(9, 0);
        let mut same = Rng::new(9, 0);
        assert_eq!(wait(0.0, &mut other), usize::MAX);
        assert_eq!(other.next(), same.next());
        assert!(Slips::default().check(5, 16) && Loops::new(&Slips::default(), 5).is_none());
        assert!(!Slips { lost: 1e-5, ..Default::default() }.check(5, 16));
        assert_eq!(Seen::default().learn(4, 16).loops.len(), 0);
    }
}
