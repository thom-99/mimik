//! Errors recur at the same places more often than the network expects from the bases it sees. Every place has a fixed
//! factor for each kind of error. Only the spread of the factors is learned. The factors follow from the bases around
//! the place, so that both haplotypes, repeats and repeated simulations agree.

use crate::fasta::complement;
use crate::net::{Data, PAD, PARTS};
use rayon::prelude::*;
use std::sync::LazyLock;

/// Kinds of error with a factor of their own: a shorter run, a longer run, each called base, foreign bases.
const KINDS: usize = 7;
/// The spread that each kind uses.
const SPREAD: [usize; KINDS] = [0, 1, 2, 2, 2, 2, 3];
pub const SPREADS: usize = 4;
/// Outcome without a change in length.
const SAME: usize = 3;
/// Bases on either side that name a place.
const AROUND: usize = 8;
const LEVELS: usize = 256;

/// Name of the run of `len` bases at `at`, as a read in this direction meets it. None near the ends.
pub fn key(seq: &[u8], at: usize, len: usize, reverse: bool) -> Option<u64> {
    let word = |i: usize| seq.get(i..i + AROUND).map(|x| <[u8; AROUND]>::try_from(x).unwrap());
    let (mut before, mut after, mut base) = (word(at.checked_sub(AROUND)?)?, word(at + len)?, seq[at]);
    if reverse {
        let turn = |mut x: [u8; AROUND]| {
            x.reverse();
            x.map(complement)
        };
        (before, after, base) = (turn(after), turn(before), complement(base));
    }
    let (before, after) = (u64::from_le_bytes(before), u64::from_le_bytes(after));
    let mix = |x: u64| {
        let z = (x ^ (x >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        let z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    };
    Some(mix(mix(before ^ (len as u64) << 3 ^ base as u64).wrapping_add(after)))
}

/// Factors by level for each spread. Their mean is one.
pub struct Factors(Vec<[f32; LEVELS]>);

impl Factors {
    pub fn new(spreads: &[f32; SPREADS]) -> Self {
        // The same for every model, and slow to find.
        static NORMAL: LazyLock<[f64; LEVELS]> =
            LazyLock::new(|| std::array::from_fn(|i| quantile((i as f64 + 0.5) / LEVELS as f64)));
        Factors(
            spreads
                .iter()
                .map(|&s| {
                    let mut x: [f64; LEVELS] = std::array::from_fn(|i| (s as f64 * NORMAL[i]).exp());
                    let mean = x.iter().sum::<f64>() / LEVELS as f64;
                    x.iter_mut().for_each(|x| *x /= mean);
                    x.map(|x| x as f32)
                })
                .collect(),
        )
    }

    /// Changes the weights of the errors at a place where `right` is the true base.
    #[inline]
    pub fn apply(&self, key: Option<u64>, right: usize, odds: &mut [f32; PAD]) {
        let Some(key) = key else { return };
        let f: [f32; KINDS] = std::array::from_fn(|i| self.0[SPREAD[i]][(key >> (8 * i)) as usize & (LEVELS - 1)]);
        for x in &mut odds[..SAME] {
            *x *= f[0]
        }
        for x in &mut odds[SAME + 1..PARTS[1]] {
            *x *= f[1]
        }
        for b in 0..4 {
            if b != right {
                odds[PARTS[1] + b] *= f[2 + b]
            }
        }
        for x in &mut odds[PARTS[2] + 1..PARTS[3]] {
            *x *= f[6]
        }
    }
}

/// Value of a standard normal distribution below which this share lies.
fn quantile(p: f64) -> f64 {
    let below = |x: f64| {
        // Sum of the density by Simpson's rule from -8.
        let n = 400;
        let h = (x + 8.0) / n as f64;
        (0..=n)
            .map(|i| {
                let v = -8.0 + h * i as f64;
                (-v * v / 2.0).exp()
                    * if i == 0 || i == n {
                        1.0
                    } else if i % 2 == 1 {
                        4.0
                    } else {
                        2.0
                    }
            })
            .sum::<f64>()
            * h
            / 3.0
            / std::f64::consts::TAU.sqrt()
    };
    let (mut a, mut b) = (-6.0, 6.0);
    for _ in 0..50 {
        let m = (a + b) / 2.0;
        if below(m) < p {
            a = m
        } else {
            b = m
        }
    }
    (a + b) / 2.0
}

/// What the training data keeps of a place: its name and the true base. Zero where there is none.
pub fn note(key: Option<u64>, right: usize) -> u32 {
    match key {
        Some(k) if right < 4 => ((k >> 16) as u32 & !3).max(4) | right as u32,
        _ => 0,
    }
}

/// Kinds of error in an outcome, one bit each.
pub fn errors(outcome: [u8; 3], right: usize) -> u8 {
    let [change, base, foreign] = outcome.map(|x| x as usize);
    (change < SAME) as u8 | ((change > SAME) as u8) << 1 | ((base != right) as u8) << (2 + base) | ((foreign > 0) as u8) << 6
}

/// How often two reads hold the same error at one place, relative to errors that strike at random.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Agreement {
    excess: [f64; SPREADS],
    reads: [u64; SPREADS],
}

impl Agreement {
    /// Takes the name of the place and the errors of every reading, see `errors`.
    pub fn of(mut readings: Vec<(u32, u8)>) -> Self {
        readings.par_sort_unstable();
        let (mut both, mut one, mut all, mut reads) = ([0f64; SPREADS], [0f64; SPREADS], 0f64, [0u64; SPREADS]);
        for place in readings.chunk_by(|a, b| a.0 == b.0) {
            // Each reading counts once. By pairs, the few names that repeats share would outweigh everything else.
            let size = place.len() as f64;
            if size < 2.0 {
                continue;
            }
            all += size;
            for (k, &s) in SPREAD.iter().enumerate() {
                let n = place.iter().filter(|x| x.1 >> k & 1 == 1).count();
                both[s] += (n * n.saturating_sub(1)) as f64 / (size - 1.0);
                one[s] += n as f64;
                reads[s] += if n > 1 { n as u64 } else { 0 };
            }
        }
        Agreement { excess: std::array::from_fn(|s| both[s] * all / one[s].powi(2).max(1.0)), reads }
    }

    /// Readings of real reads.
    pub fn real(data: &Data) -> Self {
        Self::of(
            data.sites
                .iter()
                .zip(&data.ticks)
                .filter(|(&site, t)| site > 0 && t.known)
                .map(|(&site, t)| (site, errors(t.outcome, site as usize & 3)))
                .collect(),
        )
    }

    /// Moves the spreads so that written reads agree as often as real ones. Small steps even out chance.
    pub fn correct(&self, written: &Agreement, step: f64, spreads: &mut [f32; SPREADS]) {
        for (s, spread) in spreads.iter_mut().enumerate() {
            // Few agreeing reads prove nothing.
            if self.reads[s] < 40 || written.excess[s] <= 0.0 {
                *spread = 0.0;
                continue;
            }
            // The factors multiply the agreement by the exponent of their squared spread.
            *spread = ((*spread as f64).powi(2) + step * (self.excess[s] / written.excess[s]).ln()).clamp(0.0, 4.0).sqrt() as f32;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::net::{Tick, ROWS};
    use crate::rng::Rng;

    #[test]
    fn factors_leave_the_mean_and_the_right_outcome() {
        let f = Factors::new(&[0.8, 0.0, 0.5, 0.0]);
        for x in &f.0 {
            assert!((x.iter().sum::<f32>() / LEVELS as f32 - 1.0).abs() < 1e-4)
        }
        let spread = f.0[0].iter().map(|x| x.ln() as f64).fold((0.0, 0.0), |a, x| (a.0 + x, a.1 + x * x));
        assert!(((spread.1 / 256.0 - (spread.0 / 256.0).powi(2)).sqrt() - 0.8).abs() < 0.02);
        let mut odds = [1.0; PAD];
        f.apply(Some(0x1234_5678_9ABC_DEF0), 2, &mut odds);
        assert_eq!((odds[SAME], odds[PARTS[1] + 2], odds[PARTS[2]]), (1.0, 1.0, 1.0));
        assert_ne!(odds[0], 1.0);
        assert_eq!(odds[SAME + 1], 1.0);
    }

    #[test]
    fn a_place_has_one_name_on_both_haplotypes() {
        let seq = b"GATTACAGGCTTAAACCGTGATCA";
        let moved = [b"CC".as_slice(), seq].concat();
        let turned: Vec<u8> = seq.iter().rev().map(|&b| complement(b)).collect();
        assert_eq!(key(seq, 9, 1, false), key(&moved, 11, 1, false));
        assert_eq!(key(seq, 10, 2, true), key(&turned, seq.len() - 12, 2, false));
        assert_ne!(key(seq, 9, 1, false), key(seq, 9, 1, true));
        assert_eq!((key(seq, 7, 1, false), key(seq, 16, 1, false)), (None, None));
    }

    #[test]
    fn spread_is_learned_from_agreeing_reads() {
        let mut rng = Rng::new(5, 0);
        for spread in [0.0f32, 0.7] {
            let f = Factors::new(&[0.0, 0.0, spread, 0.0]);
            let (mut data, mut written) = (Data::default(), Vec::new());
            for site in 0..60_000u32 {
                let key = Some(Rng::new(site as u64, 9).next());
                // Half of the places are known to be four times worse.
                let known: [f32; PAD] = std::array::from_fn(|i| {
                    if i == SAME || i == PARTS[1] || i == PARTS[2] {
                        100.0
                    } else if site % 2 == 0 {
                        1.0
                    } else {
                        4.0
                    }
                });
                for _ in 0..12 {
                    let mut read = |odds: &[f32; PAD]| -> [u8; 3] {
                        std::array::from_fn(|i| crate::net::draw(&odds[PARTS[i]..PARTS[i + 1]], &mut rng) as u8)
                    };
                    written.push((site, errors(read(&known), 0)));
                    let mut odds = known;
                    f.apply(key, 0, &mut odds);
                    data.ticks.push(Tick { rows: [0; ROWS], outcome: read(&odds), known: true, at: 0 });
                    data.sites.push(note(key, 0));
                }
            }
            let mut found = [0.0; SPREADS];
            Agreement::real(&data).correct(&Agreement::of(written), 1.0, &mut found);
            assert!((found[2] - spread).abs() < 0.15, "{found:?}");
            assert!([0, 1, 3].iter().all(|&i| found[i] < 0.15), "{found:?}");
        }
    }
}
