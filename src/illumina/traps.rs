//! What makes errors pile up beyond the factors of `site`: places that catch many reads, and molecules that are read twice.

use crate::rng::Rng;

/// Shares of the reads that a trap catches.
pub const STRENGTHS: [f64; 6] = [0.1, 0.2, 0.3, 0.45, 0.6, 0.8];
/// What a model keeps: traps for each base of either strand, [true base][wrong base], then the weight of every
/// strength, then that of every quality value. The machine doubts most of these letters, which the network, that
/// expects no error there, would not.
pub const TABLE: usize = 16 + STRENGTHS.len();

/// Whether this pair is a copy of the one before it, which lay in the next well. Follows from the seed alone, so any
/// block can tell.
pub fn copied(seed: u64, id: u64, share: f32) -> bool {
    share > 0.0 && id > 0 && Rng::new(seed ^ 0xC0B1_ED00_0000_0001, id).unit() < share as f64
}

pub struct Traps {
    often: [f64; 16],
    strength: [f64; STRENGTHS.len()],
    pub quality: Vec<f32>,
}

impl Traps {
    pub fn new(table: &[f32]) -> Option<Self> {
        if table.len() <= TABLE {
            return None;
        }
        let (often, weight) = table[..TABLE].split_at(16);
        let all: f64 = weight.iter().map(|&x| x as f64).sum();
        Some(Traps {
            often: std::array::from_fn(|i| often[i] as f64),
            strength: std::array::from_fn(|i| weight[i] as f64 / all),
            quality: table[TABLE..].to_vec(),
        })
    }

    /// The wrong base (0 to 3) and the share of the reads that get it, if the place of this name is a trap. See `site::key`.
    #[inline]
    pub fn at(&self, key: u64, right: usize) -> Option<(usize, f64)> {
        let even = |x: u64| (x >> 11) as f64 / (1u64 << 53) as f64;
        let (mut x, row) = (even(key.wrapping_mul(0x9E37_79B9_7F4A_7C15)), &self.often[right * 4..][..4]);
        let wrong = row.iter().position(|&f| {
            x -= f;
            x < 0.0
        })?;
        let mut x = even(key.rotate_left(32).wrapping_mul(0xD134_2543_DE82_EF95));
        Some((
            wrong,
            STRENGTHS[self
                .strength
                .iter()
                .position(|&w| {
                    x -= w;
                    x < 0.0
                })
                .unwrap_or(STRENGTHS.len() - 1)],
        ))
    }

    /// Share of reads of this length that are caught.
    pub fn catch(&self, length: usize) -> f64 {
        let mean = self.strength.iter().zip(STRENGTHS).map(|(w, s)| w * s).sum::<f64>();
        1.0 - (-mean * self.often.iter().sum::<f64>() / 4.0 * length as f64).exp()
    }
}

/// Class of a read with this many errors from traps. `share` gives the reads of its level with no and with one error,
/// and `caught` all that are in a trap. A trap makes a read without errors one with an error, for which another such
/// read has to go.
pub fn class(class: usize, traps: usize, share: [f32; 2], caught: f64, rng: &mut Rng) -> usize {
    match class {
        0..=2 if traps > 0 => class.max(traps.min(2)),
        1 if rng.unit() * share[1] as f64 * (1.0 - caught) < caught * share[0] as f64 => 0,
        _ => class,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn traps_are_as_many_and_as_strong_as_asked() {
        let mut table = [0f32; TABLE + 3];
        (table[1], table[4 + 2], table[16], table[20]) = (0.01, 0.02, 3.0, 1.0);
        let t = Traps::new(&table).unwrap();
        let (mut rng, n) = (Rng::new(3, 0), 400_000);
        let found: Vec<_> = (0..n).filter_map(|i| t.at(rng.next(), i % 2)).collect();
        assert!((found.len() as f64 / n as f64 - 0.015).abs() < 0.001);
        assert!((found.iter().filter(|x| x.0 == 1).count() as f64 / found.len() as f64 - 1.0 / 3.0).abs() < 0.02);
        assert!((found.iter().filter(|x| x.1 == 0.6).count() as f64 / found.len() as f64 - 0.25).abs() < 0.02);
        assert!((t.catch(100) - (1.0 - (-100.0 * 0.03 / 4.0 * 0.225f64).exp())).abs() < 1e-6);
        assert!(Traps::new(&[]).is_none());
    }

    #[test]
    fn caught_reads_leave_the_number_of_errors() {
        let (mut rng, share, caught, n) = (Rng::new(4, 0), [0.8f32, 0.2], 0.05, 400_000);
        let one = (0..n)
            .filter(|_| {
                let (before, trap) = ((rng.unit() < 0.2) as usize, (rng.unit() < caught) as usize);
                class(before, trap, share, caught, &mut rng) == 1
            })
            .count();
        assert!((one as f64 / n as f64 - 0.2).abs() < 0.003, "{one}");
    }

    #[test]
    fn copies_come_as_often_as_asked() {
        let n = 100_000;
        assert!(((0..n).filter(|&i| copied(7, i, 0.15)).count() as f64 / n as f64 - 0.15).abs() < 0.005);
        assert!(!(0..n).any(|i| copied(7, i, 0.0)));
    }
}
