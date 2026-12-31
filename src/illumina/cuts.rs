//! Where molecules are cut. Enzymes prefer some letters around the cut, and even sound breaks DNA more easily at some.
//! The first letters of reads show it.
//!
//! Every letter around a cut has a weight, and the weights of all of them are multiplied. They are fitted until cuts
//! drawn with them from the usual places of the genome have the same letters around them as the real ones.

use crate::fasta::code;
use crate::rng::Rng;

/// Letters before the cut, and all that are looked at.
const BEFORE: usize = 8;
pub const AROUND: usize = 20;
/// Cuts that are compared.
pub const MOST: f64 = 400_000.0;
const LEAST: usize = 5_000;
/// No place is cut more often than this, against the usual one.
const TOP: f64 = 4.0;

/// The letter `i` of those around a cut before `at`, in the direction of the read that starts there.
fn letter(seq: &[u8], at: usize, plus: bool, i: usize) -> Option<usize> {
    let place = if plus { (at + i).checked_sub(BEFORE) } else { (at + BEFORE).checked_sub(i + 1) };
    let b = code(*seq.get(place?)?);
    (b < 4).then_some(if plus { b } else { 3 - b })
}

/// Letters around real cuts, and around places a little further inside the same molecules.
#[derive(Default)]
pub struct Cuts {
    real: Vec<[u8; AROUND]>,
    usual: Vec<[u8; AROUND]>,
}

impl Cuts {
    pub fn add(&mut self, seq: &[u8], at: usize, plus: bool, rng: &mut Rng) {
        let around = |at: usize| -> Option<[u8; AROUND]> {
            let mut out = [0; AROUND];
            for (i, x) in out.iter_mut().enumerate() {
                *x = letter(seq, at, plus, i)? as u8
            }
            Some(out)
        };
        let step = AROUND + rng.below(2 * AROUND);
        let Some(inside) = (if plus { Some(at + step) } else { at.checked_sub(step) }) else { return };
        if let (Some(a), Some(b)) = (around(at), around(inside)) {
            self.real.push(a);
            self.usual.push(b);
        }
    }

    /// Weights, [place][letter]. The usual place has 1 on average.
    pub fn learn(&self) -> Vec<f32> {
        let mut out = vec![1f64; 4 * AROUND];
        if self.real.len() < LEAST {
            return vec![1.0; 4 * AROUND];
        }
        let mut wanted = vec![1f64; 4 * AROUND];
        for x in &self.real {
            x.iter().enumerate().for_each(|(i, &b)| wanted[4 * i + b as usize] += 1.0)
        }
        for _ in 0..40 {
            let (mut got, mut sum) = (vec![0f64; 4 * AROUND], 0.0);
            for x in &self.usual {
                let w: f64 = x.iter().enumerate().map(|(i, &b)| out[4 * i + b as usize]).product();
                x.iter().enumerate().for_each(|(i, &b)| got[4 * i + b as usize] += w);
                sum += w;
            }
            // Neighbours in a genome are not independent, so half a step is taken at once.
            let n = self.usual.len() as f64;
            for ((w, a), b) in out.iter_mut().zip(&wanted).zip(&got) {
                *w = (*w * (a / (b * n / sum + 1.0)).sqrt()).clamp(0.05, 20.0)
            }
            let mean: f64 = self
                .usual
                .iter()
                .map(|x| x.iter().enumerate().map(|(i, &b)| out[4 * i + b as usize]).product::<f64>())
                .sum::<f64>()
                / n;
            out.iter_mut().for_each(|w| *w *= mean.powf(-1.0 / AROUND as f64));
        }
        out.iter().map(|&x| x as f32).collect()
    }
}

/// How much more often than usual a molecule is cut here. Letters beyond the end of a sequence count as usual ones.
pub fn weight(weights: &[f32], seq: &[u8], at: usize, plus: bool) -> f64 {
    (0..AROUND).map(|i| letter(seq, at, plus, i).map_or(1.0, |b| weights[4 * i + b] as f64)).product()
}

/// Chance that a molecule cut here is kept.
pub fn keep(weights: &[f32], seq: &[u8], at: usize, plus: bool) -> f64 {
    if weights.is_empty() {
        return 1.0;
    }
    weight(weights, seq, at, plus) / TOP
}

pub fn check(weights: &[f32]) -> bool {
    weights.iter().all(|x| (0.001..=1000.0).contains(x))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn preferred_letters_are_learned_back() {
        let mut rng = Rng::new(5, 0);
        // Letters depend on the one before, as in genomes.
        let mut seq = vec![b'A'];
        for _ in 0..400_000 {
            let b = *seq.last().unwrap();
            seq.push(if rng.below(4) == 0 { b } else { b"ACGT"[rng.below(4)] })
        }
        // G is liked as the first letter of a read, T is not liked as the last one before it.
        let mut weights = vec![1f32; 4 * AROUND];
        weights[4 * BEFORE + 2] = 2.0;
        weights[4 * (BEFORE - 1) + 3] = 0.4;
        let (mut cuts, mut n) = (Cuts::default(), 0);
        while n < 200_000 {
            let (at, plus) = (100 + rng.below(seq.len() - 200), rng.below(2) == 0);
            if rng.unit() < keep(&weights, &seq, at, plus) {
                cuts.add(&seq, at, plus, &mut rng);
                n += 1
            }
        }
        let found = cuts.learn();
        for i in 0..AROUND {
            let row = |w: &[f32]| {
                let x: Vec<f32> = w[4 * i..4 * i + 4].to_vec();
                let first = x[0];
                x.iter().map(|x| x / first).collect::<Vec<f32>>()
            };
            for (a, b) in row(&found).iter().zip(row(&weights)) {
                assert!((a / b - 1.0).abs() < 0.06, "{i}: {a} {b}")
            }
        }
        assert!(check(&found));
        // Few cuts tell nothing.
        assert_eq!(Cuts::default().learn(), vec![1.0; 4 * AROUND]);
    }

    #[test]
    fn both_ends_are_read_in_their_own_direction() {
        // A molecule from 10 to 30. Its right end is read on the other strand, where the first letter is the complement
        // of the last.
        let mut seq = vec![b'A'; 40];
        (seq[10], seq[29]) = (b'G', b'C');
        assert_eq!([letter(&seq, 10, true, BEFORE), letter(&seq, 30, false, BEFORE)], [Some(2), Some(2)]);
        assert_eq!([letter(&seq, 10, true, BEFORE - 1), letter(&seq, 30, false, BEFORE - 1)], [Some(0), Some(3)]);
        let mut weights = vec![1f32; 4 * AROUND];
        weights[4 * BEFORE + 2] = 3.0;
        assert_eq!(
            [keep(&weights, &seq, 10, true), keep(&weights, &seq, 30, false), keep(&weights, &seq, 20, true)],
            [3.0 / TOP, 3.0 / TOP, 1.0 / TOP]
        );
        // Beyond the ends of a sequence nothing is known, and models without weights take every place.
        assert_eq!([letter(&seq, 0, true, 0), letter(&seq, 40, false, 0)], [None; 2]);
        assert_eq!(keep(&[], &seq, 10, true), 1.0);
    }
}
