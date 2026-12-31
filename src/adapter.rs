//! Adapters that a basecaller left at the ends of long reads, found from the clipped ends alone. No kit has to be named.

use crate::fasta::code;
use crate::rng::Rng;
use serde::{Deserialize, Serialize};
use std::collections::HashMap;

/// Letters looked at together.
const WORD: usize = 10;
/// Most clipped ends compared with the adapter, the shortest that can tell and the share of edits up to which they agree.
const COMPARED: usize = 1000;
const TELLING: usize = 15;
const ALIKE: f64 = 0.35;
const LONGEST: usize = 80;

/// An adapter at one end of a read, in reading direction.
#[derive(Serialize, Deserialize, Default)]
#[serde(default)]
pub struct Adapter {
    pub seq: Vec<u8>,
    /// Share of the clipped ends that hold it, and of its bases that are wrong. Those with fewer errors were trimmed.
    pub share: f32,
    pub errors: f32,
}

impl Adapter {
    pub fn check(&self) -> bool {
        self.seq.len() <= LONGEST
            && self.seq.iter().all(|&b| code(b) < 4)
            && [self.share, self.errors].iter().all(|x| (0.0..=1.0).contains(x))
            && (self.share == 0.0 || !self.seq.is_empty())
    }

    /// `n` letters of an unaligned end. The adapter touches the molecule, so a start holds its last letters.
    pub fn write(&self, n: usize, start: bool, rng: &mut Rng, seq: &mut Vec<u8>) {
        if self.share <= 0.0 || rng.unit() >= self.share as f64 {
            seq.extend((0..n).map(|_| b"ACGT"[rng.below(4)]));
            return;
        }
        let from = seq.len();
        // Written from the molecule outwards.
        let mut i = 0;
        while seq.len() < from + n {
            let next =
                if i < self.seq.len() { self.seq[if start { self.seq.len() - 1 - i } else { i }] } else { b"ACGT"[rng.below(4)] };
            if i < self.seq.len() && rng.unit() < self.errors as f64 {
                match rng.below(3) {
                    0 => {
                        seq.push(b"ACGT"[(code(next) + 1 + rng.below(3)) % 4]);
                        i += 1
                    }
                    1 => seq.push(b"ACGT"[rng.below(4)]),
                    _ => i += 1,
                }
                continue;
            }
            seq.push(next);
            i += 1;
        }
        if start {
            seq[from..].reverse()
        }
    }

    /// Finds the adapter in clipped ends. Frequent words are joined as long as they go on.
    pub fn find(clips: &[Vec<u8>]) -> Self {
        let mut seen: HashMap<&[u8], u32> = HashMap::new();
        for w in clips.iter().flat_map(|c| c.windows(WORD)).filter(|w| rich(w)) {
            *seen.entry(w).or_default() += 1
        }
        let telling: Vec<&Vec<u8>> = clips.iter().filter(|c| c.len() >= TELLING).collect();
        // Equal counts are settled by the letters, as the order of a map is not fixed.
        let Some((word, &top)) = seen.iter().max_by_key(|(w, &n)| (n, std::cmp::Reverse(**w))) else { return Self::default() };
        if top < 20 || (top as usize) < telling.len() / 50 {
            return Self::default();
        }
        let mut seq = word.to_vec();
        for forward in [true, false] {
            while seq.len() < LONGEST {
                let options = b"ACGT".iter().map(|&b| {
                    let mut w = if forward { seq[seq.len() + 1 - WORD..].to_vec() } else { seq[..WORD - 1].to_vec() };
                    if forward {
                        w.push(b)
                    } else {
                        w.insert(0, b)
                    }
                    (seen.get(&w[..]).copied().unwrap_or(0), b, w)
                });
                let (n, b, w) = options.max_by_key(|x| x.0).unwrap();
                if n * 5 < top || seq.windows(WORD).any(|x| x == w) {
                    break;
                }
                if forward {
                    seq.push(b)
                } else {
                    seq.insert(0, b)
                }
            }
        }
        let step = telling.len().div_ceil(COMPARED).max(1);
        let compared: Vec<&Vec<u8>> = telling.into_iter().step_by(step).collect();
        let far: Vec<f64> = compared.iter().map(|c| edits(c, &seq)).collect();
        let alike: Vec<f64> = far.into_iter().filter(|&x| x < ALIKE).collect();
        // Read backwards, the same letters agree by chance only.
        let chance = compared.iter().filter(|c| edits(&c.iter().rev().copied().collect::<Vec<_>>(), &seq) < ALIKE).count() as f64
            / compared.len().max(1) as f64;
        let share = (alike.len() as f64 / compared.len().max(1) as f64 - chance) / (1.0 - chance).max(1e-9);
        if share < 0.1 {
            return Self::default();
        }
        Adapter { seq, share: share as f32, errors: (alike.iter().sum::<f64>() / alike.len() as f64) as f32 }
    }
}

/// Whether a word holds three different letters. Repeats of one or two are frequent for other reasons.
fn rich(w: &[u8]) -> bool {
    let mut n = [0; 4];
    for &b in w {
        if code(b) > 3 {
            return false;
        } else {
            n[code(b)] += 1
        }
    }
    n.iter().filter(|&&x| x > 0).count() > 2
}

/// Fewest edits per base to find the shorter one within the longer.
fn edits(a: &[u8], b: &[u8]) -> f64 {
    let (x, y) = if a.len() < b.len() { (a, b) } else { (b, a) };
    let mut row = vec![0usize; y.len() + 1];
    for (i, u) in x.iter().enumerate() {
        let mut before = std::mem::replace(&mut row[0], i + 1);
        for (j, v) in y.iter().enumerate() {
            let new = (before + (u != v) as usize).min(row[j] + 1).min(row[j + 1] + 1);
            before = std::mem::replace(&mut row[j + 1], new);
        }
    }
    *row.iter().min().unwrap() as f64 / x.len().max(1) as f64
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_damaged_adapter_is_found_and_written_back() {
        let seq = b"CCTGTACTTGGTTCAGTTACGTATTGCT".to_vec();
        let mut rng = Rng::new(2, 0);
        for start in [true, false] {
            let real = Adapter { seq: seq.clone(), share: 0.7, errors: 0.2 };
            let clips: Vec<Vec<u8>> = (0..3000)
                .map(|i| {
                    let mut s = Vec::new();
                    real.write(10 + i % 25, start, &mut rng, &mut s);
                    s
                })
                .collect();
            assert!(clips.iter().enumerate().all(|(i, c)| c.len() == 10 + i % 25));
            let found = Adapter::find(&clips);
            assert!(found.check() && found.seq.len() > 20, "{}", String::from_utf8_lossy(&found.seq));
            assert!(seq.windows(found.seq.len()).any(|w| w == found.seq));
            // The end that touches the molecule must be complete.
            assert!(if start { seq.ends_with(&found.seq) } else { seq.starts_with(&found.seq) });
            assert!((found.share - 0.7).abs() < 0.1 && (found.errors - 0.2).abs() < 0.06, "{} {}", found.share, found.errors);
        }
    }

    #[test]
    fn unrelated_ends_and_repeats_hold_no_adapter() {
        let mut rng = Rng::new(4, 0);
        let mut clips: Vec<Vec<u8>> = (0..3000).map(|_| (0..30).map(|_| b"ACGT"[rng.below(4)]).collect()).collect();
        assert_eq!(Adapter::find(&clips).share, 0.0);
        clips.extend((0..500).map(|i| if i % 2 == 0 { b"T".repeat(30) } else { b"TG".repeat(15) }));
        assert_eq!(Adapter::find(&clips).share, 0.0);
        assert_eq!(Adapter::find(&[]).share, 0.0);
    }

    #[test]
    fn edits_find_the_shorter_in_the_longer() {
        assert_eq!((edits(b"GTT", b"ACGTTA"), edits(b"ACGTTA", b"GAT"), edits(b"AAAA", b"CC")), (0.0, 1.0 / 3.0, 1.0));
    }
}
