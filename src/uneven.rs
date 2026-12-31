//! Some places of a genome yield more molecules than others, for reasons beyond chance and GC content. Their size is
//! learned at three scales. Which places are rich is not learned, as it belongs to one genome. A fixed pattern along
//! each contig stands in for it, so that repeated simulations agree as repeated runs of one library do.

use crate::fasta::{gc_percent, Contig};
use crate::rng::Rng;

/// Sizes of the windows that share one factor.
pub const SCALES: [usize; 3] = [100, 1000, 10_000];
/// Largest factor. Places are drawn and kept in proportion to their factor.
const TOP: f64 = 4.0;

/// Middles of molecules by contig and window of the finest scale.
pub struct Middles(Vec<Vec<u32>>);

impl Middles {
    pub fn new(reference: &[Contig]) -> Self {
        Middles(reference.iter().map(|_| Vec::new()).collect())
    }

    pub fn add(&mut self, reference: &[Contig], contig: usize, place: usize) {
        let row = &mut self.0[contig];
        if row.is_empty() {
            row.resize(reference[contig].seq.len() / SCALES[0] + 1, 0)
        }
        row[place / SCALES[0]] += 1;
    }
}

/// Spread of the factors at each scale. Pairs of molecules in one window are counted against those expected by chance,
/// which holds for any depth and needs no random numbers. `recovery` holds the known effect of GC percent.
pub fn learn(middles: &Middles, reference: &[Contig], recovery: &[f32], length: usize) -> [f32; 3] {
    let largest = SCALES[2];
    let mut shared = [(0f64, 0f64); 3];
    for (middles, contig) in middles.0.iter().zip(reference) {
        let mut blocks = vec![0u32; contig.seq.len() / largest];
        for (i, m) in middles.iter().enumerate() {
            if let Some(x) = blocks.get_mut(i * SCALES[0] / largest) {
                *x += m
            }
        }
        let mut filled: Vec<u32> = blocks.iter().copied().filter(|&x| x > 0).collect();
        if filled.len() < 5 {
            continue;
        }
        filled.sort_unstable();
        let usual = filled[filled.len() / 2] as f64;
        // Edges of the sequenced region, deletions and collapsed repeats say nothing about the library.
        let fair: Vec<bool> = blocks.iter().map(|&x| (0.3 * usual..3.0 * usual).contains(&(x as f64))).collect();
        // Long molecules reach across the edge of a sequenced region, so its last two blocks are incomplete.
        let use_block = |b: usize| b >= 2 && b + 2 < fair.len() && fair[b - 2..=b + 2].iter().all(|&x| x);
        for (s, &size) in SCALES.iter().enumerate() {
            let mut counts = vec![0f64; fair.len() * largest / size];
            // Long molecules overlap much, so neighbouring windows share one look at their surroundings.
            let (step, mut last) = (if length > 2000 { length / 10 } else { 1 }, (usize::MAX, 1.0));
            for (i, m) in middles.iter().enumerate() {
                if let Some(x) = counts.get_mut(i * SCALES[0] / size) {
                    *x += *m as f64
                }
            }
            let rows: Vec<(f64, f64)> = counts
                .iter()
                .enumerate()
                .filter(|(i, _)| use_block(i * size / largest))
                .map(|(i, x)| {
                    let middle = i * size + size / 2;
                    let middle = middle - middle % step;
                    if middle != last.0 {
                        let around =
                            &contig.seq[middle.saturating_sub(length / 2)..(middle + length / 2 + 1).min(contig.seq.len())];
                        last = (middle, gc_percent(around).map_or(1.0, |g| recovery[g] as f64).max(0.05));
                    }
                    (*x, last.1)
                })
                .collect();
            let mean = rows.iter().map(|(n, e)| n / e).sum::<f64>() / rows.len().max(1) as f64;
            if mean <= 0.0 {
                continue;
            }
            // Every contig counts by its size.
            shared[s].0 += rows.iter().map(|(n, e)| n * (n - 1.0) / (e * mean).powi(2) - 1.0).sum::<f64>() * size as f64;
            shared[s].1 += (rows.len() * size) as f64;
        }
    }
    split(shared.map(|(sum, n)| if n > 0.0 { (sum / n).max(0.0) } else { 0.0 }))
}

/// How often long molecules of each GC percent are read, against molecules of the same lengths placed evenly. `placed`
/// holds contig, start and end of some reads. Few places of a genome are independent for long molecules, so a smooth
/// curve is fitted instead of a table, and it stays level beyond the GC that was seen.
pub fn recovery(placed: &[(u32, u32, u32)], reference: &[Contig]) -> Vec<f32> {
    let mut spans = vec![(u32::MAX, 0u32); reference.len()];
    for &(c, a, b) in placed {
        let s = &mut spans[c as usize];
        *s = (s.0.min(a), s.1.max(b))
    }
    let spans: Vec<(usize, usize, usize)> =
        spans.iter().enumerate().filter(|(_, s)| s.0 < s.1).map(|(c, s)| (c, s.0 as usize, s.1 as usize)).collect();
    let total: usize = spans.iter().map(|s| s.2 - s.1).sum();
    let gc = |c: usize, a: usize, b: usize| gc_percent(&reference[c].seq[a..b.min(reference[c].seq.len())]);
    let (mut seen, mut even, mut rng) = (vec![0f64; 101], vec![0f64; 101], Rng::new(1, 0));
    for &(c, a, b) in placed {
        if let Some(g) = gc(c as usize, a as usize, b as usize) {
            seen[g] += 1.0
        }
        for _ in 0..3 {
            let (mut x, n) = (rng.below(total), (b - a) as usize);
            let &(c, from, to) = spans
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
            if from + x + n <= to {
                if let Some(g) = gc(c, from + x, from + x + n) {
                    even[g] += 1.0
                }
            }
        }
    }
    let (all, evenly) = (seen.iter().sum::<f64>(), even.iter().sum::<f64>());
    if all < 1.0 || evenly < 1.0 {
        return vec![1.0; 101];
    }
    // Reads that overlap tell the same, so they count as one per place.
    let bases = placed.iter().map(|x| (x.2 - x.1) as f64).sum::<f64>();
    let weight = (total as f64 / bases).min(1.0);
    let mean = seen.iter().enumerate().map(|(g, n)| g as f64 * n).sum::<f64>() / all;
    let at = |g: usize| (g as f64 - mean) / 10.0;
    // Poisson regression by Newton's method. The curve is held back as if some reads had shown no effect.
    const HOLD: f64 = 10.0;
    let (mut slope, mut bend) = (0.0f64, 0.0f64);
    for _ in 0..50 {
        let shape: Vec<f64> =
            (0..101).map(|g| even[g] * (slope * at(g) + bend * at(g) * at(g)).clamp(-20.0, 20.0).exp()).collect();
        let sum = shape.iter().sum::<f64>();
        let moment = |t: &[f64], n: f64, p: i32| t.iter().enumerate().map(|(g, x)| x * at(g).powi(p)).sum::<f64>() / n;
        let (a, b): (Vec<f64>, Vec<f64>) =
            ((1..5).map(|p| moment(&seen, all, p)).collect(), (1..5).map(|p| moment(&shape, sum, p)).collect());
        let n = weight * all;
        let g = [n * (a[0] - b[0]) - HOLD * slope, n * (a[1] - b[1]) - HOLD * bend];
        let h = [n * (b[1] - b[0] * b[0]) + HOLD, n * (b[2] - b[0] * b[1]), n * (b[3] - b[1] * b[1]) + HOLD];
        let det = h[0] * h[2] - h[1] * h[1];
        let (x, y) = ((g[0] * h[2] - g[1] * h[1]) / det, (g[1] * h[0] - g[0] * h[1]) / det);
        let step = 1f64.min(0.5 / x.abs().max(y.abs()).max(1e-9));
        (slope, bend) = (slope + x * step, bend + y * step);
    }
    let reach = |share: f64| {
        let mut sum = 0.0;
        seen.iter()
            .position(|n| {
                sum += n;
                sum >= share * all
            })
            .unwrap_or(50)
    };
    let (low, high) = (reach(0.01), reach(0.99));
    (0..101)
        .map(|g: usize| {
            let x = at(g.clamp(low, high));
            (slope * x + bend * x * x).exp().clamp(0.1, 10.0) as f32
        })
        .collect()
}

/// Divides the variance seen in windows of each size among the scales. Finer factors average out in larger windows.
fn split(seen: [f64; 3]) -> [f32; 3] {
    let (r, q) = ((SCALES[1] / SCALES[0]) as f64, (SCALES[2] / SCALES[1]) as f64);
    // seen[0] = a + b + c, seen[1] = a / r + b + c, seen[2] = a / (r q) + b / q + c
    let a = ((seen[0] - seen[1]) / (1.0 - 1.0 / r)).max(0.0);
    let b = ((seen[1] - seen[2] - a / r * (1.0 - 1.0 / q)) / (1.0 - 1.0 / q)).max(0.0);
    let c = (seen[2] - a / (r * q) - b / q).max(0.0);
    [a, b, c].map(|v| (1.0 + v).ln().sqrt().min(1.5) as f32)
}

/// Chance to keep a molecule with its middle here.
pub fn keep(spread: &[f32; 3], contig: u64, middle: usize) -> f64 {
    let mut log = 0.0;
    for (s, (&spread, size)) in spread.iter().zip(SCALES).enumerate() {
        if spread > 0.0 {
            log += spread as f64 * normal(contig ^ ((s as u64 + 1) << 60), (middle / size) as u64) - 0.5 * (spread as f64).powi(2)
        }
    }
    (log.exp() / TOP).min(1.0)
}

/// The same number for the same contig in every simulation.
pub fn name(contig: &str) -> u64 {
    contig.bytes().fold(0xCBF2_9CE4_8422_2325, |h, b| (h ^ b as u64).wrapping_mul(0x100_0000_01B3))
}

#[inline]
pub fn mix(x: u64) -> u64 {
    let z = (x ^ (x >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    let z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

/// Standard normal value of a place.
pub fn normal(contig: u64, place: u64) -> f64 {
    let a = mix(contig.wrapping_add(place.wrapping_mul(0x9E37_79B9_7F4A_7C15)).wrapping_add(0x9E37_79B9_7F4A_7C15));
    let unit = |x: u64| (x >> 11) as f64 / (1u64 << 53) as f64;
    (-2.0 * (1.0 - unit(a)).ln()).sqrt() * (std::f64::consts::TAU * unit(mix(a.wrapping_add(1)))).cos()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Stretches of 50 kb with a GC share of their own.
    fn genome(rng: &mut Rng) -> Vec<Contig> {
        let mut seq = Vec::new();
        for _ in 0..100 {
            let gc = 0.3 + 0.35 * rng.unit();
            seq.extend((0..50_000).map(|_| b"ATGC"[(rng.unit() < gc) as usize * 2 + rng.below(2)]));
        }
        vec![Contig::new("x".into(), seq)]
    }

    #[test]
    fn gc_of_long_molecules_is_learned_back() {
        let mut rng = Rng::new(5, 0);
        let reference = genome(&mut rng);
        let n = reference[0].seq.len();
        let chance = |g: usize| (-(g as f64 - 35.0).max(0.0) * 0.02).exp();
        for biased in [true, false] {
            let mut placed = Vec::new();
            while placed.len() < 20_000 {
                let size = 5_000 + rng.below(20_000);
                let a = rng.below(n - size);
                if !biased || rng.unit() < chance(gc_percent(&reference[0].seq[a..a + size]).unwrap()) {
                    placed.push((0, a as u32, (a + size) as u32))
                }
            }
            let found = recovery(&placed, &reference);
            for g in [35, 40, 45, 50, 55, 60] {
                let (real, got) = (if biased { chance(g) / chance(45) } else { 1.0 }, (found[g] / found[45]) as f64);
                assert!((got / real).ln().abs() < 0.08, "{biased} {g}: {got} for {real}");
            }
            // Beyond what was seen the curve stays level.
            assert!(found[90] == found[100] && found[0] == found[10]);
        }
        // A handful of reads tells nothing.
        let few = recovery(&[(0, 0, 20_000), (0, 100_000, 120_000), (0, 300_000, 310_000)], &reference);
        assert!(few.iter().all(|x| (x / few[45] - 1.0).abs() < 0.35), "{few:?}");
    }

    #[test]
    fn variance_is_divided_among_scales() {
        let (a, b, c) = (0.09, 0.04, 0.01);
        let s = split([a + b + c, a / 10.0 + b + c, a / 100.0 + b / 10.0 + c]);
        for (s, v) in s.iter().zip([a, b, c]) {
            assert!((*s as f64 - (1.0f64 + v).ln().sqrt()).abs() < 1e-6)
        }
        assert_eq!(split([0.0; 3]), [0.0; 3]);
    }

    #[test]
    fn written_unevenness_is_learned_back() {
        let mut rng = Rng::new(4, 0);
        let reference = [Contig::new("x".into(), (0..3_000_000).map(|_| b"ACGT"[rng.below(4)]).collect())];
        for spread in [[0.0; 3], [0.3, 0.2, 0.15]] {
            let (mut middles, mut n) = (Middles::new(&reference), 0);
            while n < 400_000 {
                let at = rng.below(3_000_000);
                if rng.unit() < keep(&spread, name("x"), at) {
                    middles.add(&reference, 0, at);
                    n += 1
                }
            }
            let found = learn(&middles, &reference, &[1.0; 101], 400);
            assert!(found.iter().zip(spread).all(|(a, b)| (a - b).abs() < 0.04), "{found:?} {spread:?}");
        }
    }
}
