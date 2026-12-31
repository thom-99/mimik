//! Small fixed generator, so a seed keeps its meaning across dependency updates.

#[derive(Clone)]
pub struct Rng([u64; 4]);

impl Rng {
    /// Independent stream for one block of reads. Results never depend on thread scheduling.
    pub fn new(seed: u64, stream: u64) -> Self {
        let mut x = seed ^ stream.wrapping_mul(0xD134_2543_DE82_EF95).rotate_left(17);
        Rng(std::array::from_fn(|_| {
            // splitmix64
            x = x.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = x;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            z ^ (z >> 31)
        }))
    }

    /// xoshiro256++
    #[inline]
    #[allow(clippy::should_implement_trait)]
    pub fn next(&mut self) -> u64 {
        let s = &mut self.0;
        let out = s[0].wrapping_add(s[3]).rotate_left(23).wrapping_add(s[0]);
        let t = s[1] << 17;
        s[2] ^= s[0];
        s[3] ^= s[1];
        s[1] ^= s[2];
        s[0] ^= s[3];
        s[2] ^= t;
        s[3] = s[3].rotate_left(45);
        out
    }

    /// Uniform in [0, 1).
    pub fn unit(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }

    /// Normal with mean zero and variance one (Box and Muller).
    pub fn normal(&mut self) -> f64 {
        let (a, b) = (1.0 - self.unit(), self.unit());
        (-2.0 * a.ln()).sqrt() * (std::f64::consts::TAU * b).cos()
    }

    /// Uniform in 0..n.
    #[inline]
    pub fn below(&mut self, n: usize) -> usize {
        ((self.next() as u128 * n as u128) >> 64) as usize
    }
}

/// Many categorical distributions of equal width, sampled in constant time (Vose's alias method).
pub struct Alias {
    k: usize,
    keep: Vec<u32>,
    other: Vec<u8>,
}

impl Alias {
    pub fn new(weights: &[f32], k: usize) -> Self {
        assert!(k <= 256 && weights.len().is_multiple_of(k));
        let mut keep = vec![u32::MAX; weights.len()];
        let mut other: Vec<u8> = (0..weights.len()).map(|i| (i % k) as u8).collect();
        for (row, w) in weights.chunks(k).enumerate() {
            let total: f64 = w.iter().map(|&x| x as f64).sum();
            if total <= 0.0 {
                continue; // an unreachable row stays uniform
            }
            let mut p: Vec<f64> = w.iter().map(|&x| x as f64 * k as f64 / total).collect();
            let (mut small, mut large): (Vec<usize>, Vec<usize>) = (0..k).partition(|&i| p[i] < 1.0);
            while let (Some(&s), Some(&l)) = (small.last(), large.last()) {
                small.pop();
                keep[row * k + s] = (p[s] * u32::MAX as f64) as u32;
                other[row * k + s] = l as u8;
                p[l] -= 1.0 - p[s];
                if p[l] < 1.0 {
                    large.pop();
                    small.push(l);
                }
            }
        }
        Alias { k, keep, other }
    }

    #[inline]
    pub fn sample(&self, row: usize, rng: &mut Rng) -> usize {
        let u = rng.next();
        let i = (((u >> 32) * self.k as u64) >> 32) as usize;
        let at = row * self.k + i;
        if u as u32 <= self.keep[at] {
            i
        } else {
            self.other[at] as usize
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn alias_matches_weights() {
        let w = [1.0, 0.0, 3.0, 6.0, 5.0, 5.0, 0.0, 0.0];
        let table = Alias::new(&w, 4);
        let mut rng = Rng::new(7, 0);
        for row in 0..2 {
            let mut seen = [0f64; 4];
            for _ in 0..200_000 {
                seen[table.sample(row, &mut rng)] += 1.0 / 200_000.0;
            }
            for i in 0..4 {
                assert!((seen[i] - w[row * 4 + i] as f64 / 10.0).abs() < 0.005, "{seen:?}");
                assert!(w[row * 4 + i] > 0.0 || seen[i] == 0.0);
            }
        }
    }

    #[test]
    fn streams_differ() {
        assert_ne!(Rng::new(1, 0).next(), Rng::new(1, 1).next());
        assert_eq!(Rng::new(1, 5).next(), Rng::new(1, 5).next());
    }
}
