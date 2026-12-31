//! Some sequences are harder to read than others, and their reads are poorer from the first cycle to the last. So the
//! letters of a molecule say something about which quality course its reads take.
//!
//! The grades of real pairs are foretold from the three-letter words in either half of both reads, by linear
//! regression. Several courses are then drawn for every molecule, and one of them is taken with a chance that follows
//! how much more likely the course is with these letters than with any. So the courses of all molecules together stay
//! as they were learned.

use super::{COURSE, GRADES, PAIR, SEGMENTS};
use crate::fasta::code;

/// Words of three letters in each half of both reads.
pub const LETTERS: usize = 4 * 64;
/// Grades of a pair.
const WAYS: usize = 2 * SEGMENTS;
/// Numbers that a model keeps: the score of every grade, how scores go together, and the pull of the letters with a constant.
pub const SIZE: usize = WAYS * (GRADES + WAYS + LETTERS + 1);
/// Courses that are drawn for a molecule.
pub const TRIES: usize = 16;

/// Words of three letters in the reads of a molecule. Read one comes from its left end if it is `forward`.
pub fn letters(molecule: &[u8], forward: bool, cycles: usize) -> [u8; LETTERS] {
    let mut out = [0u8; LETTERS];
    for mate in 0..2 {
        let (mut word, mut known) = (0, 0);
        for i in 0..cycles.min(molecule.len()) {
            let b = if forward == (mate == 0) {
                code(molecule[i])
            } else {
                let b = code(molecule[molecule.len() - 1 - i]);
                if b < 4 {
                    3 - b
                } else {
                    b
                }
            };
            if b > 3 {
                known = 0;
                continue;
            }
            (word, known) = ((word * 4 + b) % 64, known + 1);
            if known >= 3 {
                let x = &mut out[(2 * mate + 2 * i / cycles) * 64 + word];
                *x = x.saturating_add(1)
            }
        }
    }
    out
}

/// The grades in a pair as kept by a model.
fn grades(pair: &[u8]) -> impl Iterator<Item = usize> + '_ {
    pair[2..].chunks(COURSE).flat_map(|x| x[1..].iter().map(|&g| g as usize))
}

/// How the letters of one molecule pull at every grade.
pub fn pull(m: &[f32], letters: &[u8; LETTERS]) -> [f32; WAYS] {
    let rows = &m[WAYS * (GRADES + WAYS)..];
    std::array::from_fn(|w| {
        let row = &rows[w * (LETTERS + 1)..][..LETTERS + 1];
        row[LETTERS] + row.iter().zip(letters).map(|(a, &n)| a * n as f32).sum::<f32>()
    })
}

/// How many times more likely a pair is with these letters than with any.
pub fn weight(m: &[f32], pull: &[f32; WAYS], pair: &[u8]) -> f64 {
    let mut y = [0f32; WAYS];
    for (w, g) in grades(pair).enumerate() {
        y[w] = m[w * GRADES + g]
    }
    let ties = &m[WAYS * GRADES..];
    let sum: f32 = (0..WAYS).map(|i| y[i] * (pull[i] + (0..WAYS).map(|j| ties[i * WAYS + j] * y[j]).sum::<f32>())).sum();
    (sum.clamp(-30.0, 30.0) as f64).exp()
}

pub fn check(m: &[f32]) -> bool {
    m.iter().all(|x| x.abs() < 1e4)
}

/// Solves a · x = b for a symmetric positive matrix of size n and every column of b, which is replaced.
fn solve(mut a: Vec<f64>, n: usize, b: &mut [f64]) {
    let k = b.len() / n;
    for i in 0..n {
        for j in 0..=i {
            let sum: f64 = (0..j).map(|l| a[i * n + l] * a[j * n + l]).sum();
            a[i * n + j] = if i == j { (a[i * n + i] - sum).max(1e-12).sqrt() } else { (a[i * n + j] - sum) / a[j * n + j] };
        }
    }
    for c in 0..k {
        for i in 0..n {
            let sum: f64 = (0..i).map(|l| a[i * n + l] * b[l * k + c]).sum();
            b[i * k + c] = (b[i * k + c] - sum) / a[i * n + i]
        }
        for i in (0..n).rev() {
            let sum: f64 = (i + 1..n).map(|l| a[l * n + i] * b[l * k + c]).sum();
            b[i * k + c] = (b[i * k + c] - sum) / a[i * n + i]
        }
    }
}

/// The point below which this share of a normal distribution lies.
fn normal(share: f64) -> f64 {
    // The logistic curve is close enough for a score, and so scaled that its spread is 1.
    (share / (1.0 - share)).ln() * 3f64.sqrt() / std::f64::consts::PI
}

/// A real pair, the sequence it lies on, and its letters.
pub struct Known {
    pub pair: [u8; PAIR],
    pub contig: u32,
    pub letters: [u8; LETTERS],
}

/// Learns from real pairs. Too few of them tell nothing, and every course suits then.
pub fn learn(known: &[Known]) -> Vec<f32> {
    let mut out = vec![0f32; SIZE];
    let n = known.len();
    if n < 8 * LETTERS {
        return out;
    }
    let mut seen = vec![0f64; WAYS * GRADES];
    for x in known {
        for (w, g) in grades(&x.pair).enumerate() {
            seen[w * GRADES + g] += 1.0
        }
    }
    for (scores, seen) in out.chunks_mut(GRADES).zip(seen.chunks(GRADES)) {
        let mut below = 0.0;
        for (s, x) in scores.iter_mut().zip(seen) {
            *s = normal((below + x / 2.0 + 0.5) / (n as f64 + 1.0)) as f32;
            below += x
        }
    }
    // Sequences, and the runs they come from, differ in much else, so letters are compared within each.
    let contigs = known.iter().map(|x| x.contig).max().unwrap() as usize + 1;
    let (mut mean, mut count) = (vec![0f64; contigs * LETTERS], vec![0f64; contigs]);
    for x in known {
        count[x.contig as usize] += 1.0;
        mean[x.contig as usize * LETTERS..].iter_mut().zip(&x.letters).for_each(|(m, &v)| *m += v as f64);
    }
    let usual: Vec<f64> = (0..LETTERS).map(|j| mean.iter().skip(j).step_by(LETTERS).sum::<f64>() / n as f64).collect();
    mean.chunks_mut(LETTERS).zip(&count).for_each(|(m, c)| m.iter_mut().for_each(|x| *x /= c.max(1.0)));
    let y: Vec<[f64; WAYS]> = {
        let mut y: Vec<[f64; WAYS]> = known
            .iter()
            .map(|x| {
                let mut y = [0.0; WAYS];
                grades(&x.pair).enumerate().for_each(|(w, g)| y[w] = out[w * GRADES + g] as f64);
                y
            })
            .collect();
        for w in 0..WAYS {
            let mean = y.iter().map(|y| y[w]).sum::<f64>() / n as f64;
            y.iter_mut().for_each(|y| y[w] -= mean)
        }
        y
    };
    let from_mean = |x: &Known| -> Vec<f64> {
        mean[x.contig as usize * LETTERS..].iter().zip(&x.letters).map(|(m, &v)| v as f64 - m).collect()
    };
    let (mut xx, mut xy) = (vec![0f64; LETTERS * LETTERS], vec![0f64; LETTERS * WAYS]);
    for (x, y) in known.iter().zip(&y) {
        let x = from_mean(x);
        for (i, a) in x.iter().enumerate() {
            xx[i * LETTERS..=i * LETTERS + i].iter_mut().zip(&x).for_each(|(s, b)| *s += a * b);
            xy[i * WAYS..(i + 1) * WAYS].iter_mut().zip(y).for_each(|(s, b)| *s += a * b);
        }
    }
    // Words that are rare tell little, so all weights are held back a little.
    for i in 0..LETTERS {
        xx[i * LETTERS + i] = 1.01 * xx[i * LETTERS + i] + 1.0
    }
    solve(xx, LETTERS, &mut xy);
    // What the letters foretell, and what they leave open.
    let (mut told, mut open) = (vec![0f64; WAYS * WAYS], vec![0f64; WAYS * WAYS]);
    for (x, y) in known.iter().zip(&y) {
        let mut u = [0f64; WAYS];
        for (a, row) in from_mean(x).iter().zip(xy.chunks(WAYS)) {
            u.iter_mut().zip(row).for_each(|(u, w)| *u += a * w)
        }
        for i in 0..WAYS {
            for j in 0..WAYS {
                told[i * WAYS + j] += u[i] * u[j] / n as f64;
                open[i * WAYS + j] += (y[i] - u[i]) * (y[j] - u[j]) / n as f64
            }
        }
    }
    for i in 0..WAYS {
        open[i * WAYS + i] += 0.01
    }
    let inverse = |a: Vec<f64>| {
        let mut one = vec![0f64; WAYS * WAYS];
        (0..WAYS).for_each(|i| one[i * WAYS + i] = 1.0);
        solve(a, WAYS, &mut one);
        one
    };
    let any = inverse(open.iter().zip(&told).map(|(a, b)| a + b).collect());
    let given = inverse(open);
    for i in 0..WAYS {
        for j in 0..WAYS {
            out[WAYS * GRADES + i * WAYS + j] = ((any[i * WAYS + j] - given[i * WAYS + j]) / 2.0) as f32
        }
        let row = &mut out[WAYS * (GRADES + WAYS) + i * (LETTERS + 1)..][..LETTERS + 1];
        for l in 0..LETTERS {
            let w: f64 = (0..WAYS).map(|j| given[i * WAYS + j] * xy[l * WAYS + j]).sum();
            row[l] = w as f32;
            row[LETTERS] -= (w * usual[l]) as f32;
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rng::Rng;

    #[test]
    fn words_are_counted_as_they_are_read() {
        // Read one from the left end reads GATTAC, read two from the other strand of the right end CTGTAA.
        let (a, b) = (letters(b"GATTACAG", true, 6), letters(b"GATTACAG", false, 6));
        let word = |x: &[u8; 3]| x.iter().fold(0, |w, &b| w * 4 + code(b));
        for (mate, half, w) in [
            (0, 0, b"GAT"),
            (0, 1, b"ATT"),
            (0, 1, b"TTA"),
            (0, 1, b"TAC"),
            (1, 0, b"CTG"),
            (1, 1, b"TGT"),
            (1, 1, b"GTA"),
            (1, 1, b"TAA"),
        ] {
            assert_eq!([a[(2 * mate + half) * 64 + word(w)], b[(2 * (1 - mate) + half) * 64 + word(w)]], [1, 1]);
        }
        assert_eq!(
            [a.iter().map(|&x| x as u32).sum::<u32>(), letters(b"GATNACAG", true, 6).iter().map(|&x| x as u32).sum()],
            [8, 3]
        );
    }

    #[test]
    fn courses_follow_the_letters_and_stay_the_same_in_all() {
        let mut rng = Rng::new(3, 0);
        // Reads with more G are poorer. Two sequences of other runs, one with better reads for no reason that letters could tell.
        let draw = |rng: &mut Rng, contig: usize| {
            let rich = rng.unit();
            let s: Vec<u8> = (0..200).map(|_| if rng.unit() < 0.4 * rich { b'G' } else { b"ACGT"[rng.below(4)] }).collect();
            (letters(&s, true, 60), rich - 0.5, contig)
        };
        let course = |rng: &mut Rng, g: f64| {
            let mut p = [0u8; PAIR];
            let read = rng.normal();
            for i in 0..WAYS {
                p[2 + i / SEGMENTS * COURSE + 1 + i % SEGMENTS] = (8.0 + g + 2.0 * read + rng.normal()).clamp(0.0, 15.0) as u8
            }
            p
        };
        let known: Vec<Known> = (0..20_000)
            .map(|i| {
                let (letters, g, contig) = draw(&mut rng, i % 2);
                Known { pair: course(&mut rng, 3.0 * contig as f64 - 6.0 * g), contig: contig as u32, letters }
            })
            .collect();
        let m = learn(&known);
        assert!(check(&m) && m.len() == SIZE);
        let height = |p: &[u8]| grades(p).sum::<usize>() as f64 / WAYS as f64;
        let mut new = Vec::new();
        for i in 0..20_000 {
            let (letters, g, _) = draw(&mut rng, i % 2);
            let (pull, mut sum, mut best) = (pull(&m, &letters), 0.0, 0);
            for _ in 0..TRIES {
                let k = rng.below(known.len());
                let w = weight(&m, &pull, &known[k].pair);
                sum += w;
                if rng.unit() * sum < w {
                    best = k
                }
            }
            new.push((g, height(&known[best].pair)));
        }
        let stats = |x: &[(f64, f64)]| {
            let n = x.len() as f64;
            let (a, b) = (x.iter().map(|x| x.0).sum::<f64>() / n, x.iter().map(|x| x.1).sum::<f64>() / n);
            let (c, v, w) = x.iter().fold((0.0, 0.0, 0.0), |s, x| {
                (s.0 + (x.0 - a) * (x.1 - b) / n, s.1 + (x.0 - a).powi(2) / n, s.2 + (x.1 - b).powi(2) / n)
            });
            (b, w.sqrt(), c / v)
        };
        let old: Vec<(f64, f64)> = known.iter().map(|x| (0.0, height(&x.pair))).collect();
        let ((mean, spread, _), (mean2, spread2, slope)) = (stats(&old), stats(&new));
        assert!((mean - mean2).abs() < 0.15 && (spread / spread2 - 1.0).abs() < 0.05, "{mean} {mean2} {spread} {spread2}");
        // Grades that end at 0 and 15, and words that show the share of G only roughly, take some of the slope of 6.
        assert!((-6.0..-3.5).contains(&slope), "{slope}");
        // Too few pairs tell nothing.
        let nothing = learn(&known[..100]);
        assert!(weight(&nothing, &pull(&nothing, &known[0].letters), &known[0].pair) == 1.0);
    }
}
