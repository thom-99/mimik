//! Sequencing runs differ, and what differs hangs together: a run of poorer reads also has more errors. A model learned from
//! several runs writes their average. With the characters of these runs it can also behave like a run of its own.
//!
//! A character is a handful of numbers, measured against all training runs together by `benchmark/character.py`: how the shares
//! of good and poor reads and the lengths of reads or fragments are tilted, and how many more errors reads hold than their
//! quality tells. A new character is the average run plus a random blend of the distances of the known runs from it. The
//! blend is drawn once, so everything moves together as it does between real runs. Only small tables change, not the network.

use crate::illumina::{Illumina, CLEAN, LEVELS, SPANS};
use crate::long::{Long, READS};
use crate::model::Profile;
use crate::net::PARTS;
use crate::rng::Rng;

/// Fewer runs do not tell how runs differ.
pub const FEWEST: usize = 4;
/// Reads are drawn from streams of their own, which are numbers of blocks.
const STREAM: u64 = 0xC4A2_AC7E_2000_0000;

/// Numbers of a character. Two for the qualities of each mate, two for the fragments, then substitutions, insertions,
/// deletions and how coverage follows GC. Long reads have one mate and no GC.
pub fn numbers(profile: &Profile) -> usize {
    if matches!(profile, Profile::Illumina(_)) {
        10
    } else {
        7
    }
}

/// The character of a run that nobody has seen. Mean and covariance are those of the known runs, a little wider because both were
/// estimated from few runs. Nothing goes further beyond them than half their range, as nothing is known out there.
pub fn fresh(runs: &[Vec<f32>], seed: u64) -> Vec<f64> {
    let (n, mut rng) = (runs.len() as f64, Rng::new(seed, STREAM));
    let each = |f: &dyn Fn(f64, f64) -> f64, from: f64| -> Vec<f64> {
        (0..runs[0].len()).map(|j| runs.iter().fold(from, |a, r| f(a, r[j] as f64))).collect()
    };
    let (sum, low, high) = (each(&|a, x| a + x, 0.0), each(&f64::min, f64::INFINITY), each(&f64::max, f64::NEG_INFINITY));
    let mean: Vec<f64> = sum.iter().map(|x| x / n).collect();
    let spread = ((1.0 + 1.0 / n) / (n - 1.0)).sqrt();
    for _ in 0..1000 {
        let blend: Vec<f64> = runs.iter().map(|_| spread * rng.normal()).collect();
        let new: Vec<f64> = mean
            .iter()
            .enumerate()
            .map(|(j, m)| m + runs.iter().zip(&blend).map(|(r, b)| b * (r[j] as f64 - m)).sum::<f64>())
            .collect();
        if new.iter().zip(low.iter().zip(&high)).all(|(x, (l, h))| {
            let room = (h - l) / 2.0 + 1e-9;
            (l - room..=h + room).contains(x)
        }) {
            return new;
        }
    }
    mean
}

/// Tilts a histogram by a slope and a curvature in the logarithm, over the rank that each bin has in the `usual` one.
/// Its sum stays.
fn bent(table: &[f64], change: &[f64], usual: &[f64]) -> Vec<f64> {
    let (total, sum) = (usual.iter().sum::<f64>(), table.iter().sum::<f64>());
    let mut below = 0.0;
    let new: Vec<f64> = table
        .iter()
        .zip(usual)
        .map(|(t, u)| {
            let rank = 2.0 * (below + u / 2.0) / total - 1.0;
            below += u;
            t * (rank * change[0] + rank * rank * change[1]).exp()
        })
        .collect();
    let factor = sum / new.iter().sum::<f64>();
    new.iter().map(|x| x * factor).collect()
}

fn wide(x: &[f32]) -> Vec<f64> {
    x.iter().map(|&x| x as f64).collect()
}
fn narrow(x: &[f64]) -> Vec<f32> {
    x.iter().map(|&x| x as f32).collect()
}
fn scale(x: &mut [f32], by: f64, most: f64) {
    x.iter_mut().for_each(|x| *x = (*x as f64 * by).min(most) as f32)
}

/// Sums of the levels of either mate, [mate][level], over all fragment groups with these shares.
fn sides(level: &[f64], share: &[f64]) -> [Vec<f64>; 2] {
    let mut out = [vec![0.0; LEVELS], vec![0.0; LEVELS]];
    for (i, x) in level.iter().enumerate() {
        let x = x * share[i / (LEVELS * LEVELS)];
        out[0][i / LEVELS % LEVELS] += x;
        out[1][i % LEVELS] += x;
    }
    out
}

/// Classes of reads with `factor` times as many errors in all. Where classes say how many errors a read gets, no other table can
/// change that. Every level of quality is tilted alike, so better reads stay better.
fn crowded(clean: &[f64], factor: f64) -> Vec<f64> {
    let errors: Vec<f64> = (0..CLEAN).map(|i| if i < 3 { i as f64 } else { 1.5 * (i as f64 - 2.0).exp2() }).collect();
    let tilted = |s: f64| -> Vec<f64> {
        clean
            .chunks(CLEAN)
            .flat_map(|row| {
                let x: Vec<f64> = row.iter().zip(&errors).map(|(c, e)| c * (s * e.ln_1p()).exp()).collect();
                let sum: f64 = x.iter().sum();
                x.into_iter().map(move |x| x / sum)
            })
            .collect()
    };
    let count = |x: &[f64]| -> f64 { x.iter().enumerate().map(|(i, x)| x * errors[i % CLEAN]).sum() };
    let (wanted, mut low, mut high) = (factor * count(&tilted(0.0)), -3.0, 3.0);
    for _ in 0..50 {
        let middle = (low + high) / 2.0;
        if count(&tilted(middle)) < wanted {
            low = middle
        } else {
            high = middle
        }
    }
    tilted(low)
}

/// Gives a model this character.
pub fn dress(profile: &mut Profile, c: &[f64]) {
    match profile {
        Profile::Illumina(m) => short(m, c),
        Profile::Pacbio(m) | Profile::Nanopore(m) => long(m, c),
    }
}

fn short(m: &mut Illumina, c: &[f64]) {
    let mut share = vec![0.0; SPANS];
    for (i, &x) in m.insert.iter().enumerate() {
        share[crate::illumina::span(i)] += x as f64
    }
    let sum: f64 = share.iter().sum();
    share.iter_mut().for_each(|x| *x /= sum);
    let mut level: Vec<f64> = wide(&m.level)
        .chunks(LEVELS * LEVELS)
        .flat_map(|x| {
            let sum: f64 = x.iter().sum();
            x.iter().map(|x| x / sum).collect::<Vec<_>>()
        })
        .collect();
    let [one, two] = sides(&level, &share);
    let wanted = [bent(&one, &c[..2], &one), bent(&two, &c[2..4], &two)];
    // Both mates vary together. Changing one after the other would count twice what they share.
    for _ in 0..30 {
        for mate in 0..2 {
            let now = sides(&level, &share);
            let by: Vec<f64> = wanted[mate].iter().zip(&now[mate]).map(|(w, x)| w / x.max(1e-12)).collect();
            level.iter_mut().enumerate().for_each(|(i, x)| *x *= by[if mate == 0 { i / LEVELS % LEVELS } else { i % LEVELS }]);
        }
    }
    m.level = narrow(&level);
    let gc: Vec<f64> = m.gc.iter().enumerate().map(|(i, &x)| x as f64 * (c[9] * (i as f64 / 100.0 - 0.45)).exp()).collect();
    let most = gc.iter().cloned().fold(0.0, f64::max);
    m.gc = gc.iter().map(|x| (x / most) as f32).collect();
    let insert = wide(&m.insert);
    m.insert = narrow(&bent(&insert, &c[4..6], &insert));
    if m.exact {
        m.clean = narrow(&crowded(&wide(&m.clean), c[6].exp()))
    } else {
        scale(&mut m.lift, c[6].exp(), f64::MAX)
    }
    scale(&mut m.ins, c[7].exp(), 0.5);
    scale(&mut m.del, c[8].exp(), 0.5);
}

fn long(m: &mut Long, c: &[f64]) {
    let groups = wide(&m.groups);
    let usual: Vec<f64> = (0..READS).map(|i| groups.iter().skip(i).step_by(READS).sum()).collect();
    m.groups = groups.chunks(READS).flat_map(|x| narrow(&bent(x, &c[..2], &usual))).collect();
    let lengths = wide(&m.lengths);
    m.lengths = narrow(&bent(&lengths, &c[2..4], &lengths));
    outcomes(&mut m.odds, c);
}

/// Odds of the outcomes of a homopolymer run: three shorter ones, the exact one, three longer ones, then the right and
/// a wrong base, then none, one or more bases behind it.
fn outcomes(odds: &mut [f32], c: &[f64]) {
    let exact = PARTS[1] / 2;
    for row in odds.chunks_mut(PARTS[3]) {
        scale(&mut row[..exact], c[6].exp(), f64::MAX);
        scale(&mut row[exact + 1..PARTS[1]], c[5].exp(), f64::MAX);
        scale(&mut row[PARTS[1] + 1..PARTS[1] + 2], c[4].exp(), f64::MAX);
        scale(&mut row[PARTS[2] + 1..], c[5].exp(), f64::MAX);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::illumina::{entries, simulate::SLOTS, ADAPTER, EXTRAS, RUN};
    use crate::net::Net;

    /// Six runs in which the second number always is twice the first, and the third does not vary.
    fn runs() -> Vec<Vec<f32>> {
        [-0.3, -0.1, 0.0, 0.1, 0.1, 0.2f32].iter().map(|&x| vec![x, 2.0 * x, 0.5]).collect()
    }

    #[test]
    fn new_runs_vary_as_known_ones_do() {
        let runs = runs();
        assert_eq!(fresh(&runs, 5), fresh(&runs, 5));
        let new: Vec<Vec<f64>> = (0..4000).map(|seed| fresh(&runs, seed)).collect();
        for x in &new {
            assert!((x[1] - 2.0 * x[0]).abs() < 1e-6 && (x[2] - 0.5).abs() < 1e-6, "relationships hold in every run: {x:?}");
            assert!((-0.55..=0.45).contains(&x[0]));
        }
        let mean = new.iter().map(|x| x[0]).sum::<f64>() / new.len() as f64;
        let sd = (new.iter().map(|x| (x[0] - mean).powi(2)).sum::<f64>() / new.len() as f64).sqrt();
        // The known runs have a standard deviation of 0.179. New ones get 0.193, less what lies too far outside.
        assert!(mean.abs() < 0.015 && (0.16..0.2).contains(&sd), "{mean} {sd}");
        // Runs that do not differ give no other one.
        assert_eq!(fresh(&vec![vec![0.25, -1.0]; 4], 3), [0.25, -1.0]);
    }

    #[test]
    fn a_tilt_keeps_the_sum_and_moves_the_weight() {
        let x = [1.0, 2.0, 0.0, 4.0, 1.0];
        assert_eq!(bent(&x, &[0.0, 0.0], &x).to_vec(), x);
        let up = bent(&x, &[1.0, 0.0], &x);
        assert!((up.iter().sum::<f64>() - 8.0).abs() < 1e-12 && up[0] < 1.0 && up[4] > 1.0 && up[2] == 0.0);
        let out = bent(&x, &[0.0, 1.0], &x);
        assert!(out[0] > 1.0 && out[4] > 1.0 && out[1] + out[3] < 6.0);
    }

    #[test]
    fn classes_get_as_many_more_errors_as_asked() {
        let errors = |x: &[f64]| {
            x.iter()
                .enumerate()
                .map(|(i, x)| x * [0.0, 1.0, 2.0, 3.0, 6.0, 12.0, 24.0, 48.0, 96.0, 192.0][i % CLEAN])
                .sum::<f64>()
        };
        let clean: Vec<f64> = (0..3 * CLEAN).map(|i| 0.5f64.powi((i % CLEAN) as i32) + (i / CLEAN) as f64 * 0.01).collect();
        let usual = errors(&crowded(&clean, 1.0));
        for factor in [0.5, 1.0, 1.7] {
            let x = crowded(&clean, factor);
            assert!((errors(&x) / usual / factor - 1.0).abs() < 1e-9, "{factor}");
            assert!(x.chunks(CLEAN).all(|r| (r.iter().sum::<f64>() - 1.0).abs() < 1e-12));
        }
    }

    #[test]
    fn both_mates_get_their_qualities_at_once() {
        let mut insert = vec![0.0; 900];
        insert[50..].fill(1.0);
        let (table, fall) =
            (|n: usize| (0..2 * LEVELS * n).map(|i| (i % n == 0) as u8 as f32).collect::<Vec<f32>>(), crate::illumina::FALLS + 1);
        let mut m = Illumina {
            reads: 1,
            mean_identity: 1.0,
            adapter: ADAPTER.map(|a| a.to_vec()),
            net: Net::new(entries(50, 2), EXTRAS, 2, &mut Rng::new(1, 0)),
            lengths: vec![50],
            insert,
            gc: vec![0.5; 101],
            uneven: [0.0; 3],
            site: Default::default(),
            lift: [1.0; 2],
            tilt: vec![1.0; SLOTS * 2],
            level: Vec::new(),
            clean: table(CLEAN),
            fall: table(fall),
            alphabet: vec![2, 37],
            no_call: vec![0.0; 2],
            ins: vec![0.01; RUN],
            del: vec![0.01; RUN],
            ins_size: vec![1.0],
            del_size: vec![1.0],
            flaws: Vec::new(),
            exact: false,
            own: Vec::new(),
            due: Vec::new(),
            last: Vec::new(),
            pairs: Vec::new(),
            suits: Vec::new(),
            cuts: Vec::new(),
            numbers: Vec::new(),
            dark: Vec::new(),
            copies: 0.0,
            traps: Vec::new(),
        };
        // Mates agree, and long fragments are poorer.
        m.level = (0..SPANS * LEVELS * LEVELS)
            .map(|i| {
                let (s, a, b) = (i / (LEVELS * LEVELS), i / LEVELS % LEVELS, i % LEVELS);
                (-(a.abs_diff(b) as f32) / 8.0 - (s * a) as f32 / 100.0).exp()
            })
            .collect();
        let mut share = vec![0.0; SPANS];
        for (i, &x) in m.insert.iter().enumerate() {
            share[crate::illumina::span(i)] += x as f64 / m.insert.iter().sum::<f32>() as f64
        }
        let even = |m: &Illumina| {
            sides(
                &wide(&m.level)
                    .chunks(LEVELS * LEVELS)
                    .flat_map(|x| {
                        let s: f64 = x.iter().sum();
                        x.iter().map(move |x| x / s).collect::<Vec<_>>()
                    })
                    .collect::<Vec<_>>(),
                &share,
            )
        };
        let before = even(&m);
        let c = [0.8, 0.0, -0.5, 0.3, 0.0, 0.0, 0.0, 0.7, 60.0, 1.0];
        short(&mut m, &c);
        let after = sides(&wide(&m.level), &share);
        for (mate, change) in [(0, &c[..2]), (1, &c[2..4])] {
            for (x, y) in after[mate].iter().zip(bent(&before[mate], change, &before[mate])) {
                assert!((x - y).abs() < 1e-4, "{x} {y}")
            }
        }
        assert!(m.gc[60] > m.gc[40] && m.gc.iter().all(|x| (0.0..=1.0).contains(x)));
        assert!(m.del.iter().all(|&x| x <= 0.5) && m.check().is_ok());
    }

    #[test]
    fn errors_of_each_kind_change_apart() {
        let mut odds = vec![1.0; 2 * PARTS[3]];
        outcomes(&mut odds, &[0.0, 0.0, 0.0, 0.0, 2f64.ln(), 3f64.ln(), 5f64.ln()]);
        let row: Vec<f32> = odds[..PARTS[3]].iter().map(|x| x.round()).collect();
        assert_eq!(row, [5.0, 5.0, 5.0, 1.0, 3.0, 3.0, 3.0, 1.0, 2.0, 1.0, 1.0, 1.0, 3.0, 3.0]);
        assert_eq!(odds[..PARTS[3]], odds[PARTS[3]..]);
    }
}
