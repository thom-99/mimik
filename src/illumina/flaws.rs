//! Wrong bases that a molecule holds before it is read, from damage or copying. Both mates show them where they overlap,
//! with the qualities of right bases. Errors of the machine are not shared.

use crate::fasta::{code, complement};
use crate::rng::Rng;
use std::borrow::Cow;
use std::collections::{HashMap, HashSet};

/// Fewest shared errors that tell how frequent they are.
const LEAST: usize = 10;
/// Bases next to the ends of alignments that are not trusted.
pub const EDGE: usize = 5;
/// Quality from which a wrong base is hardly ever an error of the machine, given how many bases have each one. Poor bases of both
/// mates often show the same wrong one, as the machine errs towards the same neighbour. So only the better half counts.
pub fn good(seen: &[u64]) -> u8 {
    let (half, mut sum) = (seen.iter().sum::<u64>() / 2, 0);
    (seen
        .iter()
        .position(|x| {
            sum += x;
            sum > half
        })
        .unwrap_or(0) as u8)
        .max(30)
}

/// One mate as the other one needs it: aligned reference bases, which of them were read with good quality, and the wrong ones
/// among these by place.
pub struct Half {
    pub from: usize,
    pub good: Vec<bool>,
    pub wrong: Vec<(usize, u8)>,
}

impl Half {
    fn good(&self, p: usize) -> bool {
        self.good[p - self.from]
    }
}

/// Wrong bases among those of good quality.
#[derive(Default)]
pub struct Clear {
    wrong: f64,
    bases: f64,
}

impl Clear {
    pub fn add(&mut self, wrong: usize, bases: usize) {
        self.wrong += wrong as f64;
        self.bases += bases as f64;
    }

    /// With a few pseudo-events, so that two rates without events are alike.
    fn rate(&self, usual: f64) -> f64 {
        (self.wrong + 5.0) / (self.bases + 5.0 / usual)
    }
}

/// Errors that both mates of a fragment show with good quality, the bases that both read so, and all errors of good quality where
/// they overlap.
#[derive(Default)]
pub struct Shared {
    seen: Vec<(usize, usize, u8, u8)>,
    bases: [f64; 4],
    clear: Clear,
}

impl Shared {
    /// Compares two mates on a contig. `reference` gives known bases only.
    pub fn compare(&mut self, contig: usize, a: &Half, b: &Half, reference: impl Fn(usize) -> Option<usize>) {
        let inside = a.from.max(b.from) + EDGE..(a.from + a.good.len()).min(b.from + b.good.len()).saturating_sub(EDGE);
        for p in inside.clone().filter(|&p| a.good(p) && b.good(p)) {
            if let Some(x) = reference(p) {
                self.bases[x] += 1.0
            }
        }
        for mate in [a, b] {
            self.clear.add(
                mate.wrong.iter().filter(|x| inside.contains(&x.0)).count(),
                inside.clone().filter(|&p| mate.good(p)).count(),
            );
        }
        for &(p, called) in a.wrong.iter().filter(|x| inside.contains(&x.0) && b.wrong.contains(x)) {
            if let Some(x) = reference(p) {
                self.seen.push((contig, p, x as u8, code(called) as u8))
            }
        }
    }

    /// Chance of every base to stand as another one in the molecule, [base][other]. Empty when too little was seen. Only short
    /// fragments have overlapping mates, and they are damaged more often than others. `all` holds the errors of good quality in
    /// all reads and tells how much more often.
    pub fn learn(mut self, all: &Clear) -> Vec<f32> {
        let usual = (self.clear.wrong + 1.0) / (self.clear.bases + 1.0);
        let short = (all.rate(usual) / self.clear.rate(usual)).min(1.0);
        // What several fragments show belongs to the sample.
        let mut fragments: HashMap<(usize, usize, u8), usize> = HashMap::new();
        for x in &self.seen {
            *fragments.entry((x.0, x.1, x.3)).or_default() += 1
        }
        let several: HashSet<_> = fragments.into_iter().filter(|x| x.1 > 1).map(|x| x.0).collect();
        self.seen.retain(|x| !several.contains(&(x.0, x.1, x.3)));
        if self.seen.len() < LEAST {
            return Vec::new();
        }
        // Either strand is read as often as the other, so a change and its complement are one.
        let (mut n, mut of) = ([[0f64; 4]; 4], [0f64; 4]);
        for x in &self.seen {
            for (a, b) in [(x.2, x.3), (3 - x.2, 3 - x.3)] {
                n[a as usize][b as usize] += 1.0
            }
        }
        for i in 0..4 {
            of[i] = self.bases[i] + self.bases[3 - i]
        }
        let usual = 2.0 * self.seen.len() as f64 / (3.0 * of.iter().sum::<f64>());
        // Rare changes lean on the mean of all.
        (0..16)
            .map(|i| if i / 4 == i % 4 { 0.0 } else { (short * (n[i / 4][i % 4] + 5.0) / (of[i / 4] + 5.0 / usual)) as f32 })
            .collect()
    }
}

/// Flaws are read with any quality, as right bases are. So they cannot be more frequent than errors are among the bases
/// of that quality which has the fewest. `seen` holds wrong bases and all bases by mate and quality. Both mates may err
/// alike, and where they often do, what they share is more than the flaws.
pub fn limit(flaws: &mut [f32], seen: &[[u64; 2]]) {
    let usual = flaws.iter().sum::<f32>() as f64 / 4.0;
    // A value counts if it is not by chance that it has few errors.
    let rates = seen.iter().filter(|x| x[1] as f64 * usual >= 100.0).map(|x| (x[0] as f64 + (x[0] as f64).sqrt()) / x[1] as f64);
    let least = rates.fold(f64::INFINITY, f64::min);
    if least < usual {
        flaws.iter_mut().for_each(|x| *x *= (least / usual) as f32)
    }
}

pub fn check(flaws: &[f32]) -> bool {
    flaws.is_empty() || flaws.len() == 16 && flaws.iter().all(|x| (0.0..0.01).contains(x))
}

/// The molecule with its flaws, and those as place and true base. Most molecules have none, and models without flaws spend no
/// random number.
pub fn molecule<'a>(source: &'a [u8], flaws: &[f32], rng: &mut Rng, list: &mut Vec<(usize, u8)>) -> Cow<'a, [u8]> {
    list.clear();
    let mut out = Cow::Borrowed(source);
    let most = flaws.chunks(4).map(|x| x.iter().sum::<f32>()).fold(0.0, f32::max) as f64;
    if most <= 0.0 {
        return out;
    }
    let mut at = 0;
    loop {
        at += (-(1.0 - rng.unit()).ln() / most) as usize;
        if at >= source.len() {
            return out;
        }
        let b = code(source[at]);
        if b < 4 {
            let mut left = rng.unit() * most;
            if let Some(new) = (0..4).find(|&i| {
                left -= flaws[b * 4 + i] as f64;
                left < 0.0
            }) {
                list.push((at, source[at]));
                out.to_mut()[at] = b"ACGT"[new];
            }
        }
        at += 1;
    }
}

/// Class of a read by the errors of the machine alone. Classes were learned from all errors, and a read holds `flaws` that the
/// machine did not make. `share` gives the reads of its level with no and with one error, `flawed` all reads with a flaw.
pub fn rest(class: usize, flaws: usize, share: [f32; 2], flawed: f64, rng: &mut Rng) -> usize {
    match class {
        1 | 2 if flaws > 0 => class.saturating_sub(flaws),
        // A flaw in a read of class 0 makes it one with an error, for which another such read has to go.
        1 if rng.unit() * share[1] as f64 * (1.0 - flawed) < flawed * share[0] as f64 => 0,
        _ => class,
    }
}

/// Factors by cycle for the odds of an error of the machine, for reads with one and with two errors. The network
/// learned where all errors of such reads stand. Flaws stand anywhere, the machine errs late, and writing both without
/// a correction would give too many early errors. `seen` counts the errors of these reads by cycle and keeps those of
/// the machine, `reads` counts those with no, one and two errors, and `flawed` is the share of reads with a flaw.
pub fn own(seen: [&mut [f64]; 2], reads: [f64; 3], flawed: f64) -> Vec<f32> {
    // How many errors of these reads are flaws follows from the reads with one error of the machine less.
    let one = (flawed / (1.0 - flawed) * reads[0] / reads[1].max(1.0)).min(0.95);
    let two = (0.5 * flawed / (1.0 - flawed) * (1.0 - one) * reads[1] / reads[2].max(1.0)).min(0.95);
    seen.into_iter()
        .zip([one, two])
        .flat_map(|(seen, share)| {
            let (n, all) = (seen.len(), seen.iter().sum::<f64>().max(1.0));
            let even = share * all / n as f64;
            let near = |c: usize| {
                let x = &seen[c.saturating_sub(n / 30)..(c + n / 30 + 1).min(n)];
                (x.iter().sum::<f64>() + 1.0) / x.len() as f64
            };
            let left: Vec<f64> = (0..n).map(|c| (1.0 - even / near(c)).max(0.05)).collect();
            let rest = seen.iter().zip(&left).map(|(x, y)| x * y).sum::<f64>().max(1e-9);
            // The network gives the chance of an error now if none came before, so what is still to come counts as well.
            let (mut a, mut b) = (0.0, 0.0);
            (0..n)
                .map(|c| {
                    let factor = left[c] * all / rest * (1.0 - a + 0.01) / (1.0 - b + 0.01);
                    (a, b) = (a + seen[c] / all, b + seen[c] * left[c] / rest);
                    seen[c] *= left[c];
                    factor.clamp(0.02, 20.0) as f32
                })
                .collect::<Vec<_>>()
        })
        .collect()
}

/// Moves the factors of `own` half way towards errors at the same cycles as in real reads. An error that comes too
/// rarely is still owed at the end, so without this too many would gather in the last cycle.
pub fn place(factors: &mut [f32], real: &[f64], written: &[f64]) {
    let end = factors.len() - 1;
    let shares = |x: &[f64]| {
        let near = |c: usize| {
            let x = &x[c.saturating_sub(end / 30)..(c + end / 30 + 1).min(end)];
            (x.iter().sum::<f64>() + 1.0) / x.len() as f64
        };
        let mut to_come = x[end] + 1.0;
        let mut out: Vec<f64> = (0..end)
            .rev()
            .map(|c| {
                to_come += near(c);
                near(c) / to_come
            })
            .collect();
        out.reverse();
        out
    };
    for ((f, a), b) in factors.iter_mut().zip(shares(real)).zip(shares(written)) {
        *f = (*f * (a / b).sqrt() as f32).clamp(0.02, 50.0)
    }
}

/// Flaws as a read of either strand meets them, by place from its first base.
pub fn along(list: &[(usize, u8)], size: usize, plus: bool) -> Vec<(usize, u8)> {
    list.iter().map(|&(p, b)| if plus { (p, b) } else { (size - 1 - p, complement(b)) }).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn flaws_are_learned_back() {
        let mut rng = Rng::new(1, 0);
        let genome: Vec<u8> = (0..2_000_000).map(|_| b"ACGT"[rng.below(4)]).collect();
        // Oxidised G is read as T, on the other strand C as A.
        let mut flaws = vec![1e-5f32; 16];
        for i in 0..4 {
            flaws[i * 5] = 0.0
        }
        (flaws[4], flaws[11]) = (1e-3, 1e-3);
        let (mut shared, mut list) = (Shared::default(), Vec::new());
        for i in 0..20_000 {
            let from = rng.below(genome.len() - 200);
            let m = molecule(&genome[from..from + 200], &flaws, &mut rng, &mut list);
            assert!(list.iter().all(|&(p, b)| genome[from + p] == b && m[p] != b));
            let mut half = || {
                let mut wrong: Vec<(usize, u8)> = list.iter().map(|&(p, _)| (from + p, m[p])).collect();
                // The machine errs on its own, and a variant at one place is in every molecule.
                let own = from + rng.below(200);
                if !wrong.iter().any(|x| x.0 == own) {
                    wrong.push((own, b"ACGT"[(code(genome[own]) + 1 + rng.below(3)) % 4]))
                }
                if (from..from + 200).contains(&1_000_000) {
                    wrong.push((1_000_000, if genome[1_000_000] == b'T' { b'G' } else { b'T' }))
                }
                Half { from, good: vec![true; 200], wrong }
            };
            let (a, b) = (half(), half());
            shared.compare(0, &a, &b, |p| Some(code(genome[p])));
            assert!(i > 0 || shared.bases.iter().sum::<f64>() == 190.0);
        }
        let found = shared.learn(&Clear { wrong: 1e5, bases: 1e6 });
        assert!(
            check(&found) && (found[4] / 1e-3 - 1.0).abs() < 0.15 && found[4] == found[11] && found[1] < 1e-4 && found[0] == 0.0,
            "{found:?}"
        );
        assert!(Shared::default().learn(&Clear::default()).is_empty());
    }

    #[test]
    fn the_better_half_of_all_bases_is_good() {
        let seen = |x: &[(usize, u64)]| {
            let mut out = [0; 94];
            x.iter().for_each(|x| out[x.0] = x.1);
            good(&out)
        };
        assert_eq!(
            [
                seen(&[(12, 10), (30, 15), (37, 20), (38, 40)]),
                seen(&[(2, 5), (12, 10), (24, 10), (40, 90)]),
                seen(&[(2, 50), (12, 10), (24, 10), (40, 20)])
            ],
            [37, 40, 30]
        );
    }

    #[test]
    fn flaws_are_no_more_frequent_than_the_rarest_errors() {
        let flaws = |seen: &[[u64; 2]]| {
            let mut x = vec![1e-4f32; 16];
            limit(&mut x, seen);
            x.iter().sum::<f32>() / 4.0
        };
        // 400 in a million. Bases of one quality are wrong 200 times in a million, others more often.
        assert!((flaws(&[[2000, 10_000_000], [9000, 10_000_000], [0, 0]]) / 2.04e-4 - 1.0).abs() < 0.01);
        assert!((flaws(&[[5000, 10_000_000], [9000, 10_000_000]]) / 4e-4 - 1.0).abs() < 1e-4);
        // Too few bases of a quality tell nothing.
        assert!((flaws(&[[0, 10_000], [9000, 10_000_000]]) / 4e-4 - 1.0).abs() < 1e-4);
        limit(&mut [], &[]);
    }

    #[test]
    fn overlaps_do_not_set_the_rate_of_all_reads() {
        // Every fifth pair shares an error of good quality. Half of the bases are poor in one mate, and errors there do
        // not count.
        let shared = |poor: bool| {
            let mut s = Shared::default();
            for i in 0..10_000usize {
                let shows = i % 5 == 0;
                let half = |good: Vec<bool>| Half {
                    from: i,
                    wrong: if shows && good[50] { vec![(i + 50, b'T')] } else { Vec::new() },
                    good,
                };
                s.compare(0, &half(vec![true; 110]), &half((0..110).map(|p| !poor || (p + i / 5) % 2 == 0).collect()), |_| {
                    Some(0)
                });
            }
            s
        };
        let rate = |s: Shared, wrong: f64| s.learn(&Clear { wrong, bases: 1e8 })[3] as f64;
        // 2,000 errors in 1,000,000 bases that both mates read. All reads show as many, or half as many.
        assert!((rate(shared(false), 2e5) / 2e-3 - 1.0).abs() < 0.01 && (rate(shared(false), 1e5) / 1e-3 - 1.0).abs() < 0.01);
        assert!((rate(shared(true), 2e5) / 2e-3 - 1.0).abs() < 0.03, "{}", rate(shared(true), 2e5));
        // More errors in all reads come from false alignments and add nothing.
        assert!((rate(shared(false), 9e5) / 2e-3 - 1.0).abs() < 0.01);
    }

    #[test]
    fn as_many_reads_have_one_error_as_were_seen() {
        let mut rng = Rng::new(6, 0);
        let (one, flawed) = (0.08, 0.03);
        let mut n = [0usize; 3];
        for _ in 0..200_000 {
            let class = if rng.unit() < one { 1 } else { 0 };
            let flaws = (rng.unit() < flawed) as usize;
            n[rest(class, flaws, [1.0 - one as f32, one as f32], flawed, &mut rng) + flaws] += 1;
        }
        assert!((n[1] as f64 / 200_000.0 - one).abs() < 0.002 && n[2] == 0, "{n:?}");
        assert_eq!(
            (rest(2, 1, [0.9, 0.1], 0.1, &mut rng), rest(5, 1, [0.9, 0.1], 0.1, &mut rng), rest(0, 1, [0.9, 0.1], 0.1, &mut rng)),
            (1, 5, 0)
        );
    }

    #[test]
    fn errors_of_machine_and_molecule_stand_where_all_were_seen() {
        // Reads of 100 cycles. Machine errors grow towards the end, flaws stand anywhere.
        let (n, flawed, single) = (100, 0.04, 0.08);
        let machine: Vec<f64> = (0..n).map(|c| (c as f64 / 25.0).exp()).collect();
        let sum: f64 = machine.iter().sum();
        let ones = 1e6 * (single * (1.0 - flawed) + (1.0 - single) * flawed);
        let seen: Vec<f64> =
            machine.iter().map(|x| 1e6 * (single * (1.0 - flawed) * x / sum + (1.0 - single) * flawed / n as f64)).collect();
        let (mut one, mut two) = (seen.clone(), seen.clone());
        let f = own([&mut one, &mut two], [1e6 * (1.0 - single) * (1.0 - flawed), ones, 1e4], flawed);
        assert!((one[80] / one[79] - machine[80] / machine[79]).abs() < 0.02 && one[0] < 0.6 * seen[0]);
        assert_eq!(f.len(), 2 * n);
        // What a network that learned all errors writes with the factors.
        let (mut left, mut before, mut early, mut late) = (1.0, 0.0, 0.0, 0.0);
        for c in 0..n {
            let chance = (seen[c] / ones / (1.0f64 - before).max(1e-9) * f[c] as f64).min(1.0);
            if c < 30 {
                early += left * chance
            } else if c >= 70 {
                late += left * chance
            }
            (left, before) = (left * (1.0 - chance), before + seen[c] / ones);
        }
        let real = |r: std::ops::Range<usize>| machine[r].iter().sum::<f64>() / sum;
        assert!(
            (early - real(0..30)).abs() < 0.02 && (late - real(70..100)).abs() < 0.03 && left < 0.02,
            "{early} {} {late} {} {left}",
            real(0..30),
            real(70..100)
        );
        // Without flaws nothing changes.
        assert!(own([&mut seen.clone(), &mut seen.clone()], [1e6, ones, 1e4], 0.0).iter().all(|x| (x - 1.0).abs() < 1e-6));
    }

    #[test]
    fn owed_errors_do_not_gather_in_the_last_cycle() {
        // The network gives two thirds of the right chance everywhere, and the last cycle takes what is left.
        let n = 100;
        let real: Vec<f64> = (0..n).map(|c| if c + 1 == n { 5e3 } else { 100.0 * (c as f64 / 25.0).exp() }).collect();
        let write = |f: &[f32]| {
            let (mut left, mut to_come) = (real.iter().sum::<f64>(), real.iter().sum::<f64>());
            (0..n)
                .map(|c| {
                    let x = if c + 1 == n { left } else { left * (real[c] / to_come * 0.66 * f[c] as f64).min(1.0) };
                    (left, to_come) = (left - x, to_come - real[c]);
                    x
                })
                .collect::<Vec<_>>()
        };
        let mut f = vec![1.0; n];
        assert!(write(&f)[n - 1] > 2.0 * real[n - 1]);
        for _ in 0..8 {
            let x = write(&f);
            place(&mut f, &real, &x)
        }
        let x = write(&f);
        assert!(
            (x[n - 1] / real[n - 1] - 1.0).abs() < 0.03 && (x[50] / real[50] - 1.0).abs() < 0.03,
            "{} {}",
            x[n - 1] / real[n - 1],
            x[50] / real[50]
        );
    }

    #[test]
    fn both_strands_meet_a_flaw_at_the_same_base() {
        assert_eq!(along(&[(1, b'C')], 10, true), [(1, b'C')]);
        assert_eq!(along(&[(1, b'C')], 10, false), [(8, b'G')]);
        let (mut a, mut b, mut list) = (Rng::new(3, 0), Rng::new(3, 0), vec![(3, b'A')]);
        assert!(matches!(molecule(b"ACGT", &[], &mut a, &mut list), Cow::Borrowed(_)) && list.is_empty());
        assert_eq!(a.next(), b.next());
    }
}
