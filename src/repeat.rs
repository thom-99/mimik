//! Repeats of short units, such as CACACACA. Every machine reads long ones worse, and what matters is their whole length, which no
//! window of a few neighbours shows.

use noodles::sam::alignment::record::cigar::op::Kind;

/// Longest unit.
const UNIT: usize = 6;
/// Classes by total length in bases, for runs of one base and for longer units.
const RUNS: [usize; 5] = [5, 7, 9, 12, 16];
const LONG: [usize; 5] = [6, 9, 12, 18, 28];
/// Units of one, two, three, four and more bases, five lengths, and the start, the inside and the end of a repeat. The last kind
/// is no repeat.
pub const KINDS: usize = 5 * 5 * 3 + 1;
pub const NONE: u8 = KINDS as u8 - 1;

/// The kind of place that every base stands in, from the longest repeat around it. A repeat has at least three units, and a
/// run of one base at least five. `runs` tells whether those count.
pub fn mark(seq: &[u8], runs: bool, out: &mut Vec<u8>) {
    out.clear();
    out.resize(seq.len(), NONE);
    let mut longest = vec![0u32; seq.len()];
    for unit in if runs { 1 } else { 2 }..=UNIT {
        let edges = if unit == 1 { &RUNS } else { &LONG };
        let mut at = unit;
        while at < seq.len() {
            if seq[at] != seq[at - unit] || seq[at] == b'N' { at += 1; continue }
            let start = at - unit;
            while at < seq.len() && seq[at] == seq[at - unit] { at += 1 }
            let size = at - start;
            // A run of one base repeats units of every length.
            if size < edges[0].max(3 * unit) || unit > 1 && seq[start..start + unit].iter().all(|&b| b == seq[start]) { continue }
            let class = edges.iter().rposition(|&x| size >= x).unwrap_or(0);
            for i in 0..size {
                if longest[start + i] >= size as u32 { continue }
                longest[start + i] = size as u32;
                let place = if i < (2 * unit).max(4) { 0 } else if i + unit >= size { 2 } else { 1 };
                out[start + i] = (((unit - 1).min(4) * 5 + class) * 3 + place) as u8;
            }
        }
    }
}

/// Repeats of two letters whose length a machine gets wrong by whole units: classes by length in bases, and changes from
/// `-MOST` to `MOST` units.
pub const PAIRS: [usize; 6] = [9, 12, 16, 20, 28, 40];
pub const MOST: usize = 8;
pub const CHANGES: usize = 2 * MOST + 1;

/// Start and end of every repeat of two different letters of at least the first class.
pub fn pairs(seq: &[u8]) -> Vec<(usize, usize)> {
    let (mut out, mut at) = (Vec::new(), 2);
    while at < seq.len() {
        let start = at - 2;
        while at < seq.len() && seq[at] == seq[at - 2] && seq[at] != b'N' { at += 1 }
        if at - start >= PAIRS[0] && seq[start] != seq[start + 1] { out.push((start, at)) }
        at += 1;
    }
    out
}

/// Bases that a read must show on either side of a repeat, reads that a place needs, and largest change that is told apart.
const FLANK: usize = 8;
const DEPTH: usize = 8;
const FAR: usize = 24;
/// Places of one class that are looked at, and reads that a class needs for a row of its own.
const PLACES: usize = 4000;
const READS: f64 = 100.0;
/// How much better two true lengths must explain the reads of a place than one, as a logarithm.
const SECOND: f64 = 2.0;
const TURNS: usize = 25;

/// How many bases longer a read shows every repeat that it spans, by the number of the repeat. `spans` are in order.
pub fn changes(ops: &[(Kind, usize)], start: usize, spans: &[(usize, usize)], mut each: impl FnMut(usize, i32)) {
    let end = start + ops.iter().filter(|x| x.0.consumes_reference()).map(|x| x.1).sum::<usize>();
    let first = spans.partition_point(|x| x.0 < start + FLANK);
    let last = spans.partition_point(|x| x.1 + FLANK <= end);
    if first >= last { return }
    let mut found = vec![0i32; last - first];
    let mut p = start;
    for &(kind, n) in ops {
        if matches!(kind, Kind::Insertion | Kind::Deletion) {
            let (to, change) = if kind == Kind::Deletion { (p + n, -(n as i32)) } else { (p, n as i32) };
            for (x, sum) in spans[first..last].iter().zip(&mut found).skip(spans[first..last].partition_point(|x| x.1 + 1 < p)) {
                if x.0 > to + 1 { break }
                *sum += change;
            }
        }
        if kind.consumes_reference() { p += n }
    }
    found.into_iter().enumerate().for_each(|(i, change)| each(first + i, change));
}

/// How often a machine reads a repeat too short or too long by whole units, [class][change]. Every place comes with its length in the
/// reference and the changes that its reads show. A sample may differ from the reference, and its two copies from each other, so every
/// place has one or two true lengths and every class of length one habit of the machine. Both are found in turns. Classes with few reads
/// take the row of the next shorter ones. Nothing is returned when even the shortest class has few.
pub fn habit(places: impl Iterator<Item = (usize, Vec<i32>)>) -> Vec<f32> {
    const ALL: usize = 2 * FAR + 2;
    let (zero, other) = (FAR, ALL - 1);
    let at = |d: i32| if d.unsigned_abs() as usize <= FAR { (d + FAR as i32) as usize } else { other };
    let mut seen = [0; PAIRS.len()];
    // Changes of a place with their numbers, the most frequent first.
    let places: Vec<(usize, Vec<(i32, f64)>)> = places.filter(|x| x.1.len() >= DEPTH).filter_map(|(size, mut all)| {
        seen[class(size)] += 1;
        if seen[class(size)] > PLACES { return None }
        all.sort_unstable();
        let mut count: Vec<(i32, f64)> = all.chunk_by(|a, b| a == b).map(|x| (x[0], x.len() as f64)).collect();
        count.sort_by(|a, b| b.1.total_cmp(&a.1).then(a.0.abs().cmp(&b.0.abs())).then(a.0.cmp(&b.0)));
        Some((size, count))
    }).collect();
    let mut start = [1e-4; ALL];
    for (d, x) in [(0, 0.9), (2, 0.03), (1, 0.01)] { (start[zero + d], start[zero - d]) = (x, x) }
    let mut habits = [start; PAIRS.len()];
    let mut reads = [0.0; PAIRS.len()];
    for _ in 0..TURNS {
        let mut new = [[0f64; ALL]; PAIRS.len()];
        for (size, count) in &places {
            let class = |own: i32| class((*size as i32 + own).max(0) as usize);
            let chance = |own: i32, d: i32| -> f64 { habits[class(own)][at(d - own)] };
            let own: Vec<i32> = count.iter().take(8).map(|x| x.0).collect();
            let (mut best, mut most) = ((own[0], own[0]), f64::NEG_INFINITY);
            for (i, &a) in own.iter().enumerate() {
                for &b in &own[i..] {
                    let sum = count.iter().map(|&(d, n)| n * (0.5 * chance(a, d) + 0.5 * chance(b, d)).ln()).sum::<f64>() - if a == b { 0.0 } else { SECOND };
                    if sum > most { (best, most) = ((a, b), sum) }
                }
            }
            for &(d, n) in count {
                let (x, y) = (chance(best.0, d), chance(best.1, d));
                new[class(best.0)][at(d - best.0)] += n * x / (x + y);
                new[class(best.1)][at(d - best.1)] += n * y / (x + y);
            }
        }
        for ((habit, new), reads) in habits.iter_mut().zip(&new).zip(&mut reads) {
            *reads = new.iter().sum();
            let little = 0.001 * reads.max(1.0) / ALL as f64;
            for (x, n) in habit.iter_mut().zip(new) { *x = (n + little) / (*reads + little * ALL as f64) }
        }
    }
    if reads[0] < READS { return Vec::new() }
    let mut out: Vec<f32> = Vec::with_capacity(PAIRS.len() * CHANGES);
    for (habit, reads) in habits.iter().zip(reads) {
        if reads < READS { out.extend_from_within(out.len() - CHANGES..); continue }
        let mut row: Vec<f64> = (0..CHANGES).map(|i| if i == MOST { 0.0 } else { habit[zero + 2 * i - 2 * MOST] }).collect();
        row[MOST] = 1.0 - row.iter().sum::<f64>();
        out.extend(row.iter().map(|&x| x as f32));
    }
    out
}

/// Class of a repeat of `size` bases.
pub fn class(size: usize) -> usize { PAIRS.iter().rposition(|&x| size >= x).unwrap_or(0) }

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rng::Rng;

    fn kinds(seq: &[u8], runs: bool) -> Vec<u8> {
        let mut out = Vec::new();
        mark(seq, runs, &mut out);
        out
    }

    #[test]
    fn places_know_the_repeat_around_them() {
        // Five units of CA between other bases: the fifth of nine bases on is inside, the last unit is the end.
        let two = |class: usize, place: usize| (5 + class) as u8 * 3 + place as u8;
        assert_eq!(kinds(b"GGCACACACACATT", false), [&[NONE; 2][..], &[two(1, 0); 4], &[two(1, 1); 4], &[two(1, 2); 2], &[NONE; 2]].concat());
        // Two units are no repeat, and a run of one base counts where asked for only.
        assert_eq!(kinds(b"GGCACATT", false), [NONE; 8]);
        assert_eq!(kinds(b"CAAAAAAT", false), [NONE; 8]);
        assert_eq!(kinds(b"CAAAAAAT", true), [NONE, 0, 0, 0, 0, 1, 2, NONE]);
        assert_eq!(kinds(b"CAAAAT", true), [NONE; 6]);
        // Unknown bases repeat nothing.
        assert_eq!(kinds(&[b'N'; 30], true), [NONE; 30]);
        assert!(kinds(b"", true).is_empty() && kinds(b"A", true) == [NONE]);
    }

    #[test]
    fn repeats_of_two_letters_are_found_with_both_ends() {
        assert_eq!(pairs(b"GGCACACACACATT"), [(2, 12)]);
        assert_eq!(pairs(b"CACACACAGGTGTGTGTGT"), [(9, 19)]); // eight letters are too few
        assert_eq!(pairs(b"CACACACACTCTCTCTCTC"), [(0, 9), (8, 19)]); // two may share a letter
        assert!(pairs(&[b'A'; 40]).is_empty() && pairs(&[b'N'; 40]).is_empty() && pairs(b"").is_empty() && pairs(b"A").is_empty());
        assert_eq!([9, 11, 12, 19, 27, 28, 39, 40, 900].map(class), [0, 0, 1, 2, 3, 4, 4, 5, 5]);
    }

    #[test]
    fn a_read_tells_the_length_of_the_repeats_it_spans() {
        use Kind::{Deletion, Insertion, Match, SoftClip};
        let found = |start: usize, ops: &[(Kind, usize)]| { let mut out = Vec::new(); changes(ops, start, &[(20, 30), (50, 70)], |i, x| out.push((i, x))); out };
        assert_eq!(found(0, &[(Match, 100)]), [(0, 0), (1, 0)]);
        // Changes at either edge count, and those beyond it do not.
        assert_eq!(found(0, &[(SoftClip, 5), (Match, 20), (Insertion, 4), (Match, 30), (Deletion, 2), (Match, 48)]), [(0, 4), (1, -2)]);
        assert_eq!(found(0, &[(Match, 30), (Insertion, 2), (Match, 10), (Insertion, 9), (Match, 60)]), [(0, 2), (1, 0)]);
        // One deletion may touch both.
        assert_eq!(found(0, &[(Match, 25), (Deletion, 30), (Match, 45)]), [(0, -30), (1, -30)]);
        // Eight bases have to follow and to come before.
        assert_eq!(found(13, &[(Match, 65)]), [(1, 0)]);
        assert_eq!(found(12, &[(Match, 65)]), [(0, 0)]);
    }

    #[test]
    fn habits_are_told_from_the_true_lengths_of_a_sample() {
        let mut rng = Rng::new(5, 0);
        // Reads are 2 too short in 20% and 2 too long in 10%. A third of the places have two lengths, some none like the reference.
        let mut places = Vec::new();
        for i in 0..600 {
            let own = match i % 6 { 0 | 1 => [0, 6], 2 => [4, 4], _ => [0, 0] };
            let reads = (0..24).map(|_| own[rng.below(2)] + match rng.below(10) { 0 | 1 => -2, 2 => 2, _ => 0 }).collect();
            places.push((22 - own[0].max(0) as usize / 4, reads));
        }
        let table = habit(places.iter().cloned().chain((0..20).map(|_| (10, vec![0; 20]))));
        let row = &table[3 * CHANGES..][..CHANGES];
        assert!((row[MOST - 1] - 0.2).abs() < 0.02 && (row[MOST + 1] - 0.1).abs() < 0.02, "{row:?}");
        assert!((row.iter().sum::<f32>() - 1.0).abs() < 1e-5 && row[MOST + 3] < 0.01);
        // Classes without reads take the row before, and without short repeats nothing can be said.
        assert_eq!(table[CHANGES..2 * CHANGES], table[..CHANGES]);
        assert!(habit(places.into_iter()).is_empty() && habit(std::iter::empty()).is_empty());
    }

    #[test]
    fn the_longest_repeat_counts_and_every_kind_has_a_number() {
        // Four units of AAC hold runs of two, which are none. Units of six that are three units of two count as two.
        assert!(kinds(b"AACAACAACAAC", true).iter().all(|&k| (2 * 5 * 3..3 * 5 * 3).contains(&k)));
        assert!(kinds(&b"CA".repeat(20), true).iter().all(|&k| k as usize / 15 == 1));
        // A run of eight inside of units of nine bases wins.
        assert_eq!(kinds(b"TCAAAAAAAACAACAACT", true)[3] as usize / 15, 0);
        let long = [&b"A".repeat(30)[..], &b"ACGTAC".repeat(9)[..]].concat();
        assert!(kinds(&long, true).iter().all(|&k| k <= NONE));
    }
}
