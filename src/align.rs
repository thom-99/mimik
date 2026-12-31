//! Aligns a written read with its template. Neighbouring errors often have a simpler explanation than the true one,
//! so an aligner reports fewer than were written. Training data come from an aligner, and so must what is compared.

use noodles::sam::alignment::record::cigar::op::Kind;

/// Scores minimap2 uses for noisy long reads. A gap of n bases costs OPEN + n * EXTEND.
const MATCH: i32 = 2;
const MISMATCH: i32 = -4;
const OPEN: i32 = 4;
const EXTEND: i32 = 2;
/// Bases searched on either side of the true path.
const BAND: usize = 24;
const NEVER: i32 = i32::MIN / 2;

/// Empty cells kept before the first and after the last one of a row.
const EDGE: usize = 8;

/// Best scores of one row of the table and those of paths that end in a deletion. Cells start at `EDGE`.
#[derive(Default)]
struct Row {
    best: Vec<i32>,
    gap: Vec<i32>,
}

impl Row {
    /// Keeps `n` cells and gives room for `room` in all. What was never written cannot be reached.
    fn fit(&mut self, n: usize, room: usize) {
        for v in [&mut self.best, &mut self.gap] {
            if v.is_empty() {
                v.resize(EDGE, NEVER)
            }
            v.truncate(EDGE + n);
            v.resize(EDGE + room.max(n) + EDGE, NEVER);
        }
    }
}

/// End-to-end alignment near the true path. `path` holds the read position of every template base and the read length.
pub fn align(template: &[u8], read: &[u8], path: &[usize]) -> Vec<(Kind, usize)> {
    #[cfg(target_arch = "x86_64")]
    if std::is_x86_feature_detected!("avx2") {
        // The feature was just checked.
        return search(template, read, path, |a, b, c, d, e, f| unsafe { fast::fill(a, b, c, d, e, f) });
    }
    search(template, read, path, fill)
}

/// Fills the cells of a row that starts `shift` cells after the one above it. `read` holds the bases before each
/// cell. Bits of `from`: 1 and 2 say that the best path ends in a deletion or insertion, 4 and 8 that such a gap goes on.
fn fill(above: &Row, shift: usize, base: u8, read: &[u8], row: &mut Row, from: &mut [u8]) {
    let mut insertion = NEVER;
    for x in 0..from.len() {
        let mut bits = 0;
        let (open, go) = (above.best[EDGE + shift + x] - OPEN - EXTEND, above.gap[EDGE + shift + x] - EXTEND);
        let deletion = open.max(go);
        if go > open {
            bits |= 4
        }
        if x > 0 {
            let (open, go) = (row.best[EDGE + x - 1] - OPEN - EXTEND, insertion - EXTEND);
            insertion = open.max(go);
            if go > open {
                bits |= 8
            }
        }
        let mut top = above.best[EDGE + shift + x - 1] + if base == read[x] { MATCH } else { MISMATCH };
        if deletion > top {
            top = deletion;
            bits |= 1
        }
        if insertion > top {
            top = insertion;
            bits = (bits & !1) | 2
        }
        (row.best[EDGE + x], row.gap[EDGE + x], from[x]) = (top, deletion, bits);
    }
}

#[cfg(target_arch = "x86_64")]
mod fast {
    use super::*;
    use std::arch::x86_64::*;

    /// Eight cells at once. Opening a gap costs more than going on, so the best insertion before a cell needs only paths that
    /// did not end in one, and comes from a running maximum. All cells that can be reached are those of `super::fill`.
    #[target_feature(enable = "avx2")]
    pub unsafe fn fill(above: &Row, shift: usize, base: u8, read: &[u8], row: &mut Row, from: &mut [u8]) {
        let n = from.len();
        let room = n.next_multiple_of(8);
        assert!(
            shift + EDGE + room <= above.best.len().min(above.gap.len())
                && EDGE + room <= row.best.len().min(row.gap.len())
                && n <= read.len()
        );
        let all = |x: i32| _mm256_set1_epi32(x);
        let up = _mm256_setr_epi32(0, 0, 1, 2, 3, 4, 5, 6);
        let mut carry = all(NEVER);
        let mut goes = _mm256_setzero_si256();
        // Twice the number of the cell.
        let mut place = _mm256_setr_epi32(0, 2, 4, 6, 8, 10, 12, 14);
        let (mut text, mut out) = ([0u8; 8], [0u8; 8]);
        for x in (0..n).step_by(8) {
            let rest = (n - x).min(8);
            let bases = if x + 8 <= read.len() {
                read.as_ptr().add(x)
            } else {
                text[..rest].copy_from_slice(&read[x..x + rest]);
                text.as_ptr()
            };
            let same = _mm256_cmpeq_epi32(_mm256_cvtepu8_epi32(_mm_loadl_epi64(bases.cast())), all(base as i32));
            let at = |v: &Vec<i32>, i: usize| _mm256_loadu_si256(v.as_ptr().add(i).cast());
            let (open, go) = (
                _mm256_sub_epi32(at(&above.best, EDGE + shift + x), all(OPEN + EXTEND)),
                _mm256_sub_epi32(at(&above.gap, EDGE + shift + x), all(EXTEND)),
            );
            let deletion = _mm256_max_epi32(open, go);
            let more = _mm256_cmpgt_epi32(go, open);
            let score = _mm256_blendv_epi8(all(MISMATCH), all(MATCH), same);
            let through = _mm256_add_epi32(at(&above.best, EDGE + shift + x - 1), score);
            let lost = _mm256_cmpgt_epi32(deletion, through);
            let top = _mm256_max_epi32(through, deletion);
            // Running maximum over this and all earlier cells.
            let mut run = _mm256_add_epi32(top, place);
            run = _mm256_max_epi32(run, _mm256_blend_epi32::<0b1>(_mm256_permutevar8x32_epi32(run, up), all(NEVER)));
            run = _mm256_max_epi32(run, _mm256_blend_epi32::<0b11>(_mm256_permute4x64_epi64::<0b10_01_00_00>(run), all(NEVER)));
            run = _mm256_max_epi32(run, _mm256_blend_epi32::<0b1111>(_mm256_permute2x128_si256::<0x00>(run, run), all(NEVER)));
            run = _mm256_max_epi32(run, carry);
            let before = _mm256_blend_epi32::<0b1>(_mm256_permutevar8x32_epi32(run, up), carry);
            carry = _mm256_permutevar8x32_epi32(run, all(7));
            let insertion = _mm256_sub_epi32(_mm256_sub_epi32(before, all(OPEN)), place);
            place = _mm256_add_epi32(place, all(16));
            let gained = _mm256_cmpgt_epi32(insertion, top);
            let best = _mm256_max_epi32(top, insertion);
            // Whether the insertion of the next cell goes on from this one.
            let on = _mm256_cmpgt_epi32(_mm256_add_epi32(insertion, all(OPEN)), best);
            let went = _mm256_blend_epi32::<0b1>(_mm256_permutevar8x32_epi32(on, up), goes);
            goes = _mm256_permutevar8x32_epi32(on, all(7));
            let bit = |mask: __m256i, bit: i32| _mm256_and_si256(mask, all(bit));
            let bits = _mm256_or_si256(
                _mm256_or_si256(bit(more, 4), bit(went, 8)),
                _mm256_or_si256(bit(gained, 2), _mm256_andnot_si256(gained, bit(lost, 1))),
            );
            _mm256_storeu_si256(row.best.as_mut_ptr().add(EDGE + x).cast(), best);
            _mm256_storeu_si256(row.gap.as_mut_ptr().add(EDGE + x).cast(), deletion);
            let narrow = _mm_packus_epi32(_mm256_castsi256_si128(bits), _mm256_extracti128_si256::<1>(bits));
            _mm_storel_epi64(out.as_mut_ptr().cast(), _mm_packus_epi16(narrow, narrow));
            from[x..x + rest].copy_from_slice(&out[..rest]);
        }
    }
}

fn search(
    template: &[u8],
    read: &[u8],
    path: &[usize],
    fill: impl Fn(&Row, usize, u8, &[u8], &mut Row, &mut [u8]),
) -> Vec<(Kind, usize)> {
    let rows = template.len() + 1;
    let window =
        |i: usize| (path[i.saturating_sub(1)].saturating_sub(BAND), (path[(i + 1).min(rows - 1)] + BAND).min(read.len()));
    // Every cell looks at the base before it. Nothing comes before the first.
    let read: Vec<u8> = [&[0], read].concat();
    let (mut from, mut starts): (Vec<u8>, _) = (Vec::with_capacity(rows * (2 * BAND + 4)), Vec::with_capacity(rows));
    let (mut row, mut above) = (Row::default(), Row::default());
    let mut before = 0;
    for i in 0..rows {
        let (low, high) = window(i);
        let (n, at) = (high - low + 1, from.len());
        starts.push((at, low));
        from.resize(at + n, 0);
        above.fit(if i == 0 { 0 } else { starts[i].0 - starts[i - 1].0 }, high + 1 - before);
        // The path starts in front of the first base, as if it came from a match.
        if i == 0 {
            above.best[EDGE - 1] = -MISMATCH
        }
        row.fit(0, n);
        fill(&above, low - before, if i > 0 { template[i - 1] } else { 1 }, &read[low..], &mut row, &mut from[at..]);
        above.best[EDGE - 1] = NEVER;
        std::mem::swap(&mut row, &mut above);
        before = low;
    }
    let read = &read[1..];
    let (mut i, mut j, mut gap) = (rows - 1, read.len(), 0);
    let mut ops: Vec<(Kind, usize)> = Vec::new();
    while i > 0 || j > 0 {
        let (row, low) = starts[i];
        let bits: u8 = from[row + j - low];
        if gap == 0 {
            gap = bits & 3
        }
        let kind = match gap {
            1 => {
                i -= 1;
                if bits & 4 == 0 {
                    gap = 0
                }
                Kind::Deletion
            }
            2 => {
                j -= 1;
                if bits & 8 == 0 {
                    gap = 0
                }
                Kind::Insertion
            }
            _ => {
                i -= 1;
                j -= 1;
                Kind::Match
            }
        };
        match ops.last_mut() {
            Some(last) if last.0 == kind => last.1 += 1,
            _ => ops.push((kind, 1)),
        }
    }
    ops.reverse();
    ops
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rng::Rng;

    /// Best score over all alignments, without a band or traceback.
    fn score(a: &[u8], b: &[u8]) -> i32 {
        let gap = |n: usize| if n == 0 { 0 } else { -OPEN - EXTEND * n as i32 };
        let mut h = vec![vec![NEVER; b.len() + 1]; a.len() + 1];
        for i in 0..=a.len() {
            for j in 0..=b.len() {
                let mut top = if i + j == 0 { 0 } else { NEVER };
                if i > 0 && j > 0 {
                    top = h[i - 1][j - 1] + if a[i - 1] == b[j - 1] { MATCH } else { MISMATCH }
                }
                for k in 1..=i {
                    top = top.max(h[i - k][j] + gap(k))
                }
                for k in 1..=j {
                    top = top.max(h[i][j - k] + gap(k))
                }
                h[i][j] = top;
            }
        }
        h[a.len()][b.len()]
    }

    #[test]
    fn finds_the_best_alignment() {
        let mut rng = Rng::new(3, 0);
        for _ in 0..200 {
            let template: Vec<u8> = (0..30).map(|_| b"ACGT"[rng.below(4)]).collect();
            let (mut read, mut path) = (Vec::new(), Vec::new());
            for &b in &template {
                path.push(read.len());
                match rng.below(8) {
                    0 => {}
                    1 => read.extend([b, b"ACGT"[rng.below(4)]]),
                    2 => read.push(b"ACGT"[rng.below(4)]),
                    _ => read.push(b),
                }
            }
            path.push(read.len());
            let ops = align(&template, &read, &path);
            let (mut i, mut j, mut total) = (0, 0, 0);
            for (kind, n) in ops {
                match kind {
                    Kind::Match => {
                        for _ in 0..n {
                            total += if template[i] == read[j] { MATCH } else { MISMATCH };
                            i += 1;
                            j += 1;
                        }
                    }
                    Kind::Deletion => {
                        i += n;
                        total -= OPEN + EXTEND * n as i32
                    }
                    _ => {
                        j += n;
                        total -= OPEN + EXTEND * n as i32
                    }
                }
            }
            assert_eq!((i, j), (template.len(), read.len()));
            assert_eq!(total, score(&template, &read));
        }
    }

    #[test]
    fn wide_and_plain_code_agree() {
        let mut rng = Rng::new(9, 0);
        for round in 0..300 {
            // Few letters give many ties. Long gaps move the band by more than its width.
            let template: Vec<u8> = (0..1 + rng.below(120)).map(|_| b"ACGT"[rng.below(1 + round % 4)]).collect();
            let (mut read, mut path) = (Vec::new(), Vec::new());
            for &b in &template {
                path.push(read.len());
                match rng.below(12) {
                    0 | 1 => {}
                    2 => {
                        for _ in 0..rng.below(if round % 5 == 0 { 90 } else { 4 }) {
                            read.push(b"ACGT"[rng.below(4)])
                        }
                    }
                    3 => read.push(b"ACGT"[rng.below(4)]),
                    _ => read.push(b),
                }
            }
            path.push(read.len());
            assert_eq!(align(&template, &read, &path), search(&template, &read, &path, fill));
        }
    }

    #[test]
    fn follows_long_gaps() {
        let mut rng = Rng::new(4, 0);
        let a: Vec<u8> = (0..900).map(|_| b"ACGT"[rng.below(4)]).collect();
        let short = [&a[..300], &a[600..]].concat();
        let lost: Vec<usize> = (0..=900).map(|i| if i < 300 { i } else { i.max(600) - 300 }).collect();
        let gained: Vec<usize> = (0..=600).map(|i| if i <= 300 { i } else { i + 300 }).collect();
        let sizes = |ops: Vec<(Kind, usize)>| ops.iter().filter(|x| x.0 != Kind::Match).map(|x| (x.0, x.1)).collect::<Vec<_>>();
        assert_eq!(sizes(align(&a, &short, &lost)), [(Kind::Deletion, 300)]);
        assert_eq!(sizes(align(&short, &a, &gained)), [(Kind::Insertion, 300)]);
    }
}
