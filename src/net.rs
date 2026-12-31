//! One small recurrent network for every platform. Each tick, a cycle or a homopolymer run, adds up rows of learned
//! tables, updates a memory of `H` numbers and scores errors and qualities through a layer of the same width. All sums
//! use one fixed order and fused arithmetic, so results do not depend on threads or on the width of the processor's
//! vectors.

use crate::rng::Rng;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

/// Table rows added per tick and per quality.
pub const ROWS: usize = 14;
pub const EXTRA: usize = 5;
/// Stands for a row that is not used. In a tick only used ones may stand before it.
pub const NONE: u16 = u16::MAX;
/// Error outcomes: length change from -3 to 3, called base, foreign bases from 0 to 2.
pub const PARTS: [usize; 4] = [0, 7, 11, 14];
const E: usize = PARTS[3];
/// Scores are padded to whole vectors of eight. Rows of sixteen hold the error outcomes.
pub const PAD: usize = 16;
/// Memory comes in cells of this many numbers. Only numbers of one cell change each other directly.
pub const CELL: usize = 32;
/// Ticks between updates of the weights.
const SPAN: usize = 128;
const LANES: usize = 96;
/// Fixed groups of lanes. Their gradients are summed in order.
const GROUPS: usize = 8;
/// Weights that a thread updates at once.
const PIECE: usize = 16384;

#[repr(C, align(64))]
#[derive(Clone, Copy)]
struct Line([f32; 16]);

/// Numbers that start at a cache line. Wide loads that cross two lines cost twice as much.
#[derive(Clone, Serialize, Deserialize)]
#[serde(from = "Vec<f32>", into = "Vec<f32>")]
pub struct Weights(Vec<Line>, usize);

impl From<Vec<f32>> for Weights {
    fn from(x: Vec<f32>) -> Self {
        let line = |x: &[f32]| Line(std::array::from_fn(|i| x.get(i).copied().unwrap_or(0.0)));
        Weights(x.chunks(16).map(line).collect(), x.len())
    }
}

impl From<Weights> for Vec<f32> {
    fn from(x: Weights) -> Self {
        x.to_vec()
    }
}

impl std::ops::Deref for Weights {
    type Target = [f32];
    // A line is sixteen numbers and nothing else.
    fn deref(&self) -> &[f32] {
        unsafe { std::slice::from_raw_parts(self.0.as_ptr().cast(), self.1) }
    }
}

impl std::ops::DerefMut for Weights {
    fn deref_mut(&mut self) -> &mut [f32] {
        unsafe { std::slice::from_raw_parts_mut(self.0.as_mut_ptr().cast(), self.1) }
    }
}

#[derive(Serialize, Deserialize, Clone)]
pub struct Net<const H: usize> {
    /// Rows of the tick table and of the quality table, then the number of quality values.
    pub entries: usize,
    pub extras: usize,
    pub values: usize,
    pub weights: Weights,
}

/// Start of each weight block. Matrices are stored by input, so products need no horizontal sums.
struct Layout {
    gate: usize,
    skip: usize,
    risk: usize,
    extra: usize,
    turn: usize,
    gate_bias: usize,
    a: usize,
    a_bias: usize,
    b: usize,
    b_bias: usize,
    c: usize,
    c_bias: usize,
    d: usize,
    d_bias: usize,
    end: usize,
}

fn layout<const H: usize>(entries: usize, extras: usize, values: usize) -> Layout {
    let (g, m) = (3 * H, H);
    let mut at = 0;
    let mut take = |n: usize| {
        at += n;
        at - n
    };
    Layout {
        gate: take(entries * g),
        skip: take(entries * m),
        risk: take(entries * m),
        extra: take(extras * m),
        turn: take(H * 3 * CELL),
        gate_bias: take(g),
        a: take(H * m),
        a_bias: take(m),
        b: take(m * wide(values)),
        b_bias: take(wide(values)),
        c: take(H * m),
        c_bias: take(m),
        d: take(m * PAD),
        d_bias: take(PAD),
        end: take(0),
    }
}

/// Room for this many scores.
pub fn wide(values: usize) -> usize {
    values.next_multiple_of(8)
}

#[inline(always)]
fn exp(x: f32) -> f32 {
    // Unlike `clamp` this also turns what is not a number into one, at no cost.
    #[allow(clippy::manual_clamp)]
    let x = x.max(-80.0).min(80.0);
    let n = (x * std::f32::consts::LOG2_E + 0.5).floor();
    let r = n.mul_add(-1.428_606_8e-6, n.mul_add(-0.693_145_75, x));
    let p = r
        .mul_add(0.008_301_1, 0.041_906_2)
        .mul_add(r, 0.166_675_9)
        .mul_add(r, 0.499_991_5)
        .mul_add(r, 0.999_999_9)
        .mul_add(r, 1.0);
    // Always a number within range by now.
    p * f32::from_bits(((unsafe { n.to_int_unchecked::<i32>() } + 127) << 23) as u32)
}

#[inline(always)]
fn sigmoid(x: f32) -> f32 {
    1.0 / (1.0 + exp(-x))
}

#[inline(always)]
fn add(out: &mut [f32], row: &[f32]) {
    out.iter_mut().zip(row).for_each(|(a, b)| *a += b);
}

#[inline(always)]
fn axpy(out: &mut [f32], k: f32, row: &[f32]) {
    out.iter_mut().zip(row).for_each(|(a, b)| *a = b.mul_add(k, *a));
}

/// out += sum of x[j] * rows[j] in every lane, with `n` numbers in a row, a multiple of eight.
#[inline]
fn product<const H: usize>(out: &mut [f32], n: usize, x: &[[f32; H]], rows: &[f32]) {
    assert!(n.is_multiple_of(8) && out.len() == n * x.len() && rows.len() == n * H);
    #[cfg(target_arch = "x86_64")]
    if std::is_x86_feature_detected!("avx2") && std::is_x86_feature_detected!("fma") {
        // The features and all sizes were just checked.
        return unsafe { fast::product::<H>(out.as_mut_ptr(), n, x.as_ptr().cast(), x.len(), (n, H), rows.as_ptr()) };
    }
    plain_product(out, n, x, rows)
}

/// The same where negative numbers in `x` were cut to zero.
#[inline]
fn thin_product<const H: usize>(out: &mut [f32], n: usize, x: &[[f32; H]], rows: &[f32]) {
    assert!(n.is_multiple_of(8) && out.len() == n * x.len() && rows.len() == n * H && H <= 64 && H.is_multiple_of(8));
    #[cfg(target_arch = "x86_64")]
    // With fewer sums than this, one lane alone cannot keep the processor busy.
    if n >= 40 && std::is_x86_feature_detected!("avx2") && std::is_x86_feature_detected!("fma") {
        // The features and all sizes were just checked.
        for (out, x) in out.chunks_exact_mut(n).zip(x) {
            unsafe { fast::sparse(out, x, rows) }
        }
        return;
    }
    product(out, n, x, rows)
}

fn plain_product<const H: usize>(out: &mut [f32], n: usize, x: &[[f32; H]], rows: &[f32]) {
    for (out, x) in out.chunks_exact_mut(n).zip(x) {
        for (&x, row) in x.iter().zip(rows.chunks_exact(n)) {
            axpy(out, x, row)
        }
    }
}

/// out = start + the sum of the rows of a table.
#[inline]
fn gather(out: &mut [f32], start: &[f32], table: &[f32], rows: &[u16; ROWS]) {
    let n = out.len();
    let used = rows.iter().rposition(|&i| i != NONE).map_or(0, |i| i + 1);
    let all: [&[f32]; ROWS] = std::array::from_fn(|i| if i < used { &table[rows[i] as usize * n..][..n] } else { &[][..] });
    let rows = &all[..used];
    #[cfg(target_arch = "x86_64")]
    if std::is_x86_feature_detected!("avx2") && n.is_multiple_of(8) {
        assert!(start.len() >= n);
        // The feature and all sizes were just checked.
        return unsafe { fast::gather(out, start, rows) };
    }
    plain_gather(out, start, rows)
}

fn plain_gather(out: &mut [f32], start: &[f32], rows: &[&[f32]]) {
    for (i, out) in out.iter_mut().enumerate() {
        *out = rows.iter().fold(start[i], |x, r| x + r[i])
    }
}

/// The loops that take most of the time. They add in the same order as the plain ones and give the same bits, but
/// keep their sums in registers.
#[cfg(target_arch = "x86_64")]
mod fast {
    use std::arch::x86_64::*;

    /// `out` and `x` of the next lane lie `far.0` and `far.1` numbers further on. `J` numbers of `x` meet rows of `n`.
    #[target_feature(enable = "avx2,fma")]
    pub unsafe fn product<const J: usize>(
        out: *mut f32,
        n: usize,
        x: *const f32,
        lanes: usize,
        far: (usize, usize),
        rows: *const f32,
    ) {
        let mut l = 0;
        while l < lanes {
            // A product takes four cycles, two start in each. Eight or more sums keep the processor busy.
            macro_rules! lanes {
                ($lanes:literal, $wide:literal) => {{
                    let (out, x) = (out.add(l * far.0), x.add(l * far.1));
                    let mut i = 0;
                    if $lanes == 1 {
                        while i + 96 <= n {
                            tile::<12, $lanes, J>(out.add(i), n, x, far, rows.add(i));
                            i += 96
                        }
                    }
                    while i + 8 * $wide <= n {
                        tile::<$wide, $lanes, J>(out.add(i), n, x, far, rows.add(i));
                        i += 8 * $wide
                    }
                    if $lanes < 4 {
                        while i + 32 <= n {
                            tile::<4, $lanes, J>(out.add(i), n, x, far, rows.add(i));
                            i += 32
                        }
                    }
                    while i < n {
                        tile::<1, $lanes, J>(out.add(i), n, x, far, rows.add(i));
                        i += 8
                    }
                    l += $lanes;
                }};
            }
            match lanes - l {
                8.. if n == 8 => lanes!(8, 1),
                1 => lanes!(1, 8),
                2 | 3 => lanes!(2, 4),
                _ => lanes!(4, 2),
            }
        }
    }

    #[inline]
    #[target_feature(enable = "avx2,fma")]
    unsafe fn tile<const V: usize, const L: usize, const J: usize>(
        out: *mut f32,
        n: usize,
        x: *const f32,
        far: (usize, usize),
        rows: *const f32,
    ) {
        let mut sums = [[_mm256_setzero_ps(); V]; L];
        for l in 0..L {
            for v in 0..V {
                sums[l][v] = _mm256_loadu_ps(out.add(l * far.0 + 8 * v))
            }
        }
        for j in 0..J {
            let row: [__m256; V] = std::array::from_fn(|v| _mm256_loadu_ps(rows.add(j * n + 8 * v)));
            for l in 0..L {
                let x = _mm256_set1_ps(*x.add(l * far.1 + j));
                for v in 0..V {
                    sums[l][v] = _mm256_fmadd_ps(row[v], x, sums[l][v])
                }
            }
        }
        for l in 0..L {
            for v in 0..V {
                _mm256_storeu_ps(out.add(l * far.0 + 8 * v), sums[l][v])
            }
        }
    }

    /// One lane whose `x` holds many zeros. They change no sum and are left out.
    #[target_feature(enable = "avx2,fma")]
    pub unsafe fn sparse(out: &mut [f32], x: &[f32], rows: &[f32]) {
        let n = out.len();
        let mut some = 0u64;
        for (i, x) in x.chunks_exact(8).enumerate() {
            let x = _mm256_cmp_ps::<_CMP_NEQ_UQ>(_mm256_loadu_ps(x.as_ptr()), _mm256_setzero_ps());
            some |= (_mm256_movemask_ps(x) as u64) << (8 * i);
        }
        let mut i = 0;
        macro_rules! wide { ($($v:literal)*) => { $(while n - i >= 8 * $v {
            let mut sums: [__m256; $v] = std::array::from_fn(|v| _mm256_loadu_ps(out.as_ptr().add(i + 8 * v)));
            let mut left = some;
            while left != 0 {
                let j = left.trailing_zeros() as usize;
                left &= left - 1;
                let (x, row) = (_mm256_set1_ps(*x.get_unchecked(j)), rows.as_ptr().add(j * n + i));
                for v in 0..$v { sums[v] = _mm256_fmadd_ps(_mm256_loadu_ps(row.add(8 * v)), x, sums[v]) }
            }
            for v in 0..$v { _mm256_storeu_ps(out.as_mut_ptr().add(i + 8 * v), sums[v]) }
            i += 8 * $v;
        })* } }
        wide!(12 8 7 6 5 4 3 2 1);
    }

    /// Products of `y` with the rows of a table that `list` names, eight rows at a time in the order of `super::dot`.
    /// The last eight are filled up with the first row, so `out` needs a multiple of eight.
    #[target_feature(enable = "avx2,fma")]
    pub unsafe fn dots(table: *const f32, y: &[f32], list: &[u8], out: &mut [f32]) {
        let n = y.len();
        assert!(out.len() >= list.len().next_multiple_of(8));
        for (list, out) in list.chunks(8).zip(out.chunks_exact_mut(8)) {
            let mut rows = [table.add(list[0] as usize * n); 8];
            for (r, &i) in rows.iter_mut().zip(list) {
                *r = table.add(i as usize * n)
            }
            let mut s = [_mm256_setzero_ps(); 8];
            let mut i = 0;
            while i < n {
                let y = _mm256_loadu_ps(y.as_ptr().add(i));
                for r in 0..8 {
                    s[r] = _mm256_fmadd_ps(_mm256_loadu_ps(rows[r].add(i)), y, s[r])
                }
                i += 8;
            }
            // Turned, so that the eight sums of every row are added first to last.
            let (a0, a1, a2, a3) = (
                _mm256_unpacklo_ps(s[0], s[1]),
                _mm256_unpackhi_ps(s[0], s[1]),
                _mm256_unpacklo_ps(s[2], s[3]),
                _mm256_unpackhi_ps(s[2], s[3]),
            );
            let (b0, b1, b2, b3) = (
                _mm256_unpacklo_ps(s[4], s[5]),
                _mm256_unpackhi_ps(s[4], s[5]),
                _mm256_unpacklo_ps(s[6], s[7]),
                _mm256_unpackhi_ps(s[6], s[7]),
            );
            let a = [
                _mm256_shuffle_ps::<0x44>(a0, a2),
                _mm256_shuffle_ps::<0xEE>(a0, a2),
                _mm256_shuffle_ps::<0x44>(a1, a3),
                _mm256_shuffle_ps::<0xEE>(a1, a3),
            ];
            let b = [
                _mm256_shuffle_ps::<0x44>(b0, b2),
                _mm256_shuffle_ps::<0xEE>(b0, b2),
                _mm256_shuffle_ps::<0x44>(b1, b3),
                _mm256_shuffle_ps::<0xEE>(b1, b3),
            ];
            let mut sum = _mm256_permute2f128_ps::<0x20>(a[0], b[0]);
            for i in 1..4 {
                sum = _mm256_add_ps(sum, _mm256_permute2f128_ps::<0x20>(a[i], b[i]))
            }
            for i in 0..4 {
                sum = _mm256_add_ps(sum, _mm256_permute2f128_ps::<0x31>(a[i], b[i]))
            }
            _mm256_storeu_ps(out.as_mut_ptr(), sum);
        }
    }

    /// Row `j` of `out`, `n` long, += the sum of x[k][j] * d[k], first to last. `far` numbers lie between one `k` and the next in
    /// `x`. There are `rows` rows, a multiple of four, and `n` is a multiple of eight.
    #[target_feature(enable = "avx2,fma")]
    pub unsafe fn outer(out: *mut f32, rows: usize, n: usize, x: *const f32, d: *const f32, far: usize, many: usize) {
        for j in (0..rows).step_by(4) {
            let mut i = 0;
            macro_rules! wide { ($($wide:literal)*) => { $(while i + 8 * $wide <= n {
                let at = |l: usize, v: usize| (j + l) * n + i + 8 * v;
                let mut sums: [[__m256; $wide]; 4] = std::array::from_fn(|l| std::array::from_fn(|v| _mm256_loadu_ps(out.add(at(l, v)))));
                for k in 0..many {
                    let d: [__m256; $wide] = std::array::from_fn(|v| _mm256_loadu_ps(d.add(k * n + i + 8 * v)));
                    for l in 0..4 {
                        let x = _mm256_set1_ps(*x.add(k * far + j + l));
                        for v in 0..$wide { sums[l][v] = _mm256_fmadd_ps(d[v], x, sums[l][v]) }
                    }
                }
                for l in 0..4 { for v in 0..$wide { _mm256_storeu_ps(out.add(at(l, v)), sums[l][v]) } }
                i += 8 * $wide;
            })* } }
            wide!(2 1);
        }
    }

    #[target_feature(enable = "avx2")]
    pub unsafe fn gather(out: &mut [f32], start: &[f32], rows: &[&[f32]]) {
        for i in (0..out.len()).step_by(8) {
            let mut x = _mm256_loadu_ps(start.as_ptr().add(i));
            for r in rows {
                x = _mm256_add_ps(x, _mm256_loadu_ps(r.as_ptr().add(i)))
            }
            _mm256_storeu_ps(out.as_mut_ptr().add(i), x);
        }
    }
}

/// Eight running sums, whatever the processor.
#[inline(always)]
fn dot(a: &[f32], b: &[f32]) -> f32 {
    let mut s = [0f32; 8];
    let (x, y) = (a.chunks_exact(8), b.chunks_exact(8));
    let rest: f32 = x.remainder().iter().zip(y.remainder()).map(|(a, b)| a * b).sum();
    for (x, y) in x.zip(y) {
        for i in 0..8 {
            s[i] = x[i].mul_add(y[i], s[i])
        }
    }
    s.iter().sum::<f32>() + rest
}

/// Products of `y` with the rows of a table that `list` names. `out` needs room for a multiple of eight.
#[inline(always)]
fn dots(table: &[f32], y: &[f32], list: &[u8], out: &mut [f32]) {
    let n = y.len();
    assert!(list.iter().fold(0, |x, &i| x.max(i)) as usize * n + n <= table.len());
    #[cfg(target_arch = "x86_64")]
    if n.is_multiple_of(8) && std::is_x86_feature_detected!("avx2") && std::is_x86_feature_detected!("fma") {
        // The features and all sizes were just checked.
        return unsafe { fast::dots(table.as_ptr(), y, list, out) };
    }
    for (out, &i) in out.iter_mut().zip(list) {
        *out = dot(&table[i as usize * n..][..n], y)
    }
}

/// Updates of a matrix that wait to be made together, which spares most of the loads and stores: row `j` of the matrix,
/// `n` long, grows by x[j] times `d`, in the order of arrival.
struct Later<const X: usize> {
    x: Vec<Lanes<[f32; X]>>,
    d: Weights,
    n: usize,
}

impl<const X: usize> Later<X> {
    const ROOM: usize = 64;
    fn new(n: usize) -> Self {
        Later { x: Vec::with_capacity(Self::ROOM), d: vec![0.0; Self::ROOM * n].into(), n }
    }

    #[inline(always)]
    fn push(&mut self, x: &[f32; X], d: &[f32], out: &mut [f32]) {
        self.d[self.x.len() * self.n..][..self.n].copy_from_slice(d);
        self.x.push(Lanes(*x));
        if self.x.len() == Self::ROOM {
            self.done(out)
        }
    }

    /// Makes all updates of `out`.
    fn done(&mut self, out: &mut [f32]) {
        assert!(out.len() == X * self.n && self.x.len() * self.n <= self.d.len());
        #[cfg(target_arch = "x86_64")]
        if X.is_multiple_of(4)
            && self.n.is_multiple_of(8)
            && std::is_x86_feature_detected!("avx2")
            && std::is_x86_feature_detected!("fma")
        {
            // The features and all sizes were just checked.
            unsafe {
                fast::outer(
                    out.as_mut_ptr(),
                    X,
                    self.n,
                    self.x.as_ptr().cast(),
                    self.d.as_ptr(),
                    size_of::<Lanes<[f32; X]>>() / 4,
                    self.x.len(),
                )
            };
            self.x.clear();
            return;
        }
        for (x, d) in self.x.drain(..).zip(self.d.chunks_exact(self.n)) {
            for (&x, out) in x.0.iter().zip(out.chunks_exact_mut(self.n)) {
                axpy(out, x, d)
            }
        }
    }
}

/// Runs a function compiled for wide vectors where the processor has them.
macro_rules! wide {
    ($(#[$doc:meta])* $vis:vis fn $name:ident(&$self:ident $(, $arg:ident: $type:ty)*) $(-> $out:ty)? $body:block) => {
        $(#[$doc])*
        $vis fn $name(&$self $(, $arg: $type)*) $(-> $out)? {
            #[cfg(target_arch = "x86_64")]
            {
                #[target_feature(enable = "avx2,fma")]
                unsafe fn fast<const H: usize>(this: &Net<H> $(, $arg: $type)*) $(-> $out)? { this.plain($($arg),*) }
                #[allow(clippy::items_after_statements)]
                trait Plain<const H: usize> { fn plain(&self $(, $arg: $type)*) $(-> $out)?; }
                impl<const H: usize> Plain<H> for Net<H> { #[inline(always)] fn plain(&$self $(, $arg: $type)*) $(-> $out)? $body }
                if std::is_x86_feature_detected!("avx2") && std::is_x86_feature_detected!("fma") {
                    // The features were just checked.
                    return unsafe { fast($self $(, $arg)*) };
                }
                $self.plain($($arg),*)
            }
            #[cfg(not(target_arch = "x86_64"))]
            $body
        }
    };
}

/// Molecules written side by side.
pub const WIDTH: usize = 16;

/// Memory of up to `WIDTH` molecules and the scores shared by all qualities of their current ticks.
#[repr(align(64))]
pub struct State<const H: usize> {
    h: [[f32; H]; WIDTH],
    quality: [[f32; H]; WIDTH],
}

impl<const H: usize> Default for State<H> {
    fn default() -> Self {
        State { h: [[0.0; H]; WIDTH], quality: [[0.0; H]; WIDTH] }
    }
}

impl<const H: usize> State<H> {
    /// Starts a new molecule in this lane.
    pub fn clear(&mut self, lane: usize) {
        self.h[lane] = [0.0; H]
    }
    /// Moves the molecule of one lane to another.
    pub fn shift(&mut self, from: usize, to: usize) {
        self.h[to] = self.h[from]
    }
}

/// Working space that starts at a cache line.
#[repr(align(64))]
struct Lanes<T>(T);

/// One training tick. Rows index the tick table, `outcome` the three error parts.
#[derive(Clone, Copy)]
pub struct Tick {
    pub rows: [u16; ROWS],
    pub outcome: [u8; 3],
    /// Whether the outcome is certain enough to learn from.
    pub known: bool,
    /// First quality that belongs to this tick.
    pub at: u32,
}

/// Marks a quality that only serves as context.
pub const SKIP: u8 = u8::MAX;

#[derive(Clone, Copy)]
pub struct Mark {
    pub extra: [u16; EXTRA],
    pub value: u8,
}

/// Training molecules laid end to end. The tick list ends with one spare entry that closes the last tick.
#[derive(Default)]
pub struct Data {
    pub ticks: Vec<Tick>,
    pub marks: Vec<Mark>,
    /// Start of every molecule.
    pub starts: Vec<u32>,
    /// Name of the place of every tick, see `site`.
    pub sites: Vec<u32>,
}

impl Data {
    /// Memory of one tick with one quality.
    pub const EACH: usize = size_of::<Tick>() + size_of::<Mark>() + 12;

    /// Room for this many ticks with one quality each. Growing would need up to three times as much at once.
    pub fn with_room(n: usize) -> Self {
        Data { ticks: Vec::with_capacity(n + 1), marks: Vec::with_capacity(n), starts: Vec::new(), sites: Vec::with_capacity(n) }
    }

    pub fn close(&mut self) {
        self.starts.push(self.ticks.len() as u32);
        self.ticks.push(Tick { rows: [0; ROWS], outcome: [0; 3], known: false, at: self.marks.len() as u32 });
    }
}

/// What the backward pass needs from one tick.
#[derive(Clone)]
struct Trace<const H: usize> {
    tick: u32,
    first: bool,
    before: [f32; H],
    r: [f32; H],
    z: [f32; H],
    n: [f32; H],
    u: [[f32; H]; 3],
    after: [f32; H],
    back: [f32; H],
}

struct Lane<const H: usize> {
    molecules: Vec<u32>,
    which: usize,
    tick: u32,
    h: [f32; H],
}

impl<const H: usize> Net<H> {
    /// Weights per row of the three gates.
    const G: usize = 3 * H;
    const M: usize = H;
    /// Every number of the memory.
    const ALL: [u8; H] = {
        let mut x = [0; H];
        let mut i = 0;
        while i < H {
            x[i] = i as u8;
            i += 1
        }
        x
    };
    /// Weights from one memory number to the gates of its cell.
    const T: usize = 3 * CELL;

    /// Sizes fit and no sum of products can overflow. Trained weights stay far below the limit.
    pub fn check(&self) -> bool {
        self.values > 0
            && self.weights.len() == layout::<H>(self.entries, self.extras, self.values).end
            && self.weights.iter().all(|x| x.abs() <= 1e4)
    }

    pub fn new(entries: usize, extras: usize, values: usize, rng: &mut Rng) -> Self {
        let l = layout::<H>(entries, extras, values);
        let mut weights = vec![0f32; l.end];
        let mut fill = |at: usize, n: usize, size: f64| {
            for w in &mut weights[at..at + n] {
                *w = ((2.0 * rng.unit() - 1.0) * size) as f32
            }
        };
        fill(l.gate, entries * Self::G, 0.15);
        fill(l.skip, l.extra - l.skip, 0.1);
        fill(l.extra, extras * Self::M, 0.3);
        fill(l.turn, H * Self::T, (1.0 / CELL as f64).sqrt());
        for (at, n) in [
            (l.a, H * Self::M),
            (l.a_bias, Self::M),
            (l.b, Self::M * wide(values)),
            (l.c, H * Self::M),
            (l.c_bias, Self::M),
            (l.d, Self::M * PAD),
        ] {
            fill(at, n, (1.0 / Self::M as f64).sqrt())
        }
        Net { entries, extras, values, weights: weights.into() }
    }

    /// A copy with other tables. Row `i` of its tick table is row `from(i)` of this one. Rows that this one lacks say nothing.
    pub fn with_rows(&self, entries: usize, extras: usize, from: impl Fn(usize) -> usize) -> Self {
        let (old, new) = (layout::<H>(self.entries, self.extras, self.values), layout::<H>(entries, extras, self.values));
        let mut weights = vec![0f32; new.end];
        let mut copy = |at: usize, i: usize, x: &[f32]| weights[at + i * x.len()..][..x.len()].copy_from_slice(x);
        for (i, j) in (0..entries).map(|i| (i, from(i))).filter(|x| x.1 < self.entries) {
            copy(new.gate, i, self.row(old.gate, j, Self::G));
            copy(new.skip, i, self.row(old.skip, j, Self::M));
            copy(new.risk, i, self.row(old.risk, j, Self::M));
        }
        for i in 0..extras.min(self.extras) {
            copy(new.extra, i, self.row(old.extra, i, Self::M))
        }
        weights[new.turn..].copy_from_slice(&self.weights[old.turn..]);
        Net { entries, extras, values: self.values, weights: weights.into() }
    }

    fn row(&self, at: usize, i: usize, n: usize) -> &[f32] {
        &self.weights[at + i * n..][..n]
    }

    /// What the memory of some lanes adds to their gates, [cell][gate][number].
    #[inline(always)]
    fn turn(&self, l: &Layout, h: &[[f32; H]], u: &mut [[[f32; H]; 3]]) {
        assert!(h.len() == u.len());
        u.as_flattened_mut().as_flattened_mut().fill(0.0);
        for (c, rows) in self.weights[l.turn..][..H * Self::T].chunks_exact(CELL * Self::T).enumerate() {
            #[cfg(target_arch = "x86_64")]
            if std::is_x86_feature_detected!("avx2") && std::is_x86_feature_detected!("fma") {
                // Cell `c` starts inside of every lane, and the rows hold a whole cell.
                unsafe {
                    fast::product::<CELL>(
                        u.as_mut_ptr().cast::<f32>().add(c * Self::T),
                        Self::T,
                        h.as_ptr().cast::<f32>().add(c * CELL),
                        h.len(),
                        (Self::G, H),
                        rows.as_ptr(),
                    )
                };
                continue;
            }
            for (u, h) in u.iter_mut().zip(h) {
                plain_product(
                    &mut u.as_flattened_mut()[c * Self::T..][..Self::T],
                    Self::T,
                    std::slice::from_ref(&h.as_chunks::<CELL>().0[c]),
                    rows,
                );
            }
        }
    }

    /// Gates and new memory from the inputs `x`, the memory `h` and what the memory adds to the gates, `u`.
    #[inline(always)]
    fn gates(x: &[[f32; H]; 3], u: &[[f32; H]; 3], h: &[f32; H]) -> ([f32; H], [f32; H], [f32; H], [f32; H]) {
        let (mut r, mut z, mut n, mut out) = ([0f32; H], [0f32; H], [0f32; H], [0f32; H]);
        let (x, u) = (x.as_flattened(), u.as_flattened());
        for c in 0..H / CELL {
            let (x, u) = (x[c * Self::T..][..Self::T].as_chunks::<CELL>().0, u[c * Self::T..][..Self::T].as_chunks::<CELL>().0);
            let c = c * CELL;
            for i in 0..CELL {
                r[c + i] = sigmoid(x[0][i] + u[0][i])
            }
            for i in 0..CELL {
                z[c + i] = sigmoid(x[1][i] + u[1][i])
            }
            for i in 0..CELL {
                n[c + i] = 2.0 * sigmoid(2.0 * u[2][i].mul_add(r[c + i], x[2][i])) - 1.0;
                out[c + i] = z[c + i].mul_add(h[c + i] - n[c + i], n[c + i]);
            }
        }
        (r, z, n, out)
    }

    /// One hidden layer in every lane, before negative values are cut.
    #[inline(always)]
    fn layer(&self, matrix: usize, bias: usize, skip: usize, rows: &[[u16; ROWS]], h: &[[f32; H]], out: &mut [[f32; H]]) {
        for (out, rows) in out.iter_mut().zip(rows) {
            gather(out, &self.weights[bias..], &self.weights[skip..], rows);
        }
        product(out.as_flattened_mut(), H, h, &self.weights[matrix..][..H * Self::M]);
    }

    wide! {
        /// Moves the memory of the first `rows.len()` lanes on by one tick.
        pub fn tick(&self, rows: &[[u16; ROWS]], s: &mut State<H>) {
            let l = layout::<H>(self.entries, self.extras, self.values);
            let n = rows.len();
            let (mut x, mut u) = (Lanes([[[0f32; H]; 3]; 4]), Lanes([[[0f32; H]; 3]; 4]));
            for (h, rows) in s.h[..n].chunks_mut(4).zip(rows.chunks(4)) {
                for (x, rows) in x.0.iter_mut().zip(rows) { gather(x.as_flattened_mut(), &self.weights[l.gate_bias..], &self.weights[l.gate..], rows) }
                self.turn(&l, h, &mut u.0[..rows.len()]);
                for ((h, x), u) in h.iter_mut().zip(&x.0).zip(&u.0) { *h = Self::gates(x, u, h).3 }
            }
            self.layer(l.a, l.a_bias, l.skip, rows, &s.h[..n], &mut s.quality[..n]);
        }
    }

    wide! {
        /// Relative weights of the error outcomes of this tick.
        pub fn errors(&self, rows: &[[u16; ROWS]], s: &State<H>, out: &mut [[f32; PAD]; WIDTH]) {
            let l = layout::<H>(self.entries, self.extras, self.values);
            let mut a = Lanes([[0f32; H]; WIDTH]);
            let a = &mut a.0;
            let n = rows.len();
            self.layer(l.c, l.c_bias, l.risk, rows, &s.h[..n], &mut a[..n]);
            for x in a[..n].as_flattened_mut() { *x = x.max(0.0) }
            for out in &mut out[..n] { *out = self.weights[l.d_bias..][..PAD].try_into().unwrap() }
            product(out[..n].as_flattened_mut(), PAD, &a[..n], &self.weights[l.d..][..Self::M * PAD]);
            for x in out[..n].as_flattened_mut() { *x = exp(*x) }
        }
    }

    wide! {
        /// Relative weights of the quality values of the next base in some lanes, one after another in `out` with
        /// `wide` places each.
        pub fn quality(&self, next: &[(usize, [u16; EXTRA])], s: &State<H>, out: &mut [f32]) {
            let l = layout::<H>(self.entries, self.extras, self.values);
            let mut a = Lanes([[0f32; H]; WIDTH]);
            let a = &mut a.0;
            for (a, &(lane, extra)) in a.iter_mut().zip(next) {
                *a = s.quality[lane];
                for i in extra.into_iter().filter(|&i| i != NONE) { add(a, self.row(l.extra, i as usize, H)) }
                for x in a { *x = x.max(0.0) }
            }
            let n = wide(self.values);
            let out = &mut out[..n * next.len()];
            for out in out.chunks_exact_mut(n) { out.copy_from_slice(&self.weights[l.b_bias..][..n]) }
            thin_product(out, n, &a[..next.len()], &self.weights[l.b..][..Self::M * n]);
            for x in out { *x = exp(*x) }
        }
    }

    wide! {
        /// Loss and gradient over the next stretch of each lane. Returns summed losses of errors and qualities and their number.
        fn learn(&self, data: &Data, lanes: &mut [Lane<H>], grad: &mut [f32], train: bool) -> [f64; 3] {
            let l = layout::<H>(self.entries, self.extras, self.values);
            let nq = self.values;
            let mut total = [0f64; 3];
            let mut trace: Vec<Trace<H>> = Vec::with_capacity(SPAN);
            let mut p = vec![0f32; wide(nq)];
            let [mut later_a, mut later_c, mut later_b, mut later_d] = [H, H, wide(nq), PAD].map(Later::<H>::new);
            // The gates of each cell.
            let mut later_turn: Vec<Later<CELL>> = (0..H / CELL).map(|_| Later::new(Self::T)).collect();
            let one = |matrix, bias, skip, rows: &[u16; ROWS], h: &[f32; H]| {
                let mut out = [[0f32; H]];
                self.layer(matrix, bias, skip, std::slice::from_ref(rows), std::slice::from_ref(h), &mut out);
                out[0]
            };
            for lane in lanes {
                trace.clear();
                for _ in 0..SPAN {
                    let Some(&m) = lane.molecules.get(lane.which) else { break };
                    let first = lane.tick == data.starts[m as usize];
                    if first { lane.h = [0.0; H] }
                    let id = lane.tick;
                    lane.tick += 1;
                    if lane.tick == data.starts[m as usize + 1] {
                        lane.which += 1;
                        if let Some(&next) = lane.molecules.get(lane.which) { lane.tick = data.starts[next as usize] }
                    }
                    let t = &data.ticks[id as usize];
                    let before = lane.h;
                    let mut x = [[0f32; H]; 3];
                    gather(x.as_flattened_mut(), &self.weights[l.gate_bias..], &self.weights[l.gate..], &t.rows);
                    let mut u = [[0f32; H]; 3];
                    self.turn(&l, std::slice::from_ref(&before), std::slice::from_mut(&mut u));
                    let (r, z, n, h) = Self::gates(&x, &u, &before);
                    lane.h = h;
                    let mut back = [0f32; H];
                    if t.known {
                        let mut a = one(l.c, l.c_bias, l.risk, &t.rows, &h);
                        for x in &mut a { *x = x.max(0.0) }
                        let mut o: [f32; PAD] = self.weights[l.d_bias..][..PAD].try_into().unwrap();
                        product(&mut o, PAD, std::slice::from_ref(&a), &self.weights[l.d..][..Self::M * PAD]);
                        o[E..].fill(0.0);
                        for part in 0..3 {
                            let o = &mut o[PARTS[part]..PARTS[part + 1]];
                            total[0] += score(o, t.outcome[part] as usize) as f64;
                            // Errors are rare next to qualities.
                            o.iter_mut().for_each(|x| *x *= 3.0);
                        }
                        if train { self.pull(&o, &a, l.d, l.d_bias, l.c, l.c_bias, l.risk, &t.rows, &h, &[], l.extra, grad, [&mut later_d, &mut later_c], &mut back) }
                    }
                    let shared = one(l.a, l.a_bias, l.skip, &t.rows, &h);
                    for mark in data.marks[t.at as usize..data.ticks[id as usize + 1].at as usize].iter().filter(|m| m.value != SKIP) {
                        let mut a = shared;
                        for i in mark.extra.into_iter().filter(|&i| i != NONE) { add(&mut a, self.row(l.extra, i as usize, Self::M)) }
                        for x in &mut a { *x = x.max(0.0) }
                        p.copy_from_slice(&self.weights[l.b_bias..][..wide(nq)]);
                        thin_product(&mut p, wide(nq), std::slice::from_ref(&a), &self.weights[l.b..][..Self::M * wide(nq)]);
                        p[nq..].fill(0.0);
                        total[1] += score(&mut p[..nq], mark.value as usize) as f64;
                        total[2] += 1.0;
                        if train { self.pull(&p, &a, l.b, l.b_bias, l.a, l.a_bias, l.skip, &t.rows, &h, &mark.extra, l.extra, grad, [&mut later_b, &mut later_a], &mut back) }
                    }
                    if train { trace.push(Trace { tick: id, first, before, r, z, n, u, after: h, back }) }
                }
                let mut next = [0f32; H];
                for t in trace.iter().rev() {
                    let mut g = [[0f32; H]; 3];
                    let g = g.as_flattened_mut();
                    let u = t.u.as_flattened();
                    let mut kept = [0f32; H];
                    // The place of each gate of number i.
                    let at = |gate: usize, i: usize| i / CELL * Self::T + gate * CELL + i % CELL;
                    for i in 0..H {
                        let d = next[i] + t.back[i];
                        kept[i] = d * t.z[i];
                        let new = d * (1.0 - t.z[i]) * (1.0 - t.n[i] * t.n[i]);
                        g[at(1, i)] = d * (t.before[i] - t.n[i]) * t.z[i] * (1.0 - t.z[i]);
                        g[at(2, i)] = new;
                        g[at(0, i)] = new * u[at(2, i)] * t.r[i] * (1.0 - t.r[i]);
                    }
                    add(&mut grad[l.gate_bias..][..Self::G], g);
                    for &i in data.ticks[t.tick as usize].rows.iter().filter(|&&i| i != NONE) { add(&mut grad[l.gate + i as usize * Self::G..][..Self::G], g) }
                    // The third gate sees the memory after the reset.
                    for i in 0..H { g[at(2, i)] *= t.r[i] }
                    next = kept;
                    for (c, later) in later_turn.iter_mut().enumerate() {
                        let g = &g[c * Self::T..][..Self::T];
                        let at = l.turn + c * CELL * Self::T;
                        later.push(t.before[c * CELL..][..CELL].try_into().unwrap(), g, &mut grad[at..][..CELL * Self::T]);
                        let mut sums = [0f32; CELL];
                        dots(&self.weights[at..][..CELL * Self::T], g, &Self::ALL[..CELL], &mut sums);
                        add(&mut next[c * CELL..][..CELL], &sums);
                    }
                    if t.first { next = [0.0; H] }
                    debug_assert!(t.after[0].is_finite());
                }
            }
            if train {
                for (later, at) in [(&mut later_a, l.a), (&mut later_b, l.b), (&mut later_c, l.c), (&mut later_d, l.d)] {
                    let size = H * later.n;
                    later.done(&mut grad[at..][..size]);
                }
                for (c, later) in later_turn.iter_mut().enumerate() { later.done(&mut grad[l.turn + c * CELL * Self::T..][..CELL * Self::T]) }
            }
            total
        }
    }

    /// Sends the error of one output layer back to its weights and to the memory.
    #[inline(always)]
    #[allow(clippy::too_many_arguments)]
    fn pull(
        &self,
        error: &[f32],
        a: &[f32; H],
        out: usize,
        out_bias: usize,
        matrix: usize,
        bias: usize,
        skip: usize,
        rows: &[u16; ROWS],
        h: &[f32; H],
        extra: &[u16],
        extra_at: usize,
        grad: &mut [f32],
        later: [&mut Later<H>; 2],
        back: &mut [f32; H],
    ) {
        let n = error.len();
        add(&mut grad[out_bias..][..n], error);
        let mut d = [0f32; H];
        let (mut list, mut many) = ([0u8; H], 0);
        for m in 0..H {
            list[many] = m as u8;
            many += (a[m] > 0.0) as usize;
        }
        // Numbers that were cut to zero change nothing.
        later[0].push(a, error, &mut grad[out..][..H * n]);
        let mut sums = [0f32; H];
        dots(&self.weights[out..][..H * n], error, &list[..many], &mut sums);
        for (&m, x) in list[..many].iter().zip(sums) {
            d[m as usize] = x
        }
        add(&mut grad[bias..][..Self::M], &d);
        for &i in rows.iter().filter(|&&i| i != NONE) {
            add(&mut grad[skip + i as usize * Self::M..][..Self::M], &d)
        }
        for &i in extra.iter().filter(|&&i| i != NONE) {
            add(&mut grad[extra_at + i as usize * Self::M..][..Self::M], &d)
        }
        later[1].push(h, &d, &mut grad[matrix..][..H * H]);
        dots(&self.weights[matrix..][..H * H], &d, &Self::ALL, &mut sums);
        add(back, &sums);
    }

    /// Fits a network by gradient descent with moment estimates (Adam) and a rate that falls to 2%.
    #[allow(clippy::too_many_arguments)]
    pub fn train(
        data: &Data,
        start: Option<Self>,
        seed: u64,
        entries: usize,
        extras: usize,
        values: usize,
        rounds: usize,
        mut report: impl FnMut(f64),
    ) -> Self {
        let mut rng = Rng::new(seed, 0);
        let mut net = Net::new(entries, extras, values, &mut rng);
        if let Some(start) = start {
            assert!((start.entries, start.extras, start.values) == (entries, extras, values), "a network of another shape");
            net = start;
        }
        let size = net.weights.len();
        let (mut m, mut v) = (vec![0f32; size], vec![0f32; size]);
        let mut grads = vec![vec![0f32; size]; GROUPS];
        let steps = (rounds * (data.ticks.len() / (LANES * SPAN) + 8)) as f64;
        let mut done = 0;
        for round in 0..rounds {
            let mut lanes = lanes(data, &mut rng);
            while lanes.iter().any(|x| x.which < x.molecules.len()) {
                let written: Vec<f64> = lanes
                    .par_chunks_mut(LANES / GROUPS)
                    .zip(&mut grads)
                    .map(|(lanes, g)| {
                        g.fill(0.0);
                        net.learn(data, lanes, g, true)[2]
                    })
                    .collect();
                let written = written.iter().fold(0.0, |a, b| a + b);
                if written == 0.0 {
                    continue;
                }
                let (first, rest) = grads.split_first_mut().unwrap();
                first.par_chunks_mut(PIECE).enumerate().for_each(|(i, first)| {
                    for g in &*rest {
                        add(first, &g[i * PIECE..][..first.len()])
                    }
                });
                let scale = 1.0 / written as f32;
                let norm = (first.iter().map(|g| (g * scale) as f64 * (g * scale) as f64).sum::<f64>()).sqrt() as f32;
                let scale = scale / norm.max(1.0);
                done += 1;
                let progress = (done as f64 / steps).min(1.0);
                report(progress);
                let rate = 8e-3 * (done as f64 / 60.0).min(1.0) * (0.5 + 0.5 * (std::f64::consts::PI * progress).cos()).max(0.02);
                let (keep_m, keep_v) = (0.9f32, 0.999f32);
                let rate = (rate * (1.0 - 0.999f64.powi(done)).sqrt() / (1.0 - 0.9f64.powi(done))) as f32;
                let parts = net
                    .weights
                    .par_chunks_mut(PIECE)
                    .zip(m.par_chunks_mut(PIECE))
                    .zip(v.par_chunks_mut(PIECE))
                    .zip(first.par_chunks(PIECE));
                parts.for_each(|(((w, m), v), g)| {
                    for (((w, m), v), g) in w.iter_mut().zip(m).zip(v).zip(g) {
                        let g = g * scale;
                        *m = keep_m * *m + (1.0 - keep_m) * g;
                        *v = keep_v * *v + (1.0 - keep_v) * g * g;
                        *w -= rate * *m / (v.sqrt() + 1e-8);
                    }
                });
            }
            report((round + 1) as f64 / rounds as f64);
        }
        net
    }
}

/// Shares molecules out so that all lanes have similar work.
fn lanes<const H: usize>(data: &Data, rng: &mut Rng) -> Vec<Lane<H>> {
    let mut order: Vec<u32> = (0..data.starts.len() as u32 - 1).collect();
    for i in (1..order.len()).rev() {
        order.swap(i, rng.below(i + 1))
    }
    let mut lanes: Vec<(u32, Lane<H>)> =
        (0..LANES).map(|_| (0, Lane { molecules: Vec::new(), which: 0, tick: 0, h: [0.0; H] })).collect();
    for m in order {
        let lane = lanes.iter_mut().min_by_key(|x| x.0).unwrap();
        if lane.1.molecules.is_empty() {
            lane.1.tick = data.starts[m as usize]
        }
        lane.0 += data.starts[m as usize + 1] - data.starts[m as usize];
        lane.1.molecules.push(m);
    }
    lanes.into_iter().map(|x| x.1).collect()
}

/// Turns scores into chances minus the observed outcome, which is the gradient. Returns the loss.
#[inline(always)]
fn score(x: &mut [f32], seen: usize) -> f32 {
    let top = x.iter().cloned().fold(f32::MIN, f32::max);
    x.iter_mut().for_each(|v| *v = exp(*v - top));
    let sum: f32 = x.iter().sum();
    x.iter_mut().for_each(|v| *v /= sum);
    let loss = -x[seen].max(1e-30).ln();
    x[seen] -= 1.0;
    loss
}

/// Moves the factors of some outcomes half way towards the real frequencies.
pub fn steer(factors: &mut [f32], real: &[u64], written: &[u64]) {
    let (x, y) = (real.iter().sum::<u64>() as f64, written.iter().sum::<u64>() as f64);
    if x == 0.0 || y == 0.0 {
        return;
    }
    for ((f, &a), &b) in factors.iter_mut().zip(real).zip(written) {
        // Two pseudo-counts keep rare outcomes in place.
        *f *= (((a as f64 + 2.0 * x / (x + y)) / (b as f64 + 2.0 * y / (x + y))) * y / x).sqrt() as f32;
    }
}

/// Draws an outcome in proportion to its weight. Sums of eight are independent of each other, which is quicker.
#[inline]
pub fn draw(weights: &[f32], rng: &mut Rng) -> usize {
    if weights.len() < 8 {
        let mut left = rng.unit() as f32 * weights.iter().sum::<f32>();
        let passed = weights
            .iter()
            .map(|w| {
                left -= w;
                (left >= 0.0) as usize
            })
            .sum::<usize>();
        if passed < weights.len() {
            return passed;
        }
        return weights.iter().rposition(|&w| w > 0.0).unwrap_or(0);
    }
    let mut sums = [0f32; 32];
    let sums = &mut sums[..weights.len().div_ceil(8)];
    let (eights, rest) = weights.as_chunks::<8>();
    for (s, w) in sums.iter_mut().zip(eights) {
        *s = w.iter().sum()
    }
    if !rest.is_empty() {
        sums[eights.len()] = rest.iter().sum()
    }
    let mut left = rng.unit() as f32 * sums.iter().sum::<f32>();
    // The same steps as below without a branch that is hard to foresee.
    if weights.len() <= 64 {
        let (mut rest, mut all) = (left, [0f32; 8]);
        let i = all
            .iter_mut()
            .zip(&*sums)
            .map(|(x, s)| {
                *x = rest;
                rest -= s;
                (rest >= 0.0) as usize
            })
            .sum::<usize>();
        if let Some(w) = eights.get(i) {
            let mut left = all[i];
            let passed = w
                .iter()
                .map(|w| {
                    left -= w;
                    (left >= 0.0) as usize
                })
                .sum::<usize>();
            if passed < 8 {
                return 8 * i + passed;
            }
        }
    }
    for (i, (w, &s)) in weights.chunks(8).zip(&*sums).enumerate() {
        if left >= s {
            left -= s;
            continue;
        }
        // Weights are never negative, so counting finds the first place below zero without a branch per value.
        let passed = w
            .iter()
            .map(|w| {
                left -= w;
                (left >= 0.0) as usize
            })
            .sum::<usize>();
        if passed < w.len() {
            return 8 * i + passed;
        }
    }
    // Rounding can leave a tiny rest.
    weights.iter().rposition(|&w| w > 0.0).unwrap_or(0)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn toy(rng: &mut Rng, molecules: usize, length: usize) -> Data {
        let mut d = Data::default();
        for _ in 0..molecules {
            d.starts.push(d.ticks.len() as u32);
            let mut last = 4;
            for _ in 0..length {
                let mut rows = [0u16; ROWS];
                for (i, r) in rows.iter_mut().enumerate() {
                    *r = (4 + i * 3 + rng.below(3)) as u16
                }
                rows[0] = last;
                d.ticks.push(Tick {
                    rows,
                    outcome: [rng.below(7) as u8, rng.below(4) as u8, rng.below(3) as u8],
                    known: rng.unit() < 0.9,
                    at: d.marks.len() as u32,
                });
                for _ in 0..rng.below(3) {
                    // The next value usually repeats the previous one.
                    let value = if last < 4 && rng.unit() < 0.9 { last as u8 } else { rng.below(4) as u8 };
                    d.marks.push(Mark {
                        extra: [rng.below(3) as u16, 3 + last.min(4), NONE, last.min(7), NONE],
                        value: if rng.unit() < 0.1 { SKIP } else { value },
                    });
                    last = value as u16;
                }
            }
        }
        d.close();
        d
    }

    #[test]
    fn other_tables_keep_what_was_learned() {
        let net = Net::<32>::new(44, 8, 4, &mut Rng::new(8, 0));
        // Two rows more in the middle, which repeat the one before, and three at the end that nobody knows.
        let new = net.with_rows(49, 9, |i| if i < 20 { i } else { (i - 2).max(19) });
        let (a, b) = (layout::<32>(44, 8, 4), layout::<32>(49, 9, 4));
        assert_eq!(new.weights.len(), b.end);
        for (old, now, n) in [(a.gate, b.gate, Net::<32>::G), (a.skip, b.skip, Net::<32>::M), (a.risk, b.risk, Net::<32>::M)] {
            for (i, j) in [(0, 0), (19, 19), (20, 19), (21, 19), (22, 20), (45, 43)] {
                assert_eq!(new.row(now, i, n), net.row(old, j, n), "row {i}")
            }
            assert!((46..49).all(|i| new.row(now, i, n).iter().all(|&x| x == 0.0)));
        }
        assert!(
            new.row(b.extra, 7, Net::<32>::M) == net.row(a.extra, 7, Net::<32>::M)
                && new.row(b.extra, 8, Net::<32>::M).iter().all(|&x| x == 0.0)
        );
        assert_eq!(new.weights[b.turn..], net.weights[a.turn..]);
    }

    #[test]
    fn gradient_matches_small_changes() {
        let mut rng = Rng::new(8, 0);
        let data = toy(&mut rng, 3, 40);
        let mut net = Net::<32>::new(44, 8, 4, &mut rng);
        let mut grad = vec![0f32; net.weights.len()];
        let start = || lanes(&data, &mut Rng::new(4, 0));
        net.learn(&data, &mut start(), &mut grad, true);
        let l = layout::<32>(44, 8, 4);
        let loss = |net: &Net<32>| {
            let x = net.learn(&data, &mut start(), &mut [], false);
            3.0 * x[0] + x[1]
        };
        for (name, at, n) in [
            ("gate", l.gate, l.skip),
            ("skip", l.skip, l.risk),
            ("risk", l.risk, l.extra),
            ("extra", l.extra, l.turn),
            ("turn", l.turn, l.gate_bias),
            ("gate bias", l.gate_bias, l.a),
            ("a", l.a, l.b),
            ("b", l.b, l.c),
            ("c", l.c, l.d),
            ("d", l.d, l.end),
        ] {
            // Step along the gradient of one block, so that single precision suffices.
            let norm = grad[at..n].iter().map(|g| (*g as f64).powi(2)).sum::<f64>().sqrt();
            let step = 0.02 / norm;
            let saved = net.weights.clone();
            let mut side = |k: f64| {
                for i in at..n {
                    net.weights[i] = saved[i] + (k * step * grad[i] as f64) as f32
                }
                loss(&net)
            };
            let slope = (side(1.0) - side(-1.0)) / 0.04;
            net.weights = saved;
            assert!((slope / norm - 1.0).abs() < 0.03, "{name}: {slope} {norm}");
        }
    }

    #[test]
    fn learns_memory_and_writes_what_it_scores() {
        let mut rng = Rng::new(9, 0);
        let data = toy(&mut rng, 400, 60);
        let net = Net::<32>::train(&data, None, 1, 44, 8, 4, 100, |_| {});
        let (mut lanes, mut sum) = (lanes(&data, &mut rng), [0.0; 3]);
        while lanes.iter().any(|x| x.which < x.molecules.len()) {
            let part = net.learn(&data, &mut lanes, &mut [], false);
            sum = std::array::from_fn(|i| sum[i] + part[i]);
        }
        let quality = sum[1] / sum[2];
        // Repeats at 90% plus a quarter of the rest leave 0.35 nats, four equal values would cost 1.39.
        assert!(quality < 0.45, "{quality}");
        let mut state = State::default();
        let mut by_hand = 0.0;
        let mut n = 0.0;
        for t in 0..60 {
            let k = &data.ticks[t];
            net.tick(&[k.rows], &mut state);
            for m in &data.marks[k.at as usize..data.ticks[t + 1].at as usize] {
                let mut w = [0f32; 8];
                net.quality(&[(0, m.extra)], &state, &mut w);
                if m.value != SKIP {
                    by_hand -= (w[m.value as usize % 4] / w[..4].iter().sum::<f32>()).ln() as f64;
                    n += 1.0
                }
            }
        }
        let mut lane = [Lane { molecules: vec![0], which: 0, tick: 0, h: [0.0; 32] }];
        let x = net.learn(&data, &mut lane, &mut [], false);
        assert!(x[2] == n && (x[1] - by_hand).abs() < 1e-2, "{x:?} {by_hand}");
    }

    #[test]
    fn lanes_do_not_influence_each_other() {
        let mut rng = Rng::new(3, 0);
        let net = Net::<32>::new(44, 8, 5, &mut rng);
        let rows: Vec<[[u16; ROWS]; 3]> =
            (0..20).map(|_| std::array::from_fn(|_| std::array::from_fn(|_| rng.below(44) as u16))).collect();
        let write = |lanes: &[usize]| {
            let (mut s, mut e, mut q) = (State::default(), [[0f32; PAD]; WIDTH], [0f32; 24]);
            for r in &rows {
                let r: Vec<_> = lanes.iter().map(|&i| r[i]).collect();
                net.tick(&r, &mut s);
                net.errors(&r, &s, &mut e);
            }
            // Only the last lane writes a base.
            net.quality(&[(lanes.len() - 1, [1, 2, NONE, NONE, NONE])], &s, &mut q);
            (e[lanes.len() - 1], q[..5].to_vec())
        };
        assert_eq!(write(&[2]), write(&[0, 1, 2]));
    }

    #[test]
    fn fast_loops_give_the_same_bits() {
        let mut rng = Rng::new(8, 0);
        let mut fill = |n: usize| -> Vec<f32> { (0..n).map(|_| rng.unit() as f32 - 0.5).collect() };
        for n in [8, 16, 24, 56, 64, 96] {
            for lanes in [1, 2, 3, 4, 7, WIDTH] {
                let (rows, start) = (fill(n * 32), fill(n * lanes));
                let x: Vec<[f32; 32]> = (0..lanes).map(|_| fill(32).try_into().unwrap()).collect();
                let (mut a, mut b) = (start.clone(), start);
                product(&mut a, n, &x, &rows);
                plain_product(&mut b, n, &x, &rows);
                assert_eq!(a, b);
            }
            let (table, start, which) = (fill(n * 20), fill(n), std::array::from_fn(|i| (i * 7 % 20) as u16));
            let (mut a, mut b) = (vec![0.0; n], vec![0.0; n]);
            gather(&mut a, &start, &table, &which);
            plain_gather(&mut b, &start, &which.map(|i| &table[i as usize * n..][..n]));
            assert_eq!(a, b);
        }
    }

    /// Reads and models must not depend on the processor.
    #[test]
    fn wide_and_plain_code_give_the_same_bits() {
        let mut rng = Rng::new(5, 0);
        let mut some = |n: usize| (0..n).map(|_| (rng.unit() * 2.0 - 1.0) as f32).collect::<Vec<f32>>();
        let bits = |x: &[f32]| x.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
        for n in [8, 16, 32, 40, 56, 96, 136] {
            let rows = some(n * 64);
            for lanes in [1, 2, 3, 4, 7, 8, 11, 16] {
                let mut x: Vec<[f32; 64]> = (0..lanes).map(|_| some(64).try_into().unwrap()).collect();
                let start = some(n * lanes);
                let (mut a, mut b) = (start.clone(), start.clone());
                product(&mut a, n, &x, &rows);
                plain_product(&mut b, n, &x, &rows);
                assert_eq!(bits(&a), bits(&b), "{n} {lanes}");
                // Negative numbers cut to zero are left out.
                x.as_flattened_mut().iter_mut().for_each(|x| *x = x.max(0.0));
                let (mut a, mut b) = (start.clone(), start);
                thin_product(&mut a, n, &x, &rows);
                plain_product(&mut b, n, &x, &rows);
                assert_eq!(bits(&a), bits(&b), "{n} {lanes}");
            }
            let (y, list) = (some(n), [3u8, 9, 10, 0, 63, 20, 21, 7, 8, 40, 41]);
            let mut sums = [0f32; 16];
            dots(&rows, &y, &list, &mut sums);
            for (&i, x) in list.iter().zip(sums) {
                assert_eq!(x.to_bits(), dot(&rows[i as usize * n..][..n], &y).to_bits())
            }
            // More updates than fit at once.
            let (mut later, mut a) = (Later::<32>::new(n), some(n * 32));
            let mut b = a.clone();
            for _ in 0..Later::<32>::ROOM + 5 {
                let (x, d): ([f32; 32], _) = (some(32).try_into().unwrap(), some(n));
                later.push(&x, &d, &mut a);
                for (&x, b) in x.iter().zip(b.chunks_exact_mut(n)) {
                    axpy(b, x, &d)
                }
            }
            later.done(&mut a);
            assert_eq!(bits(&a), bits(&b), "{n}");
        }
    }

    /// The quick way through many weights takes the same steps as the plain one.
    #[test]
    fn quick_draws_match_plain_ones() {
        let mut rng = Rng::new(6, 0);
        for round in 0..20_000 {
            let n = 8 + round % 60;
            let weights: Vec<f32> = (0..n).map(|_| if rng.below(3) == 0 { 0.0 } else { rng.unit().powi(6) as f32 }).collect();
            let seed = rng.next();
            let mut left = Rng::new(seed, 0).unit() as f32 * weights.chunks(8).map(|w| w.iter().sum::<f32>()).sum::<f32>();
            let mut plain = None;
            for (i, w) in weights.chunks(8).enumerate() {
                let sum: f32 = w.iter().sum();
                if left >= sum {
                    left -= sum;
                    continue;
                }
                for (j, w) in w.iter().enumerate() {
                    left -= w;
                    if left < 0.0 {
                        plain = Some(8 * i + j);
                        break;
                    }
                }
                if plain.is_some() {
                    break;
                }
            }
            let plain = plain.unwrap_or_else(|| weights.iter().rposition(|&w| w > 0.0).unwrap_or(0));
            assert_eq!(draw(&weights, &mut Rng::new(seed, 0)), plain);
        }
    }

    #[test]
    fn draws_follow_the_weights() {
        let mut rng = Rng::new(3, 0);
        let weights: Vec<f32> = (0..21).map(|i| if i % 5 == 0 { 0.0 } else { i as f32 }).collect();
        let mut seen = [0f64; 21];
        for _ in 0..200_000 {
            seen[draw(&weights, &mut rng)] += 1.0 / 200_000.0
        }
        let sum: f32 = weights.iter().sum();
        assert!(
            seen.iter().zip(&weights).all(|(s, w)| (s - (w / sum) as f64).abs() < 0.004 && (*w > 0.0 || *s == 0.0)),
            "{seen:?}"
        );
    }

    #[test]
    fn fast_exponential_is_close() {
        // Nothing may leave the range of the unchecked conversion.
        for x in [f32::NAN, -f32::NAN, f32::INFINITY, f32::NEG_INFINITY, f32::MAX, f32::MIN] {
            assert!(exp(x).is_finite() && exp(x) > 0.0, "{x}")
        }
        for i in -700..700 {
            let x = i as f32 / 10.0;
            assert!((exp(x) as f64 / (x as f64).exp() - 1.0).abs() < 2e-5, "{x}");
        }
    }
}
