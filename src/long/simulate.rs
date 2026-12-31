use super::*;

/// Reads written together. A read has its own random numbers and does not depend on the others.
pub(super) const BLOCK: usize = 128;
/// Memory that a thread needs for every base of a block, measured with all platforms.
const EACH: usize = 8;

pub struct Job<'a> {
    pub model: &'a Long,
    pub genome: &'a Genome<'a>,
    pub coverage: f64,
    pub seed: u64,
}

pub(super) struct Tables {
    size: Alias,
    foreign: Alias,
    ragged_size: Alias,
    ragged_quality: Alias,
    drift: Alias,
    groups: Alias,
    site: Factors,
    loops: Option<Loops>,
    noise: Option<Alias>,
    pairs: Option<Alias>,
    /// Chance to read a molecule by its GC percent. Empty without an effect.
    gc: Vec<f64>,
}

impl Tables {
    /// Chance to read these bases.
    fn read(&self, m: &Long, place: &Place, start: usize, n: usize) -> f64 {
        let gc = if self.gc.is_empty() { 1.0 } else { self.gc[gc_percent(&place.contig.seq[start..start + n]).unwrap_or(50)] };
        gc * uneven::keep(&m.uneven, place.key, start + n / 2)
    }

    pub(super) fn new(m: &Long) -> Self {
        Tables {
            size: Alias::new(&m.size, SIZES),
            foreign: Alias::new(&m.foreign, SIZES),
            ragged_size: Alias::new(&m.ragged_size, RAGGED),
            ragged_quality: Alias::new(&m.ragged_quality, m.alphabet.len()),
            drift: Alias::new(&m.drift, LEVELS),
            groups: Alias::new(&m.groups, READS),
            site: Factors::new(&m.site),
            loops: Loops::new(&m.slips, m.alphabet.len()),
            gc: m.gc.iter().map(|x| (x / m.gc.iter().fold(0f32, |a, &b| a.max(b))) as f64).collect(),
            noise: (!m.slips.garbled.is_empty()).then(|| Alias::new(&m.slips.noise, m.alphabet.len())),
            pairs: (!m.pairs.is_empty()).then(|| Alias::new(&m.pairs, repeat::CHANGES)),
        }
    }
}

pub fn run(job: &Job, out: &mut [Out], progress: impl FnMut(f64)) -> Result<Totals> {
    let m = job.model;
    let t = Tables::new(m);
    let places = job.genome;
    // Choosing every molecule first fixes the exact depth independently of threads.
    let lengths = Alias::new(&m.lengths, LENGTHS);
    // One read is the least that can be written, however low the depth.
    let target = ((job.coverage * job.genome.size).round() as u64).max(1);
    let mut rng = Rng::new(job.seed, u64::MAX);
    let (mut plan, mut sum) = (Vec::new(), 0u64);
    while sum < target {
        let place = places.index(&mut rng);
        let n = m.length((lengths.sample(0, &mut rng) as f64 + rng.unit()) / LENGTHS as f64) as usize;
        let n = n.clamp(1, places.places[place].len);
        // The last read is kept when that brings the total closer.
        if sum + n as u64 / 2 > target && !plan.is_empty() {
            break;
        }
        sum += n as u64;
        plan.push((place as u32, n as u32));
    }
    let ends = blocks(plan.iter().map(|x| x.1), sum);
    let starts = |b: usize| if b == 0 { 0 } else { ends[b - 1] };
    let largest =
        (0..ends.len()).map(|b| plan[starts(b)..ends[b]].iter().map(|x| x.1 as usize).sum::<usize>()).max().unwrap_or(0);
    let (threads, room) = memory::share(EACH * largest + (1 << 20))?;
    engine::run(ends.len() as u64, threads, room, out, progress, |b| {
        let first = starts(b as usize);
        block(m, &t, places, first, &plan[first..ends[b as usize]], job.seed)
    })
}

/// Where blocks of reads end. Small jobs get small blocks, or threads run out of work before the end. A block has some reads
/// at least, as they are written side by side. The sizes must not depend on the number of threads, as the compressed file would.
fn blocks(reads: impl Iterator<Item = u32>, bases: u64) -> Vec<usize> {
    let (mut ends, mut n, mut sum) = (Vec::new(), 0, 0);
    let mut last = 0;
    for x in reads {
        n += 1;
        sum += x as u64;
        if n - last == BLOCK || n - last >= BLOCK / 2 && sum >= bases / 256 {
            ends.push(n);
            (last, sum) = (n, 0);
        }
    }
    if last < n {
        ends.push(n)
    }
    ends
}

fn block(m: &Long, t: &Tables, places: &Genome, first: usize, plan: &[(u32, u32)], seed: u64) -> Block {
    let start = |i: usize| {
        let (place, n) = plan[i];
        let mut rng = Rng::new(seed, (first + i) as u64);
        let (place, total) = (&places.places[place as usize], n as usize);
        let fold = (rng.unit() < m.fold as f64).then(|| m.folds[rng.below(m.folds.len())]);
        let glued = (fold.is_none() && m.glue > 0.0 && rng.unit() < m.glue as f64).then(|| m.glued[rng.below(m.glued.len())]);
        let mut n = fold.map(|f| f.0).or(glued).map_or(total, |ratio| ((total as f64 / (1.0 + ratio as f64)) as usize).max(1));
        // Either molecule may come first.
        if glued.is_some() && n < total && rng.below(2) == 0 {
            n = total - n
        }
        let whole = &place.contig.seq;
        let start = place.accepted(n, &mut rng, |s| t.read(m, place, s, n));
        let forward = rng.next() >> 63 == 0;
        let mut template = whole[start..start + n].to_vec();
        if !forward {
            flip(&mut template)
        }
        let sign = |forward: bool| if forward { "+" } else { "-" };
        let mut head = format!("@read_{} hap={} ref={}:{}-{}", first + i + 1, place.hap, place.contig.name, start + 1, start + n);
        let mut strand = sign(forward).to_string();
        let mut parts = Vec::new();
        // A read that folds back repeats the end of its molecule along the other strand.
        if let Some((part, group)) = fold.map(|f| (turn(n, total - n, f.1 as usize), f.2 as usize)).filter(|b| !b.0.is_empty()) {
            let (a, b) =
                if forward { (start + part.start, start + part.end) } else { (start + n - part.end, start + n - part.start) };
            write!(head, ",{}:{}-{}", place.contig.name, a + 1, b).unwrap();
            strand = format!("{strand},{}", sign(!forward));
            let mut back = template[part].to_vec();
            flip(&mut back);
            parts.push(Part { from: 0, length: back.len(), group: Some(group), ends: [false, true], template: back });
        }
        let mut group = None;
        if glued.is_some() && n < total {
            // The header names one haplotype, so both molecules come from it.
            let other = (0..100).map(|_| &places.places[places.index(&mut rng)]).find(|x| x.hap == place.hap).unwrap_or(place);
            let size = (total - n).min(other.len);
            let start = other.accepted(size, &mut rng, |s| t.read(m, other, s, size));
            let forward = rng.below(2) == 0;
            let mut more = other.contig.seq[start..start + size].to_vec();
            if !forward {
                flip(&mut more)
            }
            write!(head, ",{}:{}-{}", other.contig.name, start + 1, start + size).unwrap();
            strand = format!("{strand},{}", sign(forward));
            // The same pore or well reads both, equally well.
            group = Some(t.groups.sample(m.spans.partition_point(|&x| x <= total), &mut rng));
            parts.push(Part { from: 0, length: size, group, ends: [false, true], template: more });
        }
        parts.push(Part { from: 0, length: n, group, ends: [true, parts.is_empty()], template });
        (format!("{head} strand={strand}\n"), parts, rng)
    };
    let (heads, pens): (Vec<_>, _) = (0..plan.len()).map(start).map(|(head, parts, rng)| (head, Pen::new(parts, rng))).unzip();
    let mut done = write(m, t, pens);
    // The machine never gave out reads this poor. They are written again from the same molecule and with the same read group.
    for again in 1..=TRIES {
        let poor: Vec<usize> =
            (0..done.len()).filter(|&i| m.worst < 1.0 && promised(done[i].qual.iter().map(|q| q - 33)) > m.worst).collect();
        if poor.is_empty() {
            break;
        }
        let pens = poor
            .iter()
            .map(|&i| {
                let (_, mut parts, mut rng) = start(i);
                let part = parts.last_mut().unwrap();
                part.group = Some(t.groups.sample(m.spans.partition_point(|&x| x <= part.length), &mut rng.clone()));
                Pen::new(parts, Rng::new(rng.next(), again))
            })
            .collect();
        for (i, pen) in poor.iter().zip(write(m, t, pens)) {
            done[*i] = pen
        }
    }
    let mut text = Vec::new();
    let mut totals = Totals::default();
    for (pen, head) in done.iter().zip(&heads) {
        for part in [head.as_bytes(), &pen.seq, b"\n+\n", &pen.qual, b"\n"] {
            text.extend_from_slice(part)
        }
        totals.read(pen.genomic, pen.right, pen.aligned);
        totals.lengths.push(pen.seq.len() as u32);
    }
    Ok((vec![compress(text)], totals))
}

/// The part of a molecule of `n` bases that a fold reads again, `size` bases long and `skip` before the end.
fn turn(n: usize, size: usize, skip: usize) -> Range<usize> {
    let end = n.saturating_sub(skip);
    end.saturating_sub(size)..end
}

/// A base that belongs to neither neighbour. One that did would only lengthen a run.
fn stranger(before: u8, after: u8, rng: &mut Rng) -> u8 {
    loop {
        let b = b"ACGT"[rng.below(4)];
        if b != before && b != after {
            return b;
        }
    }
}

/// A template that is all or part of a read.
pub(super) struct Part {
    pub(super) template: Vec<u8>,
    /// Where the template starts in the whole read and the length of that. Quality differs between start and middle.
    pub(super) from: usize,
    pub(super) length: usize,
    /// Read group, drawn by length when not given.
    pub(super) group: Option<usize>,
    /// Whether the start and end may be ragged.
    pub(super) ends: [bool; 2],
}

/// One read while it is written.
pub(super) struct Pen {
    rng: Rng,
    /// What is left to write, the next part last.
    parts: Vec<Part>,
    pub(super) seq: Vec<u8>,
    pub(super) qual: Vec<u8>,
    /// Read position of every template base and the end, where wanted.
    pub(super) path: Option<Vec<usize>>,
    /// Matching bases, aligned columns and read bases that stand on a template base.
    right: usize,
    aligned: usize,
    genomic: usize,
    /// Quality level of each stretch of the current part, the place in its template and what was written last.
    levels: Vec<usize>,
    repeats: Vec<u8>,
    /// Repeats of two letters still to come, the next one last, and how many units of the current one have to be
    /// written once more.
    pairs: Vec<(usize, usize)>,
    again: usize,
    at: usize,
    last: Before,
    before: usize,
    gone: bool,
    /// Whether the last run and the one before hold errors.
    near: [usize; 2],
    /// Length of the run at that place.
    run: usize,
    /// Where in the template the next loop, the next jump and the next garbled stretch come, and how often one does.
    stuck: usize,
    jump: usize,
    garble: usize,
    garbled: f32,
}

/// What one lane writes for the current run.
#[derive(Clone, Copy, Default)]
struct Plan {
    len: usize,
    n: usize,
    foreign: usize,
    wrong: usize,
    call: usize,
    next: u8,
    also: [Option<(usize, usize)>; MORE],
}

impl Pen {
    pub(super) fn new(parts: Vec<Part>, rng: Rng) -> Self {
        let n = parts.iter().map(|p| p.template.len()).sum::<usize>();
        Pen {
            rng,
            parts,
            seq: Vec::with_capacity(n + n / 8),
            qual: Vec::with_capacity(n + n / 8),
            path: None,
            right: 0,
            aligned: 0,
            genomic: 0,
            levels: Vec::new(),
            repeats: Vec::new(),
            pairs: Vec::new(),
            again: 0,
            at: 0,
            last: Before::none(0),
            before: 0,
            gone: false,
            near: [0; 2],
            run: 0,
            stuck: usize::MAX,
            jump: usize::MAX,
            garble: usize::MAX,
            garbled: 0.0,
        }
    }

    /// Prepares the next part.
    fn begin(&mut self, m: &Long, t: &Tables) {
        let part = &self.parts[self.parts.len() - 1];
        let span = m.spans.partition_point(|&x| x <= part.length);
        let (group, mut level) = (part.group.unwrap_or_else(|| t.groups.sample(span, &mut self.rng)), LEVELS);
        self.levels.clear();
        repeat::mark(&part.template, false, &mut self.repeats);
        if t.pairs.is_some() {
            self.pairs = repeat::pairs(&part.template);
            self.pairs.reverse();
        }
        let need = stretches(part.length, m.stretch);
        if let Some(courses) = m.courses.get(group) {
            follow(courses, need, m.whole, &mut self.rng, &mut self.levels)
        }
        for _ in self.levels.len()..need {
            level = t.drift.sample(group * (LEVELS + 1) + level, &mut self.rng);
            self.levels.push(level);
        }
        (self.at, self.last, self.before, self.gone, self.near) = (0, Before::none(m.alphabet.len()), PAST - 1, false, [0; 2]);
        (self.stuck, self.jump) = (slips::wait(m.slips.stuck, &mut self.rng), slips::wait(m.slips.lost, &mut self.rng));
        self.garbled = *m.slips.garbled.get(group).unwrap_or(&0.0);
        self.garble = slips::wait(self.garbled, &mut self.rng);
        self.ragged(m, t, 0);
    }

    fn ragged(&mut self, m: &Long, t: &Tables, end: usize) {
        if !self.parts[self.parts.len() - 1].ends[end] || self.rng.unit() >= m.ragged[end] as f64 {
            return;
        }
        let mut prev = m.alphabet.len();
        let i = t.ragged_size.sample(end, &mut self.rng);
        let n = ragged_edge(i) + self.rng.below(ragged_edge(i + 1) - ragged_edge(i));
        let k = m.alphabet.len();
        let table = if n >= FEW && m.ragged_quality.len() > (k + 1) * k { k + 1 } else { 0 };
        let adapter = &m.adapters[end];
        for _ in 0..n {
            prev = t.ragged_quality.sample(table + prev, &mut self.rng);
            if adapter.share <= 0.0 {
                self.seq.push(b"ACGT"[self.rng.below(4)])
            }
            self.qual.push(m.alphabet[prev] + 33);
        }
        if adapter.share > 0.0 {
            adapter.write(n, end == 0, &mut self.rng, &mut self.seq)
        }
    }

    /// Ends finished parts and starts the next. False when the read is complete.
    fn ready(&mut self, m: &Long, t: &Tables) -> bool {
        if let Some(path) = &mut self.path {
            path.push(self.seq.len())
        }
        self.ragged(m, t, 1);
        self.parts.pop();
        if self.parts.is_empty() {
            return false;
        }
        self.begin(m, t);
        true
    }

    fn rows(&mut self, m: &Long) -> [u16; ROWS] {
        let part = &self.parts[self.parts.len() - 1];
        let (template, p) = (&part.template, self.at);
        self.run = template[p..].iter().take_while(|&&b| b == template[p]).count();
        rows(
            context(template, p, self.run, false, &m.cap),
            self.before,
            self.levels[stretch(part.from + p, part.length, m.stretch)],
            &self.last,
            self.repeats[p],
            self.last.recent(&m.recent),
            Shape::of(&m.net),
        )
    }

    /// Draws the errors of the current run.
    fn plan(&mut self, m: &Long, t: &Tables, odds: &mut [f32; PAD]) -> Plan {
        let template = &self.parts[self.parts.len() - 1].template;
        let (p, len, rng) = (self.at, self.run, &mut self.rng);
        let base = template[p];
        let factors = &m.odds[(len.min(LONG) - 1) * PARTS[3]..][..PARTS[3]];
        for i in (0..PARTS[1]).chain(PARTS[2]..PARTS[3]) {
            odds[i] *= factors[i]
        }
        for b in 0..4 {
            odds[PARTS[1] + b] *= factors[PARTS[1] + (b != code(base)) as usize]
        }
        t.site.apply(site::key(template, p, len, false), code(base), odds);
        let part = |i: usize, rng: &mut Rng| draw(&odds[PARTS[i]..PARTS[i + 1]], rng);
        let (change, call, mut foreign);
        if m.joint.is_empty() {
            change = part(0, rng) as i32 - LARGE as i32;
            call = part(1, rng);
            foreign = part(2, rng);
        } else {
            let factors = &m.joint[match self.near {
                [1, _] => 1,
                [_, 1] => 2,
                _ => 0,
            } * TOGETHER..][..TOGETHER];
            let own = PARTS[1] + code(base).min(3);
            let calls = [odds[own], odds[PARTS[1]..PARTS[2]].iter().sum::<f32>() - odds[own]];
            // Weight of a wrong base and of foreign ones, given what happens to the length.
            let rest: [[f32; 6]; 3] = std::array::from_fn(|c| {
                std::array::from_fn(|i| factors[c * 6 + i] * calls[i / 3].max(0.0) * odds[PARTS[2] + i % 3])
            });
            let sums = rest.map(|x| x.iter().sum::<f32>());
            let lengths: [f32; PARTS[1]] = std::array::from_fn(|i| odds[i] * sums[(i > LARGE) as usize + (i >= LARGE) as usize]);
            change = draw(&lengths, rng) as i32 - LARGE as i32;
            let both = draw(&rest[(change.signum() + 1) as usize], rng);
            foreign = both % 3;
            call = if both < 3 {
                own - PARTS[1]
            } else {
                odds[own] = 0.0;
                draw(&odds[PARTS[1]..PARTS[2]], rng)
            };
        }
        let mut size = change.unsigned_abs() as usize;
        if size == LARGE {
            size += t.size.sample((change < 0) as usize * RUNS + run_group(len), rng)
        }
        if foreign == 2 {
            foreign += t.foreign.sample(0, rng)
        }
        let n = if change < 0 { len.saturating_sub(size) } else { len + size };
        let next = *template.get(p + len).unwrap_or(&b'N');
        let mut also = [None; MORE];
        // A base like a neighbour often stands next to it.
        let wrong = if !m.stands.is_empty() && n > 0 && call != code(base) {
            let before = if p > 0 { template[p - 1] } else { b'N' };
            let row = &m.stands[stand(b"ACGT"[call], [before, base, next], len)..][..3];
            // Runs of two have no inside.
            let row = [row[0], if n > 2 { row[1] } else { 0.0 }, row[2]];
            let first = match if n == 1 { 0 } else { draw(&row, rng) } {
                0 => 0,
                1 => 1 + rng.below(n - 2),
                _ => n - 1,
            };
            for i in 0..MORE.min(n - 1) {
                if rng.unit() >= m.more[run_group(len)] as f64 {
                    break;
                }
                let at = rng.below(n);
                if at != first && !also.iter().flatten().any(|x: &(usize, usize)| x.0 == at) {
                    also[i] = Some((at, (code(base) + 1 + rng.below(3)) % 4))
                }
            }
            first
        } else if n == 0 || call == code(base) {
            usize::MAX
        } else if call == code(next) {
            n - 1
        } else if p > 0 && call == code(template[p - 1]) {
            0
        } else {
            rng.below(n)
        };
        self.aligned += len.max(n) + foreign;
        self.genomic += len.min(n);
        self.right += len.min(n) - (wrong < len.min(n)) as usize - also.iter().flatten().filter(|x| x.0 < len.min(n)).count();
        if let Some(path) = &mut self.path {
            path.extend((0..len).map(|i| self.seq.len() + i.min(n)))
        }
        Plan { len, n, foreign, wrong, call, next, also }
    }

    /// Writes base `j` of the current run and returns its row for the quality.
    fn call(&mut self, plan: &Plan, j: usize, shape: Shape) -> [u16; EXTRA] {
        let template = &self.parts[self.parts.len() - 1].template;
        let base = template[self.at];
        let Plan { len, n, foreign, wrong, call, next, also } = *plan;
        let other = if j == wrong { Some(call) } else { also.iter().flatten().find(|x| x.0 == j).map(|x| x.1) };
        let (role, letter) = if j >= n {
            (
                Role::Foreign,
                stranger(if j == n { base } else { b'N' }, if j + 1 == n + foreign { next } else { b'N' }, &mut self.rng),
            )
        } else if let Some(call) = other {
            let slip = slips(b"ACGT"[call], self.at.checked_sub(1).map(|x| &template[x]), Some(&next), j, n);
            (if slip { Role::Slip } else { Role::Sub }, b"ACGT"[call])
        } else {
            (Role::Run, base)
        };
        self.seq.push(letter);
        extra(tag(role, len, j, n, n != len || (self.gone && j == 0)), j.min(n), n, &self.last, shape)
    }

    /// Moves on to the next run. False at the end of the part.
    fn advance(&mut self, m: &Long, t: &Tables, plan: &Plan) -> bool {
        self.gone = plan.n + plan.foreign == 0;
        self.before = past(plan.n as i32 - plan.len as i32, plan.wrong != usize::MAX, plan.foreign > 0);
        self.near = [(plan.n != plan.len || plan.wrong != usize::MAX || plan.foreign > 0) as usize, self.near[0]];
        self.at += plan.len;
        let template = &self.parts[self.parts.len() - 1].template;
        if self.at >= self.stuck && self.at < template.len() {
            if let Some(loops) = &t.loops {
                self.aligned += loops.write(&m.slips, &m.alphabet, &mut self.rng, &mut self.seq, &mut self.qual)
            }
            self.stuck = self.at.saturating_add(slips::wait(m.slips.stuck, &mut self.rng));
        }
        let (mut skip, mut written) = (0, 0);
        if self.at >= self.jump && self.at < template.len() {
            skip = m.slips.jumps[self.rng.below(m.slips.jumps.len())] as usize;
        } else if let (Some(noise), true) = (&t.noise, self.at >= self.garble && self.at < template.len()) {
            (written, skip) = slips::garble(&m.slips, noise, &m.alphabet, &mut self.rng, &mut self.seq, &mut self.qual);
        }
        if skip > 0 {
            let from = self.at;
            self.at = (from + skip).min(template.len() - 1);
            // The next run is read from its start.
            while self.at < template.len() && template[self.at] == template[self.at - 1] {
                self.at += 1
            }
            let gone = self.at - from;
            self.aligned += gone.max(written);
            let start = self.seq.len() - written;
            if let Some(path) = &mut self.path {
                path.extend((0..gone).map(|i| start + i * written / gone.max(1)))
            }
            if from >= self.jump {
                self.jump = self.at.saturating_add(slips::wait(m.slips.lost, &mut self.rng))
            } else {
                self.garble = self.at.saturating_add(slips::wait(self.garbled, &mut self.rng))
            }
        }
        if let Some(changes) = &t.pairs {
            self.stutter(changes)
        }
        self.at < self.parts[self.parts.len() - 1].template.len()
    }
}

impl Pen {
    /// After the first unit of a repeat of two letters its next ones may be left out, or that unit is written again.
    fn stutter(&mut self, changes: &Alias) {
        while self.pairs.last().is_some_and(|x| x.1 < self.at + 2) {
            self.pairs.pop();
            self.again = 0
        }
        let Some(&(start, end)) = self.pairs.last() else { return };
        if self.at != start + 2 {
            return;
        }
        if self.again == 0 {
            let change = changes.sample(repeat::class(end - start), &mut self.rng) as i32 - repeat::MOST as i32;
            if change <= 0 {
                self.pairs.pop();
                let gone = (2 * change.unsigned_abs() as usize).min((end - self.at) / 2 * 2);
                if gone == 0 {
                    return;
                }
                if let Some(path) = &mut self.path {
                    path.extend(std::iter::repeat_n(self.seq.len(), gone))
                }
                self.at += gone;
                self.aligned += gone;
                (self.gone, self.before, self.near[0]) = (true, past(-1, false, false), 1);
                return;
            }
            self.again = change as usize + 1;
        }
        self.again -= 1;
        if self.again == 0 {
            self.pairs.pop();
            return;
        }
        // The letters written so far become the extra ones, which match nothing.
        if let Some(path) = &mut self.path {
            path.truncate(path.len() - 2)
        }
        self.at = start;
        (self.genomic, self.right) = (self.genomic.saturating_sub(2), self.right.saturating_sub(2));
    }
}

/// Writes reads side by side, the longest first, and returns them in their order.
pub(super) fn write(m: &Long, t: &Tables, pens: Vec<Pen>) -> Vec<Pen> {
    let (values, shape) = (m.alphabet.len(), Shape::of(&m.net));
    let mut waiting: Vec<(usize, Pen)> = pens.into_iter().enumerate().collect();
    waiting.sort_by_key(|(_, p)| p.parts.iter().map(|x| x.template.len()).sum::<usize>());
    let (mut done, mut lanes) = (Vec::<(usize, Pen)>::new(), Vec::<(usize, Pen)>::new());
    let mut state = State::default();
    let (mut odds, mut weights) = ([[0f32; PAD]; WIDTH], vec![0f32; WIDTH * wide(values)]);
    let (mut rows, mut plans, mut next) = (Vec::with_capacity(WIDTH), [Plan::default(); WIDTH], Vec::with_capacity(WIDTH));
    loop {
        while lanes.len() < WIDTH {
            let Some(mut pen) = waiting.pop() else { break };
            pen.1.begin(m, t);
            state.clear(lanes.len());
            lanes.push(pen);
        }
        if lanes.is_empty() {
            break;
        }
        rows.clear();
        rows.extend(lanes.iter_mut().map(|(_, pen)| pen.rows(m)));
        m.net.tick(&rows, &mut state);
        m.net.errors(&rows, &state, &mut odds);
        for (((_, pen), odds), plan) in lanes.iter_mut().zip(&mut odds).zip(&mut plans) {
            *plan = pen.plan(m, t, odds)
        }
        // Every quality depends on the one before, so runs are written base by base.
        for j in 0.. {
            next.clear();
            for (i, ((_, pen), plan)) in lanes.iter_mut().zip(&plans).enumerate() {
                if j < plan.n + plan.foreign {
                    next.push((i, pen.call(plan, j, shape)))
                }
            }
            if next.is_empty() {
                break;
            }
            m.net.quality(&next, &state, &mut weights);
            for (&(i, extra), weights) in next.iter().zip(weights.chunks_exact_mut(wide(values))) {
                let pen = &mut lanes[i].1;
                let role = tag_role(extra[0] as usize);
                for (w, f) in weights.iter_mut().zip(&m.tilt[role * values..][..values]) {
                    *w *= f
                }
                let value = draw(&weights[..values], &mut pen.rng);
                pen.last.then(j, value, m.alphabet[value]);
                pen.qual.push(m.alphabet[value] + 33);
            }
        }
        for i in (0..lanes.len()).rev() {
            if lanes[i].1.advance(m, t, &plans[i]) {
                continue;
            }
            if lanes[i].1.ready(m, t) {
                state.clear(i);
                continue;
            }
            state.shift(lanes.len() - 1, i);
            done.push(lanes.swap_remove(i));
        }
    }
    done.sort_by_key(|x| x.0);
    done.into_iter().map(|x| x.1).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn repeats_change_by_whole_units_and_the_path_follows() {
        let written = |template: &[u8], change: i32| {
            let mut one = vec![0f32; repeat::PAIRS.len() * repeat::CHANGES];
            one.chunks_mut(repeat::CHANGES).for_each(|x| x[(change + repeat::MOST as i32) as usize] = 1.0);
            let part = Part { template: template.to_vec(), from: 0, length: template.len(), group: None, ends: [false; 2] };
            let mut pen = Pen::new(vec![part], Rng::new(1, 0));
            pen.path = Some(Vec::new());
            pen.pairs = repeat::pairs(template);
            pen.pairs.reverse();
            let table = Alias::new(&one, repeat::CHANGES);
            while pen.at < template.len() {
                let n = template[pen.at..].iter().take_while(|&&b| b == template[pen.at]).count();
                let from = pen.seq.len();
                pen.path.as_mut().unwrap().extend(from..from + n);
                pen.seq.extend_from_slice(&template[pen.at..pen.at + n]);
                pen.at += n;
                pen.stutter(&table);
            }
            let path = pen.path.unwrap();
            assert!(path.len() == template.len() && path.is_sorted() && pen.at == template.len());
            (String::from_utf8(pen.seq).unwrap(), path)
        };
        let template = b"GGCACACACACATTGTGTGTGTGGA";
        assert_eq!(written(template, 0).0.as_bytes(), template);
        assert_eq!(written(template, 1).0, "GGCACACACACACATTGTGTGTGTGTGGA");
        assert_eq!(written(template, 3).0, "GGCACACACACACACACATTGTGTGTGTGTGTGTGGA");
        assert_eq!(written(template, -2).0, "GGCACACATTGTGTGGA");
        // The first unit always stays.
        assert_eq!(written(template, -8).0, "GGCATTGGA");
        // The base after an added unit stands two later.
        let (seq, path) = written(template, 1);
        assert!((0..template.len()).all(|i| seq.as_bytes()[path[i]] == template[i]));
    }

    #[test]
    fn small_jobs_get_small_blocks() {
        let ends = |n: usize, size: u32| blocks(std::iter::repeat_n(size, n), n as u64 * size as u64);
        assert_eq!(ends(1, 100), [1]);
        assert_eq!(ends(200, 100), [64, 128, 192, 200]);
        // Larger ones would only fill memory.
        assert_eq!(ends(128 * 300, 100)[..2], [128, 256]);
        // One very long read ends its block as soon as there are
        // enough others.
        let mixed: Vec<u32> = (0..300).map(|i| if i == 3 { 1_000_000 } else { 10 }).collect();
        assert_eq!(blocks(mixed.iter().copied(), mixed.iter().map(|&x| x as u64).sum()), [64, 192, 300]);
    }

    #[test]
    fn foreign_bases_differ_from_their_neighbours() {
        let mut rng = Rng::new(1, 0);
        let mut seen = HashSet::new();
        for _ in 0..200 {
            seen.insert(stranger(b'A', b'T', &mut rng));
        }
        assert_eq!(seen, HashSet::from(*b"CG"));
        for _ in 0..200 {
            seen.insert(stranger(b'N', b'N', &mut rng));
        }
        assert_eq!(seen.len(), 4);
    }

    #[test]
    fn folds_repeat_the_end_and_ragged_sizes_do_not_overlap() {
        assert_eq!((turn(100, 30, 10), turn(100, 100, 10), turn(5, 3, 9).len()), (60..90, 0..90, 0));
        assert!((0..RAGGED).all(|i| ragged_edge(i) < ragged_edge(i + 1)));
        assert_eq!((ragged_edge(0), ragged_edge(RAGGED / 2)), (1, RAGGED / 2 + 1));
        assert_eq!(thin(vec![(0.5, 1, 2); 2 * FOLDS + 1], FOLDS).len(), (2 * FOLDS + 1).div_ceil(3));
    }
}
