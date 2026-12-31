use super::simulate::{write, Part, Pen, Tables, BLOCK};
use super::*;

pub fn train(bam: &Path, reference: &[Contig], effort: &Effort, report: Report) -> Result<(Long, Made)> {
    let (guided, budget) = (effort.guided, SAMPLE * effort.budget);
    let stretch = if guided { SHORT } else { WIDE } / STEPS;
    // Pass one finds read lengths, qualities and the read quality that marks the better 60%.
    let mut means = vec![0u64; 94 * 64];
    let mut lengths: Vec<u32> = Vec::new();
    let mut used = [0u64; 94];
    let (mut aligned, mut worst) = (0f64, 0f64);
    scan(
        bam,
        reference,
        false,
        |x| report("Checking alignments", x),
        |r| {
            if r.hard {
                return Ok(());
            }
            lengths.push(r.seq.len() as u32);
            if usable(r) {
                aligned += r.seq.len() as f64;
                means[(usual(r) * 64.0) as usize] += 1;
                worst = worst.max(promised(r.qual.iter().copied()));
                r.qual.iter().for_each(|&q| used[(q as usize).min(93)] += 1);
            }
            Ok(())
        },
    )?;
    let total: u64 = means.iter().sum();
    if total < 200 {
        return Err(Problem::new("Too few reads to learn from")
            .file(bam)
            .fact("Usable", format!("{total} long reads"))
            .fact("Needed", 200)
            .advice("Use a BAM with more primary alignments of mapping quality 20 or more.")
            .into());
    }
    let start = match crate::model::start(effort, if guided { "nanopore" } else { "pacbio" }, &used)? {
        Some(Profile::Nanopore(m) | Profile::Pacbio(m)) => Some(m),
        _ => None,
    };
    let alphabet: Vec<u8> =
        start.as_ref().map_or_else(|| (0..94).filter(|&q| used[q as usize] > 0).collect(), |m| m.alphabet.clone());
    if alphabet.len() < 3 {
        return Err(Problem::new("The base qualities carry no information")
            .file(bam)
            .fact("Different values", alphabet.len())
            .advice("Use reads with real base qualities. PacBio CLR reads have none.")
            .into());
    }
    memory::compare(2 * TRIALS, size_of::<(u32, u8)>())?;
    let index = nearest(&alphabet);
    let mut below = 0;
    let bar = means
        .iter()
        .position(|&n| {
            below += n;
            below as f64 > 0.4 * total as f64
        })
        .unwrap_or(0);
    let better = |r: &Read| (usual(r) * 64.0) as usize > bar;

    // Pass two collects every difference to find variants, and the places that are covered well enough to judge.
    let mut local = vec![0u64; 94 * 64];
    let masked = masks_variants(reference);
    let (mut variants, mut covered, mut depth) = (HashSet::new(), Marks::new(reference), [0i32; 4]);
    let sample = (1.4 * budget).min(aligned) as usize;
    let mut tiles = Tiles::<Pile>::new(reference, info(bam)?.sorted, memory::plan(reference, sample)?);
    let mut judge = |c: usize, i: usize, t: Option<&Pile>| {
        if t.is_none() && depth[0] + depth[1] < 8 {
            return;
        }
        for j in 0..TILE {
            if let Some(t) = t {
                for (d, x) in depth.iter_mut().zip(t.depth[j]) {
                    *d += x
                }
            }
            if depth[0] + depth[1] >= 8 && depth[0].min(depth[1]) >= 3 {
                covered.set(reference, c, i * TILE + j)
            }
            let d = |i: usize| [depth[i] as u32, depth[i + 1] as u32];
            if let Some((len, list)) = t.and_then(|t| t.found.get(&(j as u32))) {
                if variant(*len, d(0), d(2), list) {
                    variants.insert((c, i * TILE + j));
                }
            }
        }
    };
    let (mut steps, mut bases) = (Vec::new(), Vec::new());
    scan(
        bam,
        reference,
        false,
        |x| report("Identifying informative positions", x),
        |r| {
            if !usable(r) {
                return Ok(());
            }
            let (good, strand) = (better(r), r.reverse as usize);
            let seq = &reference[r.contig].seq;
            walk(r, seq, &mut steps, &mut bases);
            let Some(last) = steps.last() else { return Ok(()) };
            means_of(r, &steps, &bases, stretch).iter().for_each(|x| local[(x * 64.0) as usize] += 1);
            tiles.arrive(reference, r.contig, r.start, &mut judge)?;
            for (place, change) in [(r.start, 1), (last.start + last.len, -1)] {
                let d = &mut tiles.at(r.contig, place).depth[place % TILE];
                d[strand] += change;
                if good {
                    d[2 + strand] += change
                }
            }
            for s in &steps {
                // Where known variants are masked, nobody has to look for them.
                if masked {
                    break;
                }
                if let Some(a) = allele(s) {
                    let found = &mut tiles.at(r.contig, s.start).found;
                    let before = found.len();
                    let list = &mut found.entry((s.start % TILE) as u32).or_insert_with(|| (s.len, Vec::new())).1;
                    let i = list.iter().position(|x| x.0 == a).unwrap_or_else(|| {
                        list.push((a, [0; 2], [0; 2]));
                        list.len() - 1
                    });
                    list[i].1[strand] += 1;
                    list[i].2[strand] += good as u32;
                    let new = found.len() - before;
                    tiles.spent += FOUND * new;
                }
            }
            Ok(())
        },
    )?;
    tiles.finish(&mut judge);

    // Pass three keeps a random part of the reads for the network and measures the rest from all of them.
    let (k, shape) = (alphabet.len(), Shape { values: alphabet.len(), more: true });
    let (groups, cuts) = (split(&means, READS), split(&local, LEVELS));
    let mut drift = vec![0f32; READS * (LEVELS + 1) * LEVELS];
    lengths.sort_unstable();
    let spans: Vec<usize> = (1..SPANS).map(|i| lengths[i * lengths.len() / SPANS] as usize).collect();
    let mut quality = vec![0.1f32; SPANS * READS];
    let keep = (budget * 1.35 / aligned).min(1.0);
    // The more data, the smaller the share of every read. Before the usual piece gets too short, fewer reads give one.
    let least = if keep * aligned / 1.35 < LEAST as f64 * total as f64 { LEAST } else { 0 };
    let mut rng = Rng::new(effort.seed, 0);
    let mut data = Data::with_room(sample);
    let mut lengths_seen = [[0u64; RUN + 1]; 4];
    let (mut size, mut foreign) = (vec![0f32; 2 * RUNS * SIZES], vec![0f32; SIZES]);
    let (mut ragged, mut ragged_seen, mut ragged_size, mut ragged_quality) =
        ([0f32; 2], 0f32, vec![0f32; 2 * RAGGED], vec![0f32; 2 * (k + 1) * k]);
    let (mut stands, mut more) = (vec![0f32; STANDS], [(0f32, 0f32); RUNS]);
    let (mut clips, mut slips) = ([Vec::new(), Vec::new()], slips::Seen::default());
    let (mut folds, mut glued) = (Vec::new(), Vec::new());
    let mut courses = vec![Vec::new(); READS];
    let mut trials: Vec<(Vec<u8>, usize, usize)> = Vec::new();
    let mut middles = Middles::new(reference);
    let (mut placed, some, mut lot) = (Vec::new(), PLACED / total as f64, Rng::new(effort.seed, 2));
    let (mut identity, mut informative, mut reads, mut real) = (0.0, 0u64, 0u64, Counts::new(k));
    scan(
        bam,
        reference,
        false,
        |x| report("Collecting read statistics", x),
        |r| {
            if !usable(r) {
                return Ok(());
            }
            let seq = &reference[r.contig].seq;
            walk(r, seq, &mut steps, &mut bases);
            if steps.len() < 3 {
                return Ok(());
            }
            reads += 1;
            let ends = steps.len() - 1;
            middles.add(reference, r.contig, (steps[0].start + steps[ends].start) / 2);
            if lot.unit() < some {
                placed.push((r.contig as u32, steps[0].start as u32, (steps[ends].start + steps[ends].len) as u32))
            }
            // Partial runs at read ends, thinly covered sites and the neighbours of unknown bases teach nothing.
            let known = |j: usize| {
                let s = &steps[j];
                let open = j > 0
                    && j < ends
                    && covered.get(r.contig, s.start)
                    && [j - 1, j, j + 1].iter().all(|&i| code(steps[i].base) < 4);
                open && ![j - 1, j, j + 1].iter().any(|&i| variants.contains(&(r.contig, steps[i].start)))
            };
            let mut known: Vec<bool> = (0..steps.len()).map(known).collect();
            let group = part(&groups, usual(r));
            for (j, s) in steps.iter().enumerate() {
                if !known[j] {
                    continue;
                }
                slips.over(s.len, group);
                if s.jump > 0 {
                    slips.jump(r.contig, s.start, s.jump)
                }
                if let Some((q, n)) = s.stuck {
                    let (mut loop_, mut quality) = (
                        r.seq[q..q + n].to_vec(),
                        r.qual[q..q + n].iter().map(|&q| index[(q as usize).min(93)] as u8).collect::<Vec<_>>(),
                    );
                    if r.reverse {
                        flip(&mut loop_);
                        quality.reverse()
                    }
                    slips.stuck(r.contig, s.start, loop_, quality);
                }
                if let Some((q, n, span)) = s.garbled {
                    let mut quality: Vec<u8> = r.qual[q..q + n].iter().map(|&q| index[(q as usize).min(93)] as u8).collect();
                    if r.reverse {
                        quality.reverse()
                    }
                    slips.garbled(r.contig, s.start, group, span, quality);
                }
                // What is left of a run after a long deletion says nothing about its usual errors.
                known[j] = !s.jumped;
            }
            // Few reads hold many of the errors, so all reads count here.
            for &(q, _, role) in bases.iter().filter(|x| known[x.1]) {
                real.qualities[role as usize * k + index[(r.qual[q] as usize).min(93)]] += 1
            }
            let (mut good, mut bad) = (0.0, 0.0);
            for (j, s) in steps.iter().enumerate() {
                if !known[j] {
                    continue;
                }
                real.add(s.len, s.outcome(|b| code(b).min(3) as u8), s.sub.is_some(), near(&steps, j, r.reverse));
                lengths_seen[code(if r.reverse { complement(s.base) } else { s.base })][s.len.min(RUN)] += 1;
                let n = s.change().unsigned_abs() as usize;
                if n >= LARGE {
                    size[((s.change() < 0) as usize * RUNS + run_group(s.len)) * SIZES + (n - LARGE).min(SIZES - 1)] += 1.0
                }
                if s.foreign >= 2 {
                    foreign[(s.foreign - 2).min(SIZES - 1)] += 1.0
                }
                if let (Some((place, b)), 2.., 0) = (s.sub, s.len, s.change()) {
                    let (before, after) = (steps[j - 1].base, steps[j + 1].base);
                    let at = if r.reverse { s.start + s.len - 1 - place } else { place - s.start };
                    let run = if r.reverse { [after, s.base, before].map(complement) } else { [before, s.base, after] };
                    if s.subs == 1 {
                        stands[stand(if r.reverse { complement(b) } else { b }, run, s.len) + third(at, s.len)] += 1.0
                    }
                    let (most, also) = (s.len.min(1 + MORE), s.subs.min(1 + MORE) - 1);
                    let x = &mut more[run_group(s.len)];
                    *x = (x.0 + also as f32, x.1 + also as f32 + (also + 1 < most) as u8 as f32);
                }
                let wrong = s.sub.is_some() as u8 as f64;
                good += (s.len as f64 - s.change().min(0).unsigned_abs() as f64 - wrong).max(0.0);
                bad += s.change().unsigned_abs() as f64 + s.foreign as f64 + wrong;
            }
            bad += steps.iter().map(|s| s.jump + s.stuck.map_or(0, |x| x.1)).sum::<usize>() as f64;
            if good + bad > 0.0 {
                identity += good / (good + bad);
                informative += 1;
            }
            let levels: Vec<usize> = means_of(r, &steps, &bases, stretch).iter().map(|&x| part(&cuts, x)).collect();
            let mut before = LEVELS;
            quality[spans.partition_point(|&x| x <= r.seq.len()) * READS + group] += 1.0;
            for &level in &levels {
                drift[(group * (LEVELS + 1) + before) * LEVELS + level] += 1.0;
                before = level;
            }
            courses[group].push(levels.iter().map(|&x| x as u8).collect());
            let wanted = piece(steps.len(), keep, least, !guided, &mut rng);
            if !wanted.is_empty() {
                collect(r, seq, &steps, &bases, &known, &index, shape, (&levels, stretch), &[RUN; 4], wanted, &mut data)
            }
            let source = &seq[steps[0].start..steps[ends].start + steps[ends].len];
            let size = source.len().min(TRIAL);
            let start = rng.below(source.len() - size + 1);
            let wanted = start..start + size;
            if rng.unit() < source.len() as f64 / size as f64 * TRIALS as f64 / aligned {
                // Unknown bases become random ones.
                let from = if r.reverse { source.len() - wanted.end } else { wanted.start };
                let mut t: Vec<u8> =
                    source[wanted].iter().map(|&b| if code(b) > 3 { b"ACGT"[rng.below(4)] } else { b }).collect();
                if r.reverse {
                    t = t.iter().rev().map(|&b| complement(b)).collect()
                }
                trials.push((t, from, source.len()));
            }
            if let Some(f) = r.fold {
                folds.push((f.ratio, f.skip as u16, part(&groups, f.quality) as u8))
            }
            // An alignment that stops at the edge of the reference clips good bases.
            if r.fold.is_none() && r.start >= 200 && steps[ends].start + 200 < seq.len() {
                ragged_seen += 1.0;
                let (n, usual) = (r.ops.len(), mean(r.aligned()));
                for (at, (kind, size)) in [(0, r.ops[0]), (1, r.ops[n - 1])] {
                    if kind != Kind::SoftClip {
                        continue;
                    }
                    let clip = if at == 0 { &r.qual[..size] } else { &r.qual[r.qual.len() - size..] };
                    if size >= 200 && mean(clip) >= 0.75 * usual {
                        let place = if at == 0 { steps[0].start } else { steps[ends].start };
                        glued.push(((r.contig, place), size as f32 / (r.qual.len() - size).max(1) as f32));
                    }
                    if size >= ragged_edge(RAGGED) {
                        continue;
                    }
                    // Other long clips of good bases come from a sample that differs from the reference.
                    if size <= 100 || mean(clip) < usual / 2.0 {
                        let end = at ^ r.reverse as usize;
                        ragged[end] += 1.0;
                        if size <= 100 && clips[end].len() < CLIPS {
                            let mut clip = if at == 0 { r.seq[..size].to_vec() } else { r.seq[r.seq.len() - size..].to_vec() };
                            if r.reverse {
                                flip(&mut clip)
                            }
                            clips[end].push(clip);
                        }
                        ragged_size[end * RAGGED + (1..RAGGED).find(|&i| size < ragged_edge(i)).unwrap_or(RAGGED) - 1] += 1.0;
                        let mut before = k;
                        for i in 0..size {
                            let value = index[(clip[if r.reverse { size - 1 - i } else { i }] as usize).min(93)];
                            ragged_quality[((size >= FEW) as usize * (k + 1) + before) * k + value] += 1.0;
                            before = value;
                        }
                    }
                }
            }
            Ok(())
        },
    )?;
    if data.ticks.iter().filter(|t| t.known).count() < 300_000 {
        return Err(Problem::new("Too little sequence is covered well enough")
            .file(bam)
            .fact("Needed", "8x, to tell errors from variants")
            .advice("Use a deeper BAM, or cut it down to a region that is covered 8x or more.")
            .into());
    }
    // A row needs about 300 runs to be learned.
    let cap = lengths_seen.map(|n| (1..=RUN).rev().find(|&l| n[l..].iter().sum::<u64>() >= 300).unwrap_or(1));
    for t in &mut data.ticks {
        let own = t.rows[5] as usize - OWN;
        t.rows[5] = (OWN + own / (RUN + 1) * (RUN + 1) + (own % (RUN + 1)).min(cap[own / (RUN + 1)])) as u16;
    }
    let recent = edges(&data);
    classify(&mut data, &recent, shape);
    data.close();
    let made = Made::of(&data, effort);
    let net = Net::train(
        &data,
        start.map(|m| m.net.with_rows(shape.entries(), shape.extras(), |i| i)),
        effort.seed,
        shape.entries(),
        shape.extras(),
        k,
        ROUNDS,
        |share| report("Training model", share),
    );
    for row in size.chunks_mut(SIZES).chain([&mut foreign[..]]) {
        row.iter_mut().enumerate().for_each(|(i, x)| *x += 1.0 / (i + 1).pow(2) as f32);
        normalise(row);
    }

    // A few made-up errors, one in every third, stand in where hardly any were seen.
    stands.iter_mut().for_each(|x| *x += 1.0);
    stands.chunks_mut(3).for_each(normalise);
    smooth(&mut drift);
    ragged_quality.iter_mut().for_each(|x| *x += 0.01);
    ragged_quality.chunks_mut(k).for_each(normalise);
    for row in ragged_size.chunks_mut(RAGGED) {
        row[0] += 1.0;
        normalise(row)
    }
    // The outermost 0.1% are dropped. They would stretch the range for a handful of reads.
    let edge = lengths.len() / 1000;
    let kept = &lengths[edge..lengths.len() - edge];
    let (shortest, longest) = (kept[0].max(1) as usize, kept[kept.len() - 1] as usize + 1);
    let mut histogram = vec![0f32; LENGTHS];
    for &n in kept {
        let x = (n as f64 / shortest as f64).ln() / (longest as f64 / shortest as f64).ln();
        histogram[((x * LENGTHS as f64) as usize).min(LENGTHS - 1)] += 1.0;
    }
    normalise(&mut histogram);
    let glued = joined(&glued);
    let gc = uneven::recovery(&placed, reference);
    let mut model = Long {
        glue: glued.len() as f32 / ragged_seen.max(1.0),
        glued: thin(glued, FOLDS),
        reads,
        mean_identity: identity / informative.max(1) as f64,
        shortest,
        longest,
        lengths: histogram,
        cap,
        size,
        foreign,
        stretch,
        courses: courses.into_iter().map(|x| thin(x, COURSES)).collect(),
        whole: false,
        pairs: Vec::new(),
        joint: vec![1.0; NEAR * TOGETHER],
        recent,
        stands,
        more: more.iter().map(|x| x.0 / x.1.max(1.0)).collect(),
        adapters: clips.map(|x| Adapter::find(&x)),
        slips: noticed(slips.learn(k, READS), effort.seed),
        worst: (worst * 1.0001).min(1.0),
        ragged: ragged.iter().map(|x| x / ragged_seen.max(1.0)).collect(),
        ragged_size,
        ragged_quality,
        drift,
        odds: vec![1.0; LONG * PARTS[3]],
        tilt: untilted(&alphabet, &used, ROLES),
        alphabet,
        net,
        fold: folds.len() as f32 / reads.max(1) as f32,
        folds: thin(folds, FOLDS),
        site: [0.0; SPREADS],
        uneven: uneven::learn(&middles, reference, &gc, lengths[lengths.len() / 2] as usize),
        gc,
        spans,
        groups: {
            quality.chunks_mut(READS).for_each(normalise);
            quality
        },
    };
    let agreement = Agreement::real(&data);
    // The comparison needs room of its own.
    drop(data);
    let trials_at: Vec<u32> = trials
        .iter()
        .scan(0, |at, x| {
            *at += x.0.len() as u32;
            Some(*at - x.0.len() as u32)
        })
        .collect();
    for round in 0..CORRECTIONS {
        report("Comparing with real reads", round as f64 / CORRECTIONS as f64);
        let t = Tables::new(&model);
        // Every piece is written twice, which shows how often two reads agree.
        let written = trials
            .par_chunks(BLOCK / 2)
            .enumerate()
            .map(|(i, trials)| {
                let pens = trials
                    .iter()
                    .chain(trials)
                    .enumerate()
                    .map(|(j, (template, from, length))| {
                        // Poor reads are few and hold many errors, so groups are spread evenly instead of drawn.
                        let share = ((i * BLOCK + j) as f64 * 0.618_033_988_749_895).fract() as f32;
                        let part = Part {
                            template: template.clone(),
                            from: *from,
                            length: *length,
                            group: Some(model.group(*length, share)),
                            ends: [true; 2],
                        };
                        let mut pen = Pen::new(vec![part], Rng::new(effort.seed.wrapping_add(1), (i * BLOCK + j) as u64));
                        pen.path = Some(Vec::with_capacity(template.len() + 1));
                        pen
                    })
                    .collect();
                let mut counts = Counts::new(k);
                for (j, pen) in write(&model, &t, pens).into_iter().enumerate() {
                    let j = j % trials.len();
                    counts.read(
                        &trials[j].0,
                        Read { seq: pen.seq, qual: pen.qual, ..Default::default() },
                        &pen.path.unwrap(),
                        &index,
                        trials_at[i * BLOCK / 2 + j],
                        if trials[j].1 > 0 { WARM } else { 0 },
                        j % 2 == 1,
                    );
                }
                counts
            })
            .reduce(|| Counts::new(k), Counts::merge);
        correct(&mut model.odds, &mut model.joint, &mut model.tilt, &real, &written);
        agreement.correct(&Agreement::of(written.readings), 0.5, &mut model.site);
    }
    report("Comparing with real reads", 1.0);
    Ok((model, made))
}

/// Letters made up at random sometimes look like the reference, and such stretches were not counted. Some more have to be written
/// for as many to be seen.
fn noticed(mut s: Slips, seed: u64) -> Slips {
    if s.garbles.is_empty() {
        return s;
    }
    const TRIED: usize = 400;
    let mut rng = Rng::new(seed, 0x6a7b);
    let seen = (0..TRIED)
        .filter(|_| {
            let (n, span) = s.garbles[rng.below(s.garbles.len())];
            let (n, span, edge) = (n as usize, span as usize, 200);
            let mut letters = |n: usize| (0..n).map(|_| b"ACGT"[rng.below(4)]).collect::<Vec<u8>>();
            let (template, middle) = (letters(edge + span + edge), letters(n));
            let read = [&template[..edge], &middle, &template[edge + span..]].concat();
            let path: Vec<usize> = (0..=template.len())
                .map(|i| {
                    if i < edge {
                        i
                    } else if i < edge + span {
                        edge + (i - edge) * n / span
                    } else {
                        i + n - span
                    }
                })
                .collect();
            let r = Read { ops: align(&template, &read, &path), qual: vec![0; read.len()], seq: read, ..Default::default() };
            let (mut steps, mut bases) = (Vec::new(), Vec::new());
            walk(&r, &template, &mut steps, &mut bases);
            steps.iter().any(|s| s.garbled.is_some())
        })
        .count();
    let more = TRIED as f32 / seen.max(TRIED / 10) as f32;
    s.garbled.iter_mut().for_each(|x| *x = (*x * more).min(0.009));
    s
}

/// How often each error occurred by run length, and each quality by role.
struct Counts {
    errors: Vec<u64>,
    joint: Vec<u64>,
    qualities: Vec<u64>,
    readings: Vec<(u32, u8)>,
}

impl Counts {
    fn new(values: usize) -> Self {
        Counts {
            errors: vec![0; LONG * PARTS[3]],
            joint: vec![0; NEAR * TOGETHER],
            qualities: vec![0; ROLES * values],
            readings: Vec::new(),
        }
    }

    fn merge(mut self, other: Counts) -> Counts {
        self.errors.iter_mut().zip(other.errors).for_each(|(a, b)| *a += b);
        self.joint.iter_mut().zip(other.joint).for_each(|(a, b)| *a += b);
        self.qualities.iter_mut().zip(other.qualities).for_each(|(a, b)| *a += b);
        self.readings.extend(other.readings);
        self
    }

    fn add(&mut self, len: usize, outcome: [u8; 3], wrong: bool, near: usize) {
        self.joint[near * TOGETHER + together(outcome[0] as i32 - LARGE as i32, wrong, outcome[2] as usize)] += 1;
        let row = &mut self.errors[(len.clamp(1, LONG) - 1) * PARTS[3]..][..PARTS[3]];
        for (i, x) in [outcome[0], wrong as u8, outcome[2]].into_iter().enumerate() {
            row[PARTS[i] + x as usize] += 1
        }
    }

    /// Adds a written read the way an aligner reports it. Neighbouring errors may then look like other, simpler ones. Aligners
    /// put gaps as far left as they can, which is late in a read of the reverse strand, so half of the reads are turned to
    /// that strand (`back`).
    #[allow(clippy::too_many_arguments)]
    fn read(&mut self, template: &[u8], mut r: Read, path: &[usize], index: &[usize; 94], from: u32, warm: usize, back: bool) {
        let (first, end, n) = (path[0], path[template.len()], template.len());
        r.seq = r.seq[first..end].to_vec();
        r.qual = r.qual[first..end].to_vec();
        r.reverse = back;
        let (mut template, mut path) = (template.to_vec(), path.iter().map(|x| x - first).collect::<Vec<_>>());
        if back {
            flip(&mut template);
            flip(&mut r.seq);
            r.qual.reverse();
            path = path.iter().rev().map(|x| end - first - x).collect();
        }
        r.ops = align(&template, &r.seq, &path);
        let (mut steps, mut bases) = (Vec::new(), Vec::new());
        walk(&r, &template, &mut steps, &mut bases);
        let turn = |b: u8| if back { complement(b) } else { b };
        // Place in the read.
        let start = |s: &Step| if back { n - s.start - s.len } else { s.start };
        for (j, s) in steps.iter().enumerate().filter(|(_, s)| start(s) >= warm && !s.jumped) {
            let outcome = s.outcome(|b| code(turn(b)) as u8);
            self.add(s.len, outcome, s.sub.is_some(), near(&steps, j, back));
            self.readings.push((from + start(s) as u32, site::errors(outcome, code(turn(s.base)))));
        }
        let values = self.qualities.len() / ROLES;
        for (q, _, role) in bases.into_iter().filter(|x| start(&steps[x.1]) >= warm && !steps[x.1].jumped) {
            self.qualities[role as usize * values + index[(r.qual[q] - 33) as usize]] += 1
        }
    }
}

/// Moves the factors half way towards the real frequencies.
fn correct(odds: &mut [f32], joint: &mut [f32], tilt: &mut [f32], real: &Counts, written: &Counts) {
    for ((joint, real), written) in
        joint.chunks_mut(TOGETHER).zip(real.joint.chunks(TOGETHER)).zip(written.joint.chunks(TOGETHER))
    {
        steer(joint, real, written)
    }
    for (i, odds) in odds.chunks_mut(PARTS[3]).enumerate() {
        for part in 0..3 {
            let r = i * PARTS[3] + PARTS[part]..i * PARTS[3] + PARTS[part + 1];
            steer(&mut odds[PARTS[part]..PARTS[part + 1]], &real.errors[r.clone()], &written.errors[r]);
        }
    }
    let k = tilt.len() / ROLES;
    for (i, tilt) in tilt.chunks_mut(k).enumerate() {
        steer(tilt, &real.qualities[i * k..][..k], &written.qualities[i * k..][..k])
    }
}

#[cfg(test)]
mod tests {
    use super::super::tests::read;
    use super::*;

    #[test]
    fn garbled_stretches_are_found_and_kept_from_the_network() {
        let mut rng = Rng::new(8, 0);
        let mut letters = |n: usize| (0..n).map(|_| b"ACGT"[rng.below(4)]).collect::<Vec<u8>>();
        let (template, other) = (letters(900), letters(150));
        let mut seq = template.clone();
        seq[400..550].copy_from_slice(&other);
        let (mut steps, mut bases) = (Vec::new(), Vec::new());
        // Three quarters of the letters differ where nothing is shifted.
        walk(&read(0, &seq, vec![(Kind::Match, 900)]), &template, &mut steps, &mut bases);
        let all: Vec<_> = steps.iter().filter_map(|s| s.garbled).collect();
        assert!(all.len() == 1 && all[0].0.abs_diff(400) < 12 && all[0].1.abs_diff(150) < 20 && all[0].1 == all[0].2, "{all:?}");
        assert!(steps.iter().filter(|s| s.jumped).all(|s| s.start + s.len > 385 && s.start < 565));
        // Errors as they usually come are none, not even in a long run that is read far too short.
        for i in (0..900).step_by(5) {
            seq[i] = if template[i] == b'A' { b'C' } else { b'A' }
        }
        seq[400..550].copy_from_slice(&template[400..550]);
        walk(&read(0, &seq, vec![(Kind::Match, 900)]), &template, &mut steps, &mut bases);
        assert!(steps.iter().all(|s| s.garbled.is_none() && !s.jumped));
        let long = [&template[..100], &[b'A'; 60][..], &template[100..200]].concat();
        let short = [&template[..100], &[b'A'; 25][..], &template[100..200]].concat();
        walk(&read(0, &short, vec![(Kind::Match, 100), (Kind::Deletion, 35), (Kind::Match, 125)]), &long, &mut steps, &mut bases);
        assert!(steps.iter().all(|s| s.garbled.is_none()));
        // Every base differs from a masked one, which says nothing.
        let mut masked = template.clone();
        for i in (300..600).filter(|i| i % 5 < 3) {
            masked[i] = b'N'
        }
        walk(&read(0, &template, vec![(Kind::Match, 900)]), &masked, &mut steps, &mut bases);
        assert!(steps.iter().all(|s| s.garbled.is_none() && !s.jumped));
        // Most stretches of made-up letters are recognised, so few have to be added.
        let s = noticed(Slips { garbled: vec![1e-5; READS], garbles: vec![(60, 60)], ..Default::default() }, 1);
        assert!((1e-5..4e-5).contains(&s.garbled[0]), "{}", s.garbled[0]);
    }

    #[test]
    fn errors_are_counted_as_an_aligner_sees_them() {
        // A lost T and a foreign G in the same place are one wrong base.
        let mut counts = Counts::new(1);
        counts.read(
            b"ACATCACA",
            Read { seq: b"ACAGCACA".to_vec(), qual: vec![40; 8], ..Default::default() },
            &[0, 1, 2, 3, 4, 5, 6, 7, 8],
            &[0; 94],
            0,
            0,
            false,
        );
        assert_eq!((counts.errors[LARGE], &counts.errors[PARTS[1]..PARTS[1] + 2], counts.errors[PARTS[2]]), (8, &[7, 1][..], 8));
        assert_eq!(counts.qualities, [7, 0, 1, 0]);
    }

    #[test]
    fn corrections_reach_real_frequencies_in_every_situation() {
        let k = 4;
        let (mut real, mut odds, mut tilt) = (Counts::new(k), vec![1f32; LONG * PARTS[3]], vec![1f32; ROLES * k]);
        real.errors.iter_mut().enumerate().for_each(|(i, x)| *x = 1000 + (i * i * 37 % 5000) as u64);
        real.qualities = vec![100, 200, 300, 400, 4000, 3000, 2000, 1000, 1000, 1000, 1000, 1000, 0, 0, 0, 0];
        // A writer that prefers low outcomes, times the factors.
        let write = |f: &[f32], cuts: &[usize]| -> Vec<u64> {
            f.chunks(cuts[cuts.len() - 1])
                .flat_map(|f| {
                    cuts.windows(2)
                        .flat_map(|c| {
                            let w: Vec<f32> = f[c[0]..c[1]].iter().enumerate().map(|(i, f)| f / (i + 1) as f32).collect();
                            let sum: f32 = w.iter().sum();
                            w.iter().map(|w| (1e6 * w / sum) as u64).collect::<Vec<_>>()
                        })
                        .collect::<Vec<_>>()
                })
                .collect()
        };
        for _ in 0..12 {
            let written = Counts { errors: write(&odds, &PARTS), qualities: write(&tilt, &[0, k]), ..Counts::new(k) };
            correct(&mut odds, &mut [], &mut tilt, &real, &written);
        }
        let q = write(&tilt, &[0, k]);
        assert!((0..8).all(|i| (q[i] as f64 / 1e6 - real.qualities[i] as f64 / [1e3, 1e4][i / 4]).abs() < 0.002), "{q:?}");
        // Nothing was seen of the last role, so it stays as it was.
        assert_eq!(tilt[12..], [1.0; 4]);
        let e = write(&odds, &PARTS);
        let sum = real.errors[14..21].iter().sum::<u64>() as f64;
        assert!((e[16] as f64 / 1e6 - real.errors[16] as f64 / sum).abs() < 0.002);
    }

    #[test]
    fn written_reads_count_alike_on_both_strands() {
        let mut rng = Rng::new(12, 0);
        let template: Vec<u8> = (0..400).map(|_| b"ACGT"[rng.below(4)]).collect();
        let index: [usize; 94] = std::array::from_fn(|i| i / 47);
        let count = |seq: &[u8], path: &[usize], back: bool| {
            let mut c = Counts::new(2);
            let qual = (0..seq.len()).map(|i| if i % 3 == 0 { 33 } else { 33 + 60 }).collect();
            c.read(&template, Read { seq: seq.to_vec(), qual, ..Default::default() }, path, &index, 7, 100, back);
            c.readings.sort_unstable();
            c
        };
        // Single wrong bases, far from each other.
        let mut seq = template.clone();
        for i in (20..400).step_by(40) {
            seq[i] = if seq[i] == b'A' { b'C' } else { b'A' }
        }
        let path: Vec<usize> = (0..=400).collect();
        let (a, b) = (count(&seq, &path, false), count(&seq, &path, true));
        assert!(a.errors == b.errors && a.joint == b.joint && a.qualities == b.qualities && a.readings == b.readings);
        assert!(a.errors.iter().any(|&x| x > 0) && a.qualities.iter().sum::<u64>() > 250 && a.readings[0].0 >= 107);
        assert_eq!(a.joint.iter().sum::<u64>(), a.readings.len() as u64);
    }
}
