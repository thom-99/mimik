//! Genome sampling, scheduling and output shared by every platform.

use crate::fasta::Contig;
use crate::problem::Problem;
use crate::rng::Rng;
use crate::Result;
use flate2::{write::GzEncoder, Compression};
use std::collections::BTreeMap;
use std::io::Write;
use std::sync::{Condvar, Mutex, MutexGuard};

pub type Out = Box<dyn Write>;
/// Compressed records per output file with their totals.
pub type Block = std::result::Result<(Vec<Vec<u8>>, Totals), Problem>;

#[derive(Default, Clone)]
pub struct Totals {
    /// Threads that memory allowed.
    pub threads: usize,
    /// Lengths of long reads.
    pub lengths: Vec<u32>,
    /// Transcripts that the fragments of a block came from, and how many each gave in all.
    pub sources: Vec<u32>,
    pub counts: Vec<u64>,
    pub reads: u64,
    /// Read bases that stand on a reference base, right or wrong. Adapters, inserted bases and ragged ends do not.
    pub genomic: u64,
    /// Sum over the reads that hold any aligned base, and their number.
    pub identity: f64,
    pub scored: u64,
}

impl Totals {
    /// Counts one written read.
    pub fn read(&mut self, genomic: usize, right: usize, aligned: usize) {
        self.reads += 1;
        self.genomic += genomic as u64;
        if aligned > 0 {
            self.identity += right as f64 / aligned as f64;
            self.scored += 1;
        }
    }
    fn add(&mut self, o: &Totals) {
        self.reads += o.reads;
        self.genomic += o.genomic;
        self.identity += o.identity;
        self.scored += o.scored;
        self.lengths.extend_from_slice(&o.lengths);
        for &i in &o.sources {
            if self.counts.len() <= i as usize {
                self.counts.resize(i as usize + 1, 0)
            }
            self.counts[i as usize] += 1
        }
    }
    /// Half of all bases lie in reads of this length or more.
    pub fn n50(&mut self) -> u32 {
        self.lengths.sort_unstable_by(|a, b| b.cmp(a));
        let mut left = self.lengths.iter().map(|&x| x as u64).sum::<u64>().div_ceil(2);
        self.lengths
            .iter()
            .copied()
            .find(|&x| {
                left = left.saturating_sub(x as u64);
                left == 0
            })
            .unwrap_or(0)
    }
    pub fn mean_identity(&self) -> f64 {
        self.identity / self.scored.max(1) as f64
    }
}

/// A stretch of known bases, long enough to be read.
pub struct Place<'a> {
    pub hap: usize,
    /// Number that stands for the contig name, or the number of the transcript.
    pub key: u64,
    pub contig: &'a Contig,
    /// Where it starts in the contig, and its length.
    pub start: usize,
    pub len: usize,
}

impl Place<'_> {
    /// Start of `n` bases, all places alike.
    pub fn anywhere(&self, n: usize, rng: &mut Rng) -> usize {
        self.start + rng.below(self.len - n + 1)
    }

    /// Start of `n` bases that `keep` accepts. Where it accepts few, one is drawn without asking.
    pub fn accepted(&self, n: usize, rng: &mut Rng, keep: impl Fn(usize) -> f64) -> usize {
        for _ in 0..40_000 {
            let s = self.anywhere(n, rng);
            if rng.unit() < keep(s) {
                return s;
            }
        }
        self.anywhere(n, rng)
    }
}

/// What a simulation can read: stretches of known bases that hold the shortest usable read. Depth means depth over them.
/// Everything else is left out of both the reads and the depth.
pub struct Genome<'a> {
    pub places: Vec<Place<'a>>,
    /// Running sum of the shares by which stretches are drawn.
    ends: Vec<usize>,
    /// Bases per haplotype that can be read.
    pub size: f64,
    /// The same, had all stretches been long. A short one holds shorter molecules, so it counts for more.
    pub share: f64,
    pub shortest: usize,
    /// Sequences that yield no read at all, and all known bases that cannot be read.
    pub left_out: (usize, usize),
}

impl<'a> Genome<'a> {
    /// `mean` gives the bases that a molecule shows on average if it comes from a stretch of some length. It must not
    /// change any more once a stretch holds the longest molecule.
    pub fn new(haplotypes: &'a [Vec<Contig>], shortest: usize, mean: impl Fn(usize) -> f64) -> Result<Self> {
        let (mut places, mut ends, mut sum, mut size, mut left_out) = (Vec::new(), Vec::new(), 0, 0, (0, 0));
        let usual = mean(usize::MAX);
        for (hap, contigs) in haplotypes.iter().enumerate() {
            for contig in contigs {
                let (key, before) = (crate::uneven::name(&contig.name), places.len());
                for r in &contig.known {
                    if r.len() < shortest {
                        left_out.1 += r.len();
                        continue;
                    }
                    size += r.len();
                    sum += (r.len() as f64 * (usual / mean(r.len()))).round() as usize;
                    places.push(Place { hap: hap + 1, key, contig, start: r.start, len: r.len() });
                    ends.push(sum);
                }
                left_out.0 += (places.len() == before) as usize;
            }
        }
        if places.is_empty() {
            let longest = haplotypes.iter().flatten().map(Contig::longest).max().unwrap_or(0);
            return Err(Problem::new("The reference is too fragmented for this model")
                .fact("Needed", format!("{shortest} known bases in a row"))
                .fact("Longest found", format!("{longest} bases"))
                .advice("Use a reference with longer sequences, or a model of shorter reads.")
                .into());
        }
        let n = haplotypes.len() as f64;
        Ok(Genome { places, ends, size: size as f64 / n, share: sum as f64 / n, shortest, left_out })
    }

    /// Transcripts, drawn in proportion to what `weigh` gives for their number and length.
    pub fn weighted(contigs: &'a [Contig], weigh: impl Fn(usize, usize) -> f64) -> Self {
        let all = |f: &mut dyn FnMut(usize, &'a Contig, std::ops::Range<usize>, f64)| {
            for (i, contig) in contigs.iter().enumerate() {
                contig.known.iter().for_each(|r| f(i, contig, r.clone(), weigh(i, r.len())))
            }
        };
        let mut sum = 0.0;
        all(&mut |_, _, _, w| sum += w);
        let (mut places, mut ends, mut end, mut size) = (Vec::new(), Vec::new(), 0, 0);
        all(&mut |i, contig, r, w| {
            let share = (w / sum * (1u64 << 52) as f64) as usize;
            if share > 0 {
                end += share;
                size += r.len();
                places.push(Place { hap: 1, key: i as u64, contig, start: r.start, len: r.len() });
                ends.push(end)
            }
        });
        Genome { places, ends, size: size as f64, share: size as f64, shortest: 0, left_out: (0, 0) }
    }

    /// Share of all known bases that cannot be read.
    pub fn missing(&self) -> f64 {
        let out = self.left_out.1 as f64;
        out / (out + self.places.iter().map(|p| p.len).sum::<usize>() as f64)
    }

    pub fn index(&self, rng: &mut Rng) -> usize {
        let u = rng.below(*self.ends.last().unwrap());
        self.ends.partition_point(|&e| e <= u)
    }

    pub fn pick(&self, rng: &mut Rng) -> &Place<'a> {
        &self.places[self.index(rng)]
    }
}

/// Concatenated gzip members form one valid file.
pub fn compress(text: Vec<u8>) -> Vec<u8> {
    let mut z = GzEncoder::new(Vec::with_capacity(text.len() / 2), Compression::new(4));
    z.write_all(&text).unwrap();
    z.finish().unwrap()
}

/// Finished blocks that wait for an earlier one.
struct Queue {
    done: BTreeMap<u64, Block>,
    /// Their size, the next block to start and the next to write.
    held: usize,
    next: u64,
    written: u64,
    stop: bool,
}

struct Line {
    queue: Mutex<Queue>,
    changed: Condvar,
}

impl Line {
    fn lock(&self) -> MutexGuard<'_, Queue> {
        self.queue.lock().unwrap_or_else(|e| e.into_inner())
    }
}

/// Wakes waiters when a worker or the writer unwinds.
struct Leave<'a>(&'a Line);
impl Drop for Leave<'_> {
    fn drop(&mut self) {
        if std::thread::panicking() {
            self.0.lock().stop = true
        }
        self.0.changed.notify_all();
    }
}

/// Makes blocks in parallel while the calling thread writes them in order. Nobody waits for a whole round to end. No block
/// starts while `room` bytes wait for a slow one, except the one that everybody waits for.
pub fn run(
    blocks: u64,
    threads: usize,
    room: usize,
    out: &mut [Out],
    mut progress: impl FnMut(f64),
    work: impl Fn(u64) -> Block + Sync,
) -> Result<Totals> {
    let line = Line {
        queue: Mutex::new(Queue { done: BTreeMap::new(), held: 0, next: 0, written: 0, stop: false }),
        changed: Condvar::new(),
    };
    let worker = || {
        let _leave = Leave(&line);
        loop {
            let mut q = line.lock();
            while !q.stop && q.next < blocks && q.next > q.written && q.held >= room {
                q = line.changed.wait(q).unwrap_or_else(|e| e.into_inner())
            }
            if q.stop || q.next >= blocks {
                return;
            }
            let b = q.next;
            q.next += 1;
            drop(q);
            let made = work(b);
            let mut q = line.lock();
            // All earlier blocks have already started. Finish those in order so the first
            // error wins, but never start another block after a known failure.
            if made.is_err() {
                q.next = blocks
            }
            q.held += size(&made);
            q.done.insert(b, made);
            if b == q.written {
                line.changed.notify_all()
            }
        }
    };
    // Threads of their own, as a caller that is itself a worker of the pool would wait for its own place in it.
    std::thread::scope(|s| {
        // A panic in the writer or progress callback must wake workers before the scope joins them.
        let _leave = Leave(&line);
        for _ in 0..threads.min(blocks as usize) {
            s.spawn(worker);
        }
        let mut write = || {
            let mut totals = Totals { threads, ..Default::default() };
            for b in 0..blocks {
                let mut q = line.lock();
                let made = loop {
                    if let Some(x) = q.done.remove(&b) {
                        break x;
                    }
                    if q.stop {
                        return Ok(totals);
                    } // a worker panicked, which the scope passes on
                    q = line.changed.wait(q).unwrap_or_else(|e| e.into_inner());
                };
                drop(q);
                let n = size(&made);
                let (text, t) = made?;
                totals.add(&t);
                for (o, x) in out.iter_mut().zip(&text) {
                    o.write_all(x).map_err(unwritten)?
                }
                drop(text);
                let mut q = line.lock();
                q.held -= n;
                q.written = b + 1;
                line.changed.notify_all();
                drop(q);
                progress((b + 1) as f64 / blocks as f64);
            }
            Ok(totals)
        };
        let end = write();
        line.lock().stop = true;
        line.changed.notify_all();
        end
    })
}

/// No room on the disk, most of the time.
pub fn unwritten(e: std::io::Error) -> Problem {
    Problem::new("Cannot write the output")
        .cause(e)
        .advice("Free some space or choose another --output. No unfinished file was left behind.")
}

/// Compressed buffers retain their spare capacity until the writer drops them.
fn size(b: &Block) -> usize {
    size_of::<Block>()
        + b.as_ref().map_or(0, |(text, t)| {
            text.capacity() * size_of::<Vec<u8>>()
                + text.iter().map(Vec::capacity).sum::<usize>()
                + (t.lengths.capacity() + t.sources.capacity()) * size_of::<u32>()
        })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reads_start_only_where_all_bases_are_known() {
        let mut seq = vec![b'N'; 100_000];
        seq[50_000..50_010].copy_from_slice(b"ACGTACGTAC");
        seq[70_000..70_004].copy_from_slice(b"ACGT");
        let haplotypes = [vec![Contig::new("x".into(), seq)]];
        let g = Genome::new(&haplotypes, 8, |_| 8.0).unwrap();
        let mut rng = Rng::new(1, 1);
        // Molecules shorter than a read still stay out of what is left out.
        for n in 1..=10 {
            for keep in [0.0, 1.0] {
                for _ in 0..3 {
                    assert!((50_000..=50_010 - n).contains(&g.pick(&mut rng).accepted(n, &mut rng, |_| keep)))
                }
            }
        }
    }

    /// Collects what is written.
    #[derive(Clone, Default)]
    struct Shared(std::sync::Arc<Mutex<Vec<u8>>>);
    impl Write for Shared {
        fn write(&mut self, x: &[u8]) -> std::io::Result<usize> {
            self.0.lock().unwrap().extend_from_slice(x);
            Ok(x.len())
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }

    #[test]
    fn half_of_the_bases_lie_in_reads_of_n50_or_more() {
        assert_eq!(Totals { lengths: vec![2, 3, 10, 5], ..Default::default() }.n50(), 10);
        assert_eq!(Totals { lengths: vec![4, 4, 4, 4, 4], ..Default::default() }.n50(), 4);
        assert_eq!(Totals::default().n50(), 0);
    }

    #[test]
    fn blocks_are_written_in_order_whoever_ends_first() {
        for (threads, room) in [(1, 0), (3, 0), (8, 20), (8, 1 << 20)] {
            let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build().unwrap();
            let (file, mut seen) = (Shared::default(), Vec::new());
            let made = std::sync::atomic::AtomicU64::new(0);
            let totals = pool
                .install(|| {
                    run(
                        100,
                        threads,
                        room,
                        &mut [Box::new(file.clone()) as Out],
                        |f| seen.push(f),
                        |b| {
                            // Early blocks take longest.
                            std::thread::sleep(std::time::Duration::from_micros(if b % 7 == 0 { 3000 } else { 10 }));
                            made.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                            Ok((vec![format!("{b} ").into_bytes()], Totals { reads: b, ..Default::default() }))
                        },
                    )
                })
                .unwrap();
            let want: String = (0..100).map(|b| format!("{b} ")).collect();
            assert_eq!(
                (String::from_utf8(file.0.lock().unwrap().clone()).unwrap(), totals.reads, made.into_inner()),
                (want, 4950, 100)
            );
            assert!(seen.len() == 100 && seen[99] == 1.0 && seen.windows(2).all(|x| x[0] < x[1]));
        }
    }

    #[test]
    fn a_failure_ends_all_workers() {
        struct Full;
        impl Write for Full {
            fn write(&mut self, _: &[u8]) -> std::io::Result<usize> {
                Err(std::io::Error::other("full"))
            }
            fn flush(&mut self) -> std::io::Result<()> {
                Ok(())
            }
        }
        let good = |b: u64| -> Block { Ok((vec![vec![b as u8; 10]], Totals::default())) };
        for room in [0, 1 << 20] {
            let sink = || [Box::new(std::io::sink()) as Out];
            assert_eq!(
                run(1 << 40, 4, room, &mut [Box::new(Full) as Out], |_| {}, good)
                    .err()
                    .unwrap()
                    .to_string()
                    .lines()
                    .nth(1)
                    .unwrap(),
                "  Cause   full"
            );
            assert_eq!(
                run(1 << 40, 4, room, &mut sink(), |_| {}, |b| if b == 50 { Err(Problem::new("no place")) } else { good(b) })
                    .err()
                    .unwrap()
                    .to_string(),
                "no place"
            );
            let panicked = std::panic::catch_unwind(|| {
                run(1 << 40, 4, room, &mut sink(), |_| {}, |b| if b == 50 { panic!("bug") } else { good(b) }).is_ok()
            });
            assert!(panicked.is_err());
        }
    }

    #[test]
    fn waiting_blocks_count_reserved_space() {
        let block = Ok((vec![Vec::with_capacity(4096)], Totals { lengths: Vec::with_capacity(100), ..Default::default() }));
        assert!(size(&block) >= 4096 + 100 * size_of::<u32>());
    }

    #[test]
    fn failed_blocks_stop_new_work_in_order() {
        let starts = std::sync::atomic::AtomicUsize::new(0);
        let error = run(
            10_000,
            4,
            1 << 20,
            &mut [],
            |_| {},
            |b| {
                starts.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                Err(Problem::new(format!("block {b}")))
            },
        );
        assert_eq!(error.err().unwrap().to_string(), "block 0");
        assert!(starts.into_inner() <= 4);
    }

    #[test]
    fn a_panicking_writer_releases_waiting_workers() {
        let (send, received) = std::sync::mpsc::channel();
        std::thread::spawn(move || {
            let result =
                std::panic::catch_unwind(|| run(100, 2, 0, &mut [], |_| panic!("progress"), |_| Ok((vec![], Totals::default()))));
            send.send(result.is_err()).unwrap();
        });
        assert!(received.recv_timeout(std::time::Duration::from_secs(5)).unwrap());
    }

    #[test]
    fn depth_and_sampling_share_the_same_bases() {
        let contig = |name: &str, seq: &[u8]| Contig::new(name.into(), seq.to_vec());
        // Stretches of 4 and 6 bases, a contig that is too short, one of gaps only, and one whose bases are too scattered.
        let one = || {
            vec![
                contig("a", b"ACGTNACGTACNN"),
                contig("short", b"ACG"),
                contig("gap", b"NNNNNNNNN"),
                contig("bits", b"ACNGTNACNGTNAC"),
            ]
        };
        let two = vec![contig("a", b"ACGTACGTAC"), contig("b", b"ACGTACGTNNACGTA")];
        let haplotypes = [one(), two];
        let g = Genome::new(&haplotypes, 5, |_| 5.0).unwrap();
        let places = |g: &Genome| g.places.iter().map(|p| (p.hap, p.contig.name.clone(), p.start, p.len)).collect::<Vec<_>>();
        assert_eq!(places(&g), [(1, "a".into(), 5, 6), (2, "a".into(), 0, 10), (2, "b".into(), 0, 8), (2, "b".into(), 10, 5)]);
        assert_eq!((g.size, g.share, g.left_out), ((6.0 + 23.0) / 2.0, (6.0 + 23.0) / 2.0, (3, 4 + 3 + 10)));
        assert!((g.missing() - 17.0 / 46.0).abs() < 1e-12);
        // Every stretch is drawn as often as its share of the bases, and more often where molecules must be shorter.
        let drawn = |g: &Genome| {
            let (mut rng, mut seen) = (Rng::new(1, 2), [0; 4]);
            for _ in 0..29_000 {
                seen[g.index(&mut rng)] += 1
            }
            seen
        };
        let near = |seen: [i32; 4], want: [i32; 4]| assert!(seen.iter().zip(want).all(|(n, x)| (n - x).abs() < 400), "{seen:?}");
        near(drawn(&g), [6_000, 10_000, 8_000, 5_000]);
        let g = Genome::new(&haplotypes, 5, |n| n.min(10) as f64).unwrap();
        near(drawn(&g), [7_250; 4]);
        assert_eq!((g.size, g.share), (14.5, 20.0));
        let scattered = [vec![contig("bits", b"ACNGT")]];
        assert!(Genome::new(&scattered, 5, |_| 5.0).is_err());
    }
}
