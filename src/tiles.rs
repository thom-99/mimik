//! Counts for every reference base without holding a whole genome. They live in tiles that appear with the first read.
//! In a sorted BAM a tile is judged and dropped as soon as no later read can reach it, which leaves one bit per base.

use crate::fasta::Contig;
use crate::memory;
use crate::problem::Problem;
use crate::Result;

pub const TILE: usize = 1 << 16;

pub trait Tile {
    fn new() -> Self;
    /// Memory it takes, with whatever it collected.
    fn bytes(&self) -> usize;
}

/// `T` holds the counts of `TILE` neighbouring bases.
pub struct Tiles<T> {
    contigs: Vec<Vec<Option<T>>>,
    /// First tile of every contig that was not judged yet.
    next: Vec<usize>,
    sorted: bool,
    last: Option<(usize, usize)>,
    /// Bytes in use and the most allowed. Whoever adds to a tile adds here too.
    pub spent: usize,
    room: usize,
}

impl<T: Tile> Tiles<T> {
    /// `sorted` promises reads in the order of their starts, `room` limits the memory.
    pub fn new(reference: &[Contig], sorted: bool, room: usize) -> Self {
        Tiles {
            contigs: reference.iter().map(|_| Vec::new()).collect(),
            next: vec![0; reference.len()],
            sorted,
            last: None,
            spent: 0,
            room,
        }
    }

    /// Announces the next read. Tiles that lie before it are complete and go to `judge` in order, with their contig and number.
    /// Tiles that no read touched are None.
    pub fn arrive(
        &mut self,
        reference: &[Contig],
        contig: usize,
        start: usize,
        judge: &mut impl FnMut(usize, usize, Option<&T>),
    ) -> Result<()> {
        if self.contigs[contig].is_empty() {
            self.contigs[contig].resize_with(reference[contig].seq.len() / TILE + 1, || None);
        }
        if self.sorted {
            if let Some((c, s)) = self.last {
                if c == contig && start < s || c != contig && self.next[contig] > 0 {
                    return Err(Problem::new("The BAM is not sorted, although its header says so")
                        .advice("Sort it with: samtools sort -o sorted.bam reads.bam")
                        .into());
                }
                if c != contig {
                    self.close(c, usize::MAX, judge)
                }
            }
            self.close(contig, start / TILE, judge);
            // A contig that was left is complete, also when its reads end in the first tile.
            self.last = Some((contig, start));
        }
        if self.spent > self.room {
            return Err(Problem::new("Not enough memory to count bases")
                .fact("Available", memory::show(self.room))
                .advice(if self.sorted {
                    "Use fewer reads or a smaller region."
                } else {
                    "Sort the BAM by coordinate, which needs far less, or use a smaller region."
                })
                .into());
        }
        Ok(())
    }

    /// The tile that holds this base.
    pub fn at(&mut self, contig: usize, place: usize) -> &mut T {
        debug_assert!(place / TILE >= self.next[contig], "this tile was judged already");
        let tile = &mut self.contigs[contig][place / TILE];
        if tile.is_none() {
            let new = T::new();
            self.spent += new.bytes();
            *tile = Some(new);
        }
        tile.as_mut().unwrap()
    }

    fn close(&mut self, contig: usize, end: usize, judge: &mut impl FnMut(usize, usize, Option<&T>)) {
        let end = end.min(self.contigs[contig].len());
        for i in self.next[contig]..end {
            let tile = self.contigs[contig][i].take();
            judge(contig, i, tile.as_ref());
            self.spent -= tile.map_or(0, |t| t.bytes());
        }
        self.next[contig] = self.next[contig].max(end);
    }

    /// Judges what is left.
    pub fn finish(mut self, judge: &mut impl FnMut(usize, usize, Option<&T>)) {
        for c in 0..self.contigs.len() {
            self.close(c, usize::MAX, judge)
        }
    }
}

/// One mark per base of every contig that holds any.
pub struct Marks(Vec<Vec<u64>>);

impl Marks {
    pub fn new(reference: &[Contig]) -> Self {
        Marks(reference.iter().map(|_| Vec::new()).collect())
    }

    pub fn set(&mut self, reference: &[Contig], contig: usize, place: usize) {
        let row = &mut self.0[contig];
        if row.is_empty() {
            row.resize(reference[contig].seq.len() / 64 + 1, 0)
        }
        row[place / 64] |= 1 << (place % 64);
    }

    #[inline]
    pub fn get(&self, contig: usize, place: usize) -> bool {
        self.0[contig].get(place / 64).is_some_and(|x| x >> (place % 64) & 1 == 1)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rng::Rng;

    /// Depth of every base.
    struct Depth(Vec<u32>);
    impl Tile for Depth {
        fn new() -> Self {
            Depth(vec![0; TILE])
        }
        fn bytes(&self) -> usize {
            4 * TILE
        }
    }

    fn contigs(sizes: &[usize]) -> Vec<Contig> {
        sizes.iter().enumerate().map(|(i, &n)| Contig::new(i.to_string(), vec![b'A'; n])).collect()
    }

    /// Depth by contig and base through tiles, and the most memory used.
    fn depth(reference: &[Contig], reads: &[(usize, usize, usize)], sorted: bool) -> Result<(Vec<Vec<u32>>, usize)> {
        let mut out: Vec<Vec<u32>> = reference.iter().map(|c| vec![0; c.seq.len()]).collect();
        let mut judge = |c: usize, i: usize, t: Option<&Depth>| {
            if let Some(t) = t {
                for (j, &x) in t.0.iter().enumerate() {
                    if let Some(o) = out[c].get_mut(i * TILE + j) {
                        *o += x
                    }
                }
            }
        };
        let (mut tiles, mut most) = (Tiles::<Depth>::new(reference, sorted, usize::MAX), 0);
        for &(c, a, b) in reads {
            tiles.arrive(reference, c, a, &mut judge)?;
            for p in a..b {
                tiles.at(c, p).0[p % TILE] += 1
            }
            most = most.max(tiles.spent);
        }
        tiles.finish(&mut judge);
        Ok((out, most))
    }

    #[test]
    fn sorted_reads_give_the_same_counts_in_little_memory() {
        let reference = contigs(&[700_000, 50_000, TILE, 900_000]);
        let mut rng = Rng::new(2, 0);
        let mut reads: Vec<(usize, usize, usize)> = (0..4000)
            .map(|_| {
                let c = rng.below(4);
                let n = reference[c].seq.len();
                let a = rng.below(n);
                (c, a, (a + 1 + rng.below(3000)).min(n))
            })
            .collect();
        let mut plain: Vec<Vec<u32>> = reference.iter().map(|c| vec![0; c.seq.len()]).collect();
        for &(c, a, b) in &reads {
            plain[c][a..b].iter_mut().for_each(|x| *x += 1)
        }
        let (any, all) = depth(&reference, &reads, false).unwrap();
        // Contigs may come in another order than in the FASTA.
        reads.sort_by_key(|x| ([2, 0, 3, 1][x.0], x.1));
        let (sorted, few) = depth(&reference, &reads, true).unwrap();
        assert!(any == plain && sorted == plain);
        assert!(all >= 24 * 4 * TILE && few <= 2 * 4 * TILE, "{all} {few}");
        // A wrong promise is noticed, within a contig and between contigs.
        assert!(depth(&reference, &[(0, 100, 200), (0, 99, 150)], true).is_err());
        assert!(depth(&reference, &[(0, 100, 200), (1, 5, 9), (0, 300, 400)], true).is_err());
    }

    #[test]
    fn too_many_tiles_stop_with_advice() {
        let reference = contigs(&[1_000_000]);
        let mut tiles = Tiles::<Depth>::new(&reference, false, 3 * 4 * TILE);
        let mut seen = 0;
        let error = loop {
            if let Err(e) = tiles.arrive(&reference, 0, seen * TILE, &mut |_, _, _| {}) {
                break e.to_string();
            }
            tiles.at(0, seen * TILE);
            seen += 1;
        };
        assert!(seen == 4 && error.contains("Sort the BAM"), "{seen} {error}");
    }

    #[test]
    fn marks_are_kept_by_place() {
        let reference = contigs(&[130, 10]);
        let mut m = Marks::new(&reference);
        for p in [0, 63, 64, 129] {
            m.set(&reference, 0, p)
        }
        assert_eq!((0..200).filter(|&p| m.get(0, p)).collect::<Vec<_>>(), [0, 63, 64, 129]);
        assert!(!m.get(1, 0));
    }
}
