//! Which genes of bacteria share one RNA. Annotations give the places of genes but not of their RNA, so neighbours are
//! joined as often as in public runs, see reports/RNA.md. Their names decide, and each job with a genome joins the same.

use crate::uneven::mix;
use std::collections::HashMap;

/// A gene of the annotation, from the base before its first to its last.
#[derive(Clone, Debug)]
pub struct Gene {
    pub name: String,
    pub contig: String,
    pub plus: bool,
    pub start: usize,
    pub end: usize,
}

/// One kind of RNA: its genes from low to high places, where it lies, and its TPM.
#[derive(Debug, PartialEq)]
pub struct Rna {
    pub genes: Vec<usize>,
    pub start: usize,
    pub end: usize,
    pub tpm: f64,
}

/// Share of neighbours on one RNA, for gaps up to so many bases.
const JOINED: [(usize, f64); 6] = [(15, 0.92), (30, 0.85), (60, 0.8), (100, 0.55), (150, 0.45), (500, 0.27)];
/// Mean length of RNA before the first gene and behind the last.
const BEFORE: f64 = 50.0;
const BEHIND: f64 = 70.0;

/// A number from 0 to 1 that belongs to a name.
fn chance(name: &str, salt: u64) -> f64 {
    (name.bytes().fold(mix(salt), |x, b| mix(x ^ b as u64)) >> 11) as f64 / (1u64 << 53) as f64
}

fn joined(a: &Gene, b: &Gene) -> bool {
    let gap = b.start.saturating_sub(a.end);
    let share = JOINED.iter().find(|x| gap <= x.0).map_or(0.0, |x| x.1);
    a.contig == b.contig && a.plus == b.plus && chance(&b.name, 1) < share
}

/// Genes of a shared RNA differ in abundance. What all have is one RNA, and what some have beyond that are shorter ones.
fn layers(genes: &[usize], tpm: &[f64], below: f64, out: &mut Vec<(Vec<usize>, f64)>) {
    let least = genes.iter().map(|&i| tpm[i]).fold(f64::INFINITY, f64::min);
    out.push((genes.to_vec(), least - below));
    genes.split(|&i| tpm[i] == least).filter(|x| !x.is_empty()).for_each(|x| layers(x, tpm, least, out))
}

/// The RNAs that give each gene its TPM. They may reach beyond the end of a contig, whose length is not known here.
pub fn rnas(genes: &[Gene], tpm: &[f64]) -> Vec<Rna> {
    let mut order: Vec<usize> = (0..genes.len()).filter(|&i| tpm[i] > 0.0).collect();
    order.sort_by_key(|&i| (&genes[i].contig, genes[i].plus, genes[i].start, i));
    let mut all = Vec::new();
    order.chunk_by(|&a, &b| joined(&genes[a], &genes[b])).for_each(|x| layers(x, tpm, 0.0, &mut all));
    let more = |i: usize, mean: f64, salt| (-mean * (1.0 - chance(&genes[i].name, salt)).ln()) as usize;
    let rna = |(on, tpm): (Vec<usize>, f64)| {
        let (low, high) = (on[0], on[on.len() - 1]);
        let (left, right) = if genes[low].plus {
            (more(low, BEFORE, 2), more(high, BEHIND, 3))
        } else {
            (more(low, BEHIND, 3), more(high, BEFORE, 2))
        };
        let end = on.iter().map(|&i| genes[i].end).max().unwrap_or(0);
        Rna { start: genes[low].start.saturating_sub(left), end: end + right, genes: on, tpm }
    };
    all.into_iter().map(rna).collect()
}

/// All genes that each RNA touches on its strand. It may reach into some that it does not carry.
pub fn touched(genes: &[Gene], rnas: &[Rna]) -> Vec<Vec<usize>> {
    // Genes of each strand by their start, and the farthest end so far.
    let mut strands: HashMap<(&str, bool), Vec<(usize, usize)>> = HashMap::new();
    let mut order: Vec<usize> = (0..genes.len()).collect();
    order.sort_by_key(|&i| genes[i].start);
    for i in order {
        let row = strands.entry((&genes[i].contig, genes[i].plus)).or_default();
        row.push((i, genes[i].end.max(row.last().map_or(0, |x| x.1))))
    }
    let on = |r: &Rna| {
        let first = &genes[r.genes[0]];
        let row = &strands[&(&first.contig[..], first.plus)];
        let near = row.partition_point(|x| x.1 <= r.start)..row.partition_point(|x| genes[x.0].start < r.end);
        row[near].iter().map(|x| x.0).filter(|&i| genes[i].end > r.start).collect()
    };
    rnas.iter().map(on).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn genes(places: &[(usize, usize, bool)]) -> Vec<Gene> {
        let one = |(i, &(start, end, plus))| Gene { name: format!("g{i}"), contig: "c".into(), plus, start, end };
        places.iter().enumerate().map(one).collect()
    }

    #[test]
    fn every_gene_keeps_its_abundance() {
        let all = genes(&[(0, 900, true), (890, 2000, true), (2010, 3000, true), (3001, 4000, true), (4005, 4500, true)]);
        let (order, tpm) = ([0, 1, 2, 3, 4], [5.0, 2.0, 7.0, 7.0, 3.0]);
        let mut out = Vec::new();
        layers(&order, &tpm, 0.0, &mut out);
        assert_eq!(out, [(vec![0, 1, 2, 3, 4], 2.0), (vec![0], 3.0), (vec![2, 3, 4], 1.0), (vec![2, 3], 4.0)]);
        let rnas = rnas(&all, &tpm);
        for (i, g) in all.iter().enumerate() {
            let with: Vec<&Rna> = rnas.iter().filter(|r| r.genes.contains(&i)).collect();
            assert!((with.iter().map(|r| r.tpm).sum::<f64>() - tpm[i]).abs() < 1e-9);
            assert!(with.iter().all(|r| r.start <= g.start && g.end <= r.end))
        }
    }

    #[test]
    fn neighbours_share_an_rna_by_distance_and_strand() {
        let share = |gap: usize, plus: bool| {
            let pairs: Vec<_> = (0..2000)
                .flat_map(|i| [(i * 9000, i * 9000 + 900, true), (i * 9000 + 900 + gap, i * 9000 + 2000, plus)])
                .collect();
            let both = rnas(&genes(&pairs), &[1.0; 4000]).iter().filter(|r| r.genes.len() == 2).count();
            both as f64 / 2000.0
        };
        assert!((share(10, true) - 0.92).abs() < 0.02 && (share(120, true) - 0.45).abs() < 0.04);
        assert!(share(501, true) == 0.0 && share(10, false) == 0.0);
    }

    #[test]
    fn rna_reaches_beyond_the_genes() {
        let all = genes(&(1..3001).map(|i| (i * 9000, i * 9000 + 900, i % 2 == 0)).collect::<Vec<_>>());
        let (mut before, mut behind) = (0.0, 0.0);
        for r in rnas(&all, &[1.0; 3000]) {
            let g = &all[r.genes[0]];
            let (low, high) = ((g.start - r.start) as f64, (r.end - g.end) as f64);
            let (a, b) = if g.plus { (low, high) } else { (high, low) };
            before += a / 3000.0;
            behind += b / 3000.0
        }
        // Every one touches its own gene, and a neighbour where it reaches that far.
        let close = genes(&[(0, 5000, true), (100, 200, true), (900, 1000, true), (1100, 1300, false), (1320, 2000, true)]);
        let rna = |start, end, gene| Rna { genes: vec![gene], start, end, tpm: 1.0 };
        let on = touched(&close, &[rna(850, 1010, 2), rna(1050, 1350, 3), rna(4000, 5100, 0), rna(150, 1321, 1)]);
        assert_eq!(on, [vec![0, 2], vec![3], vec![0], vec![0, 1, 2, 4]]);
        assert!((before / BEFORE - 1.0).abs() < 0.08 && (behind / BEHIND - 1.0).abs() < 0.08, "{before} {behind}");
    }
}
