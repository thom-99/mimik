//! How much memory is free, so that a job which cannot fit is refused before it starts.

use crate::fasta::Contig;
use crate::net::Data;
use crate::problem::Problem;
use crate::Result;
use std::fs::{metadata, read_to_string};
use std::path::{Path, PathBuf};
use std::sync::OnceLock;

/// Most that this process may use in total, where the user set a limit.
static LIMIT: OnceLock<usize> = OnceLock::new();

pub fn limit(bytes: usize) {
    let _ = LIMIT.set(bytes);
}

/// Reads sizes such as 12G or 800M, in steps of 1,024.
pub fn parse(text: &str) -> std::result::Result<usize, String> {
    let end = text.find(|c: char| !c.is_ascii_digit() && c != '.').unwrap_or(text.len());
    let power = match text[end..].to_ascii_uppercase().trim_end_matches('B').trim_end_matches('I') {
        "K" => 10,
        "M" => 20,
        "G" => 30,
        "T" => 40,
        _ => 0,
    };
    match text[..end].parse::<f64>() {
        Ok(x) if power > 0 && x > 0.0 && x < 1e6 => Ok((x * (1u64 << power) as f64) as usize),
        _ => Err("use a size with its unit, such as 12G or 800M".into()),
    }
}

/// A size for people.
pub fn show(bytes: usize) -> String {
    let x = bytes as f64 / (1 << 20) as f64;
    if x < 1000.0 {
        format!("{x:.0} MiB")
    } else {
        format!("{:.1} GiB", x / 1024.0)
    }
}

/// Memory in use now, and the most so far.
pub fn used() -> Option<[usize; 2]> {
    let text = read_to_string("/proc/self/status").ok()?;
    Some([field(&text, "VmRSS:")? * 1024, field(&text, "VmHWM:")? * 1024])
}

/// Memory this process can still take, within its own limit and those of the system. None where nobody tells.
pub fn free() -> Option<usize> {
    let own = LIMIT.get().map(|&most| most.saturating_sub(used().map_or(0, |x| x[0])));
    match (system(), own) {
        (Some(a), Some(b)) => Some(a.min(b)),
        (a, b) => a.or(b),
    }
}

/// How many threads can work and how many bytes of finished reads may wait, where a thread needs this much for its block.
pub fn share(each: usize) -> Result<(usize, usize)> {
    divide(each, rayon::current_num_threads(), free())
}

fn divide(each: usize, threads: usize, free: Option<usize>) -> Result<(usize, usize)> {
    // More room for reads that wait did not make anything faster.
    const WAITING: usize = 64 << 20;
    let Some(free) = free else { return Ok((threads, WAITING)) };
    check(each, Some(free), "Use a smaller reference, or allow more with --memory.")?;
    let waiting = WAITING.min(free / 4);
    Ok((threads.min((free - waiting) / each.max(1)).max(1), waiting))
}

/// Refuses references that cannot fit, judged by their files. It rather asks for too little, as packed files do not tell.
pub fn references(files: &[PathBuf]) -> Result<()> {
    check(
        files.iter().map(|p| size(p)).sum(),
        free(),
        "Use a smaller reference, allow more with --memory, or use a computer with more memory.",
    )
}

/// Memory that the system and the control groups of this process leave free.
fn system() -> Option<usize> {
    let mut free = field(&read_to_string("/proc/meminfo").ok()?, "MemAvailable:")? * 1024;
    let groups = read_to_string("/proc/self/cgroup").unwrap_or_default();
    let mut path =
        groups.lines().find_map(|l| l.strip_prefix("0::")).map(|p| Path::new("/sys/fs/cgroup").join(p.trim_start_matches('/')));
    while let Some(p) = path.filter(|p| p.starts_with("/sys/fs/cgroup")) {
        // Cached files count towards the group but are given up when needed.
        let most = read_to_string(p.join("memory.max")).ok().and_then(|x| x.trim().parse::<usize>().ok());
        let used = read_to_string(p.join("memory.stat")).ok().and_then(|x| field(&x, "anon"));
        if let (Some(most), Some(used)) = (most, used) {
            free = free.min(most.saturating_sub(used))
        }
        path = p.parent().map(|p| p.to_path_buf());
    }
    Some(free)
}

fn field(text: &str, name: &str) -> Option<usize> {
    text.lines().find_map(|l| l.split_whitespace().next().filter(|&k| k == name).and(l.split_whitespace().nth(1)))?.parse().ok()
}

const ADVICE: &str =
    "Use a reference with only the sequences that the reads cover, allow more with --memory, or use a computer with more memory.";

/// Marks of this many reference bases: one bit each, and two counts for every 100.
fn marks(bases: usize) -> usize {
    bases / 8 + bases * 8 / 100
}

fn size(path: &Path) -> usize {
    metadata(path).map_or(0, |m| m.len() as usize)
}

/// Refuses a training that cannot fit, judged by its files before any is read. It rather asks for too little, as `plan`
/// knows more. `genome` is what the BAM header states and `sample` the most bases that the network learns from.
pub fn ahead(reference: &Path, genome: usize, bam: &Path, sample: usize) -> Result<()> {
    // Compressed references are about a quarter of their length.
    let bases = genome.min(size(reference) * if reference.extension().is_some_and(|e| e == "gz") { 5 } else { 1 });
    // A base with its quality takes less than a byte.
    check(bases + marks(bases) + sample.min(size(bam)) * Data::EACH, free(), ADVICE)
}

/// Refuses a training whose marks and sample of this many bases cannot fit beside the reference. Returns what is left
/// for `Tiles`.
pub fn plan(reference: &[Contig], sample: usize) -> Result<usize> {
    let (need, free) = (marks(reference.iter().map(|c| c.seq.len()).sum()) + sample * Data::EACH, free());
    check(need, free, ADVICE)?;
    Ok(free.map_or(usize::MAX, |f| f - need))
}

/// Refuses a training that has no room to compare this many written bases with real ones. They are gathered twice, but fewer
/// than half of the planned reads find a place, so once is what was measured.
pub fn compare(bases: usize, each: usize) -> Result<()> {
    check(bases * each, free(), "Allow more with --memory, or use a computer with more memory.")
}

/// Most bases that a BAM of this size can hold. Even without any qualities worth storing, a base takes an eighth of a byte.
pub fn most_bases(bam: &Path) -> usize {
    size(bam).saturating_mul(8)
}

/// Refuses a job that needs more than there is.
pub fn check(need: usize, free: Option<usize>, advice: &str) -> Result<()> {
    match free {
        Some(free) if need > free => Err(Problem::new("Not enough memory")
            .fact("Needed", format!("about {}", show(need)))
            .fact("Available", show(free))
            .advice(advice)
            .into()),
        _ => Ok(()),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sizes_need_a_unit() {
        assert_eq!(
            ["12G", "1.5g", "800MB", "2GiB", "64k"].map(|x| parse(x).unwrap()),
            [12 << 30, 3 << 29, 800 << 20, 2 << 30, 64 << 10]
        );
        assert!(["12", "", "G", "-1G", "0G", "1e3G", "3X", "nanG"].iter().all(|x| parse(x).is_err()));
        assert_eq!([5 << 20, 999 << 20, 1 << 30, 12 << 30].map(show), ["5 MiB", "999 MiB", "1.0 GiB", "12.0 GiB"]);
    }

    #[test]
    fn little_memory_means_fewer_threads() {
        let m = 1 << 20;
        assert_eq!(divide(10 * m, 8, None).unwrap(), (8, 64 * m));
        assert_eq!(divide(10 * m, 8, Some(1000 * m)).unwrap(), (8, 64 * m));
        assert_eq!(divide(10 * m, 8, Some(40 * m)).unwrap(), (3, 10 * m));
        assert_eq!(divide(10 * m, 8, Some(10 * m)).unwrap().0, 1);
        assert!(divide(10 * m, 8, Some(9 * m)).is_err());
    }

    #[test]
    fn only_what_cannot_fit_is_refused() {
        assert!(check(5, Some(5), "").is_ok() && check(5, None, "").is_ok());
        assert_eq!(
            check(6 << 30, Some(5 << 30), "Rest.").unwrap_err().to_string(),
            "Not enough memory\n  Needed      about 6.0 GiB\n  Available   5.0 GiB\n  Rest."
        );
        assert_eq!(field("Mem: 7 kB\nMemAvailable:   12 kB\n", "MemAvailable:"), Some(12));
        let file = std::env::temp_dir().join(format!("mimik-size-{}", std::process::id()));
        std::fs::File::create(&file).unwrap().set_len(1 << 43).unwrap();
        // A header may name a whole genome where the reference holds one region, and the other way round.
        assert!(
            ahead(&file, 1000, Path::new("none"), 1000).is_ok()
                && ahead(Path::new("none"), 1 << 43, Path::new("none"), 1000).is_ok()
        );
        #[cfg(target_os = "linux")]
        assert!(ahead(&file, 1 << 43, Path::new("none"), 0).is_err() && ahead(Path::new("none"), 0, &file, 1 << 43).is_err());
        std::fs::remove_file(&file).unwrap();
        #[cfg(target_os = "linux")]
        assert!(free().unwrap() > 1 << 20);
    }
}
