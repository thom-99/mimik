//! Lists the models at hand and shows what one of them knows about itself.

use crate::screen::{bases, count};
use mimik::character::FEWEST;
use mimik::illumina::Illumina;
use mimik::long::Long;
use mimik::model::{Made, Model, Profile};
use mimik::problem::Problem;
use mimik::Result;
use std::path::{Path, PathBuf};

const UNKNOWN: &str = "not recorded";

/// Where models are looked for: the folders in MIMIK_MODELS, then beside the program, then those of a source tree.
fn folders() -> Vec<PathBuf> {
    let own = std::env::var_os("MIMIK_MODELS").map(|x| std::env::split_paths(&x).collect::<Vec<_>>()).unwrap_or_default();
    let exe = std::env::current_exe().ok().and_then(|p| p.canonicalize().ok()).and_then(|p| Some(p.parent()?.to_path_buf()));
    let near = exe.iter().flat_map(|d| ["models", "../share/mimik/models", "../../data/models"].map(|x| d.join(x)));
    own.into_iter().chain(near).filter_map(|p| p.canonicalize().ok()).filter(|p| p.is_dir()).collect()
}

/// Model files by name. The first folder wins where two hold the same name.
fn files() -> Vec<(String, PathBuf)> {
    let mut all: Vec<(String, PathBuf)> = Vec::new();
    for folder in folders() {
        for path in std::fs::read_dir(folder).into_iter().flatten().flatten().map(|x| x.path()) {
            let (Some(name), true) = (path.file_stem(), path.extension().is_some_and(|e| e == "mimik")) else { continue };
            let name = name.to_string_lossy().into_owned();
            if all.iter().all(|x| x.0 != name) {
                all.push((name, path))
            }
        }
    }
    all.sort();
    all
}

fn nothing() -> Problem {
    Problem::new("No models found")
        .advice("Put .mimik files into a folder and name it in the variable MIMIK_MODELS, or train one with `mimik train`.")
}

pub fn list() -> Result<String> {
    let files = files();
    if files.is_empty() {
        return Err(nothing().into());
    }
    let mut rows = vec![["MODEL", "PLATFORM", "READ LENGTH", "MODE"].map(String::from)];
    for (name, path) in &files {
        rows.push(match Model::load(path) {
            Ok(m) => [name.clone(), platform(&m.profile).into(), span(&m.profile), mode(&m).into()],
            Err(_) => [name.clone(), "unreadable".into(), "-".into(), "-".into()],
        });
    }
    let wide: Vec<usize> = (0..4).map(|i| rows.iter().map(|r| r[i].chars().count()).max().unwrap()).collect();
    let mut text: String = rows
        .iter()
        .map(|r| {
            let line: Vec<String> = r.iter().zip(&wide).map(|(x, &w)| format!("{x:w$}")).collect();
            format!("{}\n", line.join("   ").trim_end())
        })
        .collect();
    let mut places: Vec<_> = files.iter().filter_map(|x| x.1.parent()).collect();
    places.dedup();
    for p in places {
        text += &format!("\nFolder: {}", p.display())
    }
    Ok(text + "\nDetails: mimik models --info MODEL")
}

/// The file of a model given by path or by its name in the list.
pub fn find(which: &Path) -> Result<PathBuf> {
    if which.is_file() {
        return Ok(which.to_path_buf());
    }
    let files = files();
    if let Some(x) = files.iter().find(|x| Path::new(&x.0) == which) {
        return Ok(x.1.clone());
    }
    let names: Vec<_> = files.iter().map(|x| &x.0[..]).collect();
    Err(Problem::new("Unknown model")
        .fact("Requested", which.display())
        .fact("Known", if names.is_empty() { "none".into() } else { names.join(", ") })
        .advice("Choose a known model or give the path of a .mimik file.")
        .into())
}

/// Describes a model given by name or path.
pub fn info(which: &Path) -> Result<String> {
    let path = find(which)?;
    Ok(describe(&path, &Model::load(&path)?))
}

fn platform(p: &Profile) -> &'static str {
    match p {
        Profile::Illumina(_) => "Illumina",
        Profile::Pacbio(_) => "PacBio",
        Profile::Nanopore(_) => "Nanopore",
    }
}

fn span(p: &Profile) -> String {
    match p {
        Profile::Illumina(m) => {
            format!("up to {} bp", m.lengths[0])
        }
        _ => "Variable".into(),
    }
}

fn mode(m: &Model) -> &'static str {
    let caller = m.about.basecaller.as_deref().unwrap_or("").to_lowercase();
    match &m.profile {
        Profile::Illumina(_) => "Paired",
        Profile::Pacbio(_) => "HiFi",
        Profile::Nanopore(_) => {
            ["sup", "hac", "fast"].iter().zip(["SUP", "HAC", "Fast"]).find(|x| caller.contains(x.0)).map_or(UNKNOWN, |x| x.1)
        }
    }
}

/// Short name for the header of a simulation.
pub fn title(m: &Model, path: &Path) -> String {
    m.about.instrument.clone().unwrap_or_else(|| path.file_stem().map_or(String::new(), |x| x.to_string_lossy().into_owned()))
}

/// What the network of a model learned from.
pub fn made(m: &Made) -> String {
    let start = m.start.as_ref().map_or(String::new(), |x| format!(", started from {x}"));
    format!("{} positions in {} pieces of reads, half of them longer than {}. Errors are certain at {:.0}%. Seed {}, budget {}{start}",
        count(m.places), count(m.pieces), count(m.lengths[1] as u64), 100.0 * m.certain as f64 / m.places.max(1) as f64, m.seed, m.budget)
}

fn describe(path: &Path, m: &Model) -> String {
    let short_reads = matches!(m.profile, Profile::Illumina(_));
    let told = |x: &Option<String>| x.clone().unwrap_or_else(|| UNKNOWN.into());
    let mut rows = vec![
        ("File", path.display().to_string()),
        ("Platform", platform(&m.profile).into()),
        ("Instrument", told(&m.about.instrument)),
        ("Chemistry", told(&m.about.chemistry)),
        ("Mode", if short_reads { "Paired (or --ends single)".into() } else { mode(m).into() }),
    ];
    if !short_reads {
        rows.push(("Basecaller", told(&m.about.basecaller)))
    }
    let (reads, identity) = match &m.profile {
        Profile::Illumina(x) => {
            rows.extend(short(x));
            (x.reads, x.mean_identity)
        }
        Profile::Pacbio(x) | Profile::Nanopore(x) => {
            rows.extend(long(x));
            (x.reads, x.mean_identity)
        }
    };
    rows.extend([
        ("Mean identity", format!("{:.2}%", 100.0 * identity)),
        ("Learned from", format!("{} reads", count(reads))),
        ("Network saw", m.made.as_ref().map_or_else(|| UNKNOWN.into(), made)),
        (
            "Runs",
            if m.runs.len() < FEWEST {
                "writes an average run only".into()
            } else {
                format!("{} known, so --vary-run gives every seed a run of its own", m.runs.len())
            },
        ),
        ("Origin of reads", told(&m.about.reads_from)),
        ("Licence", told(&m.about.licence)),
        ("Limitations", told(&m.about.limits)),
        ("Written by", format!("Mimik {}", m.mimik)),
        ("Model format", m.format.to_string()),
    ]);
    let wide = rows.iter().map(|x| x.0.len()).max().unwrap();
    let lines: Vec<String> = rows.iter().map(|(name, value)| format!("  {name:wide$}   {}", wrap(value, 78, wide + 5))).collect();
    format!("{}\n{}", title(m, path), lines.join("\n"))
}

fn short(m: &Illumina) -> Vec<(&'static str, String)> {
    let lengths: Vec<String> = m.lengths.iter().rev().map(|x| x.to_string()).collect();
    let sum: f32 = m.insert[1..].iter().sum();
    let part = |share: f32| {
        let mut x = share * sum;
        1 + m.insert[1..]
            .iter()
            .position(|w| {
                x -= w;
                x <= 0.0
            })
            .unwrap_or(m.insert.len() - 2)
    };
    let mut rows = vec![
        (
            "Read lengths",
            format!("up to 2 x {} bp (choose with --read-length), learned from {} bp", m.lengths[0], lengths.join(", ")),
        ),
        ("Fragments", format!("median {} bp, 90% between {} and {} bp", part(0.5), part(0.05), part(0.95))),
    ];
    if m.copies > 0.0 {
        rows.push(("Copies", format!("{:.1}% of the reads are duplicates (choose with --copies)", 100.0 * m.copies)))
    }
    rows
}

fn long(m: &Long) -> Vec<(&'static str, String)> {
    let [mean, median, n50] = m.read_lengths();
    vec![
        ("Read lengths", format!("{} to {}, as in the training reads", bases(m.shortest as f64), bases(m.longest as f64))),
        ("", format!("mean {}, median {}, N50 {}", bases(mean), bases(median), bases(n50))),
    ]
}

/// Breaks text into lines, the later ones indented.
fn wrap(text: &str, width: usize, indent: usize) -> String {
    let (mut out, mut used) = (String::new(), 0);
    for word in text.split(' ') {
        let n = word.chars().count();
        if used > 0 && used + 1 + n > width {
            out += &format!("\n{:indent$}", "");
            used = 0
        }
        if used > 0 {
            out.push(' ');
            used += 1
        }
        out += word;
        used += n;
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn text_is_wrapped_between_words() {
        assert_eq!(wrap("one two three", 7, 2), "one two\n  three");
        assert_eq!(wrap("/a/very/long/path", 5, 2), "/a/very/long/path");
    }
}
