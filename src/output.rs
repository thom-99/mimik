//! Finished files or none: output is written beside its destination and takes the name at the end.

use mimik::problem::Problem;
use mimik::Result;
use std::fs::{self, OpenOptions};
use std::path::{Path, PathBuf};

/// Output written beside its destination and renamed only when complete.
pub struct Pending {
    path: PathBuf,
    pub temp: PathBuf,
    overwrite: bool,
}

impl Pending {
    pub fn new(path: PathBuf, inputs: &[&Path], overwrite: bool) -> Result<Self> {
        if path.is_dir() {
            return Err(Problem::new("The output is a folder").file(&path).advice("Choose another --output.").into());
        }
        if path.exists() {
            let real = fs::canonicalize(&path).ok();
            if real.is_some() && inputs.iter().any(|i| fs::canonicalize(i).ok() == real) {
                return Err(Problem::new("The output is also an input").file(&path).advice("Choose another --output.").into());
            }
            if !overwrite {
                return Err(Problem::new("The output already exists")
                    .file(&path)
                    .advice("Choose another --output, or replace it with --overwrite.")
                    .into());
            }
        }
        let temp = beside(&path, "partial");
        OpenOptions::new().write(true).create_new(true).open(&temp).map_err(|e| {
            Problem::new("Cannot write the output")
                .file(&path)
                .cause(e)
                .advice("Choose another --output, in a folder that exists and is yours.")
        })?;
        Ok(Pending { path, temp, overwrite })
    }
}

impl Drop for Pending {
    fn drop(&mut self) {
        // Gone already when the file was published.
        let _ = fs::remove_file(&self.temp);
    }
}

/// A name of this process next to a file.
fn beside(path: &Path, end: &str) -> PathBuf {
    let mut name = path.to_path_buf().into_os_string();
    name.push(format!(".{}.{end}", std::process::id()));
    name.into()
}

/// Renames finished files to their destinations, all or none. Two mates of different runs would pass for a pair, so files
/// that are replaced are set aside until the last one is in place.
pub fn publish(files: Vec<Pending>) -> Result<()> {
    let place = |p: &Pending, old: &Path| -> Result<()> {
        let taken = fs::symlink_metadata(&p.path).is_ok();
        if taken && !p.overwrite {
            return Err("it was created while this run was writing. Use --overwrite to replace it".into());
        }
        // One file alone is replaced in a single step.
        if taken && files.len() > 1 {
            fs::rename(&p.path, old)?
        }
        Ok(fs::rename(&p.temp, &p.path)?)
    };
    let olds: Vec<PathBuf> = files.iter().map(|p| beside(&p.path, "old")).collect();
    for (i, (p, old)) in files.iter().zip(&olds).enumerate() {
        if let Err(e) = place(p, old) {
            for (p, old) in files.iter().zip(&olds).take(i) {
                let _ = fs::rename(&p.path, &p.temp);
                let _ = fs::rename(old, &p.path);
            }
            let _ = fs::rename(old, &p.path);
            let kept = olds
                .iter()
                .find(|old| old.exists())
                .map_or("Nothing was changed.".into(), |old| format!("The previous file is now {}.", old.display()));
            return Err(Problem::new("Cannot write the output").file(&p.path).cause(e).advice(kept).into());
        }
    }
    olds.iter().for_each(|old| {
        let _ = fs::remove_file(old);
    });
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_pair_is_replaced_whole_or_not_at_all() {
        let d = std::env::temp_dir().join(format!("mimik-pair-{}", std::process::id()));
        let _ = fs::remove_dir_all(&d);
        fs::create_dir_all(&d).unwrap();
        let (one, two) = (d.join("1"), d.join("2"));
        let read = |p: &Path| fs::read_to_string(p).unwrap_or_default();
        let write = |overwrite: bool| -> Vec<Pending> {
            let files: Vec<Pending> = [&one, &two].map(|p| Pending::new(p.clone(), &[], overwrite).unwrap()).into();
            files.iter().for_each(|p| fs::write(&p.temp, "new").unwrap());
            files
        };
        let names = || fs::read_dir(&d).unwrap().count();
        // Nothing there yet, and the second place is taken while the reads are written.
        let files = write(false);
        fs::write(&two, "foreign").unwrap();
        assert!(publish(files).unwrap_err().to_string().contains("while this run was writing"));
        assert_eq!((read(&one), read(&two), names()), ("".into(), "foreign".into(), 1));
        // Both are replaced, but the second rename fails because its source is gone.
        fs::write(&one, "old").unwrap();
        let files = write(true);
        fs::remove_file(&files[1].temp).unwrap();
        assert!(publish(files).unwrap_err().to_string().contains("Nothing was changed"));
        assert_eq!((read(&one), read(&two), names()), ("old".into(), "foreign".into(), 2));
        publish(write(true)).unwrap();
        assert_eq!((read(&one), read(&two), names()), ("new".into(), "new".into(), 2));
        fs::remove_dir_all(&d).unwrap();
    }
}
