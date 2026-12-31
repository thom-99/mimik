//! Errors that say what failed, why, and what to do about it.

use std::fmt;
use std::path::Path;

/// Shown as a headline, facts in two columns, and one sentence of advice.
#[derive(Debug, Default)]
pub struct Problem {
    what: String,
    facts: Vec<(&'static str, String)>,
    advice: String,
}

impl Problem {
    pub fn new(what: impl Into<String>) -> Self {
        Problem { what: what.into(), ..Default::default() }
    }

    pub fn fact(mut self, name: &'static str, value: impl fmt::Display) -> Self {
        self.facts.push((name, value.to_string()));
        self
    }

    pub fn file(self, path: &Path) -> Self {
        self.fact("File", path.display())
    }

    /// What the system or a library reports, without its error numbers.
    pub fn cause(self, e: impl fmt::Display) -> Self {
        let text = e.to_string();
        let end = text.find(" (os error ").unwrap_or(text.len());
        self.fact("Cause", &text[..end])
    }

    pub fn advice(mut self, text: impl Into<String>) -> Self {
        self.advice = text.into();
        self
    }
}

impl fmt::Display for Problem {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        f.write_str(&self.what)?;
        let wide = self.facts.iter().map(|x| x.0.len()).max().unwrap_or(0);
        for (name, value) in &self.facts {
            write!(f, "\n  {name:wide$}   {value}")?
        }
        if !self.advice.is_empty() {
            write!(f, "\n  {}", self.advice)?
        }
        Ok(())
    }
}

impl std::error::Error for Problem {}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_problem_names_cause_and_remedy() {
        let p = Problem::new("Cannot open the reference")
            .file(Path::new("a.fa"))
            .cause(std::io::Error::from_raw_os_error(2))
            .advice("Check the path.");
        assert_eq!(
            p.to_string(),
            "Cannot open the reference\n  File    a.fa\n  Cause   No such file or directory\n  Check the path."
        );
        assert_eq!(Problem::new("Short").to_string(), "Short");
    }
}
