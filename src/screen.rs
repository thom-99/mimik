//! What people see on the terminal. Everything goes to standard error, so that pipes stay clean.

use mimik::memory;
use std::io::{IsTerminal, Write};
use std::time::{Duration, Instant};

/// One line that is redrawn on a terminal. Elsewhere, only finished steps are written.
pub struct Screen {
    quiet: bool,
    live: bool,
    colour: bool,
    /// Terminals without UTF-8 get plain characters.
    signs: &'static Signs,
    step: Option<(&'static str, Instant)>,
    shown: Option<Instant>,
}

struct Signs {
    full: char,
    empty: char,
    done: char,
    now: char,
    dot: &'static str,
    times: char,
}
const FANCY: Signs = Signs { full: '█', empty: '░', done: '✓', now: '●', dot: " · ", times: '×' };
const PLAIN: Signs = Signs { full: '#', empty: '-', done: '+', now: '>', dot: ", ", times: 'x' };

const BOLD: &str = "1";
pub const RED: &str = "1;31";
const GREEN: &str = "32";
const YELLOW: &str = "1;33";
const CYAN: &str = "36";

fn var(name: &str) -> String {
    std::env::var(name).unwrap_or_default()
}

/// Whether text for this stream may have colours: only on a terminal, and not where NO_COLOR is set.
pub fn colours(stream: &impl IsTerminal) -> bool {
    stream.is_terminal() && var("TERM") != "dumb" && var("NO_COLOR").is_empty()
}

pub fn paint(on: bool, style: &str, text: &str) -> String {
    if on {
        format!("\x1b[{style}m{text}\x1b[0m")
    } else {
        text.into()
    }
}

/// Makes the first line bold and colours the names in the first column of the lines below, which end before a gap of three spaces.
pub fn highlight(on: bool, text: &str) -> String {
    let line = |(i, line): (usize, &str)| {
        let name = line.trim_start();
        let indent = line.len() - name.len();
        match name.find("   ") {
            _ if i == 0 => paint(on, BOLD, line),
            Some(end) if indent <= 2 => format!("{}{}{}", &line[..indent], paint(on, CYAN, &name[..end]), &name[end..]),
            _ => line.into(),
        }
    };
    text.split('\n').enumerate().map(line).collect::<Vec<_>>().join("\n")
}

impl Screen {
    pub fn new(quiet: bool) -> Self {
        let live = std::io::stderr().is_terminal() && var("TERM") != "dumb";
        let locale =
            ["LC_ALL", "LC_CTYPE", "LANG"].map(var).into_iter().find(|x| !x.is_empty()).unwrap_or_default().to_lowercase();
        let signs = if locale.contains("utf-8") || locale.contains("utf8") { &FANCY } else { &PLAIN };
        Screen { quiet, live: live && !quiet, colour: colours(&std::io::stderr()), signs, step: None, shown: None }
    }

    pub fn join(&self, parts: &[String]) -> String {
        parts.join(self.signs.dot)
    }
    pub fn times(&self) -> char {
        self.signs.times
    }

    fn paint(&self, style: &str, text: &str) -> String {
        paint(self.colour, style, text)
    }

    fn clear(&mut self) {
        if self.shown.take().is_some() {
            eprint!("\r\x1b[K")
        }
    }

    /// Names and values in two columns under an optional headline.
    pub fn table(&mut self, head: &str, rows: &[(&str, String)]) {
        if self.quiet {
            return;
        }
        self.clear();
        if !head.is_empty() {
            eprintln!("{}", self.paint(BOLD, head))
        }
        // Wide enough for `Reference`, so that a header can come in two parts.
        let wide = rows.iter().map(|x| x.0.len()).max().unwrap_or(0).max(9);
        for (name, value) in rows {
            eprintln!("  {}   {value}", self.paint(CYAN, &format!("{name:wide$}")))
        }
    }

    pub fn space(&self) {
        if !self.quiet {
            eprintln!()
        }
    }

    /// Shown even when quiet.
    pub fn warn(&mut self, text: &str) {
        self.clear();
        eprintln!("{} {text}", self.paint(YELLOW, "Warning:"));
    }

    /// Shows how much of a step is done. A new name ends the step before.
    pub fn progress(&mut self, name: &'static str, share: f64) {
        if self.step.is_none_or(|s| s.0 != name) {
            self.finish();
            self.step = Some((name, Instant::now()));
        } else if self.shown.is_some_and(|t| t.elapsed() < Duration::from_millis(100)) {
            return;
        }
        if !self.live {
            return;
        }
        let begun = self.step.unwrap().1.elapsed();
        let text = line(name, share, left(begun, share), memory::used().map(|x| x[0]), width().saturating_sub(4), self.signs);
        let text = match (text.find(self.signs.full), text.rfind(self.signs.full)) {
            (Some(a), Some(b)) => {
                let b = b + self.signs.full.len_utf8();
                format!("{}{}{}", &text[..a], self.paint(GREEN, &text[a..b]), &text[b..])
            }
            _ => text,
        };
        eprint!("\r  {} {text}\x1b[K", self.paint(GREEN, &self.signs.now.to_string()));
        let _ = std::io::stderr().flush();
        self.shown = Some(Instant::now());
    }

    /// Ends the present step with a tick.
    pub fn finish(&mut self) {
        let Some((name, _)) = self.step.take() else { return };
        self.clear();
        if !self.quiet {
            eprintln!("  {} {name}", self.paint(GREEN, &self.signs.done.to_string()))
        }
    }
}

impl Drop for Screen {
    /// An error message must not follow a half line.
    fn drop(&mut self) {
        self.clear()
    }
}

/// Time that is left at the present pace. None until that can be told.
fn left(begun: Duration, share: f64) -> Option<Duration> {
    let share = share.min(1.0);
    (begun.as_secs_f64() >= 2.0 && share >= 0.01).then(|| begun.mul_f64((1.0 - share) / share))
}

/// Name, bar, percentage, time left and memory, as far as they fit.
fn line(name: &str, share: f64, left: Option<Duration>, memory: Option<usize>, width: usize, signs: &Signs) -> String {
    let share = share.clamp(0.0, 1.0);
    let percent = format!("{:3.0}%", (share * 100.0).floor());
    let mut end: Vec<String> =
        left.map(|t| format!("{} left", duration(t))).into_iter().chain(memory.map(memory::show)).collect();
    let mut bar = 24;
    loop {
        let filled = (share * bar as f64) as usize;
        let drawn: String = (0..bar).map(|i| if i < filled { signs.full } else { signs.empty }).collect();
        let parts: Vec<&str> =
            [name, &drawn, &percent].into_iter().chain(end.iter().map(|x| &x[..])).filter(|x| !x.is_empty()).collect();
        let text = parts.join("  ");
        if text.chars().count() <= width {
            return text;
        }
        // The bar shrinks first, then memory, the time and the name go.
        if bar > 8 {
            bar -= 1
        } else if end.pop().is_none() {
            return if bar > 0 {
                bar = 0;
                continue;
            } else {
                percent.trim().chars().take(width).collect()
            };
        }
    }
}

pub fn duration(t: Duration) -> String {
    let s = t.as_secs_f64().round() as u64;
    match s {
        0 if t.as_millis() > 0 => format!("{:.1}s", t.as_secs_f64()),
        0..60 => format!("{s}s"),
        60..3600 => format!("{}m {:02}s", s / 60, s % 60),
        _ => format!("{}h {:02}m", s / 3600, s % 3600 / 60),
    }
}

/// 3.09 Gb, 4.6 Mb, 812 bp.
pub fn bases(n: f64) -> String {
    let digits = |x: f64| if x < 10.0 { 2 } else { 1 };
    match n {
        n if n < 1e3 => format!("{n:.0} bp"),
        n if n < 1e6 => format!("{:.*} kb", digits(n / 1e3), n / 1e3),
        n if n < 1e9 => format!("{:.*} Mb", digits(n / 1e6), n / 1e6),
        n => format!("{:.*} Gb", digits(n / 1e9), n / 1e9),
    }
}

/// 1,234,567.
pub fn count(n: u64) -> String {
    let text = n.to_string();
    text.char_indices()
        .flat_map(|(i, c)| (i > 0 && (text.len() - i).is_multiple_of(3)).then_some(',').into_iter().chain([c]))
        .collect()
}

/// Columns of the terminal behind standard error, 80 where it does not tell.
fn width() -> usize {
    #[cfg(target_os = "linux")]
    {
        #[repr(C)]
        #[derive(Default)]
        struct Size {
            rows: u16,
            columns: u16,
            x: u16,
            y: u16,
        }
        extern "C" {
            fn ioctl(file: i32, request: std::ffi::c_ulong, ...) -> i32;
        }
        let mut size = Size::default();
        // SAFETY: TIOCGWINSZ fills one winsize, which has this layout.
        if unsafe { ioctl(2, 0x5413, &mut size) } == 0 && size.columns > 0 {
            return size.columns as usize;
        }
    }
    80
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn names_are_coloured_and_the_text_stays() {
        let text = "Unknown model\n  Requested   a   b\n  Choose a known model.\n                  more\nmiseq   Illumina";
        assert_eq!(highlight(false, text), text);
        assert_eq!(
            highlight(true, text),
            "\x1b[1mUnknown model\x1b[0m\n  \x1b[36mRequested\x1b[0m   a   b\n  Choose a known model.\n                  more\n\x1b[36mmiseq\x1b[0m   Illumina"
        );
    }

    #[test]
    fn a_line_never_exceeds_the_terminal() {
        let t = Some(Duration::from_secs(4680));
        assert_eq!(
            line("Mimicking Illumina reads", 0.571, t, Some(3482 << 20), 100, &FANCY),
            "Mimicking Illumina reads  █████████████░░░░░░░░░░░   57%  1h 18m left  3.4 GiB"
        );
        assert_eq!(line("Mimicking", 0.5, None, None, 25, &PLAIN), "Mimicking  ####----   50%");
        for width in 0..120 {
            for (left, memory) in [(t, Some(1 << 30)), (None, None)] {
                let text = line("Identifying informative positions", 0.99999, left, memory, width, &FANCY);
                assert!(text.chars().count() <= width && !text.contains("100%"), "{width} {text}");
                assert!(width < 3 || text.contains("99%"), "{width} {text}");
            }
        }
    }

    #[test]
    fn no_time_is_promised_too_early() {
        assert_eq!(left(Duration::from_secs(1), 0.5), None);
        assert_eq!(left(Duration::from_secs(60), 0.001), None);
        assert_eq!(left(Duration::from_secs(60), 0.25), Some(Duration::from_secs(180)));
    }

    #[test]
    fn units_suit_the_size() {
        assert_eq!([812.0, 48_500.0, 4_600_000.0, 3_088_000_000.0].map(bases), ["812 bp", "48.5 kb", "4.60 Mb", "3.09 Gb"]);
        assert_eq!([0, 999, 1000, 1234567].map(count), ["0", "999", "1,000", "1,234,567"]);
        assert_eq!(
            [400, 38_000, 250_000, 4_680_000].map(|x| duration(Duration::from_millis(x))),
            ["0.4s", "38s", "4m 10s", "1h 18m"]
        );
    }
}
