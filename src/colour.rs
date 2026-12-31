//! Colours on the terminal: one for each platform, mint for commands, options and names. The text says the same without them.

use clap::builder::styling::{Ansi256Color, AnsiColor, Color, RgbColor, Style};
use std::io::IsTerminal;

pub const BOLD: Style = Style::new().bold();
pub const DIM: Style = Style::new().dimmed();
pub const RED: Style = AnsiColor::Red.on_default().bold();
pub const YELLOW: Style = AnsiColor::Yellow.on_default().bold();

fn var(name: &str) -> String {
    std::env::var(name).unwrap_or_default()
}

/// Whether text for this stream may have colours: only on a terminal, and not where NO_COLOR is set.
pub fn wanted(stream: &impl IsTerminal) -> bool {
    stream.is_terminal() && var("TERM") != "dumb" && var("NO_COLOR").is_empty()
}

/// The exact colour, or the closest one that the terminal knows.
fn closest(exact: RgbColor, of_256: u8, of_16: AnsiColor) -> Style {
    let colour = match (&var("COLORTERM")[..], var("TERM").contains("256")) {
        ("truecolor" | "24bit", _) => Color::Rgb(exact),
        (_, true) => Color::Ansi256(Ansi256Color(of_256)),
        _ => Color::Ansi(of_16),
    };
    Style::new().fg_color(Some(colour))
}

pub fn mint() -> Style {
    closest(RgbColor(0x84, 0xE1, 0xCE), 116, AnsiColor::Cyan)
}

/// The colour of the platform that a text begins with, and the length of its name.
fn platform(text: &str) -> Option<(Style, usize)> {
    let starts = |name: &str| text.get(..name.len()).is_some_and(|x| x.eq_ignore_ascii_case(name));
    let (style, name) = if starts("Illumina") {
        (closest(RgbColor(0xFF, 0xA7, 0x62), 215, AnsiColor::Yellow), "Illumina")
    } else if starts("PacBio") {
        (closest(RgbColor(0xC6, 0xAB, 0xFF), 183, AnsiColor::Magenta), "PacBio")
    } else if starts("Nanopore") {
        (closest(RgbColor(0x68, 0xB8, 0xFF), 75, AnsiColor::Blue), "Nanopore")
    } else {
        return None;
    };
    Some((style, name.len()))
}

/// Text in one style, or as it is.
pub fn paint(on: bool, style: Style, text: &str) -> String {
    if on {
        format!("{style}{text}{style:#}")
    } else {
        text.into()
    }
}

/// Text in the colour of a platform.
pub fn like(on: bool, name: &str, text: &str) -> String {
    platform(name).map_or_else(|| text.into(), |x| paint(on, x.0, text))
}

/// Gives the first platform named in a text its colour.
pub fn tint(on: bool, text: &str) -> String {
    let found = text.char_indices().find_map(|(at, _)| platform(&text[at..]).map(|x| (at, x)));
    let Some((at, (style, size))) = found else { return text.into() };
    format!("{}{}{}", &text[..at], paint(on, style, &text[at..at + size]), &text[at + size..])
}

/// Makes the first line bold and colours the names in the first column of the others, which end before a gap of three spaces.
/// A name beside a platform, such as that of a model, gets the colour of the platform.
pub fn columns(on: bool, text: &str) -> String {
    let line = |(i, line): (usize, &str)| {
        let row = line.trim_start();
        let indent = line.len() - row.len();
        let Some(end) = row.find("   ").filter(|_| indent <= 2 && i > 0) else {
            return if i == 0 { paint(on, BOLD, line) } else { line.into() };
        };
        let ((name, rest), value) = (row.split_at(end), row[end..].trim_start());
        if platform(value).is_none() {
            return format!("{}{}{rest}", &line[..indent], paint(on, mint(), name));
        }
        let name = if name == "Platform" { paint(on, mint(), name) } else { like(on, value, name) };
        format!("{}{name}{}", &line[..indent], tint(on, rest))
    };
    text.split('\n').enumerate().map(line).collect::<Vec<_>>().join("\n")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn colours_never_change_the_text() {
        let text = "MODEL   PLATFORM\nmiseq   Illumina   Paired\n  Platform   PacBio\n  Cause   a   b\n  Choose another.\n                  more";
        assert_eq!(columns(false, text), text);
        assert_eq!(
            (tint(false, "Mimicking nanopore reads"), tint(true, "Training")),
            ("Mimicking nanopore reads".into(), "Training".into())
        );
        let shown = columns(true, text);
        let plain: String =
            shown.split('\x1b').enumerate().map(|(i, x)| if i == 0 { x } else { x.split_once('m').unwrap().1 }).collect();
        assert_eq!(plain, text);
        // The name of a model has the colour of its platform, other names are mint.
        let row = |i: usize| shown.lines().nth(i).unwrap().to_string();
        assert_eq!(row(1), format!("{}   {}   Paired", like(true, "illumina", "miseq"), like(true, "illumina", "Illumina")));
        assert_eq!(row(2), format!("  {}   {}", paint(true, mint(), "Platform"), like(true, "pacbio", "PacBio")));
        assert_eq!((row(3), row(4)), (format!("  {}   a   b", paint(true, mint(), "Cause")), "  Choose another.".into()));
    }
}
