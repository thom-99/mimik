use crate::bam::MAX_PHRED;
use crate::character::{dress, fresh, numbers, FEWEST};
use crate::engine::unwritten;
use crate::illumina::Illumina;
use crate::long::Long;
use crate::net::Data;
use crate::problem::Problem;
use crate::{Effort, Result};
use flate2::{read::GzDecoder, write::GzEncoder, Compression};
use serde::de::{value::MapAccessDeserializer, DeserializeSeed, Deserializer, Error, IgnoredAny, MapAccess, Visitor};
use serde::{Deserialize, Serialize};
use std::fmt;
use std::fs::File;
use std::io::{BufReader, BufWriter, Read, Write};
use std::path::Path;

pub const FORMAT: u32 = 22;
/// Oldest format that is still read. Long-read models of format 20 have no quality courses.
const OLDEST: u32 = 20;
/// Unpacked size that no model comes near. A small file can unpack to more than fits in memory.
const MOST: u64 = 256 << 20;

#[derive(Serialize)]
pub struct Model {
    pub format: u32,
    /// Version of the program that wrote it.
    pub mimik: String,
    #[serde(skip_serializing_if = "About::is_empty")]
    pub about: About,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub made: Option<Made>,
    /// Characters of the training runs, see `character`. Without them a model only writes average runs.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub runs: Vec<Vec<f32>>,
    pub profile: Profile,
}

/// How a model was trained and what its network saw. Simulation does not use it.
#[derive(Serialize, Deserialize, Default, Clone, PartialEq, Debug)]
#[serde(default)]
pub struct Made {
    pub seed: u64,
    pub budget: f64,
    /// Whether quality follows the courses of real reads.
    pub guided: bool,
    /// Cycles or homopolymer runs that the network learned from, and those whose errors are certain.
    pub places: u64,
    pub certain: u64,
    /// Pieces of reads that they lie in, with the length that a tenth, half and nine tenths of them do not exceed.
    pub pieces: u64,
    pub lengths: [u32; 3],
    /// The model that the network started from.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub start: Option<String>,
}

impl Made {
    pub fn of(data: &Data, effort: &Effort) -> Self {
        let mut n: Vec<u32> = data.starts.windows(2).map(|x| x[1] - x[0]).filter(|&n| n > 0).collect();
        n.sort_unstable();
        let at = |share: f64| n.get((share * n.len() as f64) as usize).copied().unwrap_or(0);
        Made {
            seed: effort.seed,
            budget: effort.budget,
            guided: effort.guided,
            start: effort.start.as_ref().map(|p| p.file_stem().unwrap_or_default().to_string_lossy().into_owned()),
            places: n.iter().map(|&x| x as u64).sum(),
            certain: data.ticks.iter().filter(|t| t.known).count() as u64,
            pieces: n.len() as u64,
            lengths: [at(0.1), at(0.5), at(0.9)],
        }
    }
}

/// Where a model comes from, as far as anybody told. Simulation does not use it.
#[derive(Serialize, Deserialize, Default, Clone, PartialEq, Debug)]
#[serde(default)]
pub struct About {
    #[serde(skip_serializing_if = "Option::is_none")]
    pub instrument: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub chemistry: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub basecaller: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub reads_from: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub licence: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub limits: Option<String>,
}

impl About {
    fn is_empty(&self) -> bool {
        *self == About::default()
    }
}

#[derive(Serialize)]
#[serde(tag = "platform", rename_all = "lowercase")]
pub enum Profile {
    Illumina(Illumina),
    Pacbio(Long),
    Nanopore(Long),
}

impl Model {
    pub fn new(about: About, profile: Profile) -> Self {
        Model { format: FORMAT, mimik: env!("CARGO_PKG_VERSION").into(), about, made: None, runs: Vec::new(), profile }
    }

    /// The same model as a sequencing run of its own, another one for each seed.
    pub fn vary(&mut self, seed: u64) -> std::result::Result<(), &'static str> {
        if self.runs.len() < FEWEST {
            return Err("it learned from too few comparable runs to tell how runs differ");
        }
        dress(&mut self.profile, &fresh(&self.runs, seed));
        self.check()
    }

    fn check(&self) -> std::result::Result<(), &'static str> {
        if self.runs.iter().any(|r| r.len() != numbers(&self.profile) || !r.iter().all(|x| x.abs() < 10.0)) {
            return Err("the characters of its runs are invalid");
        }
        match &self.profile {
            Profile::Illumina(p) => p.check(),
            Profile::Pacbio(p) | Profile::Nanopore(p) => p.check(),
        }
    }

    pub fn save(&self, path: &Path) -> Result<()> {
        self.check()
            .map_err(|e| Problem::new("The trained model is not usable").cause(e).advice("Check the reads it learned from."))?;
        let write = || -> std::io::Result<()> {
            let mut out = GzEncoder::new(BufWriter::new(File::create(path)?), Compression::default());
            serde_json::to_writer(&mut out, self)?;
            out.finish()?.flush()
        };
        Ok(write().map_err(unwritten)?)
    }

    pub fn load(path: &Path) -> Result<Self> {
        let bad = |e: &dyn fmt::Display, advice: &str| {
            Problem::new("Cannot use this model").fact("Model", path.display()).cause(e).advice(advice)
        };
        let file = File::open(path).map_err(|e| bad(&e, "Check the path. `mimik models` lists the models at hand."))?;
        Ok(Self::read(BufReader::new(file)).map_err(|e| bad(&e, "Use another .mimik file or train it again."))?)
    }

    fn read(file: impl std::io::BufRead) -> std::result::Result<Self, String> {
        let mut text = Vec::new();
        GzDecoder::new(file)
            .take(MOST + 1)
            .read_to_end(&mut text)
            .map_err(|e| format!("it is damaged or not a .mimik file ({e})"))?;
        if text.len() as u64 > MOST {
            return Err(format!("it unpacks to more than {} MB, which no model does", MOST >> 20));
        }
        let mut foreign = None;
        let mut json = serde_json::Deserializer::from_slice(&text);
        let m = Reader(&mut foreign).deserialize(&mut json).and_then(|m| json.end().map(|_| m));
        if let Some(n) = foreign {
            return Err(format!("format {n} is not supported by this version, which reads formats {OLDEST} to {FORMAT}"));
        }
        let m = m.map_err(|e| format!("its content is not that of a model ({e})"))?;
        m.check()?;
        Ok(m)
    }
}

/// Reads a model in one pass. Another format is reported before its tables are looked at, as they may differ.
struct Reader<'a>(&'a mut Option<serde_json::Value>);

impl<'de> DeserializeSeed<'de> for Reader<'_> {
    type Value = Model;
    fn deserialize<D: Deserializer<'de>>(self, d: D) -> std::result::Result<Model, D::Error> {
        d.deserialize_map(self)
    }
}

impl<'de> Visitor<'de> for Reader<'_> {
    type Value = Model;
    fn expecting(&self, f: &mut fmt::Formatter) -> fmt::Result {
        f.write_str("a model")
    }

    fn visit_map<A: MapAccess<'de>>(self, mut map: A) -> std::result::Result<Model, A::Error> {
        let (mut format, mut mimik, mut about, mut made, mut runs, mut profile) = (None, None, None, None, Vec::new(), None);
        while let Some(key) = map.next_key::<String>()? {
            match &key[..] {
                "format" => {
                    let n: serde_json::Value = map.next_value()?;
                    let known = n.as_u64().and_then(|x| u32::try_from(x).ok()).filter(|x| (OLDEST..=FORMAT).contains(x));
                    if known.is_none() {
                        *self.0 = Some(n);
                        return Err(A::Error::custom("another format"));
                    }
                    format = known;
                }
                "mimik" => mimik = Some(map.next_value()?),
                "about" => about = Some(map.next_value()?),
                "made" => made = map.next_value()?,
                "runs" => runs = map.next_value()?,
                "profile" => profile = Some(map.next_value()?),
                _ => {
                    map.next_value::<IgnoredAny>()?;
                }
            }
        }
        Ok(Model {
            format: format.ok_or_else(|| A::Error::missing_field("format"))?,
            mimik: mimik.ok_or_else(|| A::Error::missing_field("mimik"))?,
            about: about.unwrap_or_default(),
            made,
            runs,
            profile: profile.ok_or_else(|| A::Error::missing_field("profile"))?,
        })
    }
}

impl<'de> Deserialize<'de> for Profile {
    fn deserialize<D: Deserializer<'de>>(d: D) -> std::result::Result<Self, D::Error> {
        struct Tagged;
        impl<'de> Visitor<'de> for Tagged {
            type Value = Profile;
            fn expecting(&self, f: &mut fmt::Formatter) -> fmt::Result {
                f.write_str("a platform and its tables")
            }

            fn visit_map<A: MapAccess<'de>>(self, mut map: A) -> std::result::Result<Profile, A::Error> {
                // Mimik writes the platform first, so the tables that follow go straight to their place.
                let mut key = map.next_key::<String>()?;
                if key.as_deref() == Some("platform") {
                    let name: String = map.next_value()?;
                    return tables(&name, MapAccessDeserializer::new(map));
                }
                // Other programs may have sorted the names.
                let mut all = serde_json::Map::new();
                while let Some(k) = key {
                    all.insert(k, map.next_value()?);
                    key = map.next_key()?;
                }
                let name = all
                    .remove("platform")
                    .and_then(|x| x.as_str().map(String::from))
                    .ok_or_else(|| A::Error::missing_field("platform"))?;
                tables(&name, serde_json::Value::Object(all)).map_err(A::Error::custom)
            }
        }
        d.deserialize_map(Tagged)
    }
}

fn tables<'de, D: Deserializer<'de>>(platform: &str, d: D) -> std::result::Result<Profile, D::Error> {
    match platform {
        "illumina" => Illumina::deserialize(d).map(Profile::Illumina),
        "pacbio" => Long::deserialize(d).map(Profile::Pacbio),
        "nanopore" => Long::deserialize(d).map(Profile::Nanopore),
        _ => Err(D::Error::custom(format!("unknown platform {platform}"))),
    }
}

/// The model that a training starts from, if one was asked for. It has to know the qualities of the reads. `used`
/// counts their bases.
pub fn start(effort: &Effort, platform: &str, used: &[u64; 94]) -> Result<Option<Profile>> {
    let Some(path) = &effort.start else { return Ok(None) };
    let profile = Model::load(path)?.profile;
    let unfit = |cause: &str| Problem::new("Cannot start from this model").fact("Model", path.display()).cause(cause);
    let (name, values) = match &profile {
        Profile::Illumina(m) => ("illumina", &m.alphabet),
        Profile::Pacbio(m) => ("pacbio", &m.alphabet),
        Profile::Nanopore(m) => ("nanopore", &m.alphabet),
    };
    if name != platform {
        return Err(unfit("it is for another platform")
            .fact("Reads", platform)
            .fact("Learned from", name)
            .advice("Start from a model of the same platform, or leave out --start.")
            .into());
    }
    let strange: u64 = (0..94).filter(|&q| !values.contains(&q)).map(|q| used[q as usize]).sum();
    if strange * 100 > used.iter().sum::<u64>() {
        let list = |x: &mut dyn Iterator<Item = u8>| {
            let x: Vec<u8> = x.collect();
            if x.len() > 8 {
                format!("{} values from {} to {}", x.len(), x[0], x[x.len() - 1])
            } else {
                x.iter().map(u8::to_string).collect::<Vec<_>>().join(", ")
            }
        };
        return Err(unfit("its base qualities are not those of the reads")
            .fact("In the reads", list(&mut (0..94).filter(|&q| used[q as usize] > 0)))
            .fact("In the model", list(&mut values.iter().copied()))
            .advice("Start from a model of the same machine and software, or leave out --start.")
            .into());
    }
    Ok(Some(profile))
}

/// How much more often than the network says a quality is written before anything was corrected. One that no read holds
/// hardly ever is.
pub fn untilted(alphabet: &[u8], used: &[u64; 94], rows: usize) -> Vec<f32> {
    (0..rows).flat_map(|_| alphabet.iter().map(|&q| if used[q as usize] > 0 { 1.0 } else { 1e-30 })).collect()
}

/// Whether these are different Phred values in rising order.
pub fn alphabet(values: &[u8]) -> bool {
    values.windows(2).all(|x| x[0] < x[1]) && values.last().is_some_and(|&q| q <= MAX_PHRED)
}

/// The closest entry of an alphabet for every quality.
pub fn nearest(values: &[u8]) -> [usize; 94] {
    std::array::from_fn(|q| (0..values.len()).min_by_key(|&i| values[i].abs_diff(q as u8)).unwrap_or(0))
}

/// Whether every row of a table can be drawn from.
pub fn drawable(table: &[f32], width: usize) -> bool {
    table
        .chunks(width)
        .all(|row| row.iter().all(|&x| x >= 0.0) && (f32::MIN_POSITIVE..f32::INFINITY).contains(&row.iter().sum::<f32>()))
}

pub fn chances(table: &[f32]) -> bool {
    table.iter().all(|x| (0.0..=1.0).contains(x))
}
