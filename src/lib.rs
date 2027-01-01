pub mod adapter;
pub mod align;
pub mod bam;
pub mod character;
pub mod engine;
pub mod fasta;
pub mod illumina;
pub mod long;
pub mod memory;
pub mod model;
pub mod net;
pub mod operon;
pub mod problem;
pub mod repeat;
pub mod rna;
pub mod rng;
pub mod site;
pub mod slips;
pub mod tiles;
pub mod uneven;

/// How much a training learns from and where its random numbers start. The defaults are those of the released models.
#[derive(Clone, Debug)]
pub struct Effort {
    pub seed: u64,
    /// Times the usual number of places that the network learns from. Memory and time grow with it.
    pub budget: f64,
    /// Long reads only. Quality follows the courses of real reads over short stretches.
    pub guided: bool,
    /// A ready-made model whose network learns on, instead of one that knows nothing.
    pub start: Option<std::path::PathBuf>,
}

impl Default for Effort {
    fn default() -> Self {
        Effort { seed: 1, budget: 1.0, guided: false, start: None }
    }
}

pub type Result<T> = std::result::Result<T, Box<dyn std::error::Error + Send + Sync>>;
/// Told the name of a step and how much of it is done.
pub type Report<'a> = &'a mut dyn FnMut(&'static str, f64);
