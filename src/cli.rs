use mod_kit::pileup::subcommand::ModBamPileup;
use std::path::PathBuf;

#[derive(Debug, clap::Parser)]
pub struct Cli {
    /// Input BAM.
    #[arg(
        short,
        long,
        default_value = "/home/koisland/Projects/rs-cdr-finder/tests/data/bam/CHM13_chr8_chr21.bam"
    )]
    pub bam: PathBuf,
    /// BED file to restrict search. Generally, the centromere region.
    #[arg(
        short = 'r',
        long,
        default_value = "/home/koisland/Projects/rs-cdr-finder/tests/data/bed/CHM13_cen_500kbp.bed"
    )]
    pub bed: PathBuf,
    /// Input fasta
    #[arg(short, long)]
    pub fasta: PathBuf,
    /// RepeatMasker BED4 or BED9.
    /// If provided, restricts search to rows where 4th column is 'ALR/Alpha'.
    #[arg(
        short = 'a',
        long,
        default_value = "/home/koisland/Projects/rs-cdr-finder/tests/data/bed/CHM13_asat.bed"
    )]
    pub rm: Option<PathBuf>,
    /// Output pileup.
    /// * https://nanoporetech.github.io/modkit/intro_pileup.html#bedmethyl-column-descriptions
    #[arg(short, long, default_value = "out.bed")]
    pub pileup: PathBuf,
    /// Threads for modkit pileup
    #[arg(short, long, default_value_t = 4)]
    pub threads: usize,
    /// Window size to bin pileup.
    #[arg(short, long, default_value_t = 5_000)]
    pub window_size: u64,
}

/// Use modkit pileup
#[derive(clap::Parser)]
pub enum CliPileup {
    Pileup(ModBamPileup),
}
