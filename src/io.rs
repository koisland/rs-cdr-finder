use std::{
    collections::HashMap,
    fs::File,
    io::{BufRead, BufReader},
    path::Path,
};

use clap::Parser;
use eyre::bail;
use flate2::read::GzDecoder;
use itertools::Itertools;
use ordered_float::OrderedFloat;
use rust_lapper::{Interval, Lapper};

use crate::cli::CliPileup;

#[derive(Debug, PartialEq, Eq, Clone)]
pub struct AvgCpGInfo {
    pub cov: OrderedFloat<f32>,
    pub avg: OrderedFloat<f32>,
}

type ChromItvs = HashMap<String, Vec<Interval<u64, (OrderedFloat<f32>, u32)>>>;
pub(crate) type ChromBinItvs = HashMap<String, Lapper<u64, AvgCpGInfo>>;

pub fn read_methyl(
    infile: impl AsRef<Path>,
    bed: &HashMap<String, Lapper<u64, ()>>,
) -> eyre::Result<ChromItvs> {
    let is_gzip = infile.as_ref().ends_with("gz");
    let file = File::open(infile)?;
    let reader = if is_gzip {
        Box::new(BufReader::new(GzDecoder::new(file))) as Box<dyn BufRead>
    } else {
        Box::new(BufReader::new(file)) as Box<dyn BufRead>
    };
    let mut chrom_itvs: ChromItvs = HashMap::new();
    let null_bed: Lapper<u64, ()> = Lapper::new(vec![]);

    for line in reader.lines().map_while(Result::ok) {
        // https://nanoporetech.github.io/modkit/intro_pileup.html#bedmethyl-column-descriptions
        let Some((
            chrom,
            start,
            stop,
            motif,
            _score,
            _strand,
            _start,
            _stop,
            _color,
            n_cov,
            perc_mod,
        )) = line.trim().split('\t').get(..11).collect_tuple()
        else {
            bail!("Invalid formatted line: {line}")
        };

        if motif != "m" {
            continue;
        }

        let start = start.parse()?;
        let stop = stop.parse()?;

        let bed_itvs = bed.get(chrom).unwrap_or(&null_bed);
        if bed_itvs.count(start, stop) == 0 {
            continue;
        }

        let perc_mod = if perc_mod != "nan" {
            perc_mod.parse()?
        } else {
            OrderedFloat(0.0)
        };
        let n_cov = n_cov.parse()?;
        let itv = Interval {
            start,
            stop,
            val: (perc_mod, n_cov),
        };

        if let Some(chrom_itvs) = chrom_itvs.get_mut(chrom) {
            chrom_itvs.push(itv)
        } else {
            chrom_itvs.entry(chrom.to_string()).insert_entry(vec![itv]);
        }
    }

    Ok(chrom_itvs)
}

pub fn bin_methyl(chrom_itvs: ChromItvs, window: u64) -> eyre::Result<ChromBinItvs> {
    let mut binned_chrom_itvs: ChromBinItvs = HashMap::default();
    for (chrom, itvs) in chrom_itvs.into_iter() {
        let Some(min_st) = itvs
            .iter()
            .min_by(|a, b| a.start.cmp(&b.start))
            .map(|itv| itv.start)
        else {
            bail!("No intervals for {chrom}")
        };
        let binned_itvs = itvs
            .iter()
            .map(|itv| {
                // Convert to relative coordinates to calculate bin
                let rel_st = itv.start - min_st;
                let rel_end = itv.stop - min_st;
                let bin = rel_st / window;

                Interval {
                    start: rel_st,
                    stop: rel_end,
                    val: (bin, itv.val.0, itv.val.1),
                }
            })
            .chunk_by(|a| a.val.0)
            .into_iter()
            .map(|(bin, bin_itvs)| {
                // Average over bins
                let mut sum_avg_methyl: OrderedFloat<f32> = OrderedFloat(0.0);
                let mut sum_cov: u32 = 0;
                let mut n = 0;
                for itv in bin_itvs {
                    sum_avg_methyl += itv.val.1;
                    sum_cov += itv.val.2;
                    n += 1;
                }
                let n = OrderedFloat::from(n as f32);
                Interval {
                    start: min_st + bin * window,
                    stop: min_st + (bin + 1) * window,
                    val: AvgCpGInfo {
                        cov: OrderedFloat(sum_cov as f32) / n,
                        avg: sum_avg_methyl / n,
                    },
                }
            })
            .collect();

        binned_chrom_itvs
            .entry(chrom.to_owned())
            .insert_entry(Lapper::new(binned_itvs));
    }

    Ok(binned_chrom_itvs)
}

pub fn read_bed(bed: impl AsRef<Path>) -> eyre::Result<HashMap<String, Lapper<u64, ()>>> {
    let bed_reader = BufReader::new(File::open(bed)?);
    let mut itvs: HashMap<String, Lapper<u64, ()>> = HashMap::new();
    for line in bed_reader.lines().map_while(Result::ok) {
        let [chrom, start, stop] = line.trim().split('\t').collect_vec()[0..3] else {
            continue;
        };
        let start = start.parse::<u64>()?;
        let stop = stop.parse::<u64>()?;
        itvs.entry(chrom.to_owned())
            .and_modify(|itree| {
                itree.insert(Interval {
                    start,
                    stop,
                    val: (),
                })
            })
            .or_insert_with(|| {
                Lapper::new(vec![Interval {
                    start,
                    stop,
                    val: (),
                }])
            });
    }
    Ok(itvs)
}

pub fn run_pileup(
    input_bam: &str,
    output_pileup: &str,
    input_bed: &str,
    threads: &str,
    input_fasta: &str,
) {
    let cli_pileup = CliPileup::parse_from([
        "",
        "pileup",
        input_bam,
        output_pileup,
        "--include-bed",
        input_bed,
        "--threads",
        threads,
        "--preset",
        "traditional",
        "--ref",
        input_fasta,
    ]);
    let CliPileup::Pileup(pileup) = cli_pileup;
    pileup.run().unwrap();
}
