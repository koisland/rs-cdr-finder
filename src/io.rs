use std::{
    collections::HashMap,
    fs::File,
    io::{BufRead, BufReader},
    path::Path,
};

use clap::Parser;
use eyre::{Context, bail};
use flate2::read::GzDecoder;
use itertools::Itertools;
use noodles::{
    bgzf::{self, io::IndexedReader},
    fasta,
};
use ordered_float::OrderedFloat;
use rust_lapper::{Interval, Lapper};

use crate::{cli::CliPileup, plot::Label};

#[derive(Debug, PartialEq, Eq, Clone)]
pub struct AvgCpGInfo {
    pub cov: OrderedFloat<f32>,
    pub avg: OrderedFloat<f32>,
}

type ChromItvs = HashMap<String, Vec<Interval<u64, (OrderedFloat<f32>, u32)>>>;
pub(crate) type ChromBinItvs = HashMap<String, Lapper<u64, AvgCpGInfo>>;

pub fn read_methyl(
    infile: impl AsRef<Path>,
    bed: &HashMap<String, Lapper<u64, Option<Label>>>,
) -> eyre::Result<ChromItvs> {
    let is_gzip = infile.as_ref().ends_with("gz");
    let file = File::open(infile)?;
    let reader = if is_gzip {
        Box::new(BufReader::new(GzDecoder::new(file))) as Box<dyn BufRead>
    } else {
        Box::new(BufReader::new(file)) as Box<dyn BufRead>
    };
    let mut chrom_itvs: ChromItvs = HashMap::new();
    let null_bed: Lapper<u64, Option<Label>> = Lapper::new(vec![]);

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

pub fn read_bed(
    bed: impl AsRef<Path>,
) -> eyre::Result<HashMap<String, Lapper<u64, Option<Label>>>> {
    let bed_reader = BufReader::new(File::open(bed)?);
    let mut itvs: HashMap<String, Lapper<u64, Option<Label>>> = HashMap::new();
    for line in bed_reader.lines().map_while(Result::ok) {
        let elems = line.trim().split('\t').collect_vec();
        let (chrom, start, stop, name, item_rgb) = match elems.len() {
            3 => (elems[0], elems[1], elems[2], None, None),
            4..9 => (elems[0], elems[1], elems[2], Some(elems[3]), None),
            9.. => (elems[0], elems[1], elems[2], Some(elems[3]), Some(elems[8])),
            _ => bail!("Invalid BED format for {line}"),
        };
        let start = start.parse::<u64>()?;
        let stop = stop.parse::<u64>()?;
        let label = if let (Some(name), Some(item_rgb)) = (name, item_rgb) {
            Some(Label {
                color: item_rgb.to_owned(),
                label: name.to_owned(),
            })
        } else {
            None
        };
        itvs.entry(chrom.to_owned())
            .and_modify(|itree| {
                itree.insert(Interval {
                    start,
                    stop,
                    val: label.clone(),
                })
            })
            .or_insert_with(|| {
                Lapper::new(vec![Interval {
                    start,
                    stop,
                    val: label,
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

pub enum FastaReader {
    Bgzip(fasta::io::Reader<IndexedReader<File>>),
    Standard(fasta::io::Reader<BufReader<File>>),
}

pub struct FastaHandle {
    pub reader: FastaReader,
    pub fai: fasta::fai::Index,
}

impl FastaHandle {
    pub fn new(infile: impl AsRef<Path>) -> eyre::Result<Self> {
        let (fai, gzi) = Self::get_faidx(&infile)?;
        let fh = Self::read_fa(&infile, gzi.as_ref())?;
        Ok(Self { reader: fh, fai })
    }

    fn get_faidx(
        fa: &impl AsRef<Path>,
    ) -> eyre::Result<(fasta::fai::Index, Option<bgzf::gzi::Index>)> {
        // https://www.ginkgobioworks.com/2023/03/17/even-more-rapid-retrieval-from-very-large-files-with-rust/
        let fa_path = fa.as_ref().canonicalize()?;
        let is_bgzipped = fa_path.extension().and_then(|e| e.to_str()) == Some("gz");
        let mut fai_fname = fa_path.clone();
        fai_fname.as_mut_os_string().push(".fai");

        let fai = fasta::fai::fs::read(fai_fname);
        if is_bgzipped {
            let index_reader = bgzf::io::indexed_reader::Builder::default()
                .build_from_path(fa)
                .with_context(|| format!("Failed to read gzi for {fa_path:?}"))?;
            let gzi = index_reader.index().clone();

            if let Ok(fai) = fai {
                log::debug!("Existing fai index found for {fa_path:?}");
                return Ok((fai, Some(gzi)));
            }
            log::debug!("No existing faidx for {fa_path:?}. Generating...");
            let mut records = Vec::new();
            let mut indexer = fasta::io::Indexer::new(index_reader);
            while let Some(record) = indexer.index_record()? {
                records.push(record);
            }

            Ok((fasta::fai::Index::from(records), Some(gzi)))
        } else {
            if let Ok(fai) = fai {
                return Ok((fai, None));
            }
            log::debug!("No existing faidx for {fa_path:?}. Generating...");
            Ok((fasta::fs::index(fa)?, None))
        }
    }

    pub fn fetch(&mut self, ctg_name: &str, start: u32, stop: u32) -> eyre::Result<fasta::Record> {
        let start_pos = noodles::core::Position::new(start.clamp(1, u32::MAX) as usize).unwrap();
        let stop_pos = noodles::core::Position::new(stop.clamp(1, u32::MAX) as usize).unwrap();
        let region = noodles::core::Region::new(ctg_name, start_pos..=stop_pos);
        match &mut self.reader {
            FastaReader::Bgzip(reader) => Ok(reader.query(&self.fai, &region)?),
            FastaReader::Standard(reader) => Ok(reader.query(&self.fai, &region)?),
        }
    }

    fn read_fa(
        fa: &impl AsRef<Path>,
        fa_gzi: Option<&bgzf::gzi::Index>,
    ) -> eyre::Result<FastaReader> {
        let fa_file = std::fs::File::open(fa);
        if let Some(fa_gzi) = fa_gzi {
            Ok(FastaReader::Bgzip(
                fa_file
                    .map(|file| IndexedReader::new(file, fa_gzi.clone()))
                    .map(fasta::io::Reader::new)?,
            ))
        } else {
            Ok(FastaReader::Standard(
                fa_file
                    .map(std::io::BufReader::new)
                    .map(fasta::io::Reader::new)?,
            ))
        }
    }
}
