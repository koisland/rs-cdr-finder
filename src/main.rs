use clap::Parser;
use rust_lapper::Interval;

use crate::{
    peaks::find_peaks,
    io::{bin_methyl, read_bed, read_methyl, run_pileup},
    partition::get_self_identical_regions,
    plot::{Label, plot_cpg},
};

mod cli;
mod peaks;
mod io;
mod partition;
mod plot;

fn main() -> eyre::Result<()> {
    let args = cli::Cli::parse();

    // let args = cli::Cli::parse_from([
    //     "",
    //     "--fasta",
    //     "tests/data/fa/CHM13_chr8_chr21.fa",
    //     "--bed",
    //     "tests/data/bed/CHM13_cen_500kbp.bed",
    //     "--bam",
    //     "tests/data/bam/CHM13_chr8_chr21.bam",
    // ]);

    // Generate 5mC pileup with modkit.
    if !args.pileup.exists() {
        run_pileup(
            args.bam.as_os_str().to_str().unwrap(),
            args.pileup.as_os_str().to_str().unwrap(),
            args.bed.as_os_str().to_str().unwrap(),
            &format!("{}", args.threads),
            args.fasta.as_os_str().to_str().unwrap(),
        );
    }

    let bed = read_bed(args.bed)?;
    let chrom_itvs = read_methyl(args.pileup, &bed)?;
    let chrom_bin_itvs = bin_methyl(chrom_itvs, args.window_size)?;
    let rm_itvs = args.rm.map(|rm| read_bed(rm)).transpose()?;

    for (chrom, bin_itvs) in chrom_bin_itvs.iter() {
        let max_cov = bin_itvs.iter().max_by_key(|x| x.val.cov).unwrap().val.cov;
        let rm_chrom_itvs = rm_itvs.as_ref().and_then(|itvs| itvs.get(chrom));

        for itv in bed.get(chrom).unwrap().iter() {
            let annot_itvs: Vec<Interval<u64, Label>> = if let Some(rm_chrom_itvs) = rm_chrom_itvs {
                rm_chrom_itvs
                    .find(itv.start, itv.stop)
                    .map(|itv| Interval {
                        start: itv.start,
                        stop: itv.stop,
                        val: itv.val.clone().expect("RM interval with no label."),
                    })
                    .collect()
            } else {
                get_self_identical_regions(
                    &args.fasta,
                    Interval {
                        start: itv.start.try_into()?,
                        stop: itv.stop.try_into()?,
                        val: chrom.to_owned(),
                    },
                    args.window_size.try_into()?,
                    0,
                    95.0,
                )?
                .collect()
            };
            // Find peaks within self-identical intervals.
            for itv in annot_itvs.iter() {
                let peaks = find_peaks(
                    Interval {
                        start: itv.start,
                        stop: itv.stop,
                        val: chrom.as_str(),
                    },
                    &chrom_bin_itvs,
                    4364564646453322432,
                );
            }

            plot_cpg(
                bin_itvs.find(itv.start, itv.stop),
                annot_itvs.into_iter(),
                chrom,
                itv.start as f32..itv.stop as f32,
                *max_cov,
                &format!("{chrom}_{}_{}.png", itv.start, itv.stop),
            )
            .unwrap();
        }
    }
    Ok(())
}

#[cfg(test)]
mod test {
    #[test]
    fn test_read_methyl() {}
}
