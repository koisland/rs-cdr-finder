use clap::Parser;

use crate::{
    hmm::find_peaks,
    io::{bin_methyl, read_bed, read_methyl, run_pileup},
    plot::plot_cpg,
};

mod cli;
mod hmm;
mod io;
mod plot;

fn main() -> eyre::Result<()> {
    // let args = cli::Cli::parse();
    let args = cli::Cli::parse_from(["", "--fasta", "tests/data/fa/CHM13_chr8_chr21.fa"]);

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

    let peaks = find_peaks(&bed, &chrom_bin_itvs);

    for (chrom, bin_itvs) in chrom_bin_itvs.iter() {
        let max_cov = bin_itvs.iter().max_by_key(|x| x.val.cov).unwrap().val.cov;
        for itv in bed.get(chrom).unwrap().iter() {
            plot_cpg(
                bin_itvs.find(itv.start, itv.stop),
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
