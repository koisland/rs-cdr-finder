use std::collections::HashMap;

use itertools::Itertools;
use ordered_float::{Float, OrderedFloat};
use rust_lapper::{Interval, Lapper};

use crate::io::{AvgCpGInfo, ChromBinItvs};

// https://www.youtube.com/watch?v=qOcHydNqwX0
// Observable
pub enum Emission {
    Baseline,
    Up,
    Down,
}

// https://stats.stackexchange.com/questions/566191/are-hidden-markov-models-the-right-tool-for-signal-segmentation-task
// https://www.cs.ubc.ca/%7Emurphyk/Bayes/rabiner.pdf
pub enum State {
    Dip,
    Bg,
}
// Hidden
// 1. Dip
// 2. Peak

fn vtb_traceback() {}

fn vtb_build() {
    // Transition Pr
    // * Probability of switching from states
    // * Determined by calculating summary stats over region.

    /*
    Focusing on individual kinetochore sites, we find that they are typically 239.6 kbp long on average,
    with the smallest single site being 90 kbp long and the largest 630 kbp


    // https://bmcbioinformatics.biomedcentral.com/articles/10.1186/1471-2105-11-369#Sec9
    (1 - P) ^ L/b
    */

    // Emission Pr
    // * Probability of observation being generated from a state
}

fn convert_to_emission(bins: &[Interval<u64, AvgCpGInfo>]) {}

pub fn find_peaks(bed: &HashMap<String, Lapper<u64, ()>>, itvs: &ChromBinItvs) -> eyre::Result<()> {
    let window = 3;
    for (chrom, qitvs) in bed.iter() {
        for qitv in qitvs {
            // Sort and then
            let bin_itvs = &itvs[chrom]
                .find(qitv.start, qitv.stop)
                .sorted_by(|a, b| a.cmp(b))
                .collect_vec();
            let mut diffs: Vec<OrderedFloat<f32>> = bin_itvs
                .windows(window)
                .map(|win| (win[win.len() - 1].val.avg - win[0].val.avg))
                .collect();
            // Add remainder from window.
            diffs.extend(
                diffs
                    .iter()
                    .next_back()
                    .cloned()
                    .map(|d| [d].repeat(window - 1))
                    .unwrap_or_default(),
            );

            let mean_diff =
                diffs.iter().map(|d| d.abs()).sum::<OrderedFloat<f32>>() / diffs.len() as f32;
            let emissions: Vec<Emission> = diffs
                .iter()
                .map(|diff| {
                    if diff.is_sign_negative() && *diff.abs() > *(mean_diff + mean_diff.sqrt()) {
                        Emission::Down
                    } else if diff.is_sign_positive()
                        && *diff.abs() > *(mean_diff + mean_diff.sqrt())
                    {
                        Emission::Up
                    } else {
                        Emission::Baseline
                    }
                })
                .collect();

            let start_prob = todo!();
        }
    }
    for (chrom, bin_itvs) in itvs.iter() {}
    Ok(())
}
