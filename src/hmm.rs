use std::collections::HashMap;

use itertools::Itertools;
use ordered_float::{Float, OrderedFloat};
use rust_lapper::{Interval, Lapper};

use crate::io::{AvgCpGInfo, ChromBinItvs};

// https://stats.stackexchange.com/questions/566191/are-hidden-markov-models-the-right-tool-for-signal-segmentation-task
// https://www.cs.ubc.ca/%7Emurphyk/Bayes/rabiner.pdf
// https://medium.com/biased-algorithms/baum-welch-algorithm-cb87e11417b4
// https://adeveloperdiary.com/data-science/machine-learning/derivation-and-implementation-of-baum-welch-algorithm-for-hidden-markov-model/
// https://github.com/paulkernfeld/hmmm/tree/master
pub enum State {
    Dip,
    Bg,
}

pub fn find_peaks(bed: &HashMap<String, Lapper<u64, ()>>, itvs: &ChromBinItvs) -> eyre::Result<()> {
    let window = 3;
    for (chrom, qitvs) in bed.iter() {
        for qitv in qitvs {
            // Sort and then
            let bin_itvs = &itvs[chrom]
                .find(qitv.start, qitv.stop)
                .sorted_by(|a, b| a.cmp(b))
                .collect_vec();
            // hmmm::HMM::train(ys, 2, k, rng)
        }
    }
    for (chrom, bin_itvs) in itvs.iter() {}
    Ok(())
}
