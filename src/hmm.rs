use itertools::{Itertools, MinMaxResult};
use ndarray::Array1;
use ordered_float::{Float, OrderedFloat};
use rand::SeedableRng;
use rust_lapper::{Interval};
use strum::EnumCount;

use crate::{
    io::{AvgCpGInfo, ChromBinItvs},
    plot::Label,
};

// https://stats.stackexchange.com/questions/566191/are-hidden-markov-models-the-right-tool-for-signal-segmentation-task
// https://www.cs.ubc.ca/%7Emurphyk/Bayes/rabiner.pdf
// https://medium.com/biased-algorithms/baum-welch-algorithm-cb87e11417b4
// https://adeveloperdiary.com/data-science/machine-learning/derivation-and-implementation-of-baum-welch-algorithm-for-hidden-markov-model/
// https://github.com/paulkernfeld/hmmm/tree/master
#[derive(Debug, Clone, Copy, EnumCount)]
pub enum State {
    Dip,
    Plateau,
    Transition,
}

fn mean(data: &[OrderedFloat<f32>]) -> Option<OrderedFloat<f32>> {
    let sum = data.iter().sum::<OrderedFloat<f32>>();
    let count = data.len();

    match count {
        positive if positive > 0 => Some(sum / count as f32),
        _ => None,
    }
}

fn std_deviation(data: &[OrderedFloat<f32>]) -> Option<(OrderedFloat<f32>, OrderedFloat<f32>)> {
    match (mean(data), data.len()) {
        (Some(data_mean), count) if count > 0 => {
            let variance = data
                .iter()
                .map(|value| {
                    let diff = data_mean - *value;

                    diff * diff
                })
                .sum::<OrderedFloat<f32>>()
                / count as f32;

            Some((data_mean, variance.sqrt()))
        }
        _ => None,
    }
}

pub fn find_peaks(qitv: Interval<u64, &str>, itvs: &ChromBinItvs, seed: u64) -> eyre::Result<()> {
    let mut rng = rand::rngs::StdRng::seed_from_u64(seed);
    // Sort and then
    let bin_itvs: Vec<&Interval<u64, AvgCpGInfo>> = itvs[qitv.val]
        .find(qitv.start, qitv.stop)
        .sorted_by(|a, b| a.cmp(b))
        .collect();

    let chrom = qitv.val;
    // Convert each average methylation to the nearest whole number to get observated vars.
    // We don't need the precision here.
    let obs: Array1<usize> = bin_itvs
        .iter()
        .map(|itv| (*itv.val.avg * 10.0) as usize)
        .collect();

    const WT_STDEV_M: f32 = 0.3;
    const WT_D_M: f32 = 0.7;

    // Train the HMM assuming three possible state (N).
    // Possible values from 0-100 (K)
    let hmm = hmmm::HMM::train(&obs, State::COUNT, 1000, &mut rng);
    let states = hmm.most_likely_sequence(&obs);

    let mut regions = vec![];
    let (mut min_d_m, mut max_d_m) = (OrderedFloat(f32::MAX), OrderedFloat(f32::MIN));
    let (mut min_stdev_m, mut max_stdev_m) = (OrderedFloat(f32::MAX), OrderedFloat(f32::MIN));

    // Iterate through states grouping identical runs
    // For each state run, we collect metrics about changes in methylation and methylation stdev
    // This will be used to calculate a standard score.
    for (_group, itvs) in &states
        .iter()
        .zip(bin_itvs.iter())
        .map(|(a, b)| (b.start, b.stop, b.val.avg, a))
        .chunk_by(|a| a.3)
    {
        let itvs = itvs.into_iter().collect_vec();
        let (st, end) = match itvs.iter().minmax_by(|a, b| a.0.cmp(&b.0)) {
            MinMaxResult::NoElements => { continue;},
            MinMaxResult::OneElement(val) => (val.0, val.1),
            MinMaxResult::MinMax(min, max) => (min.0, max.1),
        };
        let m: Vec<OrderedFloat<f32>> = itvs.iter().map(|i| -i.2).collect();
        let (_, stdev_m) = std_deviation(&m).unwrap_or_default();

        let d_m: Vec<OrderedFloat<f32>> = m
            .windows(2)
            .into_iter()
            .map(|window| window[1] - window[0])
            .collect();
        let avg_d_m =  mean(&d_m).map(|v| v.abs()).unwrap_or(itvs[0].2);
        min_d_m = std::cmp::min(min_d_m, avg_d_m);
        max_d_m = std::cmp::max(max_d_m, avg_d_m);
        min_stdev_m = std::cmp::min(min_stdev_m, stdev_m);
        max_stdev_m = std::cmp::max(max_stdev_m, stdev_m);
        println!("{chrom}\t{}\t{}\t{}", st, end, _group);
        regions.push(Interval {
            start: st,
            stop: end,
            val: (avg_d_m, stdev_m),
        });
    }

    // No change in min and max so early returned in all groups
    if min_d_m == OrderedFloat(f32::MAX) {
        return Ok(());
    }

    // Standardize values
    let diff_minmax_d_m = max_d_m - min_d_m;
    let diff_minmax_stdev_m = max_stdev_m - min_stdev_m;
    let scores: Vec<OrderedFloat<f32>> = regions
        .iter()
        .map(|region| {
            let (avg_d_m, stdev_m) = region.val;
            // https://www.statology.org/r-scale-between-0-and-1/
            // * Scaled value = (value – min value) / (max value – min value)
            // Higher stdev is favored.
            let adj_avg_d_m = (stdev_m - min_stdev_m) / diff_minmax_stdev_m;
            // Lower average change in methylation is favored.
            let adj_stdev_m = OrderedFloat(1.0) - (avg_d_m - min_d_m) / diff_minmax_d_m;
            // Then give weight to values.
            adj_avg_d_m * WT_D_M + adj_stdev_m * WT_STDEV_M
        })
        .collect();

    let peaks = find_peaks::PeakFinder::new(&scores).with_min_prominence(OrderedFloat(0.1)).find_peaks();

    for rgn in regions.iter().zip(scores.iter()) {
        eprintln!("{rgn:?}")
    }
    eprintln!("{peaks:?}");
    Ok(())
}
