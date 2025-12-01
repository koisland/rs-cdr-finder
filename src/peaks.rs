use itertools::{Itertools, MinMaxResult};
use ordered_float::{Float, OrderedFloat};
use rust_lapper::{Interval};

use crate::{
    io::{AvgCpGInfo, ChromBinItvs},
    plot::Label,
};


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
    // Sort and then
    let bin_itvs: Vec<&Interval<u64, AvgCpGInfo>> = itvs[qitv.val]
        .find(qitv.start, qitv.stop)
        .sorted_by(|a, b| a.cmp(b))
        .collect();

    let chrom = qitv.val;
    // let mut regions = vec![];
    // Invert signal
    let methyl: Vec<OrderedFloat<f32>> = bin_itvs.iter().map(|bitv| -bitv.val.avg).collect();

    let mut peaks = find_peaks::PeakFinder::new(&methyl)
        .with_min_prominence(OrderedFloat(0.0))
        .find_peaks();
    peaks.sort_by(|a, b| a.position.start.cmp(&b.position.start));

    for peak in peaks.iter() {
        let midpt = peak.middle_position();
        let bin_itv = bin_itvs[midpt];
        println!("{chrom}\t{}\t{}\t{}", bin_itv.start, bin_itv.stop, peak.prominence.unwrap())
    }
    // for rgn in regions.iter().zip(scores.iter()) {
    //     println!("{rgn:?}")
    // }
    Ok(())
}
