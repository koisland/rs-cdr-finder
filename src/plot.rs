use std::ops::Range;

use plotters::prelude::*;
use rust_lapper::Interval;

use crate::io::AvgCpGInfo;

pub fn plot_cpg<'a>(
    itvs: impl Iterator<Item = &'a Interval<u64, AvgCpGInfo>>,
    title: &str,
    xlim: Range<f32>,
    max_cov: f32,
    outfile: &str,
) -> eyre::Result<()> {
    let root = BitMapBackend::new(outfile, (1500, 600)).into_drawing_area();
    root.fill(&WHITE)?;

    let axes = root.split_evenly((2, 1));
    // Draw bin average methylation
    let mut chart_avg = ChartBuilder::on(&axes[0])
        .set_label_area_size(LabelAreaPosition::Left, 60)
        .set_label_area_size(LabelAreaPosition::Bottom, 60)
        .caption(title, ("sans-serif", 40))
        .build_cartesian_2d(xlim.clone(), 0.0f32..100.0f32)?;

    chart_avg
        .configure_mesh()
        .disable_x_mesh()
        .disable_y_mesh()
        .draw()?;

    // Then coverage
    let mut chart_cov = ChartBuilder::on(&axes[1])
        .set_label_area_size(LabelAreaPosition::Left, 60)
        .set_label_area_size(LabelAreaPosition::Bottom, 60)
        .build_cartesian_2d(xlim, 0.0..max_cov + 5.0)?;

    chart_cov
        .configure_mesh()
        .disable_x_mesh()
        .disable_y_mesh()
        .draw()?;

    let mut bars_cov = vec![];
    let mut bars_cov_methyl = vec![];
    let mut bars_avg = vec![];

    // Draw all coverage and average methyl bars
    let cov_style = BLUE.to_rgba().filled();
    let cov_methyl_style = RED.to_rgba().filled();
    for itv in itvs {
        let cov_coords = [(itv.start as f32, 0.0), (itv.stop as f32, *itv.val.cov)];
        let cov_methyl_coords = [
            (itv.start as f32, 0.0),
            (itv.stop as f32, *itv.val.cov * (*itv.val.avg / 100.0)),
        ];
        let avg_coords = [(itv.start as f32, 0.0), (itv.stop as f32, *itv.val.avg)];
        bars_cov.push(Rectangle::new(cov_coords, cov_style));
        bars_cov_methyl.push(Rectangle::new(cov_methyl_coords, cov_methyl_style));
        bars_avg.push(Rectangle::new(avg_coords, BLACK.filled()));
    }
    // Draw and add legend.
    chart_avg.draw_series(bars_avg)?;
    chart_cov
        .draw_series(bars_cov)?
        .label("Total")
        .legend(move |(x, y)| Rectangle::new([(x - 5, y - 5), (x + 5, y + 5)], cov_style));
    chart_cov
        .draw_series(bars_cov_methyl)?
        .label("Methylated")
        .legend(move |(x, y)| Rectangle::new([(x - 5, y - 5), (x + 5, y + 5)], cov_methyl_style));

    chart_cov
        .configure_series_labels()
        .position(SeriesLabelPosition::UpperRight)
        .margin(10)
        .legend_area_size(10)
        .draw()
        .unwrap();
    // To avoid the IO failure being ignored silently, we manually call the present function
    root.present()?;

    Ok(())
}
