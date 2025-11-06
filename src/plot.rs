use std::{collections::HashMap, num::ParseIntError, ops::Range};

use eyre::{Context, bail};
use itertools::Itertools;
use plotters::{
    coord::{Shift, types::RangedCoordf32},
    prelude::*,
};
use rust_lapper::Interval;

use crate::io::AvgCpGInfo;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Label {
    pub color: String,
    pub label: String,
}

fn init_chart<'a>(
    ax: &DrawingArea<BitMapBackend<'a>, Shift>,
    title: Option<&str>,
    xlim: Range<f32>,
    ylim: Range<f32>,
    hide_x: bool,
    hide_y: bool,
) -> eyre::Result<ChartContext<'a, BitMapBackend<'a>, Cartesian2d<RangedCoordf32, RangedCoordf32>>>
{
    let mut binding = ChartBuilder::on(ax);
    let chart_avg = binding
        .set_label_area_size(LabelAreaPosition::Left, 60)
        .set_label_area_size(LabelAreaPosition::Bottom, 60);

    if let Some(title) = title {
        chart_avg.caption(title, ("sans-serif", 40));
    }
    let mut chart_avg = chart_avg.build_cartesian_2d(xlim, ylim)?;

    if hide_x && hide_y {
        ()
    } else if hide_x {
        chart_avg
            .configure_mesh()
            .disable_mesh()
            .disable_x_axis()
            .draw()?;
    } else if hide_y {
        chart_avg
            .configure_mesh()
            .disable_mesh()
            .disable_y_axis()
            .draw()?;
    } else {
        chart_avg.configure_mesh().disable_mesh().draw()?;
    }

    Ok(chart_avg)
}

pub fn plot_cpg<'a>(
    itvs: impl Iterator<Item = &'a Interval<u64, AvgCpGInfo>>,
    annot_itvs: impl Iterator<Item = Interval<u64, Label>>,
    title: &str,
    xlim: Range<f32>,
    max_cov: f32,
    outfile: &str,
) -> eyre::Result<()> {
    let root = BitMapBackend::new(outfile, (1500, 900)).into_drawing_area();
    root.fill(&WHITE)?;

    let axes = root.split_evenly((3, 1));

    // Draw bin average methylation
    let mut chart_annot = init_chart(
        &axes[0],
        Some(title),
        xlim.clone(),
        0.0f32..100.0f32,
        true,
        true,
    )?;
    let mut chart_avg = init_chart(&axes[1], None, xlim.clone(), 0.0f32..100.0f32, false, false)?;
    // Then coverage
    let mut chart_cov = init_chart(
        &axes[2],
        None,
        xlim.clone(),
        0.0..max_cov + 5.0,
        false,
        false,
    )?;

    let mut bars_cov = vec![];
    let mut bars_cov_methyl = vec![];
    let mut bars_avg = vec![];

    // Draw annot intervals
    let mut annot_rects = HashMap::new();
    let mut annot_rect_styles = HashMap::new();
    for itv in annot_itvs {
        // Either hexcode label or RGB.
        let rgb = if itv.val.color.starts_with('#') {
            let hex = itv.val.color.trim_matches('#');
            // https://stackoverflow.com/a/29643643
            // https://github.com/DevYatsu/hex_rgb_converter/blob/3b2cecfee12745c64023c6dc5242baf94fc6f041/src/lib.rs#L165
            [0usize, 2, 4]
                .into_iter()
                .map(|offset| &hex[offset..offset + 2])
                .map(|channel| u8::from_str_radix(channel, 16))
                .collect::<Result<Vec<u8>, ParseIntError>>()
                .with_context(|| format!("Invalid hexcode to RGB conversion for hexcode #{hex}"))
                .map(|rgb| RGBColor(rgb[0], rgb[1], rgb[2]).filled())
                .unwrap()
        } else {
            let Some((r, g, b)) = itv
                .val
                .color
                .splitn(3, ',')
                .into_iter()
                .flat_map(|channel| channel.parse::<u8>())
                .collect_tuple()
            else {
                bail!("Expected 3 RGB channels for {}", itv.val.color)
            };
            RGBColor(r, g, b).filled()
        };
        // Create rectandle with ht of 100.
        annot_rects
            .entry(itv.val.label.clone())
            .and_modify(|rects: &mut Vec<Rectangle<(f32, f32)>>| {
                rects.push(Rectangle::new(
                    [(itv.start as f32, 0.0), (itv.stop as f32, 100.0)],
                    rgb,
                ))
            })
            .or_insert_with(|| {
                vec![Rectangle::new(
                    [(itv.start as f32, 0.0), (itv.stop as f32, 100.0)],
                    rgb,
                )]
            });
        annot_rect_styles.entry(itv.val.label).insert_entry(rgb);
    }

    // Sort in lexographic order.
    for (lbl, rects) in annot_rects.into_iter().sorted_by(|a, b| a.0.cmp(&b.0)) {
        let rgb = annot_rect_styles[&lbl];
        chart_annot
            .draw_series(rects.into_iter())?
            .label(&lbl)
            .legend(move |(x, y)| Rectangle::new([(x - 5, y - 5), (x + 5, y + 5)], rgb));
    }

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

    chart_annot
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
