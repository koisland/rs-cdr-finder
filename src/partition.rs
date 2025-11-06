use ordered_float::OrderedFloat;
use rs_moddotplot::{compute_group_seq_self_identity, compute_seq_self_identity};
use rust_lapper::Interval;
use std::path::Path;

use crate::{io::FastaHandle, plot::Label};

pub const IDENT_RANGE: [(f32, f32, &str); 12] = [
    (0.0, 87.0, "#4b3991"),
    (87.0, 89.0, "#2974af"),
    (89.0, 91.0, "#4a9da8"),
    (91.0, 92.0, "#57b894"),
    (92.0, 93.0, "#9dd893"),
    (93.0, 94.0, "#e1f686"),
    (94.0, 95.0, "#ffffb2"),
    (95.0, 96.0, "#fdda79"),
    (96.0, 97.0, "#fb9e4f"),
    (97.0, 98.0, "#ee5634"),
    (98.0, 99.0, "#c9273e"),
    (99.0, 100.0, "#8a0033"),
];

pub fn calculate_self_identity(
    fasta: impl AsRef<Path>,
    itv: Interval<u64, String>,
    window_size: usize,
    min_grp_size: usize,
    min_ident: f32,
) -> eyre::Result<Vec<Interval<u64, OrderedFloat<f32>>>> {
    let ctg = &itv.val;
    let (st, end) = (itv.start, itv.stop);

    let mut reader_fasta = FastaHandle::new(fasta)?;
    let seq = reader_fasta.fetch(&ctg, st as u32, end as u32)?;

    log::info!("Calculating self-identity for {ctg}:{st}-{end} to bin region.");
    let bed_ident = compute_seq_self_identity(
        str::from_utf8(seq.sequence().as_ref())?,
        &itv.val,
        Some(rs_moddotplot::SelfIdentConfig {
            window_size,
            ..Default::default()
        }),
    );
    log::info!("Grouping repetitive intervals in {ctg}:{st}-{end}.");
    let bed_group_ident = compute_group_seq_self_identity(&bed_ident);

    Ok(bed_group_ident
        .into_iter()
        .filter(|r| (r.end - r.start > min_grp_size) && r.avg_perc_id_by_events > min_ident)
        // 0 is unbinned.
        .map(|r| Interval {
            start: r.start as u64 + st,
            stop: r.end as u64 + st,
            val: OrderedFloat(r.avg_perc_id_by_events),
        })
        .collect())
}

pub fn get_self_identical_regions(
    fasta: impl AsRef<Path>,
    itv: Interval<u64, String>,
    window_size: usize,
    min_grp_size: usize,
    min_ident: f32,
) -> eyre::Result<impl Iterator<Item = Interval<u64, Label>>> {
    let self_ident_itvs = calculate_self_identity(
        fasta,
        Interval {
            start: itv.start.try_into()?,
            stop: itv.stop.try_into()?,
            val: itv.val,
        },
        window_size,
        min_grp_size,
        min_ident,
    )?;

    Ok(self_ident_itvs.into_iter().flat_map(|itv| {
        // Binary search to find closest breakpoint.
        let (Ok(idx) | Err(idx)) =
            IDENT_RANGE.binary_search_by(|(_, brk, _)| brk.total_cmp(&itv.val));
        let (brkpt_st, brkpt_end, color) = IDENT_RANGE[idx];
        Some(Interval {
            start: itv.start,
            stop: itv.stop,
            val: Label {
                color: color.to_owned(),
                label: format!("{brkpt_st}-{brkpt_end}"),
            },
        })
    }))
}
