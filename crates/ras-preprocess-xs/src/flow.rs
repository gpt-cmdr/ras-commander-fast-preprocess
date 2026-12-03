use anyhow::{Context, Result, ensure};

use crate::Section;

/// Station boundaries of the flow-distribution slices, in left-to-right order.
///
/// The authored number of slices applies to each of the three bank zones.
/// Levees and ineffective-flow limits split a zone before it is subdivided.
/// Each resulting interval receives at least one slice, which can increase the
/// total number of slices. Manning breaks and obstructions do not add stations.
pub fn flow_distribution_stations(section: &Section) -> Result<Vec<f32>> {
    let first = section
        .points
        .first()
        .context("missing cross-section start")?[0];
    let last = section.points.last().context("missing cross-section end")?[0];
    let [left, right] = section.banks;
    ensure!(
        first.is_finite() && last.is_finite() && first <= left && left < right && right <= last,
        "invalid flow-distribution section or bank limits"
    );

    let mut bounds: Vec<_> = section
        .levees
        .iter()
        .flatten()
        .map(|levee| levee.station)
        .chain(
            section
                .ineffective
                .iter()
                .flat_map(|block| [block.left, block.right]),
        )
        .filter(|station| station.is_finite())
        .collect();
    bounds.sort_by(f32::total_cmp);
    bounds.dedup();

    let mut stations = Vec::new();
    for ([start, end], count) in [[first, left], [left, right], [right, last]]
        .into_iter()
        .zip(section.flow_slices)
    {
        if start == end {
            continue;
        }
        ensure!(
            (1..=i16::MAX as i32).contains(&count),
            "invalid authored flow-distribution slice count {count}"
        );
        let length = end - start;
        ensure!(length.is_finite(), "flow-distribution interval is too long");
        let mut from = start;
        for to in bounds
            .iter()
            .copied()
            .filter(|station| start < *station && *station < end)
            .chain(std::iter::once(end))
        {
            let span = to - from;
            let count = ((span / length) * count as f32).round().max(1.0) as i32;
            let step = span / count as f32;
            stations.extend((0..count).map(|index| from + index as f32 * step));
            from = to;
        }
    }
    stations.push(last);
    ensure!(
        stations.windows(2).all(|pair| pair[0] < pair[1]),
        "flow-distribution stations do not advance in binary32"
    );
    Ok(stations)
}
