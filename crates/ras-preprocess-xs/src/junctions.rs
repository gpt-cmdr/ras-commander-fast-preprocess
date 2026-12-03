//! Junction cells and the `XSEC Info` downstream-cell column.
//!
//! Native visits a junction's incoming reaches in the order of the
//! `Up River,Reach=` lines in the plain-text geometry, then its outgoing
//! reaches in `Dn River,Reach=` order. The HDF centerline order can differ,
//! so the text geometry is required.

use anyhow::{Context, Result, ensure};

use crate::cells::cell_row_count;
use crate::hydraulic::PreparedSection;
use crate::{Geometry, Section};

/// Endpoint order of one junction from the plain-text geometry.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct JunctionLayout {
    pub name: String,
    /// Incoming reaches as `[river, reach]`, in `Up River,Reach=` order.
    pub upstream: Vec<[String; 2]>,
    /// Outgoing reaches as `[river, reach]`, in `Dn River,Reach=` order.
    pub downstream: Vec<[String; 2]>,
}

fn river_reach(value: &str) -> Result<[String; 2]> {
    let (river, reach) = value
        .split_once(',')
        .context("junction reach line has no river/reach separator")?;
    Ok([river.trim().to_owned(), reach.trim().to_owned()])
}

/// Junction endpoint orders from a plain-text `.g##` geometry file.
pub fn junction_layouts(text: &str) -> Result<Vec<JunctionLayout>> {
    let mut layouts: Vec<JunctionLayout> = Vec::new();
    for line in text.lines() {
        if let Some(name) = line.strip_prefix("Junct Name=") {
            layouts.push(JunctionLayout {
                name: name.trim().to_owned(),
                ..JunctionLayout::default()
            });
        } else if let Some(value) = line.strip_prefix("Up River,Reach=") {
            layouts
                .last_mut()
                .context("Up River,Reach= outside a junction block")?
                .upstream
                .push(river_reach(value)?);
        } else if let Some(value) = line.strip_prefix("Dn River,Reach=") {
            layouts
                .last_mut()
                .context("Dn River,Reach= outside a junction block")?
                .downstream
                .push(river_reach(value)?);
        }
    }
    Ok(layouts)
}

/// Compute `Junction Cell Value` rows for one junction.
///
/// The endpoints are the last section of each incoming reach and the first
/// section of each outgoing reach. Their lengths come from the centerline
/// `DS XS to Junction` and `Junction to US XS` values.
pub fn junction_cell_rows(geometry: &Geometry, layout: &JunctionLayout) -> Result<Vec<[f32; 3]>> {
    let mut endpoints: Vec<(&Section, f32)> = Vec::new();
    for (names, incoming) in [(&layout.upstream, true), (&layout.downstream, false)] {
        for name in names {
            let reach = geometry
                .reaches
                .iter()
                .find(|r| &r.name == name)
                .with_context(|| format!("junction {} reach {name:?} not found", layout.name))?;
            let mut sections = geometry.sections.iter().filter(|s| &s.reach == name);
            let (section, length) = if incoming {
                (sections.next_back(), reach.downstream_section_to_junction)
            } else {
                (sections.next(), reach.junction_to_upstream_section)
            };
            let section =
                section.with_context(|| format!("reach {name:?} has no cross sections"))?;
            ensure!(
                length.is_finite() && length >= 0.0,
                "junction {} length for {name:?} is invalid",
                layout.name
            );
            ensure!(
                section.unsupported.is_empty(),
                "junction {} endpoint {}: {}",
                layout.name,
                section.id,
                section.unsupported.join(", ")
            );
            endpoints.push((section, length));
        }
    }
    let &(last, _) = endpoints
        .last()
        .context("junction has no endpoint sections")?;
    let increment = last.grid.increment;
    ensure!(
        increment.is_finite() && increment > 0.0,
        "invalid junction increment"
    );
    let mut bottom = f32::INFINITY;
    let mut top = f32::NEG_INFINITY;
    for (section, _) in &endpoints {
        let invert = section.invert();
        // The stored HTAB row count: a lidded section's truncated m (round
        // 6, 1.6; Orleans' five junctions) and a pilot section's extra row.
        let rows = crate::cross_section_grid(section)?.len();
        let tabulated = section.grid_start() + (rows - 1) as f32 * section.grid.increment;
        bottom = bottom.min(invert);
        top = top.max(tabulated);
    }
    let count = cell_row_count(top - bottom, increment)?;
    ensure!(count > 0, "junction cell has no rows");
    let prepared = endpoints
        .iter()
        .map(|(section, length)| Ok((PreparedSection::new(section)?, *length)))
        .collect::<Result<Vec<_>>>()?;

    let mut rows = Vec::with_capacity(count);
    let mut elevation = bottom;
    let mut previous = 0.0;
    rows.push([elevation, 0.0, 0.0]);
    for _ in 1..count {
        let next = elevation + increment;
        ensure!(
            next > elevation,
            "junction increment does not advance at {elevation}"
        );
        elevation = next;
        let mut volume = 0.0;
        for (section, length) in &prepared {
            let row = section.at(elevation);
            // Channel first, then the left and right overbanks.
            volume = ((row[5] * length + volume) + row[4] * length) + row[6] * length;
        }
        rows.push([elevation, volume, (volume - previous) / increment]);
        previous = volume;
    }
    for (prepared, _) in &prepared {
        if let Some(reason) = prepared.unresolved() {
            anyhow::bail!(
                "junction {}: {reason} requires native preprocessing",
                layout.name
            );
        }
    }
    Ok(rows)
}

/// The `XSEC Info` downstream-cell column.
///
/// 7.0.2 writes zero for every section except the last section of the first
/// reach record. When that reach ends at a junction, it stores the negated
/// one-based junction index.
pub fn downstream_cell_values(geometry: &Geometry) -> Vec<i32> {
    // One value per `XSEC Info` row; inline auxiliary rows store 0.
    let mut values = vec![0; geometry.sections.len() + geometry.inline.len()];
    let Some(first) = geometry.reaches.first() else {
        return values;
    };
    let Some(junction) = first
        .downstream_junction
        .as_ref()
        .and_then(|name| geometry.junctions.iter().position(|j| j == name))
    else {
        return values;
    };
    if let Some(index) = geometry
        .sections
        .iter()
        .rposition(|section| section.reach == first.name)
    {
        values[index] = -(junction as i32 + 1);
    }
    values
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_junction_blocks() {
        let text = "Junct Name=Sutter          \nJunct Desc=x\n\
            Up River,Reach=Fall River      ,Upper Reach     \n\
            Up River,Reach=Butte Cr.       ,Butte Cr.       \n\
            Dn River,Reach=Fall River      ,Lower Reach     \n";
        let layouts = junction_layouts(text).unwrap();
        assert_eq!(layouts.len(), 1);
        assert_eq!(layouts[0].name, "Sutter");
        assert_eq!(
            layouts[0].upstream,
            [
                ["Fall River".to_owned(), "Upper Reach".to_owned()],
                ["Butte Cr.".to_owned(), "Butte Cr.".to_owned()]
            ]
        );
        assert_eq!(
            layouts[0].downstream,
            [["Fall River".to_owned(), "Lower Reach".to_owned()]]
        );
    }
}
