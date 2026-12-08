use anyhow::{Context, Result, ensure};

use super::{Units, coords, field, number, required, section};

#[derive(Debug)]
pub struct StorageArea {
    pub name: String,
    pub ring: Vec<[f64; 2]>,
    pub volume_elevation: Vec<[f32; 2]>,
}

impl StorageArea {
    /// Read the authored single-ring, US-customary elevation/volume scaffold.
    pub fn parse(text: &str, units: Units) -> Result<Self> {
        ensure!(
            units == Units::UsCustomary,
            "SI storage areas are unqualified"
        );
        let lines = text.lines().collect::<Vec<_>>();
        let mut storage = lines.iter().enumerate().filter_map(|(i, line)| {
            let label = line.strip_prefix("Storage Area=")?;
            let block = section(&lines, i);
            (field(&block, "Storage Area Is2D=") == Some("0")).then_some((label, block))
        });
        let (label, block) = storage.next().context("missing authored storage area")?;
        ensure!(
            storage.next().is_none(),
            "multiple storage areas are unqualified"
        );
        let name = label.split(',').next().unwrap_or_default().trim();
        ensure!(
            !name.is_empty() && name.is_ascii() && name.len() <= 16 && !name.contains('/'),
            "invalid storage-area name"
        );
        ensure!(
            required(&block, "Storage Area Type=")? == "1"
                && field(&block, "Storage Area Area=") == Some("")
                && field(&block, "Storage Area Min Elev=") == Some(""),
            "only authored elevation/volume storage areas are qualified"
        );
        let ring = coords(&block, "Storage Area Surface Line=", 4)?;
        ensure!(
            ring.first() == ring.last() && !ring[1..ring.len() - 1].contains(&ring[0]),
            "storage-area polygon must contain one closed ring"
        );
        let volume_elevation = curve(&block)?;
        Ok(Self {
            name: name.to_owned(),
            ring,
            volume_elevation,
        })
    }
}

fn curve(lines: &[&str]) -> Result<Vec<[f32; 2]>> {
    const RECORD: &str = "Storage Area Vol Elev=";
    let (index, count) = lines
        .iter()
        .enumerate()
        .find_map(|(i, line)| line.strip_prefix(RECORD).map(|value| (i, value.trim())))
        .context("missing storage-area elevation/volume curve")?;
    let count: usize = count.parse().context("invalid elevation/volume count")?;
    ensure!(
        count >= 2 && count <= lines.len().saturating_mul(5),
        "unsupported elevation/volume count"
    );

    let mut pairs = Vec::<[f32; 2]>::with_capacity(count);
    for line in &lines[index + 1..] {
        if line.contains('=') {
            break;
        }
        if line.trim().is_empty() {
            continue;
        }
        ensure!(line.is_ascii(), "non-ASCII elevation/volume record");
        let values = line
            .as_bytes()
            .chunks(8)
            .map(|value| std::str::from_utf8(value).unwrap_or_default().trim())
            .filter(|value| !value.is_empty())
            .map(number)
            .collect::<Result<Vec<_>>>()?;
        let (rows, remainder) = values.as_chunks::<2>();
        ensure!(remainder.is_empty(), "incomplete elevation/volume record");
        pairs.extend(rows.iter().map(|&[elev, vol]| [vol, elev]));
        ensure!(pairs.len() <= count, "too many elevation/volume records");
        if pairs.len() == count {
            break;
        }
    }
    ensure!(
        pairs.len() == count
            && pairs[0][0] >= 0.0
            && pairs
                .windows(2)
                .all(|pair| pair[0][0] <= pair[1][0] && pair[0][1] < pair[1][1]),
        "invalid elevation/volume curve"
    );
    Ok(pairs)
}
