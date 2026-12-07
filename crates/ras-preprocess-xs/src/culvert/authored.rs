use std::{collections::HashMap, path::Path};

use anyhow::{Context, Result, ensure};

pub(super) type StructureKey = (String, String, String);
pub(super) type Decks = [Vec<[f32; 2]>; 2];

pub(super) struct AuthoredInputs {
    pub decks: HashMap<StructureKey, Decks>,
    pub weir_exponent: f32,
}

impl AuthoredInputs {
    pub fn read(hdf: &Path, plan: &Path) -> Result<Self> {
        let plan_text =
            std::fs::read_to_string(plan).with_context(|| format!("reading {}", plan.display()))?;
        let geom_ext = plan_text
            .lines()
            .find_map(|line| line.strip_prefix("Geom File="))
            .map(str::trim)
            .context("plan has no Geom File entry")?;
        ensure!(
            geom_ext.len() == 3
                && geom_ext.as_bytes()[0].eq_ignore_ascii_case(&b'g')
                && geom_ext.as_bytes()[1..].iter().all(u8::is_ascii_digit),
            "invalid plan geometry extension {geom_ext:?}"
        );
        let stem = plan
            .file_stem()
            .and_then(|s| s.to_str())
            .context("invalid plan filename")?;
        let plan_ext = plan
            .extension()
            .and_then(|s| s.to_str())
            .context("invalid plan extension")?;
        ensure!(
            plan_ext.len() == 3
                && plan_ext.as_bytes()[0].eq_ignore_ascii_case(&b'p')
                && plan_ext.as_bytes()[1..].iter().all(u8::is_ascii_digit),
            "expected an authored .p## plan"
        );
        let hdf_name = hdf
            .file_name()
            .and_then(|s| s.to_str())
            .context("invalid HDF filename")?;
        ensure!(
            hdf_name.eq_ignore_ascii_case(&format!("{stem}.{geom_ext}.hdf"))
                || hdf_name.eq_ignore_ascii_case(&format!("{stem}.{plan_ext}.hdf")),
            "{} does not match the geometry or plan named by {}",
            hdf.display(),
            plan.display()
        );
        let geometry = plan.with_extension(geom_ext);
        // Older projects can include Windows-encoded names and descriptions.
        let bytes =
            std::fs::read(&geometry).with_context(|| format!("reading {}", geometry.display()))?;
        Ok(Self {
            decks: decks(&String::from_utf8_lossy(&bytes))
                .with_context(|| format!("reading decks from {}", geometry.display()))?,
            weir_exponent: super::runfile::plan_weir_exponent(&plan_text)?,
        })
    }
}

fn decks(text: &str) -> Result<HashMap<StructureKey, Decks>> {
    let mut result = HashMap::new();
    let mut reach = None;
    let mut key = None;
    let mut lines = text.lines();
    while let Some(line) = lines.next() {
        if let Some(value) = line.strip_prefix("River Reach=") {
            reach = value.split_once(',').map(|(r, s)| (r.trim(), s.trim()));
            key = None;
        } else if let Some(value) = line.strip_prefix("Type RM Length L Ch R =") {
            let mut fields = value.split(',').map(str::trim);
            key = match (fields.next(), fields.next(), reach) {
                (Some("2"), Some(station), Some((river, reach))) => {
                    Some((river.to_owned(), reach.to_owned(), station.to_owned()))
                }
                _ => None,
            };
        } else if line.starts_with("Deck Dist Width WeirC")
            && let Some(key) = key.take()
        {
            let header = lines.next().context("missing deck field line")?;
            let mut fields = header.split(',').skip(4);
            let mut side = || {
                let count = fields
                    .next()
                    .context("missing deck point count")?
                    .trim()
                    .parse()?;
                let stations = fixed_values(&mut lines, count)?;
                let elevations = fixed_values(&mut lines, count)?;
                // The low-chord record may contain only blanks on a culvert.
                for _ in 0..count.div_ceil(10) {
                    lines.next().context("missing deck low-chord line")?;
                }
                Ok::<_, anyhow::Error>(
                    stations
                        .into_iter()
                        .zip(elevations)
                        .map(|(x, z)| [x, z])
                        .collect(),
                )
            };
            let deck = [side()?, side()?];
            ensure!(
                result.insert(key, deck).is_none(),
                "duplicate authored deck"
            );
        }
    }
    Ok(result)
}

fn fixed_values(lines: &mut std::str::Lines<'_>, count: usize) -> Result<Vec<f32>> {
    let mut values = Vec::new();
    for first in (0..count).step_by(10) {
        let line = lines.next().context("incomplete authored deck array")?;
        for i in 0..(count - first).min(10) {
            let field = line
                .get(i * 8..i * 8 + 8)
                .context("short authored deck field")?;
            let number: f32 = field
                .trim()
                .parse()
                .context("invalid authored deck field")?;
            ensure!(number.is_finite(), "non-finite authored deck field");
            values.push(number);
        }
    }
    Ok(values)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn keeps_collinear_deck_stations_and_blank_low_chords() {
        let text = concat!(
            "River Reach=River, Reach\n",
            "Type RM Length L Ch R = 2 ,5.4,,,\n",
            "Deck Dist Width WeirC Skew NumUp NumDn\n",
            "30,40,2.6,0,4,2\n",
            "       0     450     450    2000\n",
            "  216.93  216.93  216.93  216.93\n",
            "                                \n",
            "       0    2000\n",
            "  216.93  216.93\n",
            "                \n",
        );
        let parsed = decks(text).unwrap();
        let [us, ds] = &parsed[&("River".into(), "Reach".into(), "5.4".into())];
        assert_eq!(
            us,
            &[
                [0.0, 216.93],
                [450.0, 216.93],
                [450.0, 216.93],
                [2000.0, 216.93]
            ]
        );
        assert_eq!(ds, &[[0.0, 216.93], [2000.0, 216.93]]);
    }
}
