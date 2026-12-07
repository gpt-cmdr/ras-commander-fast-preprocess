//! Authored broad-crested lateral weirs joining a river and a 2D area.

use std::io;

use ras_commander_fast_preprocess_hdf::authored_geometry::river::River;

use crate::connection_hdf::{
    Value::{Flag as B, Float as F, Int as I, Text as S},
    records,
};
use crate::h5write::{File, H5Type};
use crate::scaffold::{compound, dataset, invalid, lines, text_field};

const STRUCTURES: &str = "Geometry/Structures";
const NAN: f32 = f32::from_bits(0xffc0_0000);
const F32: H5Type = H5Type::Float { size: 4 };
const I32: H5Type = H5Type::Int {
    size: 4,
    signed: true,
};

/// Serialize lateral structure inputs for reuse by the mixed solver kernels.
pub fn append(file: &mut File, river: &River) -> io::Result<()> {
    if river.laterals.is_empty() {
        return Ok(());
    }
    let names: Vec<_> = river
        .laterals
        .iter()
        .map(|l| format!("{}, {} ({})", river.names[0], river.names[1], l.station))
        .collect();
    let attributes: Vec<_> = river
        .laterals
        .iter()
        .zip(&names)
        .map(|(entry, name)| {
            [
                ("Type", S("Lateral", 16)),
                ("Mode", S("Weir/Gate/Culverts", 18)),
                ("River", S(&river.names[0], 16)),
                ("Reach", S(&river.names[1], 16)),
                ("RS", S(&entry.station, 8)),
                ("Connection", S("", 16)),
                ("Groupname", S(name, 45)),
                ("US Type", S("XS", 16)),
                ("US River", S(&river.names[0], 16)),
                ("US Reach", S(&river.names[1], 16)),
                ("US RS", S(&entry.upstream, 8)),
                ("US SA/2D", S("", 16)),
                ("DS Type", S("2D", 16)),
                ("DS River", S("", 16)),
                ("DS Reach", S("", 16)),
                ("DS RS", S("", 8)),
                ("DS SA/2D", S(&entry.area, 16)),
                ("Node Name", S("", 16)),
                ("Description", S("", 512)),
                ("Last Edited", S(&entry.edited, 18)),
                ("Upstream Distance", F(NAN)),
                ("Weir Width", F(entry.width)),
                ("Weir Max Submergence", F(0.98)),
                ("Weir Min Elevation", F(NAN)),
                ("Weir Coef", F(entry.coefficient)),
                ("Weir Shape", S("Broad Crested", 16)),
                ("Weir Design EG Head", F(NAN)),
                ("Weir Design Spillway HT", F(NAN)),
                ("Weir US Slope", F(0.0)),
                ("Weir DS Slope", F(0.0)),
                (
                    "Linear Routing Positive Coef",
                    F(entry.linear_coefficients[0]),
                ),
                (
                    "Linear Routing Negative Coef",
                    F(entry.linear_coefficients[1]),
                ),
                (
                    "Linear Routing Elevation",
                    F(entry.linear_elevation.unwrap_or(NAN)),
                ),
                ("LW HW Position", I(entry.upstream_position)),
                ("LW TW Position", I(entry.downstream_position)),
                ("LW HW Distance", F(entry.upstream_distance)),
                (
                    "LW TW Distance",
                    F(entry.downstream_distance.unwrap_or(NAN)),
                ),
                ("LW Span Multiple", B(false)),
                ("Use 2D for Overflow", B(false)),
                ("Use Velocity into 2D", B(false)),
                ("Hagers Weir Coef", F(NAN)),
                ("Hagers Height", F(NAN)),
                ("Hagers Slope", F(NAN)),
                ("Hagers Angle", F(NAN)),
                ("Hagers Radius", F(NAN)),
                ("Use WS for Weir Reference", B(entry.water_surface)),
                ("Pilot Flow", F(NAN)),
                ("Culvert Groups", I(0)),
                ("Culverts Flap Gates", I(0)),
                ("Gate Groups", I(0)),
                ("HTAB FF Points", I(0)),
                ("HTAB RC Count", I(0)),
                ("HTAB RC Points", I(0)),
                ("HTAB HW Max", F(0.0)),
                ("HTAB TW Max", F(0.0)),
                ("HTAB Max Flow", F(0.0)),
                ("Cell Spacing Near", F(NAN)),
                ("Cell Spacing Far", F(NAN)),
                ("Near Repeats", I(0)),
                ("Protection Radius", B(false)),
                ("Use Friction in Momentum", B(false)),
                ("Use Weight in Momentum", B(false)),
                ("Use Critical US", B(false)),
                ("Use EG for Pressure Criteria", B(false)),
                ("Ice Option", I(0)),
                ("Weir Skew", F(0.0)),
                ("Pier Skew", F(0.0)),
                ("BR Contraction", F(0.0)),
                ("BR Expansion", F(0.0)),
                ("BR Opening K", F(0.0)),
                ("BR Opening Elev", F(0.0)),
                ("BR Overtopping K", F(0.0)),
                ("BR Overtopping Elev", F(0.0)),
                ("BR Struct Mann", F(0.0)),
                ("BR US Left Bank", F(0.0)),
                ("BR US Right Bank", F(0.0)),
                ("BR DS Left Bank", F(0.0)),
                ("BR DS Right Bank", F(0.0)),
                ("XS US Left Bank", F(NAN)),
                ("XS US Right Bank", F(NAN)),
                ("XS DS Left Bank", F(NAN)),
                ("XS DS Right Bank", F(NAN)),
                ("US Ineff Left Sta", F(NAN)),
                ("US Ineff Left Elev", F(NAN)),
                ("US Ineff Right Sta", F(NAN)),
                ("US Ineff Right Elev", F(NAN)),
                ("DS Ineff Left Sta", F(NAN)),
                ("DS Ineff Left Elev", F(NAN)),
                ("DS Ineff Right Sta", F(NAN)),
                ("DS Ineff Right Elev", F(NAN)),
                ("Use Override HW Connectivity", B(entry.overrides[0])),
                ("Use Override TW Connectivity", B(entry.overrides[1])),
                ("Use RC Family", B(false)),
                ("Use Override HTabIBCurves", B(false)),
                ("SNN ID", I(entry.default_node)),
                ("Default Centerline", B(false)),
            ]
        })
        .collect();
    file.datasets.push(records(
        &format!("{STRUCTURES}/Attributes"),
        &attributes
            .iter()
            .map(|row| row.as_slice())
            .collect::<Vec<_>>(),
    )?);
    lines(
        file,
        STRUCTURES,
        "Centerline",
        river.laterals.iter().map(|l| l.centerline.as_slice()),
    )?;

    let profile_columns = [
        "Centerline Profile",
        "US XS Profile",
        "US BR Profile",
        "US BR Weir Profile",
        "US BR Lid Profile",
        "DS XS Profile",
        "DS BR Profile",
        "DS BR Weir Profile",
        "DS BR Lid Profile",
    ];
    let other_columns = ["US XS Mann", "US BR Mann", "DS XS Mann", "DS BR Mann", "RC"];
    let names: Vec<_> = profile_columns
        .into_iter()
        .chain(other_columns)
        .flat_map(|base| [format!("{base} (Index)"), format!("{base} (Count)")])
        .collect();
    let fields: Vec<_> = names.iter().map(|name| (name.as_str(), 4, I32)).collect();
    let mut table = Vec::new();
    let mut profile = Vec::new();
    let mut start = 0i32;
    let mut user_connectivity = Vec::new();
    for (i, lateral) in river.laterals.iter().enumerate() {
        let count = i32::try_from(lateral.profile.len()).map_err(invalid)?;
        table.extend([start, count].into_iter().flat_map(i32::to_le_bytes));
        profile.extend(
            lateral
                .profile
                .iter()
                .flatten()
                .flat_map(|v| v.to_le_bytes()),
        );
        start = start
            .checked_add(count)
            .ok_or_else(|| invalid("too many lateral profile points"))?;
        for _ in 1..profile_columns.len() {
            table.extend([start, 0].into_iter().flat_map(i32::to_le_bytes));
        }
        table.extend([0; 8 * 5]);
        for (side, rows) in ["HW", "TW"].into_iter().zip(&lateral.stations) {
            for (reference, station) in rows {
                user_connectivity.extend(i32::try_from(i).map_err(invalid)?.to_le_bytes());
                text_field(&mut user_connectivity, side, 2)?;
                text_field(&mut user_connectivity, reference, 10)?;
                user_connectivity.extend(station.to_le_bytes());
            }
        }
    }
    file.datasets.push(compound(
        &format!("{STRUCTURES}/Table Info"),
        &fields,
        river.laterals.len(),
        table,
    ));
    file.datasets.push(dataset(
        &format!("{STRUCTURES}/Profile Data"),
        F32,
        vec![start as u64, 2],
        profile,
        Vec::new(),
    ));
    if !user_connectivity.is_empty() {
        file.datasets.push(compound(
            &format!("{STRUCTURES}/User Defined Weir Connectivity"),
            &[
                ("SID", 4, I32),
                ("HW/TW", 2, H5Type::Str { len: 2 }),
                ("RS/FP", 10, H5Type::Str { len: 10 }),
                ("Station", 4, F32),
            ],
            user_connectivity.len() / 20,
            user_connectivity,
        ));
    }
    Ok(())
}
