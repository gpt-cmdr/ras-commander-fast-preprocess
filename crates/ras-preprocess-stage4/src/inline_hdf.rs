//! Serialize a gated inline weir on a single authored reach.
use std::io;

use ras_commander_fast_preprocess_hdf::authored_geometry::river::{InlineWeir, River};

use crate::connection_hdf::{
    Value::{Flag as B, Float as F, Int as I, Text as S},
    append_gate_records, records,
};
use crate::h5write::{Attr, File, H5Type, Values};
use crate::scaffold::{compound, dataset, invalid, lines};

const STRUCTURES: &str = "Geometry/Structures";
const NAN: f32 = f32::from_bits(0xffc0_0000);
const F32: H5Type = H5Type::Float { size: 4 };
const I32: H5Type = H5Type::Int {
    size: 4,
    signed: true,
};

/// Emit the authored inline structure scaffold for the solver kernels.
pub fn append(file: &mut File, river: &River, entry: &InlineWeir) -> io::Result<()> {
    if file.datasets.iter().any(|dataset| {
        dataset
            .name
            .trim_matches('/')
            .strip_prefix(STRUCTURES)
            .is_some_and(|suffix| suffix.is_empty() || suffix.starts_with('/'))
    }) {
        return Err(invalid("existing geometry structure inventory"));
    }
    let instance = entry
        .upstream
        .checked_add(1)
        .ok_or_else(|| invalid("bad inline upstream index"))?;
    let [upstream, downstream] = river
        .sections
        .get(entry.upstream..=instance)
        .ok_or_else(|| invalid("inline weir needs two bounding sections"))?
    else {
        return Err(invalid("inline weir needs two bounding sections"));
    };
    let node = i32::try_from(instance + 1).map_err(invalid)?;
    let name = format!("{}, {} ({})", river.names[0], river.names[1], entry.station);
    let mut scaffold = File::default();
    let attributes = [
        ("Type", S("Inline", 16)),
        ("Mode", S("", 16)),
        ("River", S(&river.names[0], 16)),
        ("Reach", S(&river.names[1], 16)),
        ("RS", S(&entry.station, 8)),
        ("Connection", S("", 16)),
        ("Groupname", S(&name, 45)),
        ("US Type", S("XS", 16)),
        ("US River", S(&river.names[0], 16)),
        ("US Reach", S(&river.names[1], 16)),
        ("US RS", S(&upstream.station, 8)),
        ("US SA/2D", S("", 16)),
        ("DS Type", S("XS", 16)),
        ("DS River", S(&river.names[0], 16)),
        ("DS Reach", S(&river.names[1], 16)),
        ("DS RS", S(&downstream.station, 8)),
        ("DS SA/2D", S("", 16)),
        ("Node Name", S("", 16)),
        ("Description", S(&entry.description, 512)),
        ("Last Edited", S(&entry.edited, 18)),
        ("Upstream Distance", F(entry.distance)),
        ("Weir Width", F(entry.width)),
        ("Weir Max Submergence", F(entry.maximum_submergence)),
        ("Weir Min Elevation", F(entry.minimum_elevation)),
        ("Weir Coef", F(entry.coefficient)),
        ("Weir Shape", S("Broad Crested", 16)),
        ("Weir Design EG Head", F(entry.design_head)),
        ("Weir Design Spillway HT", F(entry.design_height)),
        ("Weir US Slope", F(entry.slopes[0])),
        ("Weir DS Slope", F(entry.slopes[1])),
        ("Linear Routing Positive Coef", F(0.05)),
        ("Linear Routing Negative Coef", F(0.05)),
        ("Linear Routing Elevation", F(NAN)),
        ("LW HW Position", I(0)),
        ("LW TW Position", I(0)),
        ("LW HW Distance", F(NAN)),
        ("LW TW Distance", F(NAN)),
        ("LW Span Multiple", B(false)),
        ("Use 2D for Overflow", B(false)),
        ("Use Velocity into 2D", B(false)),
        ("Hagers Weir Coef", F(NAN)),
        ("Hagers Height", F(NAN)),
        ("Hagers Slope", F(NAN)),
        ("Hagers Angle", F(NAN)),
        ("Hagers Radius", F(NAN)),
        ("Use WS for Weir Reference", B(false)),
        ("Pilot Flow", F(entry.pilot_flow)),
        ("Culvert Groups", I(0)),
        ("Culverts Flap Gates", I(0)),
        ("Gate Groups", I(1)),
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
        ("Use Override HW Connectivity", B(false)),
        ("Use Override TW Connectivity", B(false)),
        ("Use RC Family", B(false)),
        ("Use Override HTabIBCurves", B(false)),
        ("SNN ID", I(node)),
        ("Default Centerline", B(true)),
    ];
    scaffold.datasets.push(records(
        &format!("{STRUCTURES}/Attributes"),
        &[&attributes],
    )?);
    lines(
        &mut scaffold,
        STRUCTURES,
        "Centerline",
        std::iter::once(entry.centerline.as_slice()),
    )?;
    let count = i32::try_from(entry.profile.len()).map_err(invalid)?;
    let profiles = [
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
    let names: Vec<_> = profiles
        .into_iter()
        .chain(["US XS Mann", "US BR Mann", "DS XS Mann", "DS BR Mann", "RC"])
        .flat_map(|base| [format!("{base} (Index)"), format!("{base} (Count)")])
        .collect();
    let fields: Vec<_> = names.iter().map(|name| (name.as_str(), 4, I32)).collect();
    let table = [[0, count]]
        .into_iter()
        .chain(std::iter::repeat_n([count, 0], profiles.len() - 1))
        .chain(std::iter::repeat_n([0, 0], 5))
        .flatten()
        .flat_map(i32::to_le_bytes)
        .collect();
    scaffold.datasets.push(compound(
        &format!("{STRUCTURES}/Table Info"),
        &fields,
        1,
        table,
    ));
    scaffold.datasets.push(dataset(
        &format!("{STRUCTURES}/Profile Data"),
        F32,
        vec![count as u64, 2],
        entry
            .profile
            .iter()
            .flatten()
            .flat_map(|v| v.to_le_bytes())
            .collect(),
        Vec::new(),
    ));
    append_gate_records(&mut scaffold, &entry.gate, 0)?;
    let numeric = |name: &str, value: i32| Attr {
        name: name.to_owned(),
        dtype: I32,
        shape: None,
        values: Values::Bytes(value.to_le_bytes().to_vec()),
    };
    scaffold.group_attrs.push((
        format!("{STRUCTURES}/Gate Groups/Openings"),
        vec![
            numeric("Bridge/Culvert Count", 0),
            numeric("Connection Count", 0),
            numeric(
                "Inline Structure Count",
                i32::try_from(entry.gate.openings.len()).map_err(invalid)?,
            ),
            numeric("Lateral Structure Count", 0),
        ],
    ));
    scaffold.group_attrs.push((
        format!("{STRUCTURES}/Property Tables"),
        vec![numeric("NRCF", 0)],
    ));
    file.datasets.extend(scaffold.datasets);
    file.group_attrs.extend(scaffold.group_attrs);
    Ok(())
}
