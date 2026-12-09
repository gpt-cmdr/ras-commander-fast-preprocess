//! Experimental HEC-RAS 7.0.2 culvert hydraulics.
pub mod approach;
mod authored;
mod family;
mod geometry;
mod grid;
mod group_solver;
mod groups;
mod inlet;
pub mod internal;
mod outlet;
mod point;
mod range;
mod replay;
pub mod roadway;
pub mod runfile;
mod shape;
mod shape_tables;
mod storage_rating;
mod table;
pub mod weir_only;

pub use family::{
    FreeFlowRow, interpolate, intersect, pack, seed_grid, seed_grid_capped, solve_curve,
};
pub(crate) use geometry::read_group;
pub use geometry::{
    Culvert, read_culverts, read_culverts_from_plan, read_culverts_run, read_culverts_with,
    validate_authored_scope,
};
pub use grid::{
    FreeFlowPoint, discharge_grid, free_flow_curve, generate_free_flow, submerged_tailwaters,
};
pub(crate) use group_solver::{
    FlowEnergyHistory, assign_reference_discharge, history_flow_balance, reference_discharge_bounds,
};
pub use group_solver::{GroupProblem, GroupSolution, reset_group_state, solve_groups};
pub use groups::{
    Group, GroupBalance, balance, balance_with, group_estimate, initial_split, split_elevation,
};
pub use inlet::{Coefficients, Correction, Form, InletHead, coefficients, inlet_head};
pub use outlet::{
    BarrelResult, BarrelRun, Boundary, Control, DownstreamForce, FULL_FRICTION, FlowState,
    NORMAL_SENTINEL, OutletHead, corrected_full_friction, trace_march,
};
pub use range::{Range, RangeSpec, RangeTrial, search_range};
pub use replay::{GridReplay, NativeFamily, replay_grid};
pub use shape::{Barrel, BarrelProperties, ConSpanRow, Shape};
pub use storage_rating::{StorageRatingFamily, StorageRatingInput, StorageRatingRequest};
pub use table::{Family, generate as generate_family};
pub(crate) use table::{RatingRangeInputs, find_rating_range};

pub use point::{
    PointSolve, crossing_headwater, downstream_boundary, inlet_area_sum, lower_range,
    solve_crossing, solve_point, upstream_stage, weir_only_point,
};

thread_local! {
    static GATED: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Probe aid: whether the point solve selected by `C1_DEBUG_GROUP_Q` is
/// running (its barrel checks print).
pub(crate) fn gated() -> bool {
    GATED.with(std::cell::Cell::get)
}

pub(crate) fn set_gated(on: bool) {
    GATED.with(|g| g.set(on));
}
