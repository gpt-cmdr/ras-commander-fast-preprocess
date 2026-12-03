//! Process-wide rules of RAS Mapper's Delaunay TIN factory that have an opt-in correction.
//!
//! **D-7, flagged-edge split spokes**
//! When constraint enforcement splits an edge that already carries
//! a flag, native flags the two halves new–num and new–num2 in every triangle of the four-triangle
//! fan that refills the hole. Its edge lookup tests edge 0, then edge 1, and otherwise answers 2
//! without checking, so a fan triangle that lacks the requested half flags its edge 2 instead
//! (the spoke from the new vertex to the triangle's first hole vertex), on both sides. All four
//! spokes end up flagged, including the spurious one to the neighbouring triangle's far vertex C.
//! A spurious perimeter spoke stops the outside deletion flood and can seal a pocket of
//! triangles as "inside" (Vermilion cell 68803).
//!
//! The engine copies this by default ([`SplitSpokeRule::Native`]). `--correct-split-spokes`
//! selects [`SplitSpokeRule::Corrected`]: only an edge the triangle holds is flagged.
//!
//! The rule is process-wide because every TIN user (Stage 2 region and classification
//! containment, Stage 4 polygon-modification and stitch TINs) builds through the same factory,
//! and a CLI run applies one rule throughout.

use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};

/// Which edge a failed flag lookup sets.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SplitSpokeRule {
    /// Native: the lookup answers edge 2 when neither edge 0 nor edge 1 matches.
    Native,
    /// Corrected: a triangle that does not hold the edge is left unflagged.
    Corrected,
}

static CORRECTED: AtomicBool = AtomicBool::new(false);
static FALLBACKS: AtomicU64 = AtomicU64::new(0);

/// Set the process-wide rule (the CLI does so once, before any TIN is built).
pub fn set_split_spoke_rule(rule: SplitSpokeRule) {
    CORRECTED.store(rule == SplitSpokeRule::Corrected, Ordering::Relaxed);
}

/// The process-wide rule (default [`SplitSpokeRule::Native`]).
pub fn split_spoke_rule() -> SplitSpokeRule {
    if CORRECTED.load(Ordering::Relaxed) {
        SplitSpokeRule::Corrected
    } else {
        SplitSpokeRule::Native
    }
}

/// Lookups that missed so far in this process: under the native rule each flagged a spoke the
/// triangle did not ask for; under the corrected rule each is a flag native would have set and
/// the engine did not. Zero means the two rules built identical TINs.
pub fn split_spoke_fallbacks() -> u64 {
    FALLBACKS.load(Ordering::Relaxed)
}

pub(crate) fn record_fallback() {
    FALLBACKS.fetch_add(1, Ordering::Relaxed);
}

/// The native flag lookup: the local edge of `v` joining `pa` and `pb`. Under the native rule a
/// miss answers 2 (and is counted); under the corrected rule a miss is `None` (also counted).
pub(crate) fn edge_lookup(v: &[i32; 3], pa: i32, pb: i32, rule: SplitSpokeRule) -> Option<usize> {
    let is = |k: usize| {
        let (a, b) = (v[k], v[(k + 1) % 3]);
        (a == pa && b == pb) || (a == pb && b == pa)
    };
    if is(0) {
        Some(0)
    } else if is(1) {
        Some(1)
    } else if is(2) {
        Some(2)
    } else {
        record_fallback();
        match rule {
            SplitSpokeRule::Native => Some(2),
            SplitSpokeRule::Corrected => None,
        }
    }
}
