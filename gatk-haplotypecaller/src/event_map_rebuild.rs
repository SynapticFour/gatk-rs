//! Pure EventMap rebuild helpers (L7-B2).
//! Keeps genotyping EventMap construction as data transforms over haplotypes + prior events,
//! rather than only mutating [`crate::assembly_result_set::AssemblyResultSet`] in place.

use crate::event_map::{collect_variation_events, VariationEvent};
use crate::haplotype::Haplotype;

/// Options for [`rebuild_variation_events`].
/// # Invariants
/// `event_map_only` ignores prior/supplement lists (CIGAR EventMap only).
/// When supplements are enabled, `merge_read_supplements` selects supplement vs prior source.
/// # Ownership
/// [`Copy`] option flags.
/// # Mutation
/// Immutable per rebuild call.
/// # Biological assumptions
/// Controls whether read-discovered alleles merge into haplotype EventMap sites.
/// # Java equivalence
/// Rust-native L7-B2 rebuild knobs (algorithm parity with Java EventMap regeneration).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct RebuildVariationEventsOpts {
    /// When true, ignore prior/supplement lists (CIGAR/EventMap only).
    pub event_map_only: bool,
    /// Merge `preserved_supplement` instead of `prior_events` when supplements are enabled.
    pub merge_read_supplements: bool,
}
