//! Test-only `call_region` snapshot used by 6R.20+ audits.
use super::*;
use crate::assembly_region_trimmer::{AssemblyRegionTrimResult, TrimVariant};
use std::cell::RefCell;

#[derive(Clone, Debug)]
pub struct AuditEvent {
    pub start: u64,
    pub end: u64,
    pub ref_al: String,
    pub alt_al: String,
    pub is_indel: bool,
}

impl AuditEvent {
}

#[derive(Clone, Debug)]
pub struct AuditTrimVar {
    pub start: u64,
    pub end: u64,
    pub is_indel: bool,
    pub overlaps_active: bool,
}

#[derive(Clone, Debug, Default)]
pub struct CallRegionAuditSnap {
    pub none_at: Option<String>,
    pub region_start: u64,
    pub region_end: u64,
    pub n_haps: usize,
    pub n_alt_haps: usize,
    pub hap_cigars: Vec<String>,
    pub events: Vec<AuditEvent>,
    pub trim_variants: Vec<AuditTrimVar>,
    pub n_trim_overlapping: usize,
    pub trim_variation_present: bool,
    pub trim_variant_start: Option<u64>,
    pub trim_variant_end: Option<u64>,
    pub trim_padded_start: Option<u64>,
    pub trim_padded_end: Option<u64>,
    pub cluster_reads_support: bool,
    pub read_variation_in_active: bool,
    pub disable_optimizations: bool,
    pub n_reads_after_filter: Option<usize>,
    pub has_variation_for_calling: Option<bool>,
    pub n_haps_after_trim: Option<usize>,
    pub n_events_after_trim: Option<usize>,
    pub events_after_trim: Vec<AuditEvent>,
    /// Test-only post-`trim_to` stage dumps (`after_trim_to` / `after_resync`).
    pub post_trim_stages: Vec<String>,
    pub needs_post_trim_resync: Option<bool>,
}

thread_local! {
    static SNAP: RefCell<CallRegionAuditSnap> = RefCell::new(CallRegionAuditSnap::default());
}

pub fn take_call_region_audit() -> CallRegionAuditSnap {
    SNAP.with(|s| s.replace(CallRegionAuditSnap::default()))
}
