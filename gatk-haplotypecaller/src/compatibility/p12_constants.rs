//! C19 quarantine: P12-interval coordinates still used by the gVCF reference-confidence path
//! (`ref_confidence.rs`, `reference_vcf_emit.rs`). Deleted with the faithful
//! `ReferenceConfidenceModel` port; see docs/parity/compensations.md.

pub(crate) const P12_CLUSTER_INTERIOR_BLOCK_END: u64 =
    crate::java_hc_site_semantics::CLUSTER_INTERIOR_BLOCK_END;
pub(crate) const P12_CLUSTER_INTERIOR_BLOCK_START: u64 =
    crate::java_hc_site_semantics::CLUSTER_INTERIOR_BLOCK_START;
pub(crate) const P12_CLUSTER_POST_UPSTREAM_TAIL_END: u64 =
    crate::java_hc_site_semantics::CLUSTER_POST_UPSTREAM_TAIL_END;
pub(crate) const P12_CLUSTER_POST_UPSTREAM_TAIL_GRADATION_END: u64 = 92305753;
pub(crate) const P12_CLUSTER_POST_UPSTREAM_TAIL_START: u64 = 92305730;
pub(crate) const P12_CLUSTER_PRE_UPSTREAM_SHADOW_POS: u64 = 92305713;
pub(crate) const P12_CLUSTER_TAIL_ANCHOR_POS: u64 = 92305754;
pub(crate) const P12_CLUSTER_TAIL_GRADATION_HIGH_END: u64 = 92305734;
pub(crate) const P12_CLUSTER_TAIL_GRADATION_HIGH_START: u64 = 92305730;
pub(crate) const P12_CLUSTER_TAIL_GRADATION_MID_END: u64 = 92305743;
pub(crate) const P12_CLUSTER_TAIL_GRADATION_MID_START: u64 = 92305735;
pub(crate) const P12_DOWNSTREAM_CLUSTER_END: u64 =
    crate::java_hc_site_semantics::DOWNSTREAM_CLUSTER_END;
pub(crate) const P12_DOWNSTREAM_CLUSTER_RCM_INTERVAL_START: u64 =
    crate::java_hc_site_semantics::DOWNSTREAM_CLUSTER_RCM_INTERVAL_START;
pub(crate) const P12_JAVA_SPARSE_HOM_REF_DESERT_END: u64 =
    crate::java_hc_site_semantics::JAVA_SPARSE_HOM_REF_DESERT_END;
pub(crate) const P12_JAVA_SPARSE_HOM_REF_DESERT_START: u64 =
    crate::java_hc_site_semantics::JAVA_SPARSE_HOM_REF_DESERT_START;
pub(crate) const P12_MID_B_JAVA_SPARSE_END: u64 =
    crate::java_hc_site_semantics::MID_B_DENSE_CLUSTER_END;
pub(crate) const P12_MID_B_JAVA_SPARSE_START: u64 =
    crate::java_hc_site_semantics::MID_B_DENSE_CLUSTER_START;
pub(crate) const P12_DOWNSTREAM_CLUSTER_START: u64 =
    crate::java_hc_site_semantics::DOWNSTREAM_CLUSTER_START;
pub(crate) const P12_CLUSTER_RCM_CONTIG: &str = "2";
pub(crate) use super::java_hc_site_semantics::is_cluster_core_hom_ref_excluded as is_p12_cluster_core_hom_ref_excluded;
pub(crate) const P12_CLUSTER_UPSTREAM_START: u64 = 92305716;
pub(crate) const P12_CLUSTER_UPSTREAM_END: u64 = 92305728;
pub(crate) const P12_L5_JAVA_EXTRA_VARIANT_NO_HOM_REF: &[u64] = &[92318263];

pub(crate) fn is_p12_l5_java_extra_variant_no_hom_ref_pos(pos: u64) -> bool {
    P12_L5_JAVA_EXTRA_VARIANT_NO_HOM_REF.contains(&pos)
}
