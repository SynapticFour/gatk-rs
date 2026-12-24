//! Shared HC variant **emit gates** for production `strict_java`.
//! Combines Java-style AF / confidence checks with optional ASM-8 production admission
//! ([`crate::read_event_discovery::is_strict_java_production_emit_admits`] — band/motif
//! predicates, **not** the `p12_java_only.tsv` oracle; Sprint L-3).
//! Harness-only baseline oracle blocking goes through `p12_baseline_emit_oracle_blocks`
//! (env + `parity_harness`). See `docs/CLAIM_MATRIX.md`.

pub use crate::emit_gates::{
    passes_cluster_anchor_read_support, passes_emit_for_variation_event,
    };

use crate::compatibility::{is_coupled_indel_for_genotyping, is_ctc_del_for_genotyping};
use crate::emit_gates::{
    gl_for_java_af_calculation, java_emit_would_pass, passes_hc_variant_emit_biallelic,
    passes_java_emit_not_hom_ref,
};
use crate::event_map::VariationEvent;
use crate::genotyping::{biallelic_genotype_index_from_pl, GenotypeFormatFields};
use crate::java_hc_site_semantics::is_cluster_anchor_snp;
use crate::read_event_discovery::{
    is_strict_java_production_emit_admits, p12_baseline_emit_oracle_blocks,
    strict_java_asm8_only_enabled,
};
use gatk_common::GatkResult;
use gatk_core::io::vcf::Genotype;

/// Dedup key for per-region VCF emission.
pub fn vcf_emit_key(
    contig: &str,
    pos: u64,
    ref_allele: &str,
    alt_allele: &str,
) -> (String, u64, String, String) {
    (
        contig.to_string(),
        pos,
        ref_allele.to_string(),
        alt_allele.to_string(),
    )
}
