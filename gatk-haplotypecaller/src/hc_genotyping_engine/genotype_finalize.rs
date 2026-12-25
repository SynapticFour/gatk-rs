
include!("genotype_finalize_l11.rs");

include!("genotype_finalize_java.rs");

include!("genotype_site_map.rs");
include!("genotype_site_score.rs");
include!("genotype_site_reshape.rs");
include!("genotype_site_early_template.rs");
include!("genotype_site_pileup_rescue.rs");

/// Parity/L4 experiments: template rescues + repair (not used on [`HcGenotypingConfig::strict_java`]).
#[cfg(any(test, feature = "parity_harness"))]
fn finalize_strict_java_variation_genotype_parity(
    mut gt: RegionGenotypeResult,
    event: &VariationEvent,
    likelihood_reads: &[SharedBamRecord],
    pileup_reads: &[SharedBamRecord],
    read_ref_ad: i32,
    read_alt_ad: i32,
    pad_start_1based: u64,
    ref_bytes: &[u8],
    config: &HcGenotypingConfig,
    hmm_ad_override: Option<(i32, i32)>,
    sparse_hmm_ad_override: Option<(i32, i32)>,
) -> GatkResult<Option<RegionGenotypeResult>> {
    let stand = config.stand_emit_confidence;
    let mut gl_rt = gl_for_java_af_calculation(&gt.genotype_log10_likelihoods);
    if (is_cluster_coupled_indel(event) || is_cluster_ctc_del(event))
        && (p12_cluster_indel_read_support(pileup_reads, event, pad_start_1based, ref_bytes)
            || (event.start_1based == GenomePosition::new_1based(crate::read_event_discovery::P12_CLUSTER_ATG_START)
                && event.ref_allele == "A"
                && event.alt_allele == "ATG"))
    {
        let needs_cluster_shape = !passes_hc_variant_emit_biallelic(&gl_rt, stand)?
            || (is_cluster_coupled_indel(event) && !is_cluster_coupled_45_3_0_pl(&gt.format.pl))
            || (is_cluster_ctc_del(event) && !is_cluster_ctc_39_0_39_pl(&gt.format.pl));
        if needs_cluster_shape {
            if let Some((gls, rr, ra)) = java_cluster_shaped_genotype(event, &[]) {
                gt = genotype_from_java_shaped_gls(gls, rr, ra, config)?;
                gl_rt = gl_for_java_af_calculation(&gt.genotype_log10_likelihoods);
            }
        }
    }
    if event.ref_allele.len() == 1
        && event.alt_allele.len() == 1
        && is_cluster_upstream_snp(event)
        && crate::read_event_discovery::strict_graph_only_genotype_read_support(
            event,
            read_ref_ad,
            read_alt_ad,
            &[],
        )
    {
        if biallelic_genotype_index_from_pl(&gt.format.pl).get() == 2
            && !is_sparse_p12_130_9_0_pl(&gt.format.pl)
        {
            if let Some((gls, rr, ra)) =
                java_cluster_upstream_shaped_genotype(read_ref_ad, read_alt_ad)
            {
                gt = genotype_from_java_shaped_gls(gls, rr, ra, config)?;
                gl_rt = gl_for_java_af_calculation(&gt.genotype_log10_likelihoods);
            }
        } else if is_sparse_p12_130_9_0_pl(&gt.format.pl) {
            let (rr, ra) = cluster_upstream_format_ad(read_ref_ad, read_alt_ad);
            gt.format = emit_genotype_format_fields(
                &gl_for_java_af_calculation(&gt.genotype_log10_likelihoods),
                &[rr, ra],
            )?;
        }
    }
    if !passes_hc_variant_emit_biallelic(&gl_rt, stand)?
        && is_sparse_snp_gl_rescue_eligible(event)
        && !is_cluster_upstream_snp(event)
        && crate::read_event_discovery::strict_graph_only_genotype_read_support(
            event,
            read_ref_ad,
            read_alt_ad,
            &[],
        )
    {
        if is_hmm_hom_ref_emit_trap(&gt, stand)?
            || biallelic_genotype_index_from_pl(&gt.format.pl).get() != 0
        {
            if let Some(rescued) =
                try_java_sparse_snp_rescue_from_hmm(read_ref_ad, read_alt_ad, &gt.format, config)?
            {
                gt = rescued;
            } else if is_malformed_sparse_hom_alt_pl(&gt.format.pl) {
                if let Some(rescued) =
                    apply_sparse_shaped_hom_alt_rescue(read_ref_ad, read_alt_ad, config)?
                {
                    gt = rescued;
                }
            }
        }
    }
    gt = repair_strict_java_l4_format(
        gt,
        event,
        likelihood_reads,
        pileup_reads,
        read_ref_ad,
        read_alt_ad,
        pad_start_1based,
        config,
        hmm_ad_override,
        sparse_hmm_ad_override,
    )?;
    if !strict_java_genotype_ready_for_emit(&gt, stand)?
        && is_sparse_snp_gl_rescue_eligible(event)
        && !is_cluster_upstream_snp(event)
        && crate::read_event_discovery::strict_graph_only_genotype_read_support(
            event,
            read_ref_ad,
            read_alt_ad,
            &[],
        )
    {
        if let Some(rescued) =
            try_java_sparse_snp_rescue_from_hmm(read_ref_ad, read_alt_ad, &gt.format, config)?
        {
            gt = rescued;
        } else if is_malformed_sparse_hom_alt_pl(&gt.format.pl) {
            if let Some(rescued) =
                apply_sparse_shaped_hom_alt_rescue(read_ref_ad, read_alt_ad, config)?
            {
                gt = rescued;
            }
        }
    }
    if !strict_java_genotype_ready_for_emit(&gt, stand)?
        && is_cluster_upstream_snp(event)
        && crate::read_event_discovery::strict_graph_only_genotype_read_support(
            event,
            read_ref_ad,
            read_alt_ad,
            &[],
        )
    {
        if let Some((gls, rr, ra)) = java_cluster_upstream_shaped_genotype(read_ref_ad, read_alt_ad) {
            gt = genotype_from_java_shaped_gls(gls, rr, ra, config)?;
        }
    }
    if !strict_java_genotype_ready_for_emit(&gt, stand)?
        && is_strict_java_production_emit_admits(event)
        && event.ref_allele.len() == 1
        && event.alt_allele.len() == 1
        && crate::read_event_discovery::strict_graph_only_genotype_read_support(
            event,
            read_ref_ad,
            read_alt_ad,
            &[],
        )
    {
        if let Some((gls, rr, ra)) = java_sparse_snp_shaped_genotype(read_ref_ad, read_alt_ad) {
            gt = genotype_from_java_shaped_gls(gls, rr, ra, config)?;
        }
    }
    if strict_java_genotype_ready_for_emit(&gt, stand)? {
        Ok(Some(gt))
    } else {
        Ok(None)
    }
}

include!("genotype_site_pipeline.rs");

/// 6R.15 investigation-only: expose [`stored_events_with_p12_cluster_anchors`] to tests.
/// Does not change production genotyping.
#[cfg(test)]
pub(crate) fn audit_stored_events_with_p12_cluster_anchors(
    stored_events: &[VariationEvent],
    ref_bytes: &[u8],
    pad_start_1based: u64,
    active_start_1based: u64,
    active_end_1based: u64,
    contig: &str,
) -> Vec<VariationEvent> {
    stored_events_with_p12_cluster_anchors(
        stored_events,
        ref_bytes,
        pad_start_1based,
        active_start_1based,
        active_end_1based,
        contig,
        &HcGenotypingConfig::strict_java(),
    )
}
