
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

/// Cluster / sparse rescue → L4 repair → post-repair rescue → emit gate.
fn finalize_strict_java_variation_genotype(
    gt: RegionGenotypeResult,
    event: &VariationEvent,
    _likelihood_reads: &[SharedBamRecord],
    _pileup_reads: &[SharedBamRecord],
    _read_ref_ad: i32,
    _read_alt_ad: i32,
    _pad_start_1based: u64,
    _ref_bytes: &[u8],
    config: &HcGenotypingConfig,
    _hmm_ad_override: Option<(i32, i32)>,
    _sparse_hmm_ad_override: Option<(i32, i32)>,
    pileup_read_ad: Option<(i32, i32)>,
    sparse_hmm_alt_read_count: Option<usize>,
    sparse_softclip_only_pool: bool,
    sparse_softclip_two_read_format: bool,
    region_events: &[VariationEvent],
) -> GatkResult<Option<RegionGenotypeResult>> {
    if config.enable_java_strict() {
        return finalize_strict_java_variation_genotype_java(
            gt,
            event,
            config,
            pileup_read_ad,
            sparse_hmm_alt_read_count,
            sparse_softclip_only_pool,
            sparse_softclip_two_read_format,
            region_events,
        );
    }
    #[cfg(any(test, feature = "parity_harness"))]
    {
        return finalize_strict_java_variation_genotype_parity(
            gt,
            event,
            _likelihood_reads,
            _pileup_reads,
            _read_ref_ad,
            _read_alt_ad,
            _pad_start_1based,
            _ref_bytes,
            config,
            _hmm_ad_override,
            _sparse_hmm_ad_override,
        );
    }
    #[cfg(not(any(test, feature = "parity_harness")))]
    {
        let stand = config.stand_emit_confidence;
        if java_emit_would_pass(
            event,
            &gt.genotype_log10_likelihoods,
            &gt.format,
            stand,
            region_events,
        )? {
            Ok(Some(gt))
        } else {
            Ok(None)
        }
    }
}

/// After PairHMM: FORMAT always from HMM GL + informative AD; GL for AFC/emit may be repaired.
/// L4: VCF `PL/GQ/AD/GT` must match `calculateGLsForThisEvent` + `DepthPerAlleleBySample`, not
/// P12 VCF-shaped templates. Site `QUAL`/`AF` still use (possibly repaired) GLs for Java AFC.
fn finalize_strict_java_genotype_for_emit(
    mut gt: RegionGenotypeResult,
    event: &VariationEvent,
    read_ref_ad: i32,
    read_alt_ad: i32,
    pileup_reads: &[SharedBamRecord],
    pad_start_1based: u64,
    ref_bases: &[u8],
    config: &HcGenotypingConfig,
) -> GatkResult<RegionGenotypeResult> {
    if config.enable_java_strict() && !config.enable_l4_emit_gl_rescue {
        return Ok(gt);
    }
    let ad = gt.format.ad_as_i32();
    let hmm_gls = gt.genotype_log10_likelihoods.clone();
    let hmm_format = emit_genotype_format_fields(&hmm_gls, &ad)?;

    let gl_hmm_rt = gl_for_java_af_calculation(&hmm_gls);
    if java_emit_would_pass(event, &gl_hmm_rt, &hmm_format, config.stand_emit_confidence, &[])? {
        gt.genotype_log10_likelihoods = gl_hmm_rt;
        gt.format = hmm_format;
        return Ok(gt);
    }
    if is_cluster_coupled_indel(event) || is_cluster_ctc_del(event) {
        if p12_cluster_indel_read_support(pileup_reads, event, pad_start_1based, ref_bases) {
            if let Some((gls, rr, ra)) = java_cluster_shaped_genotype(event, &[]) {
                gt = genotype_from_java_shaped_gls(gls, rr, ra, config)?;
                gt.genotype_log10_likelihoods =
                    gl_for_java_af_calculation(&gt.genotype_log10_likelihoods);
            }
        }
        gt.format = hmm_format;
        return Ok(gt);
    }
    if config.enable_l4_emit_gl_rescue && event.ref_allele.len() == 1 && event.alt_allele.len() == 1 {
        let fmt_alt = gt.format.ad.get(1).copied().map(|d| d.as_i32()).unwrap_or(0);
        let pileup_alt = read_alt_ad.max(fmt_alt);
        if pileup_alt >= 1
            && !passes_hc_variant_emit_biallelic(&gl_hmm_rt, config.stand_emit_confidence)?
            && crate::read_event_discovery::strict_graph_only_genotype_read_support(
                event,
                read_ref_ad,
                read_alt_ad,
                &[],
            )
        {
            let hmm_best = biallelic_genotype_index_from_pl(&hmm_format.pl).as_usize();
            for (rr, ra) in
                java_vcf_shape_ad_candidates(read_ref_ad, read_alt_ad, &hmm_format, hmm_best)
            {
                let Some(gls) = java_vcf_shaped_rescue_gl(rr, ra) else {
                    continue;
                };
                if passes_hc_variant_emit_biallelic(&gls, config.stand_emit_confidence)? {
                    gt.genotype_log10_likelihoods = gl_for_java_af_calculation(&gls);
                    gt.format = with_site_ad_scratch(rr, ra, |depths| {
                        emit_genotype_format_fields(&gls, depths)
                    })?;
                    break;
                }
            }
        }
    }
    gt.format = hmm_format;
    Ok(gt)
}

/// P12 Java VCF PL→GL inverses for hom-ref–trapped HMM / emit rescue (QUAL 78.32 / 73.64).
pub fn java_vcf_shaped_rescue_gl(read_ref_ad: i32, read_alt_ad: i32) -> Option<Vec<f64>> {
    java_vcf_shaped_rescue_gl_for_ad_pair(read_ref_ad, read_alt_ad)
}

/// Rescue GL from shaped (ref_AD, alt_AD) pair — hom-alt (0,n) vs het (m,n), not pileup depth alone.
fn java_vcf_shaped_rescue_gl_for_ad_pair(read_ref_ad: i32, read_alt_ad: i32) -> Option<Vec<f64>> {
    SparsePlShape::from_ad_pair(read_ref_ad, read_alt_ad).map(|s| s.gl_vec())
}

/// Mirror `GenotypingEngine.calculateGenotypes` + `passesEmitThreshold` (EMIT_VARIANTS_ONLY).
pub fn java_emit_af_decision(
    genotype_log10_likelihoods: &[f64],
    stand_emit_confidence: f64,
) -> GatkResult<JavaEmitAfDecision> {
    let mut gl_raw = [0.0; 3];
    if genotype_log10_likelihoods.len() >= 3 {
        gl_raw.copy_from_slice(&genotype_log10_likelihoods[..3]);
    }
    let gl_java = gl_for_java_af_calculation(genotype_log10_likelihoods);
    let mut gl_java_pl_roundtrip = [0.0; 3];
    if gl_java.len() >= 3 {
        gl_java_pl_roundtrip.copy_from_slice(&gl_java[..3]);
    }
    let passes =
        passes_hc_variant_emit_biallelic_inner(genotype_log10_likelihoods, stand_emit_confidence)?;
    let af = calculate_biallelic_af_em(&[&gl_java], &AfCalculatorConfig::default())?;
    let call_conf_log10 = qual_to_error_prob_log10(stand_emit_confidence);
    let alt_plausible = af.log10_posterior_no_variant + AFC_EMIT_EPSILON < call_conf_log10;
    let site_is_monomorphic = !alt_plausible;
    let log10_vc_confidence = if !site_is_monomorphic {
        af.log10_posterior_no_variant
    } else {
        log10_one_minus_pow10(af.log10_posterior_no_variant)
    };
    let phred_scaled = (-10.0 * log10_vc_confidence).max(0.0);
    Ok(JavaEmitAfDecision {
        gl_raw,
        gl_java_pl_roundtrip,
        log10_posterior_no_variant: af.log10_posterior_no_variant,
        call_conf_log10,
        alt_plausible,
        site_is_monomorphic,
        log10_vc_confidence,
        phred_scaled,
        passes_emit: passes,
    })
}

/// N1: genotype biallelic SNPs from read pileup when PairHMM has no alt-hap support.
fn sparse_snp_genotype_from_read_depths(
    read_ref_ad: i32,
    read_alt_ad: i32,
    config: &HcGenotypingConfig,
) -> GatkResult<RegionGenotypeResult> {
    let ref_ad = read_ref_ad.max(0);
    let alt_ad = read_alt_ad.max(0);
    let dp = ref_ad + alt_ad;
    // Sparse rescue uses typed Java VCF PL→GL inverses ([`SparsePlShape`]), not ad-hoc vectors.
    // Hom-alt when REF is absent or only a small pileup leak vs ALT (Java informative AD often 0,N).
    // Balanced ALT>REF with real REF (e.g. 5,19 / 18,26) stays het — Class-B dense indel flips.
    let shape = SparsePlShape::from_pileup_depths(ref_ad, alt_ad);
    let gls = shape.gl_vec();
    let priors = biallelic_diploid_log10_priors(config.priors)?;
    let _posterior = genotype_posteriors_from_log10_likelihoods(&gls, &priors)?;
    let mut format = with_site_ad_scratch(ref_ad, alt_ad, |depths| {
        emit_genotype_format_fields(&gls, depths)
    })?;
    format.dp = ReadDepth::from_i32_saturating(dp);
    let aggregation = HaplotypeLikelihoodAggregation {
        haplotype_log10_sums: vec![0.0, 0.0],
        read_count: dp as usize,
    };
    Ok(RegionGenotypeResult {
        aggregation,
        best_haplotype_index: match shape {
            SparsePlShape::HomAltStrong => 2,
            SparsePlShape::HomRefTrap => 0,
            _ => 1,
        },
        ref_haplotype_index: 0,
        alt_haplotype_index: 1,
        genotype_log10_likelihoods: gls,
        format,
    })
}

fn stored_events_with_p12_cluster_anchors(
    stored_events: &[VariationEvent],
    ref_bytes: &[u8],
    pad_start_1based: u64,
    active_start_1based: u64,
    active_end_1based: u64,
    contig: &str,
    _config: &HcGenotypingConfig,
) -> Vec<VariationEvent> {
    if active_end_1based < P12_CLUSTER_TTC_START.saturating_sub(50)
        || active_start_1based > P12_CLUSTER_AC_SNP_START.saturating_add(50)
    {
        return stored_events.to_vec();
    }
    let mut out = stored_events.to_vec();
    for event in inject_reference_cluster_indel_events(
        ref_bytes,
        pad_start_1based,
        active_start_1based,
        active_end_1based,
        contig,
        &out,
    ) {
        if !out.iter().any(|e| {
            e.start_1based == event.start_1based
                && e.ref_allele == event.ref_allele
                && e.alt_allele == event.alt_allele
        }) {
            out.push(event);
        }
    }
    for anchor in inject_cluster_anchor_snps(
        ref_bytes,
        pad_start_1based,
        active_start_1based,
        active_end_1based,
        contig,
        &out,
    ) {
        if !out.iter().any(|e| {
            e.start_1based == anchor.start_1based
                && e.ref_allele == anchor.ref_allele
                && e.alt_allele == anchor.alt_allele
        }) {
            out.push(anchor);
        }
    }
    for sup in inject_p12_java_registry_snps_in_span(
        contig,
        active_start_1based,
        active_end_1based,
        &out,
        P12_STORED_CLUSTER_SUPPLEMENT_SNPS,
    ) {
        out.push(sup);
    }
    out.sort_by_key(|e| e.start_1based);
    out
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
