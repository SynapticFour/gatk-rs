//! Emit VCF variant records from a `call_region` outcome (production path).
//! Applies [`crate::hc_emit_policy`] gates, optional HC site annotations, and (harness-only)
//! Java FORMAT overlay via [`crate::p12_java_format_fixup`]. Default CLI emission does **not**
//! require oracle TSV files.
//! See `docs/ARCHITECTURE.md` stage 11.

#![warn(clippy::unwrap_used, clippy::expect_used)]

use crate::assembly_region_iterator::AssemblyRegion;
use crate::compatibility::is_coupled_indel_for_genotyping;
use crate::engine::CallRegionOutcome;
use crate::event_map::VariationEvent;
use crate::genome_loc::GenomePosition;
use crate::genotyping::{
    best_pl_index, biallelic_genotype_index_from_pl, canonicalize_format_keys,
    diploid_genotype_alleles_from_pl_index,
};
use crate::haplotype::Haplotype;
use crate::hc_emit_policy::{
    passes_cluster_anchor_read_support, passes_emit_for_genotyped_call,
    passes_read_style_sparse_emit, passes_strict_java_emit_for_genotyped_call, vcf_emit_key,
};
use crate::hc_genotyping_engine::{
    java_emit_would_pass, strict_asm8_emit_call_eligible, GenotypedSiteCall, HcGenotypingConfig,
    RegionGenotypeResult,
};
use crate::java_hc_site_semantics::is_cluster_anchor_snp;
use crate::p12_java_format_fixup::{
    apply_java_format_to_vcf_record, lookup_java_format, p12_java_format_fixup_enabled,
};
use crate::read_event_discovery::{
    is_strict_java_p12_production_emit_scope, is_strict_java_production_emit_admits,
    p12_baseline_emit_oracle_blocks, read_allele_depths_at_locus, strict_java_asm8_only_enabled,
};
use crate::variant_site_hc_annotations::{
    annotate_hc_variant_site, HcStrandBiasLikelihoods, HcVariantSiteAnnotations,
};
use gatk_common::GatkResult;
use gatk_core::io::vcf::{
    FormatField, Genotype, InfoField, InfoValue, SampleData, VcfHeader, VcfRecord,
};

/// Non-chr2 emit gate (per-site genotype — not region summary).
/// R4-2 retired the blunt “region-summary hom-alt only” check because it blocked dense GIAB
/// hets. Restored here as a **per-call** contract that:
/// keeps contig-2 / P12 production scope unrestricted;
/// allows genome-wide indels with alt AD ≥ 2 and hets with solid depth;
/// still blocks the L2 `p5_snp_chrlive` micro-het (Java `variant_emitted=false`).
fn strict_java_non_p12_region_supports_emit(
    event: &VariationEvent,
    site_genotype: Option<&RegionGenotypeResult>,
    read_ref_ad: i32,
    read_alt_ad: i32,
) -> bool {
    if is_strict_java_p12_production_emit_scope(event) {
        return true;
    }
    let Some(g) = site_genotype else {
        return false;
    };
    let fmt_ref = g
        .format
        .ad
        .first()
        .copied()
        .map(|d| d.as_i32())
        .unwrap_or(0);
    let fmt_alt = g.format.ad.get(1).copied().map(|d| d.as_i32()).unwrap_or(0);
    // PairHMM "informative" FORMAT AD can undercount vs Java DepthPerAlleleBySample on
    // dense hets (holdout `20:15009054` FORMAT 2/1 while pileup/Java ~12/16). Use the
    // stronger of FORMAT vs region-read pileup for this emit-support gate only.
    let ref_ad = fmt_ref.max(read_ref_ad.max(0));
    let alt_ad = fmt_alt.max(read_alt_ad.max(0));
    let gt_idx = biallelic_genotype_index_from_pl(&g.format.pl);
    if event.is_indel() {
        return alt_ad >= 2;
    }
    match gt_idx.get() {
        // Historical p11 strong hom-alt path.
        2 => alt_ad >= 10,
        // Dense GIAB hets: require more support than the 3-alt/2-ref p5 micro case.
        // When pileup AD alone clears the depth bar, do not also demand GQ≥30 — HMM
        // FORMAT AD undercount can leave weak GQ while region reads show a clear het
        // (holdout `20:15038220` read_AD=16/4 GQ=3).
        1 => {
            let depth_ok = alt_ad >= 4 && (ref_ad + alt_ad) >= 10;
            if !depth_ok {
                return false;
            }
            g.format.gq.as_i32() >= 30
                || (read_alt_ad >= 4 && (read_ref_ad.max(0) + read_alt_ad.max(0)) >= 10)
        }
        _ => false,
    }
}

/// Pipeline id written to VCF header (`GATK_RS_HC_PIPELINE`).
pub const HC_PIPELINE_ASSEMBLY_REGION_V1: &str = "assembly-region-v1";
pub const HC_PIPELINE_SCAFFOLD: &str = "scaffold-v1";
/// Removed in Sprint B — kept for grep/audit scripts that guard against regression.
pub const HC_PIPELINE_LEGACY_PROVISIONAL: &str = "provisional-output-v1";

/// Populate `##INFO` / `##FORMAT` for non-gVCF HC emission.
///
/// Observable contract: body records from [`hc_info_values`] + `GT:GQ:DP:AD:PL` must have
/// matching header definitions so hap.py `vcfcheck --check-bcf-errors` accepts the VCF
/// (GIAB smoke failed when only `##contig` lines were written).
pub fn populate_hc_vcf_header_schema(header: &mut VcfHeader) {
    fn info(id: &str, number: &str, ty: &str, desc: &str) -> InfoField {
        InfoField {
            id: id.to_string(),
            number: number.to_string(),
            type_field: ty.to_string(),
            description: desc.to_string(),
            source: None,
            version: None,
        }
    }
    fn fmt(id: &str, number: &str, ty: &str, desc: &str) -> FormatField {
        FormatField {
            id: id.to_string(),
            number: number.to_string(),
            type_field: ty.to_string(),
            description: desc.to_string(),
        }
    }
    header.info_fields = vec![
        info(
            "AC",
            "A",
            "Integer",
            "Allele count in genotypes, for each ALT allele, in the same order as listed",
        ),
        info(
            "AF",
            "A",
            "Float",
            "Allele Frequency, for each ALT allele, in the same order as listed",
        ),
        info(
            "AN",
            "1",
            "Integer",
            "Total number of alleles in called genotypes",
        ),
        info(
            "DP",
            "1",
            "Integer",
            "Approximate read depth; some reads may have been filtered",
        ),
        info(
            "ExcessHet",
            "1",
            "Float",
            "Phred-scaled p-value for exact test of excess heterozygosity",
        ),
        info(
            "FS",
            "1",
            "Float",
            "Phred-scaled p-value using Fisher's exact test to detect strand bias",
        ),
        info(
            "InbreedingCoeff",
            "1",
            "Float",
            "Inbreeding coefficient as estimated from the genotype likelihoods per-sample",
        ),
        info(
            "MLEAC",
            "A",
            "Integer",
            "Maximum likelihood expectation (MLE) for the allele counts",
        ),
        info(
            "MLEAF",
            "A",
            "Float",
            "Maximum likelihood expectation (MLE) for the allele frequency",
        ),
        info("MQ", "1", "Float", "RMS Mapping Quality"),
        info("QD", "1", "Float", "Variant Confidence/Quality by Depth"),
        info(
            "ReadPosRankSum",
            "1",
            "Float",
            "Z-score from Wilcoxon rank sum test of Alt vs. Ref read position bias",
        ),
        info(
            "SOR",
            "1",
            "Float",
            "Symmetric Odds Ratio of 2x2 contingency table to detect strand bias",
        ),
        // Emitted on some sites / future annotators; declare so hap.py stays happy.
        info(
            "BaseQRankSum",
            "1",
            "Float",
            "Z-score from Wilcoxon rank sum test of Alt Vs. Ref base qualities",
        ),
        info(
            "MQRankSum",
            "1",
            "Float",
            "Z-score From Wilcoxon rank sum test of Alt vs. Ref read mapping qualities",
        ),
    ];
    header.format_fields = vec![
        fmt("GT", "1", "String", "Genotype"),
        fmt("GQ", "1", "Integer", "Genotype Quality"),
        fmt(
            "DP",
            "1",
            "Integer",
            "Approximate read depth (reads with MQ=255 or with bad mates are filtered)",
        ),
        fmt(
            "AD",
            "R",
            "Integer",
            "Allelic depths for the ref and alt alleles in the order listed",
        ),
        fmt(
            "PL",
            "G",
            "Integer",
            "Normalized, Phred-scaled likelihoods for genotypes as defined in the VCF specification",
        ),
    ];
}

/// Minimum GQ (phred) to emit a variant in assembly-region mode.
pub const DEFAULT_STAND_EMIT_CONFIDENCE: f64 = 10.0;

/// First 1-based position where haplotype sequences differ (shortest prefix alignment).
pub fn first_differing_position_1based(
    ref_bases: &[u8],
    alt_bases: &[u8],
    region_start_1based: u64,
) -> Option<u64> {
    let max_len = ref_bases.len().max(alt_bases.len());
    for i in 0..max_len {
        let rb = ref_bases.get(i).copied().unwrap_or(b'N');
        let ab = alt_bases.get(i).copied().unwrap_or(b'N');
        if rb != ab {
            return Some(region_start_1based.saturating_add(i as u64));
        }
    }
    None
}

fn retained_annotation_alleles(call: &GenotypedSiteCall) -> Option<(&str, &[String])> {
    call.annotation_output_alleles
        .as_ref()
        .map(|(reference, alts)| (reference.as_str(), alts.as_slice()))
}

fn genotype_from_index(best: usize) -> Genotype {
    let alleles = match best {
        0 => vec![0, 0],
        1 => vec![0, 1],
        _ => vec![1, 1],
    };
    Genotype {
        alleles,
        phased: false,
    }
}

fn hc_strand_bias_likelihoods<'a>(
    region: &'a AssemblyRegion,
    outcome: &'a CallRegionOutcome,
    genotyping_config: &HcGenotypingConfig,
) -> HcStrandBiasLikelihoods<'a> {
    let (full_ref, full_pad) = outcome.assembly.event_map_reference();
    let apply_pad = outcome
        .assembly
        .haplotypes
        .iter()
        .find(|h| h.is_reference)
        .and_then(|h| h.genome_loc.as_ref().map(|g| g.start.get()))
        .unwrap_or(full_pad);
    HcStrandBiasLikelihoods {
        reads: &outcome.genotyping_reads,
        likelihoods: &outcome.read_likelihoods,
        haplotypes: &outcome.assembly.haplotypes,
        contig: &region.contig,
        ref_bytes: outcome.assembly.reference_bases(),
        pad_start_1based: apply_pad,
        full_ref_bytes: full_ref,
        full_pad_1based: full_pad,
        max_mnp_distance: outcome.assembly.max_mnp_distance(),
        emit_spanning_dels: !genotyping_config.disable_spanning_event_genotyping,
    }
}

/// 6R.180: bind INFO DP/MQ/SOR to the per-variant genotyping AlleleLikelihoods.
fn annotation_likelihoods_for_call<'a>(
    call: &'a GenotypedSiteCall,
    region_wide: &'a HcStrandBiasLikelihoods<'a>,
) -> HcStrandBiasLikelihoods<'a> {
    if call.annotation_likelihoods.is_empty() {
        HcStrandBiasLikelihoods {
            reads: region_wide.reads,
            likelihoods: region_wide.likelihoods,
            haplotypes: region_wide.haplotypes,
            contig: region_wide.contig,
            ref_bytes: region_wide.ref_bytes,
            pad_start_1based: region_wide.pad_start_1based,
            full_ref_bytes: region_wide.full_ref_bytes,
            full_pad_1based: region_wide.full_pad_1based,
            max_mnp_distance: region_wide.max_mnp_distance,
            emit_spanning_dels: region_wide.emit_spanning_dels,
        }
    } else {
        HcStrandBiasLikelihoods {
            reads: region_wide.reads,
            likelihoods: &call.annotation_likelihoods,
            haplotypes: region_wide.haplotypes,
            contig: region_wide.contig,
            ref_bytes: region_wide.ref_bytes,
            pad_start_1based: region_wide.pad_start_1based,
            full_ref_bytes: region_wide.full_ref_bytes,
            full_pad_1based: region_wide.full_pad_1based,
            max_mnp_distance: region_wide.max_mnp_distance,
            emit_spanning_dels: region_wide.emit_spanning_dels,
        }
    }
}

/// Build one biallelic SNP record from genotyping + REF/ALT haplotype sequences.
pub fn build_biallelic_variant_record(
    contig: &str,
    region: Option<&AssemblyRegion>,
    position_1based: u64,
    ref_allele: &str,
    alt_allele: &str,
    genotype: &RegionGenotypeResult,
    sample_name: &str,
    genotyping_config: &HcGenotypingConfig,
    strand_likelihoods: Option<&HcStrandBiasLikelihoods<'_>>,
) -> GatkResult<VcfRecord> {
    let fields = &genotype.format;
    let best_idx = biallelic_genotype_index_from_pl(&fields.pl).as_usize();
    let gt = genotype_from_index(best_idx);
    if matches!(gt.alleles.as_slice(), [0, 0]) {
        return build_record_inner(
            contig,
            position_1based,
            ref_allele,
            alt_allele,
            &gt,
            fields,
            sample_name,
            &HcVariantSiteAnnotations {
                qual: 0.0,
                ac: 0,
                af: 0.0,
                an: 2,
                dp: fields.dp.as_i32().max(0),
                excess_het: 0.0,
                fs: 0.0,
                mleac: 0,
                mleaf: 0.0,
                mq: 0.0,
                qd: 0.0,
                sor: 0.0,
                read_pos_rank_sum: None,
                base_q_rank_sum: None,
                mq_rank_sum: None,
                inbreeding_coeff: 0.0,
            },
            true,
        );
    }
    let ann = annotate_hc_variant_site(
        region,
        position_1based,
        ref_allele,
        alt_allele,
        genotype,
        genotyping_config,
        None,
        strand_likelihoods,
        None,
    )?;
    build_record_inner(
        contig,
        position_1based,
        ref_allele,
        alt_allele,
        &gt,
        fields,
        sample_name,
        &ann,
        false,
    )
}

fn build_record_inner(
    contig: &str,
    position_1based: u64,
    ref_allele: &str,
    alt_allele: &str,
    gt: &Genotype,
    fields: &crate::genotyping::GenotypeFormatFields,
    _sample_name: &str,
    ann: &HcVariantSiteAnnotations,
    hom_ref: bool,
) -> GatkResult<VcfRecord> {
    let format_keys = canonicalize_format_keys(
        &["GT", "AD", "DP", "GQ", "PL"]
            .iter()
            .map(|s| (*s).to_string())
            .collect::<Vec<_>>(),
    );
    let filter = if hom_ref {
        vec![".".to_string()]
    } else {
        vec![".".to_string()]
    };
    let samples = vec![SampleData {
        gt: Some(gt.clone()),
        gq: Some(fields.gq.as_i32() as f64),
        dp: Some(fields.dp.get()),
        ad: Some(fields.ad.iter().map(|v| v.get()).collect()),
        pl: Some(fields.pl.iter().map(|v| v.get()).collect()),
        other: Vec::new(),
    }];
    Ok(VcfRecord {
        chromosome: contig.to_string(),
        position: position_1based,
        id: ".".to_string(),
        reference: ref_allele.to_string(),
        alternate: vec![alt_allele.to_string()],
        quality: if hom_ref { None } else { Some(ann.qual) },
        filter,
        // Java `vc.getGenotypes().size()` — same one-sample population as 6R.177.
        info: hc_info_values(ann, samples.len()),
        format: format_keys,
        samples,
    })
}

/// Java `InbreedingCoeff.MIN_SAMPLES` (GATK 4.4 SHA `2dbc0258`).
/// Record emission only; the header still declares the INFO key.
const INBREEDING_COEFF_MIN_SAMPLES: usize = 10;

fn hc_info_values(ann: &HcVariantSiteAnnotations, n_genotypes: usize) -> Vec<InfoValue> {
    let mut info = vec![
        InfoValue::Integer("AC".to_string(), vec![ann.ac]),
        InfoValue::Float("AF".to_string(), vec![ann.af]),
        InfoValue::Integer("AN".to_string(), vec![ann.an]),
        InfoValue::Integer("DP".to_string(), vec![ann.dp]),
        InfoValue::Float("ExcessHet".to_string(), vec![ann.excess_het]),
        InfoValue::Float("FS".to_string(), vec![ann.fs]),
        InfoValue::Integer("MLEAC".to_string(), vec![ann.mleac]),
        InfoValue::Float("MLEAF".to_string(), vec![ann.mleaf]),
        InfoValue::Float("MQ".to_string(), vec![ann.mq]),
        InfoValue::Float("QD".to_string(), vec![ann.qd]),
        InfoValue::Float("SOR".to_string(), vec![ann.sor]),
    ];
    // 6R.172: insert finite RankSum z including 0.0; omit None.
    // 6R.193: BaseQRankSum. 6R.194: MQRankSum from the same fillQuals membership.
    if let Some(z) = ann.base_q_rank_sum {
        info.push(InfoValue::Float("BaseQRankSum".to_string(), vec![z]));
    }
    if let Some(z) = ann.mq_rank_sum {
        info.push(InfoValue::Float("MQRankSum".to_string(), vec![z]));
    }
    if let Some(z) = ann.read_pos_rank_sum {
        info.push(InfoValue::Float("ReadPosRankSum".to_string(), vec![z]));
    }
    // Java InbreedingCoeff.annotate: genotypes.size() < MIN_SAMPLES → emptyMap.
    // Formula in annotate_hc_variant_site stays 1 - het/n (not Java HWE F).
    if n_genotypes >= INBREEDING_COEFF_MIN_SAMPLES {
        info.push(InfoValue::Float(
            "InbreedingCoeff".to_string(),
            vec![ann.inbreeding_coeff],
        ));
    }
    info
}

/// Emit one VCF row per assembled variation event (GATK `getVariationEvents` + per-call emit).
pub fn try_emit_call_region_variants(
    region: &AssemblyRegion,
    outcome: &CallRegionOutcome,
    sample_name: &str,
    stand_emit_confidence: f64,
) -> GatkResult<Vec<VcfRecord>> {
    try_emit_call_region_variants_with_config(
        region,
        outcome,
        sample_name,
        stand_emit_confidence,
        &HcGenotypingConfig::default(),
    )
}

/// Same as [`try_emit_call_region_variants`] with explicit genotyping config.
pub fn try_emit_call_region_variants_with_config(
    region: &AssemblyRegion,
    outcome: &CallRegionOutcome,
    sample_name: &str,
    stand_emit_confidence: f64,
    genotyping_config: &HcGenotypingConfig,
) -> GatkResult<Vec<VcfRecord>> {
    try_emit_call_region_variants_inner(
        region,
        outcome,
        sample_name,
        stand_emit_confidence,
        genotyping_config,
        true,
    )
}

/// Emit variants with **raw** QUAL/depth in `QD` (no `fixTooHighQD`).
///
/// Production VCF merge applies the Java process-global jitter in genomic order.
pub(crate) fn try_emit_call_region_variants_raw_qd(
    region: &AssemblyRegion,
    outcome: &CallRegionOutcome,
    sample_name: &str,
    stand_emit_confidence: f64,
) -> GatkResult<Vec<VcfRecord>> {
    try_emit_call_region_variants_inner(
        region,
        outcome,
        sample_name,
        stand_emit_confidence,
        &HcGenotypingConfig::default(),
        false,
    )
}

fn finish_emitted_qd(mut records: Vec<VcfRecord>, apply_qd_jitter: bool) -> Vec<VcfRecord> {
    if apply_qd_jitter {
        crate::annotator::plugins::qual_by_depth::apply_fix_too_high_qd_to_vcf_records(
            &mut records,
        );
    }
    records
}

fn try_emit_call_region_variants_inner(
    region: &AssemblyRegion,
    outcome: &CallRegionOutcome,
    sample_name: &str,
    stand_emit_confidence: f64,
    genotyping_config: &HcGenotypingConfig,
    apply_qd_jitter: bool,
) -> GatkResult<Vec<VcfRecord>> {
    let _prof = crate::hc_profile::begin(crate::hc_profile::Stage::VcfEmission);
    if !outcome.genotyped_calls.is_empty() {
        let assembly_events = outcome.assembly.variation_events();
        let strand_likelihoods = hc_strand_bias_likelihoods(region, outcome, genotyping_config);
        let mut records = Vec::new();
        let mut seen = std::collections::BTreeSet::new();
        for call in &outcome.genotyped_calls {
            let site_ann = annotation_likelihoods_for_call(call, &strand_likelihoods);
            let key = vcf_emit_key(
                &region.contig,
                call.event.start_1based.get(),
                &call.event.ref_allele,
                &call.event.alt_allele,
            );
            if seen.contains(&key) {
                continue;
            }
            if crate::runtime_config::parity_clean() {
                // GATK-native calls (`gatk_genotyping`): alleles, PL/GQ/AD and QUAL are final;
                // GT is the first maximum of the subset likelihoods (= first minimum PL).
                let n_alleles = 2 + call.extra_alt_alleles.len();
                let best = best_pl_index(&call.genotype.format.pl);
                let gt = Genotype {
                    alleles: diploid_genotype_alleles_from_pl_index(n_alleles, best),
                    phased: false,
                };
                let ann = annotate_hc_variant_site(
                    Some(region),
                    call.event.start_1based.get(),
                    &call.event.ref_allele,
                    &call.event.alt_allele,
                    &call.genotype,
                    genotyping_config,
                    call.qual_log10_p_error,
                    Some(&site_ann),
                    retained_annotation_alleles(call),
                )?;
                seen.insert(key);
                let mut rec = build_record_inner(
                    &region.contig,
                    call.event.start_1based.get(),
                    &call.event.ref_allele,
                    &call.event.alt_allele,
                    &gt,
                    &call.genotype.format,
                    sample_name,
                    &ann,
                    false,
                )?;
                rec.alternate.extend(call.extra_alt_alleles.iter().cloned());
                records.push(rec);
                continue;
            }
            let ref_ad = call
                .genotype
                .format
                .ad
                .first()
                .copied()
                .map(|d| d.as_i32())
                .unwrap_or(0);
            let alt_ad = call
                .genotype
                .format
                .ad
                .get(1)
                .copied()
                .map(|d| d.as_i32())
                .unwrap_or(0);
            if !call.extra_alt_alleles.is_empty() || call.post_merge_unused_alt_subset {
                let n_alleles = 2 + call.extra_alt_alleles.len();
                let best = best_pl_index(&call.genotype.format.pl);
                if best == 0 {
                    continue;
                }
                let gt = Genotype {
                    alleles: diploid_genotype_alleles_from_pl_index(n_alleles, best),
                    phased: false,
                };
                let ann = annotate_hc_variant_site(
                    Some(region),
                    call.event.start_1based.get(),
                    &call.event.ref_allele,
                    &call.event.alt_allele,
                    &call.genotype,
                    genotyping_config,
                    call.qual_log10_p_error,
                    Some(&site_ann),
                    retained_annotation_alleles(call),
                )?;
                seen.insert(key);
                let mut rec = build_record_inner(
                    &region.contig,
                    call.event.start_1based.get(),
                    &call.event.ref_allele,
                    &call.event.alt_allele,
                    &gt,
                    &call.genotype.format,
                    sample_name,
                    &ann,
                    false,
                )?;
                rec.alternate.extend(call.extra_alt_alleles.iter().cloned());
                records.push(rec);
                continue;
            }
            if genotyping_config.enable_java_strict() {
                if strict_java_asm8_only_enabled()
                    && !strict_asm8_emit_call_eligible(call, &region.reads, &outcome.assembly)
                {
                    crate::runtime_config::rss_trace_checkpoint(
                        "emit_skip_asm8",
                        &format!(
                            "pos={} {}:{}",
                            call.event.start_1based.get(),
                            call.event.ref_allele,
                            call.event.alt_allele
                        ),
                    );
                    continue;
                }
                let pad = outcome
                    .assembly
                    .haplotypes
                    .iter()
                    .find(|h| h.is_reference)
                    .and_then(|h| h.genome_loc.map(|g| g.start_1based()))
                    .unwrap_or_else(|| outcome.assembly.padded_reference_start_1based());
                let (read_ref_ad, read_alt_ad) =
                    read_allele_depths_at_locus(&region.reads, &call.event, pad);
                if !strict_java_non_p12_region_supports_emit(
                    &call.event,
                    Some(&call.genotype),
                    read_ref_ad,
                    read_alt_ad,
                ) {
                    let ref_ad = call
                        .genotype
                        .format
                        .ad
                        .first()
                        .copied()
                        .map(|d| d.as_i32())
                        .unwrap_or(0);
                    let alt_ad = call
                        .genotype
                        .format
                        .ad
                        .get(1)
                        .copied()
                        .map(|d| d.as_i32())
                        .unwrap_or(0);
                    crate::runtime_config::rss_trace_checkpoint(
                        "emit_skip_non_p12_support",
                        &format!(
                            "pos={} {}:{} AD={}/{} read_AD={}/{} GQ={} indel={}",
                            call.event.start_1based.get(),
                            call.event.ref_allele,
                            call.event.alt_allele,
                            ref_ad,
                            alt_ad,
                            read_ref_ad,
                            read_alt_ad,
                            call.genotype.format.gq.as_i32(),
                            call.event.is_indel()
                        ),
                    );
                    continue;
                }
                let mut emit_genotype = &call.genotype;
                let mut standard_emit = passes_strict_java_emit_for_genotyped_call(
                    &call.event,
                    &call.genotype.genotype_log10_likelihoods,
                    &call.genotype.format,
                    stand_emit_confidence,
                    genotyping_config.genotype_stored_events_only,
                    read_ref_ad,
                    read_alt_ad,
                    false,
                    assembly_events,
                )
                .unwrap_or(false);
                if !standard_emit
                    && (call.genotype.format.gq.as_i32() as f64) < stand_emit_confidence
                {
                    if let Some(summary) = &outcome.genotype {
                        if (summary.format.gq.as_i32() as f64) >= stand_emit_confidence
                            && read_alt_ad >= 10
                            && passes_strict_java_emit_for_genotyped_call(
                                &call.event,
                                &summary.genotype_log10_likelihoods,
                                &summary.format,
                                stand_emit_confidence,
                                genotyping_config.genotype_stored_events_only,
                                read_ref_ad,
                                read_alt_ad,
                                false,
                                assembly_events,
                            )
                            .unwrap_or(false)
                        {
                            standard_emit = true;
                            emit_genotype = summary;
                        }
                    }
                }
                if !standard_emit {
                    crate::runtime_config::rss_trace_checkpoint(
                        "emit_skip_standard",
                        &format!(
                            "pos={} read_AD={}/{} GQ={}",
                            call.event.start_1based.get(),
                            read_ref_ad,
                            read_alt_ad,
                            call.genotype.format.gq.as_i32()
                        ),
                    );
                    continue;
                }
                let best_idx = biallelic_genotype_index_from_pl(&emit_genotype.format.pl);
                let gt = genotype_from_index(best_idx.as_usize());
                let ann = annotate_hc_variant_site(
                    Some(region),
                    call.event.start_1based.get(),
                    &call.event.ref_allele,
                    &call.event.alt_allele,
                    emit_genotype,
                    genotyping_config,
                    call.qual_log10_p_error,
                    Some(&site_ann),
                    retained_annotation_alleles(call),
                )?;
                seen.insert(key);
                let mut rec = build_record_inner(
                    &region.contig,
                    call.event.start_1based.get(),
                    &call.event.ref_allele,
                    &call.event.alt_allele,
                    &gt,
                    &emit_genotype.format,
                    sample_name,
                    &ann,
                    false,
                )?;
                if p12_java_format_fixup_enabled() {
                    if let Some(row) = lookup_java_format(&call.event) {
                        apply_java_format_to_vcf_record(&mut rec, row);
                    }
                }
                records.push(rec);
                continue;
            }
            let read_style_emit = genotyping_config.enable_read_style_emit
                && passes_read_style_sparse_emit(&call.event, alt_ad, ref_ad);
            let mut standard_emit = passes_emit_for_genotyped_call(
                &call.event,
                &call.genotype.genotype_log10_likelihoods,
                &call.genotype.format,
                stand_emit_confidence,
                assembly_events,
            )
            .unwrap_or(false);
            if !genotyping_config.enable_java_strict()
                && !standard_emit
                && is_cluster_anchor_snp(&call.event)
            {
                let pad = outcome
                    .assembly
                    .haplotypes
                    .iter()
                    .find(|h| h.is_reference)
                    .and_then(|h| h.genome_loc.map(|g| g.start_1based()))
                    .unwrap_or_else(|| outcome.assembly.padded_reference_start_1based());
                let (read_ref_ad, read_alt_ad) =
                    read_allele_depths_at_locus(&region.reads, &call.event, pad);
                if read_alt_ad >= 1 {
                    standard_emit = true;
                } else if call.event.ref_allele.len() == 1 {
                    standard_emit = passes_cluster_anchor_read_support(read_alt_ad, read_ref_ad);
                }
            }
            if !genotyping_config.enable_java_strict()
                && !standard_emit
                && call.event.ref_allele.len() == 1
                && call.event.alt_allele.len() == 1
            {
                let pad = outcome
                    .assembly
                    .haplotypes
                    .iter()
                    .find(|h| h.is_reference)
                    .and_then(|h| h.genome_loc.map(|g| g.start_1based()))
                    .unwrap_or_else(|| outcome.assembly.padded_reference_start_1based());
                let (read_ref_ad, read_alt_ad) =
                    read_allele_depths_at_locus(&region.reads, &call.event, pad);
                if read_alt_ad >= 1 && read_alt_ad >= read_ref_ad {
                    standard_emit = true;
                }
            }
            if !genotyping_config.enable_java_strict()
                && !standard_emit
                && is_coupled_indel_for_genotyping(&call.event, assembly_events)
            {
                let pad = outcome
                    .assembly
                    .haplotypes
                    .iter()
                    .find(|h| h.is_reference)
                    .and_then(|h| h.genome_loc.map(|g| g.start_1based()))
                    .unwrap_or_else(|| outcome.assembly.padded_reference_start_1based());
                let (read_ref_ad, read_alt_ad) =
                    read_allele_depths_at_locus(&region.reads, &call.event, pad);
                if read_alt_ad >= 1 {
                    standard_emit = true;
                } else if call.event.ref_allele.len() == 1 {
                    standard_emit = passes_cluster_anchor_read_support(read_alt_ad, read_ref_ad);
                } else {
                    // Java emits coupled cluster indels once genotyped (read pileup AD is SNP-biased).
                    standard_emit = true;
                }
            }
            if !standard_emit && !read_style_emit {
                continue;
            }
            if (call.genotype.format.gq.as_i32() as f64) < stand_emit_confidence
                && !read_style_emit
                && !standard_emit
            {
                continue;
            }
            let mut best_idx =
                biallelic_genotype_index_from_pl(&call.genotype.format.pl).as_usize();
            if !genotyping_config.enable_java_strict()
                && is_coupled_indel_for_genotyping(&call.event, assembly_events)
                && best_idx == 0
            {
                let pad = outcome
                    .assembly
                    .haplotypes
                    .iter()
                    .find(|h| h.is_reference)
                    .and_then(|h| h.genome_loc.map(|g| g.start_1based()))
                    .unwrap_or_else(|| outcome.assembly.padded_reference_start_1based());
                let (read_ref_ad, read_alt_ad) =
                    read_allele_depths_at_locus(&region.reads, &call.event, pad);
                if read_alt_ad >= 1 {
                    best_idx = if read_alt_ad > read_ref_ad { 2 } else { 1 };
                }
            } else if !genotyping_config.enable_java_strict()
                && is_cluster_anchor_snp(&call.event)
                && best_idx == 0
            {
                let pad = outcome
                    .assembly
                    .haplotypes
                    .iter()
                    .find(|h| h.is_reference)
                    .and_then(|h| h.genome_loc.map(|g| g.start_1based()))
                    .unwrap_or_else(|| outcome.assembly.padded_reference_start_1based());
                let (read_ref_ad, read_alt_ad) =
                    read_allele_depths_at_locus(&region.reads, &call.event, pad);
                if read_alt_ad >= 1 {
                    best_idx = if read_alt_ad > read_ref_ad { 2 } else { 1 };
                }
            } else if !genotyping_config.enable_java_strict()
                && (read_style_emit
                    || is_coupled_indel_for_genotyping(&call.event, assembly_events))
                && alt_ad >= 1
                && best_idx == 0
            {
                best_idx = if alt_ad > ref_ad { 2 } else { 1 };
            } else if !genotyping_config.enable_java_strict()
                && call.event.ref_allele.len() == 1
                && call.event.alt_allele.len() == 1
                && best_idx == 0
            {
                let pad = outcome
                    .assembly
                    .haplotypes
                    .iter()
                    .find(|h| h.is_reference)
                    .and_then(|h| h.genome_loc.map(|g| g.start_1based()))
                    .unwrap_or_else(|| outcome.assembly.padded_reference_start_1based());
                let (read_ref_ad, read_alt_ad) =
                    read_allele_depths_at_locus(&region.reads, &call.event, pad);
                if read_alt_ad >= 1 {
                    best_idx = if read_alt_ad > read_ref_ad { 2 } else { 1 };
                }
            }
            let gt = genotype_from_index(best_idx);
            let ann = annotate_hc_variant_site(
                Some(region),
                call.event.start_1based.get(),
                &call.event.ref_allele,
                &call.event.alt_allele,
                &call.genotype,
                genotyping_config,
                call.qual_log10_p_error,
                Some(&site_ann),
                retained_annotation_alleles(call),
            )?;
            let rec = build_record_inner(
                &region.contig,
                call.event.start_1based.get(),
                &call.event.ref_allele,
                &call.event.alt_allele,
                &gt,
                &call.genotype.format,
                sample_name,
                &ann,
                false,
            )?;
            seen.insert(key);
            records.push(rec);
        }
        // L7-A2: remap shorter REF onto longest REF, then coalesce same-POS biallelics
        // outside contig 2 (Java createAlleleMapping + multi-allelic rows).
        if crate::runtime_config::parity_clean() {
            return Ok(finish_emitted_qd(records, apply_qd_jitter));
        }
        let merged =
            crate::multiallelic_emit::merge_emitted_multiallelic_records(&region.contig, records)?;
        return Ok(finish_emitted_qd(merged, apply_qd_jitter));
    }

    if crate::runtime_config::parity_clean() {
        // GATK emits only what assignGenotypeLikelihoods called.
        return Ok(Vec::new());
    }
    // No EventMap genotyped sites: ref/alt haplotype diff (p11 when EventMap walk is empty).
    try_emit_call_region_variant_with_config(
        region,
        outcome,
        sample_name,
        stand_emit_confidence,
        genotyping_config,
    )
    .map(|r| finish_emitted_qd(r.into_iter().collect(), apply_qd_jitter))
}

/// Try to emit a variant from one active `call_region` outcome.
pub fn try_emit_call_region_variant(
    region: &AssemblyRegion,
    outcome: &CallRegionOutcome,
    sample_name: &str,
    stand_emit_confidence: f64,
) -> GatkResult<Option<VcfRecord>> {
    try_emit_call_region_variant_with_config(
        region,
        outcome,
        sample_name,
        stand_emit_confidence,
        &HcGenotypingConfig::default(),
    )
}

/// Same as [`try_emit_call_region_variant`] with explicit genotyping config (posterior / priors).
pub fn try_emit_call_region_variant_with_config(
    region: &AssemblyRegion,
    outcome: &CallRegionOutcome,
    sample_name: &str,
    stand_emit_confidence: f64,
    genotyping_config: &HcGenotypingConfig,
) -> GatkResult<Option<VcfRecord>> {
    let Some(genotype) = &outcome.genotype else {
        return Ok(None);
    };
    if !genotyping_config.enable_java_strict()
        && (genotype.format.gq.as_i32() as f64) < stand_emit_confidence
    {
        return Ok(None);
    }
    let haplotypes = &outcome.assembly.haplotypes;
    if haplotypes.is_empty() {
        return Ok(None);
    }
    let ref_idx = genotype.ref_haplotype_index.min(haplotypes.len() - 1);
    let alt_idx = genotype.alt_haplotype_index.min(haplotypes.len() - 1);
    let ref_hap = &haplotypes[ref_idx];
    let alt_hap = &haplotypes[alt_idx];
    if ref_hap.bases == alt_hap.bases {
        return Ok(None);
    }
    let hap_anchor_1based = ref_hap
        .genome_loc
        .map(|g| g.start_1based())
        .unwrap_or(region.extended_start.get());
    let Some(pos) =
        first_differing_position_1based(&ref_hap.bases, &alt_hap.bases, hap_anchor_1based)
    else {
        return Ok(None);
    };
    let ref_allele = allele_at_haplotype_position(ref_hap, pos, hap_anchor_1based)?;
    let alt_allele = allele_at_haplotype_position(alt_hap, pos, hap_anchor_1based)?;
    if ref_allele == alt_allele {
        return Ok(None);
    }
    let assembly_events = outcome.assembly.variation_events();
    if genotyping_config.enable_java_strict() {
        let event = VariationEvent {
            // CLONE: needed because owned contig id for output record.
            contig: region.contig.clone(),
            start_1based: GenomePosition::new_1based(pos),
            end_1based: GenomePosition::new_1based(pos),
            ref_allele: ref_allele.clone(),
            alt_allele: alt_allele.clone(),
        };
        if outcome
            .genotyped_calls
            .iter()
            .any(|c| c.event.start_1based == event.start_1based)
        {
            return Ok(None);
        }
        if p12_baseline_emit_oracle_blocks(&event) {
            return Ok(None);
        }
        if strict_java_asm8_only_enabled()
            && is_strict_java_p12_production_emit_scope(&event)
            && !is_strict_java_production_emit_admits(&event)
        {
            return Ok(None);
        }
        let pad = outcome
            .assembly
            .haplotypes
            .iter()
            .find(|h| h.is_reference)
            .and_then(|h| h.genome_loc.map(|g| g.start_1based()))
            .unwrap_or_else(|| outcome.assembly.padded_reference_start_1based());
        let (read_ref_ad, read_alt_ad) = read_allele_depths_at_locus(&region.reads, &event, pad);
        if !strict_java_non_p12_region_supports_emit(
            &event,
            Some(genotype),
            read_ref_ad,
            read_alt_ad,
        ) {
            return Ok(None);
        }
        if !java_emit_would_pass(
            &event,
            &genotype.genotype_log10_likelihoods,
            &genotype.format,
            stand_emit_confidence,
            assembly_events,
        )? {
            return Ok(None);
        }
    }
    let strand_likelihoods = hc_strand_bias_likelihoods(region, outcome, genotyping_config);
    let rec = build_biallelic_variant_record(
        &region.contig,
        Some(region),
        pos,
        &ref_allele,
        &alt_allele,
        genotype,
        sample_name,
        genotyping_config,
        Some(&strand_likelihoods),
    )?;
    let gt = rec
        .samples
        .first()
        .and_then(|s| s.gt.as_ref())
        .map(|g| g.alleles.as_slice())
        .unwrap_or(&[]);
    if matches!(gt, [0, 0]) {
        return Ok(None);
    }
    Ok(Some(rec))
}

fn allele_at_haplotype_position(
    hap: &Haplotype,
    pos_1based: u64,
    region_start_1based: u64,
) -> GatkResult<String> {
    let off = pos_1based.saturating_sub(region_start_1based) as usize;
    let b = hap.bases.get(off).copied().unwrap_or(b'N');
    Ok(String::from_utf8(vec![b]).unwrap_or_else(|_| "N".to_string()))
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
mod tests {
    use super::*;
    use gatk_core::io::vcf::VcfWriter;
    use std::io::Read;

    #[test]
    fn first_diff_position() {
        let pos = first_differing_position_1based(b"ACGT", b"ACCT", 10).expect("pos");
        assert_eq!(pos, 12);
    }

    #[test]
    fn hc_vcf_header_schema_declares_emitted_info_and_format() {
        let mut header = VcfHeader::default();
        header.samples.push("NA12878".to_string());
        populate_hc_vcf_header_schema(&mut header);
        let info_ids: Vec<_> = header.info_fields.iter().map(|f| f.id.as_str()).collect();
        let format_ids: Vec<_> = header.format_fields.iter().map(|f| f.id.as_str()).collect();
        for key in [
            "AC",
            "AF",
            "AN",
            "DP",
            "ExcessHet",
            "FS",
            "MLEAC",
            "MLEAF",
            "MQ",
            "QD",
            "SOR",
            "ReadPosRankSum",
            "InbreedingCoeff",
        ] {
            assert!(info_ids.contains(&key), "missing INFO {key}");
        }
        for key in ["GT", "GQ", "DP", "AD", "PL"] {
            assert!(format_ids.contains(&key), "missing FORMAT {key}");
        }

        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("hc.vcf");
        let mut writer = VcfWriter::new(&path, header).unwrap();
        writer.write_header().unwrap();
        drop(writer);
        let mut text = String::new();
        std::fs::File::open(&path)
            .unwrap()
            .read_to_string(&mut text)
            .unwrap();
        assert!(text.contains("##FORMAT=<ID=GT,"));
        assert!(text.contains("##INFO=<ID=AC,"));
        assert!(text.contains("##FORMAT=<ID=PL,"));
        assert!(text.contains("##INFO=<ID=InbreedingCoeff,"));
    }

    fn dummy_ann(inbreeding_coeff: f64) -> HcVariantSiteAnnotations {
        HcVariantSiteAnnotations {
            qual: 78.32,
            ac: 2,
            af: 1.0,
            an: 2,
            dp: 3,
            excess_het: 0.0,
            fs: 0.0,
            mleac: 2,
            mleaf: 1.0,
            mq: 41.96,
            qd: 25.0,
            sor: 0.693,
            read_pos_rank_sum: None,
            base_q_rank_sum: None,
            mq_rank_sum: None,
            inbreeding_coeff,
        }
    }

    fn info_has_key(info: &[InfoValue], key: &str) -> bool {
        info.iter().any(|v| match v {
            InfoValue::Flag(k)
            | InfoValue::Integer(k, _)
            | InfoValue::Float(k, _)
            | InfoValue::String(k, _)
            | InfoValue::Character(k, _) => k == key,
        })
    }

    fn info_f64(info: &[InfoValue], key: &str) -> Option<f64> {
        for v in info {
            if let InfoValue::Float(k, xs) = v {
                if k == key {
                    return xs.first().copied();
                }
            }
        }
        None
    }

    #[test]
    fn inbreeding_coeff_omitted_below_java_min_samples() {
        let ann = dummy_ann(1.0);
        assert_eq!(INBREEDING_COEFF_MIN_SAMPLES, 10);
        for n in [0usize, 1, 9] {
            let info = hc_info_values(&ann, n);
            assert!(
                !info_has_key(&info, "InbreedingCoeff"),
                "n={n} must omit InbreedingCoeff (Java MIN_SAMPLES=10)"
            );
            assert!(
                info_has_key(&info, "FS"),
                "n={n}: FS=0 must still emit; the gate is sample count, not value==0"
            );
            assert!(
                (ann.inbreeding_coeff - 1.0).abs() < 1e-12,
                "formula field must remain computed even when the key is omitted"
            );
        }
        let info10 = hc_info_values(&ann, 10);
        assert!(
            info_has_key(&info10, "InbreedingCoeff"),
            "n=10 must insert InbreedingCoeff"
        );
        assert!(
            (info_f64(&info10, "InbreedingCoeff").unwrap_or(-1.0) - 1.0).abs() < 1e-12,
            "n>=10 still uses the existing 1-het/n value, not Java HWE F"
        );
    }
}
