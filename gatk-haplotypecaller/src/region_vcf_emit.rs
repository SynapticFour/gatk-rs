//! Emit VCF variant records from a `call_region` outcome (production path): exactly the calls
//! made by `assignGenotypeLikelihoods` (`gatk_genotyping`), plus the HC site annotations.
//! See `docs/ARCHITECTURE.md` stage 11.

#![warn(clippy::unwrap_used, clippy::expect_used)]

use crate::assembly_region_iterator::AssemblyRegion;
use crate::engine::CallRegionOutcome;
use crate::genotyping::{
    best_pl_index, biallelic_genotype_index_from_pl, canonicalize_format_keys,
    diploid_genotype_alleles_from_pl_index,
};

fn vcf_emit_key(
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
use crate::hc_genotyping_engine::{GenotypedSiteCall, HcGenotypingConfig, RegionGenotypeResult};
use crate::variant_site_hc_annotations::{
    annotate_hc_variant_site, HcStrandBiasLikelihoods, HcVariantSiteAnnotations,
};
use gatk_common::GatkResult;
use gatk_core::io::vcf::{
    FormatField, Genotype, InfoField, InfoValue, SampleData, VcfHeader, VcfRecord,
};

/// Pipeline id written to VCF header (`GATK_RS_HC_PIPELINE`).
pub const HC_PIPELINE_ASSEMBLY_REGION_V1: &str = "assembly-region-v1";
pub const HC_PIPELINE_SCAFFOLD: &str = "scaffold-v1";

/// Header of `-ERC GVCF` output: the HC schema plus the reference-confidence lines
/// (`ReferenceConfidenceModel.getVCFHeaderLines`, `GVCFWriter` band lines, raw MQ, SB).
/// `gvcf_bands`: the `GVCFWriter` band lines (GVCF; not BP_RESOLUTION).
pub fn populate_hc_gvcf_header_schema(header: &mut VcfHeader, gvcf_bands: bool) {
    populate_hc_vcf_header_schema(header);
    let int_info = |id: &str, number: &str, ty: &str, desc: &str| InfoField {
        id: id.to_string(),
        number: number.to_string(),
        type_field: ty.to_string(),
        description: desc.to_string(),
        source: None,
        version: None,
    };
    header.info_fields.retain(|f| {
        !matches!(
            f.id.as_str(),
            "AC" | "AF" | "AN" | "FS" | "MQ" | "QD" | "SOR"
        )
    });
    header.info_fields.push(int_info(
        "END",
        "1",
        "Integer",
        "Stop position of the interval",
    ));
    header.info_fields.push(int_info(
        "RAW_MQandDP",
        "2",
        "Integer",
        "Raw data (sum of squared MQ and total depth) for improved RMS Mapping Quality calculation. Incompatible with deprecated RAW_MQ formulation.",
    ));
    let fmt = |id: &str, number: &str, ty: &str, desc: &str| FormatField {
        id: id.to_string(),
        number: number.to_string(),
        type_field: ty.to_string(),
        description: desc.to_string(),
    };
    header.format_fields.push(fmt(
        "MIN_DP",
        "1",
        "Integer",
        "Minimum DP observed within the GVCF block",
    ));
    header.format_fields.push(fmt(
        "SB",
        "4",
        "Integer",
        "Per-sample component statistics which comprise the Fisher's Exact Test to detect strand bias.",
    ));
    header.format_fields.push(fmt(
        "PGT",
        "1",
        "String",
        "Physical phasing haplotype information, describing how the alternate alleles are phased in relation to one another; will always be heterozygous and is not intended to describe called alleles",
    ));
    header.format_fields.push(fmt(
        "PID",
        "1",
        "String",
        "Physical phasing ID information, where each unique ID within a given sample (but not across samples) connects records within a phasing group",
    ));
    header.format_fields.push(fmt(
        "PS",
        "1",
        "Integer",
        "Phasing set (typically the position of the first variant in the set)",
    ));
    header.other_headers.push((
        "ALT".to_string(),
        "<ID=NON_REF,Description=\"Represents any possible alternative allele not already represented at this location by REF and ALT\">".to_string(),
    ));
    if !gvcf_bands {
        return;
    }
    let bands = crate::reference_confidence_model::default_gvcf_gq_bands();
    let mut last = 0;
    for &b in bands.iter().chain(std::iter::once(&100)) {
        header.other_headers.push((
            format!("GVCFBlock{last}-{b}"),
            format!("minGQ={last}(inclusive),maxGQ={b}(exclusive)"),
        ));
        last = b;
    }
}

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
        decisions: None,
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
            decisions: call
                .gatk_annotation
                .as_ref()
                .map(|a| a.decisions.as_slice()),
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
            decisions: call
                .gatk_annotation
                .as_ref()
                .map(|a| a.decisions.as_slice()),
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
) -> GatkResult<Vec<VcfRecord>> {
    try_emit_call_region_variants_with_config(
        region,
        outcome,
        sample_name,
        &HcGenotypingConfig::default(),
    )
}

/// Same as [`try_emit_call_region_variants`] with explicit genotyping config.
pub fn try_emit_call_region_variants_with_config(
    region: &AssemblyRegion,
    outcome: &CallRegionOutcome,
    sample_name: &str,
    genotyping_config: &HcGenotypingConfig,
) -> GatkResult<Vec<VcfRecord>> {
    try_emit_call_region_variants_inner(region, outcome, sample_name, genotyping_config, true)
}

/// Emit variants with **raw** QUAL/depth in `QD` (no `fixTooHighQD`).
///
/// Production VCF merge applies the Java process-global jitter in genomic order.
pub(crate) fn try_emit_call_region_variants_raw_qd(
    region: &AssemblyRegion,
    outcome: &CallRegionOutcome,
    sample_name: &str,
) -> GatkResult<Vec<VcfRecord>> {
    try_emit_call_region_variants_inner(
        region,
        outcome,
        sample_name,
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

/// GVCF variant records (`-ERC GVCF`): one per call of `outcome.genotyped_calls`, in order.
///
/// `filterReferenceConfidenceAnnotations` drops ChromosomeCounts, FisherStrand,
/// StrandOddsRatio and QualByDepth and adds StrandBiasBySample; the reducible
/// RMSMappingQuality is written raw (`RAW_MQandDP`).
pub(crate) fn emit_gvcf_call_records(
    region: &AssemblyRegion,
    outcome: &CallRegionOutcome,
) -> GatkResult<Vec<VcfRecord>> {
    let genotyping_config = HcGenotypingConfig::default();
    let strand_likelihoods = hc_strand_bias_likelihoods(region, outcome, &genotyping_config);
    let mut out = Vec::with_capacity(outcome.genotyped_calls.len());
    for call in &outcome.genotyped_calls {
        let (mut rec, gt) =
            build_call_record(region, call, &strand_likelihoods, &genotyping_config)?;
        shape_gvcf_call_record(&mut rec, &gt, call);
        out.push(rec);
    }
    Ok(out)
}

const GVCF_VARIANT_INFO_KEYS: [&str; 7] = [
    "BaseQRankSum",
    "DP",
    "ExcessHet",
    "MLEAC",
    "MLEAF",
    "MQRankSum",
    "ReadPosRankSum",
];

fn shape_gvcf_call_record(rec: &mut VcfRecord, gt: &Genotype, call: &GenotypedSiteCall) {
    rec.info
        .retain(|v| GVCF_VARIANT_INFO_KEYS.contains(&info_key(v)));
    let ev = call.gatk_annotation.as_ref();
    if let Some(ev) = ev {
        // `annotateRawData` returns nothing without evidence.
        if ev.info_dp > 0 {
            rec.info.push(InfoValue::String(
                "RAW_MQandDP".to_string(),
                vec![format!("{},{}", ev.mq_raw.0, ev.mq_raw.1)],
            ));
        }
    }
    rec.info.sort_by(|a, b| info_key(a).cmp(info_key(b)));
    rec.filter = vec![".".to_string()];
    let called = gt.alleles.iter().all(|&a| a >= 0);
    // `Coverage`: no INFO/DP without evidence.
    rec.info
        .retain(|v| !(info_key(v) == "DP" && matches!(v, InfoValue::Integer(_, xs) if xs == &[0])));
    if !called {
        // A no-call: `ExcessHet` counts no called genotype (sampleCount 0, empty map), and
        // `DepthPerAlleleBySample` / `DepthPerSampleHC` skip `!g.isCalled()`; no GQ either.
        rec.info.retain(|v| info_key(v) != "ExcessHet");
    }
    // htsjdk writes GT first, then the remaining keys sorted.
    let base_keys: &[&str] = if called {
        &["GT", "AD", "DP", "GQ"]
    } else {
        &["GT"]
    };
    rec.format = base_keys.iter().map(|s| (*s).to_string()).collect();
    if let Some(ph) = ev.and_then(|e| e.phase.as_ref()) {
        rec.format.extend(["PGT".to_string(), "PID".to_string()]);
        rec.format.push("PL".to_string());
        rec.format.push("PS".to_string());
        for sample in &mut rec.samples {
            sample.other.push(("PGT".to_string(), ph.gt.to_string()));
            sample.other.push(("PID".to_string(), ph.id.clone()));
            sample.other.push(("PS".to_string(), ph.set.to_string()));
        }
    } else {
        rec.format.push("PL".to_string());
    }
    if called {
        if let Some(ev) = ev {
            rec.format.push("SB".to_string());
            let sb = ev
                .sb
                .iter()
                .map(i32::to_string)
                .collect::<Vec<_>>()
                .join(",");
            for sample in &mut rec.samples {
                sample.other.push(("SB".to_string(), sb.clone()));
            }
        }
    }
}

/// One call's record with the VCF-mode annotation set and its genotype.
fn build_call_record(
    region: &AssemblyRegion,
    call: &GenotypedSiteCall,
    strand_likelihoods: &HcStrandBiasLikelihoods<'_>,
    genotyping_config: &HcGenotypingConfig,
) -> GatkResult<(VcfRecord, Genotype)> {
    let site_ann = annotation_likelihoods_for_call(call, strand_likelihoods);
    let n_alleles = 2 + call.extra_alt_alleles.len();
    let called = call.gatk_annotation.as_ref().map_or(true, |a| a.is_called);
    let gt = if called {
        let best = best_pl_index(&call.genotype.format.pl);
        Genotype {
            alleles: diploid_genotype_alleles_from_pl_index(n_alleles, best),
            phased: false,
        }
    } else {
        // `makeGenotypeCall`: uninformative likelihoods → no-call, no GQ.
        Genotype {
            alleles: vec![-1, -1],
            phased: false,
        }
    };
    let mut gt = gt;
    if let Some(ph) = call.gatk_annotation.as_ref().and_then(|a| a.phase.as_ref()) {
        // `phaseVC`: phased; a het genotype is reversed when the allele at the group's alt
        // index is not the site-specific alternate.
        let allele_str = |i: i32| -> &str {
            match i {
                0 => call.event.ref_allele.as_str(),
                1 => call.event.alt_allele.as_str(),
                k if k > 1 => call
                    .extra_alt_alleles
                    .get(k as usize - 2)
                    .map_or("", String::as_str),
                _ => "",
            }
        };
        let is_het = gt.alleles.len() == 2
            && gt.alleles.iter().all(|&a| a >= 0)
            && gt.alleles[0] != gt.alleles[1];
        if is_het {
            let a = allele_str(gt.alleles[ph.alt_allele_index]);
            let site_specific = gt.alleles[ph.alt_allele_index] != 0
                && a != crate::hc_genotyping_engine::gatk_genotyping::NON_REF
                && a != crate::hc_genotyping_engine::gatk_genotyping::SPAN_DEL;
            if !site_specific {
                gt.alleles.reverse();
            }
        }
        gt.phased = true;
    }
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
    let mut rec = build_record_inner(
        &region.contig,
        call.event.start_1based.get(),
        &call.event.ref_allele,
        &call.event.alt_allele,
        &gt,
        &call.genotype.format,
        "",
        &ann,
        false,
    )?;
    if !called {
        for sample in &mut rec.samples {
            sample.gq = None;
        }
    }
    rec.alternate.extend(call.extra_alt_alleles.iter().cloned());
    set_allele_count_info(&mut rec, &gt, &call.mle_ac);
    set_depth_info(&mut rec, &gt, call, ann.qual);
    Ok((rec, gt))
}

fn try_emit_call_region_variants_inner(
    region: &AssemblyRegion,
    outcome: &CallRegionOutcome,
    sample_name: &str,
    genotyping_config: &HcGenotypingConfig,
    apply_qd_jitter: bool,
) -> GatkResult<Vec<VcfRecord>> {
    let _prof = crate::hc_profile::begin(crate::hc_profile::Stage::VcfEmission);
    // GATK emits exactly what `assignGenotypeLikelihoods` called (`gatk_genotyping`):
    // alleles, PL/GQ/AD and QUAL are final; GT is the first maximum of the subset
    // likelihoods (= first minimum PL).
    if outcome.genotyped_calls.is_empty() {
        return Ok(Vec::new());
    }
    let strand_likelihoods = hc_strand_bias_likelihoods(region, outcome, genotyping_config);
    let mut records = Vec::new();
    let mut seen = std::collections::BTreeSet::new();
    for call in &outcome.genotyped_calls {
        let key = vcf_emit_key(
            &region.contig,
            call.event.start_1based.get(),
            &call.event.ref_allele,
            &call.event.alt_allele,
        );
        if !seen.insert(key) {
            continue;
        }
        let _ = sample_name;
        let (rec, _gt) = build_call_record(region, call, &strand_likelihoods, genotyping_config)?;
        records.push(rec);
    }
    Ok(finish_emitted_qd(records, apply_qd_jitter))
}

/// INFO DP (`Coverage`) and MQ (`RMSMappingQuality`) from the call's annotation evidence, QD
/// (`QualByDepth`) from the emitted genotype (all alleles, not only the first ALT).
fn set_depth_info(rec: &mut VcfRecord, gt: &Genotype, call: &GenotypedSiteCall, qual: f64) {
    if let Some(ev) = call.gatk_annotation.as_ref() {
        set_info(rec, InfoValue::Integer("DP".to_string(), vec![ev.info_dp]));
        match ev.mq {
            Some(mq) => set_info(rec, InfoValue::Float("MQ".to_string(), vec![mq])),
            None => rec.info.retain(|v| info_key(v) != "MQ"),
        }
    }
    let depth = qual_by_depth_depth(gt, &call.genotype.format, call.gatk_annotation.as_ref());
    if depth > 0 {
        set_info(
            rec,
            InfoValue::Float("QD".to_string(), vec![qual / depth as f64]),
        );
    } else {
        // `QualByDepth.annotate` returns no QD when the depth is 0.
        rec.info.retain(|v| info_key(v) != "QD");
    }
    // htsjdk writes INFO attributes in key order.
    rec.info.sort_by(|a, b| info_key(a).cmp(info_key(b)));
}

fn info_key(v: &InfoValue) -> &str {
    match v {
        InfoValue::Flag(k)
        | InfoValue::Integer(k, _)
        | InfoValue::Float(k, _)
        | InfoValue::String(k, _)
        | InfoValue::Character(k, _) => k,
    }
}

/// GATK `QualByDepth.getDepth` for one sample: het / hom-var genotypes only; AD sum, with the
/// AD-restricted depth winning when more than one read supports a non-reference allele;
/// without AD the sample's evidence count (`likelihoods.sampleEvidenceCount`).
fn qual_by_depth_depth(
    gt: &Genotype,
    format: &crate::genotyping::GenotypeFormatFields,
    evidence: Option<&crate::hc_genotyping_engine::gatk_genotyping::GatkCallAnnotationEvidence>,
) -> i32 {
    let called: Vec<i32> = gt.alleles.iter().copied().filter(|&a| a >= 0).collect();
    let is_het = called.len() == 2 && called[0] != called[1];
    let is_hom_var = called.len() == 2 && called[0] == called[1] && called[0] > 0;
    if !is_het && !is_hom_var {
        return 0;
    }
    if !format.ad.is_empty() {
        let total: i32 = format.ad.iter().map(|d| d.as_i32()).sum();
        if total != 0 {
            // `if (totalADdepth - AD[0] > 1) ADrestrictedDepth += totalADdepth;
            //  standardDepth += totalADdepth;` — both are the AD sum for one sample.
            return total;
        }
    }
    evidence.map(|e| e.info_dp).unwrap_or(0)
}

fn set_info(rec: &mut VcfRecord, value: InfoValue) {
    let key = info_key(&value).to_string();
    if let Some(slot) = rec.info.iter_mut().find(|v| info_key(v) == key) {
        *slot = value;
    } else {
        rec.info.push(value);
    }
}

/// AC/AF/AN (`VariantContextUtils.calculateChromosomeCounts`) and MLEAC/MLEAF
/// (`GenotypingEngine.composeCallAttributes`) with one value per ALT.
fn set_allele_count_info(rec: &mut VcfRecord, gt: &Genotype, mle_ac: &[i32]) {
    let n_alt = rec.alternate.len();
    let called: Vec<usize> = gt
        .alleles
        .iter()
        .filter(|&&a| a >= 0)
        .map(|&a| a as usize)
        .collect();
    let an = called.len() as i32;
    let ac: Vec<i32> = (1..=n_alt)
        .map(|i| called.iter().filter(|&&a| a == i).count() as i32)
        .collect();
    let af: Vec<f64> = ac
        .iter()
        .map(|&c| if an > 0 { c as f64 / an as f64 } else { 0.0 })
        .collect();
    let mle: Vec<i32> = if mle_ac.len() == n_alt {
        mle_ac.to_vec()
    } else {
        ac.clone()
    };
    let mleaf: Vec<f64> = mle
        .iter()
        // `calculateMLEAlleleFrequencies`: `Math.min(1.0, (double) AC / AN)`, NaN for AN 0.
        .map(|&c| {
            let f = c as f64 / an as f64;
            // Rust's `f64::min` drops a NaN operand; Java's `Math.min` keeps it.
            if f.is_nan() {
                f
            } else {
                f.min(1.0)
            }
        })
        .collect();
    for v in &mut rec.info {
        match v {
            InfoValue::Integer(id, xs) if id == "AC" => *xs = ac.clone(),
            InfoValue::Integer(id, xs) if id == "AN" => *xs = vec![an],
            InfoValue::Integer(id, xs) if id == "MLEAC" => *xs = mle.clone(),
            InfoValue::Float(id, xs) if id == "AF" => *xs = af.clone(),
            InfoValue::Float(id, xs) if id == "MLEAF" => *xs = mleaf.clone(),
            _ => {}
        }
    }
}

/// INFO doubles as GATK writes them: annotation-specific `String.format` patterns, and
/// htsjdk `formatVCFDouble` for plain Double attributes (AF, MLEAF).
///
/// Runs when the record is written, after `fixTooHighQD` (which needs the raw double).
pub fn format_info_like_gatk(rec: &mut VcfRecord) {
    use crate::java_number_format::{format_vcf_double, java_fixed};
    for v in &mut rec.info {
        if let InfoValue::Float(id, xs) = v {
            let f: Box<dyn Fn(f64) -> String> = match id.as_str() {
                "QD" | "MQ" => Box::new(|x| java_fixed(x, 2)),
                "FS" | "SOR" | "BaseQRankSum" | "MQRankSum" | "ReadPosRankSum"
                | "ClippingRankSum" => Box::new(|x| java_fixed(x, 3)),
                "ExcessHet" | "InbreedingCoeff" => Box::new(|x| java_fixed(x, 4)),
                _ => Box::new(format_vcf_double),
            };
            let strs: Vec<String> = xs.iter().map(|&x| f(x)).collect();
            *v = InfoValue::String(std::mem::take(id), strs);
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
mod tests {
    use super::*;
    use gatk_core::io::vcf::VcfWriter;
    use std::io::Read;

    #[test]
    fn no_call_mleaf_is_nan_like_java() {
        let mut rec = VcfRecord {
            chromosome: "20".to_string(),
            position: 100,
            id: ".".to_string(),
            reference: "C".to_string(),
            alternate: vec!["CT".to_string(), "<NON_REF>".to_string()],
            quality: None,
            filter: vec![".".to_string()],
            info: vec![
                InfoValue::Integer("MLEAC".to_string(), vec![0, 0]),
                InfoValue::Float("MLEAF".to_string(), vec![0.0, 0.0]),
            ],
            format: Vec::new(),
            samples: Vec::new(),
        };
        let gt = Genotype {
            alleles: vec![-1, -1],
            phased: false,
        };
        set_allele_count_info(&mut rec, &gt, &[0, 0]);
        format_info_like_gatk(&mut rec);
        let mleaf = rec.info.iter().find(|v| info_key(v) == "MLEAF").unwrap();
        assert!(matches!(mleaf, InfoValue::String(_, xs) if xs == &["NaN", "NaN"]));
    }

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
