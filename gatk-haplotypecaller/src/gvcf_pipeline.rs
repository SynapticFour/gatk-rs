//! C19: HaplotypeCaller `-ERC GVCF` on the reference-confidence model.
//!
//! Java `HaplotypeCallerEngine.callRegion` in reference-confidence mode returns, per region,
//! one record for every position of its span: either a variant call or a reference-model site
//! (`ReferenceConfidenceModel.calculateRefConfidence`). `GVCFWriter` folds the hom-ref sites
//! into GQ-band blocks (`GVCFBlockCombiner`). This module produces the per-region record
//! stream and renders blocks and calls as VCF records.

#![warn(clippy::unwrap_used, clippy::expect_used)]

use crate::assembly_region_finalize::{
    clip_finalized_reads_in_place, finalize_region_reads_for_assembly,
    gatk_min_tail_quality_for_assembly,
};
use crate::assembly_region_iterator::AssemblyRegion;
use crate::engine::{CallRegionArgs, HaplotypeCallerEngine, RegionCall};
use crate::read_assembly_filter::passes_assembly_read;
use crate::reference_confidence_model::{
    calculate_ref_confidence, GvcfBlockCombiner, GvcfOutput, HomRefBlock, RcmRecord, RefModelSite,
};
use crate::walker::GATK_DEFAULT_ASSEMBLY_REGION_PADDING;
use gatk_common::{GatkError, GatkResult};
use gatk_core::io::vcf::{Genotype, InfoValue, SampleData, VcfRecord};
use gatk_core::reference::{ReferenceWindowCache, SequenceDictionary};
use rust_htslib::bam::Record;
use std::path::Path;

/// Diploid (`HomoSapiensConstants.DEFAULT_PLOIDY`).
const PLOIDY: usize = 2;

/// One `calculateRefConfidence` input: the region span, its padded span and the evidence.
struct RcmSpan {
    span: (u64, u64),
    padded: (u64, u64),
    reads: Vec<Record>,
}

/// What one region hands to the `GVCFWriter`, in order.
#[derive(Debug, Clone)]
pub(crate) enum GvcfItem {
    Site(RefModelSite),
    Call {
        start: u64,
        end: u64,
        record: VcfRecord,
    },
}

/// `filterNonPassingReads` on finalized reads.
fn filter_non_passing(reads: &mut Vec<Record>, args: &CallRegionArgs) {
    reads.retain(|r| passes_assembly_read(r, &args.read_filter));
}

/// `AssemblyRegion.trim(span, padding)` on the region's finalized reads.
fn flank(
    region: &AssemblyRegion,
    dict: &SequenceDictionary,
    finalized: &[Record],
    span: (u64, u64),
) -> RcmSpan {
    let contig_len = dict
        .contig(&region.contig)
        .map(|c| c.length)
        .unwrap_or(u64::MAX);
    let pad = u64::from(GATK_DEFAULT_ASSEMBLY_REGION_PADDING);
    let expanded = (
        span.0.saturating_sub(pad).max(1),
        (span.1 + pad).min(contig_len),
    );
    let padded = (
        expanded.0.max(region.extended_start.get()),
        expanded.1.min(region.extended_end.get()),
    );
    let span = (span.0.max(region.start.get()), span.1.min(region.end.get()));
    let mut shell = region.clone();
    shell.reads.clear();
    shell.start = crate::genome_loc::GenomePosition::new_1based(span.0);
    shell.end = crate::genome_loc::GenomePosition::new_1based(span.1);
    shell.extended_start = crate::genome_loc::GenomePosition::new_1based(padded.0);
    shell.extended_end = crate::genome_loc::GenomePosition::new_1based(padded.1);
    let mut reads = finalized.to_vec();
    clip_finalized_reads_in_place(&mut reads, &shell);
    RcmSpan {
        span,
        padded,
        reads,
    }
}

/// `referenceModelForNoVariation` over `region` with reads already finalized.
fn no_variation_span(
    region: &AssemblyRegion,
    mut finalized: Vec<Record>,
    args: &CallRegionArgs,
) -> RcmSpan {
    filter_non_passing(&mut finalized, args);
    RcmSpan {
        span: (region.start.get(), region.end.get()),
        padded: (region.extended_start.get(), region.extended_end.get()),
        reads: finalized,
    }
}

/// `calculateRefConfidence` for one span; calls starting in the span are taken from
/// `call_records` (by index into `calls`).
fn push_ref_confidence(
    contig: &str,
    dict: &SequenceDictionary,
    ref_cache: &mut ReferenceWindowCache,
    s: &RcmSpan,
    calls: &[(u64, u64)],
    call_records: &mut [Option<VcfRecord>],
    out: &mut Vec<GvcfItem>,
) -> GatkResult<()> {
    if s.span.0 > s.span.1 {
        return Ok(());
    }
    let ref_bases = ref_cache
        .get_interval_bytes(dict, contig, s.padded.0, s.padded.1)?
        .to_vec();
    let reads: Vec<&Record> = s.reads.iter().collect();
    for rec in calculate_ref_confidence(PLOIDY, &ref_bases, s.padded.0, s.span, &reads, calls) {
        match rec {
            RcmRecord::Site(site) => out.push(GvcfItem::Site(site)),
            RcmRecord::Call(i) => {
                // `results.add(overlappingSite)`: the same call may be returned again only
                // for an identical start, which `calculateRefConfidence` cannot produce.
                let record = call_records[i].take().ok_or_else(|| {
                    GatkError::generic("GVCF: variant call emitted twice by the reference model")
                })?;
                out.push(GvcfItem::Call {
                    start: calls[i].0,
                    end: calls[i].1,
                    record,
                });
            }
        }
    }
    Ok(())
}

/// `HaplotypeCallerEngine.callRegion` in reference-confidence mode.
pub(crate) fn gvcf_region_items(
    region: &mut AssemblyRegion,
    dict: &SequenceDictionary,
    reference_fasta: &Path,
    ref_cache: &mut ReferenceWindowCache,
    args: &CallRegionArgs,
) -> GatkResult<Vec<GvcfItem>> {
    let contig = region.contig.clone();
    let mut out = Vec::new();
    // `!region.isActive()` and `givenAlleles.isEmpty() && region.size() == 0`:
    // `referenceModelForNoVariation(region, true)` finalizes the region first.
    if !region.is_active || (args.given_alleles.is_empty() && region.reads.is_empty()) {
        let finalized = finalize_region_reads_for_assembly(
            &region.reads,
            region,
            true,
            gatk_min_tail_quality_for_assembly(10),
            false,
        );
        let s = no_variation_span(region, finalized, args);
        push_ref_confidence(&contig, dict, ref_cache, &s, &[], &mut [], &mut out)?;
        return Ok(out);
    }
    match HaplotypeCallerEngine::call_region_with_kind(region, dict, reference_fasta, args)? {
        RegionCall::NoVariation { finalized_reads } => {
            let s = no_variation_span(region, finalized_reads, args);
            push_ref_confidence(&contig, dict, ref_cache, &s, &[], &mut [], &mut out)?;
        }
        RegionCall::Called { outcome, gvcf } => {
            let ctx = gvcf.ok_or_else(|| {
                GatkError::generic("GVCF: callRegion ran without reference-confidence context")
            })?;
            let contains_calls = outcome
                .genotyped_calls
                .iter()
                .any(|c| c.gatk_annotation.as_ref().is_some_and(|a| a.is_called));
            if !contains_calls {
                let s = no_variation_span(region, ctx.region_finalized_reads, args);
                push_ref_confidence(&contig, dict, ref_cache, &s, &[], &mut [], &mut out)?;
                return Ok(out);
            }
            let records = crate::region_vcf_emit::emit_gvcf_call_records(region, &outcome)?;
            let calls: Vec<(u64, u64)> = outcome
                .genotyped_calls
                .iter()
                .map(|c| (c.event.start_1based.get(), c.event.end_1based.get()))
                .collect();
            let mut call_records: Vec<Option<VcfRecord>> = records.into_iter().map(Some).collect();
            let (vs, ve) = ctx.genotyping_span;
            if region.start.get() < vs {
                let mut s = flank(
                    region,
                    dict,
                    &ctx.region_finalized_reads,
                    (region.start.get(), vs - 1),
                );
                filter_non_passing(&mut s.reads, args);
                push_ref_confidence(&contig, dict, ref_cache, &s, &[], &mut [], &mut out)?;
            }
            let evidence: Vec<Record> = outcome
                .likelihood_evidence_read_indices()
                .into_iter()
                .map(|i| (*outcome.genotyping_reads[i]).clone())
                .collect();
            let core = RcmSpan {
                span: ctx.genotyping_span,
                padded: ctx.genotyping_padded_span,
                reads: evidence,
            };
            push_ref_confidence(
                &contig,
                dict,
                ref_cache,
                &core,
                &calls,
                &mut call_records,
                &mut out,
            )?;
            if ve < region.end.get() {
                let mut s = flank(
                    region,
                    dict,
                    &ctx.region_finalized_reads,
                    (ve + 1, region.end.get()),
                );
                filter_non_passing(&mut s.reads, args);
                push_ref_confidence(&contig, dict, ref_cache, &s, &[], &mut [], &mut out)?;
            }
        }
    }
    Ok(out)
}

/// `GVCFWriter` (GVCF: blocks and calls in input order) or, for BP_RESOLUTION, the plain
/// writer (every reference-model site as its own record).
pub(crate) struct GvcfRecordStream {
    combiner: GvcfBlockCombiner<VcfRecord>,
    bp_resolution: bool,
}

impl GvcfRecordStream {
    pub(crate) fn new(bp_resolution: bool) -> Self {
        Self {
            combiner: GvcfBlockCombiner::new(
                &crate::reference_confidence_model::default_gvcf_gq_bands(),
            ),
            bp_resolution,
        }
    }

    pub(crate) fn submit(
        &mut self,
        contig: &str,
        items: Vec<GvcfItem>,
        emit: &mut dyn FnMut(VcfRecord) -> GatkResult<()>,
    ) -> GatkResult<()> {
        if self.bp_resolution {
            for item in items {
                emit(match item {
                    GvcfItem::Site(site) => site_record(contig, &site),
                    GvcfItem::Call { record, .. } => record,
                })?;
            }
            return Ok(());
        }
        for item in items {
            match item {
                GvcfItem::Site(site) => self.combiner.submit_site(contig, &site, PLOIDY),
                GvcfItem::Call { start, end, record } => {
                    self.combiner.submit_record(contig, start, end, record)
                }
            }
        }
        for o in self.combiner.take_finalized() {
            emit(render(o))?;
        }
        Ok(())
    }

    pub(crate) fn finish(
        self,
        emit: &mut dyn FnMut(VcfRecord) -> GatkResult<()>,
    ) -> GatkResult<()> {
        for o in self.combiner.finish() {
            emit(render(o))?;
        }
        Ok(())
    }
}

fn render(o: GvcfOutput<VcfRecord>) -> VcfRecord {
    match o {
        GvcfOutput::Record(r) => r,
        GvcfOutput::Block(b) => block_record(&b),
    }
}

/// `makeReferenceConfidenceVariantContext` as written without block compression.
fn site_record(contig: &str, site: &RefModelSite) -> VcfRecord {
    VcfRecord {
        chromosome: contig.to_string(),
        position: site.position_1based,
        id: ".".to_string(),
        reference: (site.ref_base as char).to_string(),
        alternate: vec![crate::hc_genotyping_engine::gatk_genotyping::NON_REF.to_string()],
        quality: None,
        filter: vec![".".to_string()],
        info: Vec::new(),
        format: ["GT", "AD", "DP", "GQ", "PL"]
            .iter()
            .map(|s| (*s).to_string())
            .collect(),
        samples: vec![SampleData {
            gt: Some(Genotype {
                alleles: vec![0; PLOIDY],
                phased: false,
            }),
            gq: Some(f64::from(site.gq)),
            dp: Some(site.dp.max(0) as u32),
            ad: Some(site.ad.iter().map(|&d| d.max(0) as u32).collect()),
            pl: Some(site.pls.iter().map(|&p| p.max(0) as u32).collect()),
            other: Vec::new(),
        }],
    }
}

/// `HomRefBlock.toVariantContext` (`floorBlocks = false`).
fn block_record(b: &HomRefBlock) -> VcfRecord {
    VcfRecord {
        chromosome: b.contig.clone(),
        position: b.start,
        id: ".".to_string(),
        reference: (b.ref_base as char).to_string(),
        alternate: vec![crate::hc_genotyping_engine::gatk_genotyping::NON_REF.to_string()],
        quality: None,
        filter: vec![".".to_string()],
        info: vec![InfoValue::Integer("END".to_string(), vec![b.end as i32])],
        format: ["GT", "DP", "GQ", "MIN_DP", "PL"]
            .iter()
            .map(|s| (*s).to_string())
            .collect(),
        samples: vec![SampleData {
            gt: Some(Genotype {
                alleles: vec![0; b.ploidy],
                phased: false,
            }),
            gq: Some(f64::from(b.min_gq())),
            dp: Some(b.median_dp().max(0) as u32),
            ad: None,
            pl: Some(b.min_pls().iter().map(|&p| p.max(0) as u32).collect()),
            other: vec![("MIN_DP".to_string(), b.min_dp().to_string())],
        }],
    }
}
