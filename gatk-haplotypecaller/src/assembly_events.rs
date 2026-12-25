//! Assembly variation events as GATK builds them: `AssemblyResultSet.regenerateVariationEvents`
//! (`EventMap.buildEventMapsForHaplotypes` over all haplotypes, union of their events).

use crate::assembly_result_set::AssemblyResultSet;
use crate::event_map::{collect_variation_events, VariationEvent};
use crate::haplotype::Haplotype;
use crate::haplotype_cigar::{
    calculate_haplotype_cigar_for_assembly_with_offset, calculate_haplotype_cigar_with_strategy,
};
use crate::smith_waterman::{SwOverhangStrategy, SwParameters};

/// Mark the first haplotype as reference when none is (the trimmed set always carries one).
pub fn ensure_reference_haplotype(haplotypes: &mut [Haplotype]) {
    if haplotypes.is_empty() || haplotypes.iter().any(|h| h.is_reference) {
        return;
    }
    haplotypes[0].is_reference = true;
}

/// Same start, REF and ALT.
pub(crate) fn events_match(a: &VariationEvent, b: &VariationEvent) -> bool {
    a.start_1based == b.start_1based && a.ref_allele == b.ref_allele && a.alt_allele == b.alt_allele
}

/// Some alt haplotype has a length different from the reference but no indel in its CIGAR.
pub fn alt_needs_indel_cigar_refresh(haplotypes: &[Haplotype]) -> bool {
    let Some(ref_len) = haplotypes
        .iter()
        .find(|h| h.is_reference)
        .map(|h| h.bases.len())
    else {
        return haplotypes.iter().any(|h| !h.is_reference);
    };
    haplotypes.iter().any(|h| {
        if h.is_reference {
            return false;
        }
        let has_indel_cigar = h
            .cigar
            .as_ref()
            .map(|c| c.elements.iter().any(|e| e.operator.is_indel()))
            .unwrap_or(false);
        h.bases.len() != ref_len && !has_indel_cigar
    })
}

pub(crate) fn tag_alt_haplotype_from_reference(alt: &mut Haplotype, ref_hap: &Haplotype) {
    alt.kmer_size = 0;
    alt.genome_loc = ref_hap.genome_loc;
    if alt.alignment_start_hap_wrt_ref == 0 && !alt.is_reference {
        alt.alignment_start_hap_wrt_ref = ref_hap.alignment_start_hap_wrt_ref;
    }
}

/// Give every alt haplotype a CIGAR against the reference (GATK haplotypes always carry the
/// `calculateHaplotypeCigar` alignment) and express `alignmentStartHapwrtRef` on the full padded
/// reference after `trimTo`.
pub fn refresh_alt_haplotype_indel_cigars(
    haplotypes: &mut [Haplotype],
    ref_bytes: &[u8],
    full_padded_ref_start_1based: u64,
    sw: &SwParameters,
) {
    let ref_hap = haplotypes
        .iter()
        .find(|h| h.is_reference)
        .cloned()
        .unwrap_or_else(|| Haplotype::new(ref_bytes, true));
    let trim_offset_in_full_ref = ref_hap
        .genome_loc
        .map(|g| {
            g.start_1based()
                .saturating_sub(full_padded_ref_start_1based) as usize
        })
        .unwrap_or(0);
    for h in haplotypes.iter_mut() {
        if h.is_reference || h.bases == ref_bytes {
            continue;
        }
        if trim_offset_in_full_ref > 0
            && ref_bytes.len() == ref_hap.bases.len()
            && h.alignment_start_hap_wrt_ref < trim_offset_in_full_ref
        {
            h.alignment_start_hap_wrt_ref =
                trim_offset_in_full_ref.saturating_add(h.alignment_start_hap_wrt_ref);
        }
        let sequence_len_differs = h.bases.len() != ref_bytes.len();
        match &h.cigar {
            Some(c) if c.elements.iter().any(|e| e.operator.is_indel()) => continue,
            Some(_) if !sequence_len_differs => continue,
            None if !sequence_len_differs => {
                let mut c = crate::cigar::Cigar::new();
                c.push(h.bases.len(), crate::cigar::CigarOperator::Match);
                h.cigar = Some(c);
                continue;
            }
            _ => {}
        }
        let ref_cigar_len = ref_hap
            .cigar
            .as_ref()
            .map(|c| c.reference_length())
            .unwrap_or(ref_bytes.len());
        let mut applied = false;
        if let Some(assy) = calculate_haplotype_cigar_for_assembly_with_offset(
            ref_bytes,
            &h.bases,
            ref_cigar_len,
            sw,
        ) {
            if assy.cigar.elements.iter().any(|e| e.operator.is_indel()) {
                tag_alt_haplotype_from_reference(h, &ref_hap);
                h.cigar = Some(assy.cigar);
                h.alignment_start_hap_wrt_ref =
                    trim_offset_in_full_ref.saturating_add(assy.alignment_start_hap_wrt_ref);
                applied = true;
            }
        }
        if !applied && sequence_len_differs {
            if let Some(indel_cigar) = calculate_haplotype_cigar_with_strategy(
                ref_bytes,
                &h.bases,
                sw,
                SwOverhangStrategy::Indel,
            ) {
                if indel_cigar.elements.iter().any(|e| e.operator.is_indel()) {
                    tag_alt_haplotype_from_reference(h, &ref_hap);
                    h.cigar = Some(indel_cigar);
                }
            }
        }
    }
}

/// `AssemblyResultSet.regenerateVariationEvents`: the union of all haplotypes' EventMaps.
pub fn regenerate_variation_events(
    assembly: &mut AssemblyResultSet,
    contig: &str,
    sw: &SwParameters,
) {
    let trimmed_ref = assembly.apply_bases_shared();
    let (_, full_pad) = assembly.event_map_reference();
    refresh_alt_haplotype_indel_cigars(
        &mut assembly.haplotypes,
        trimmed_ref.as_ref(),
        full_pad,
        sw,
    );
    let (full_ref, full_pad) = assembly.event_map_reference();
    let mut events = collect_variation_events(
        &assembly.haplotypes,
        full_ref,
        full_pad,
        contig,
        assembly.max_mnp_distance(),
    );
    events.sort_by_key(|e| e.start_1based);
    events.dedup_by(|a, b| events_match(a, b));
    assembly.variation_events = events;
    assembly.variation_present = assembly.haplotypes.iter().any(|h| !h.is_reference)
        && assembly.haplotypes.len() > 1
        && !assembly.variation_events.is_empty();
}

/// Reference bases with one event applied at its position (`pad_start_1based` = first base).
pub(crate) fn apply_event_to_ref(
    ref_bases: &[u8],
    event: &VariationEvent,
    pad_start_1based: u64,
) -> Option<Vec<u8>> {
    let off = event.start_1based.get().saturating_sub(pad_start_1based) as usize;
    let ref_bytes = event.ref_allele.as_bytes();
    if off + ref_bytes.len() > ref_bases.len()
        || ref_bases[off..off + ref_bytes.len()] != *ref_bytes
    {
        return None;
    }
    let mut out = ref_bases.to_vec();
    out.splice(off..off + ref_bytes.len(), event.alt_allele.bytes());
    Some(out)
}
