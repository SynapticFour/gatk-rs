/// L14-B: early shaped-genotype templates (cluster / sparse / gap) before PairHMM score.
pub(crate) struct SiteEarlyTemplate;

impl SiteEarlyTemplate {
}

/// 6R.186 / 6R.189: per-variant annotation evidence from the stored haplotype likelihoods.
///
/// Observable Java 4.4 contract (`calculateGLsForThisEvent` then
/// `prepareReadAlleleLikelihoodsForAnnotation` with contamination off):
/// stored hap `AlleleLikelihoods` → `marginalize(alleleMapper)` (new object,
/// REF/ALT columns) → `retainEvidence(SimpleInterval(mergedVC) ± margin)` →
/// reuse for annotation.
///
/// 6R.186 attaches this on the cluster-TG early-template path.
/// 6R.189 attaches the same object on the default SiteScore path so
/// annotation is not built from the FORMAT-narrowed genotyping subset.
/// 6R.205 attaches the same object on the two-read hom-alt early-template
/// path (FORMAT stays shaped; Coverage consumes retainEvidence membership).
/// 6R.207 attaches the same object on the one-read hom-alt early-template
/// path (FORMAT stays shaped; Coverage consumes retainEvidence membership).
/// 6R.210 attaches the same object on the gap-sparse shaped-early
/// FORMAT path (FORMAT stays shaped; Coverage consumes retainEvidence
/// membership, including when stored unique still holds non-overlapping rows).
/// 6R.211 attaches the same object on the gap-tail het early-template
/// FORMAT path (FORMAT stays shaped; Coverage consumes retainEvidence
/// membership, including when a same-QNAME mate misses overlap).
/// 6R.212 attaches the same object on the weak-sparse het early-template
/// FORMAT path (FORMAT stays shaped; Coverage consumes retainEvidence
/// membership, including when a stored unique row misses overlap).
///
/// Attached cells stay haplotype-indexed for the retained reads so emit-time
/// remarginalize (6R.180 `strand_bias_sample_counts`) is unchanged. Membership
/// comes only from overlap retainEvidence, not QNAME/FLAG/coordinate picks.
///
/// 6R.209: default HC evidence is unique `GATKRead` (QNAME **and** FLAG).
/// Do not apply `per_variant_annotation_likelihoods` same-QNAME collapse on
/// this loc-loop object. That 6R.180 rule stays on the FORMAT-subset and
/// stored-unique callers. Loc-loop `retainEvidence` already yields Java n=1
/// at 6R.180/6R.186 when only one row overlaps; collapsing a retained mate
/// pair would drop a GATKRead Java Coverage still counts.
fn annotation_likelihoods_from_stored_haplotypes(
    likelihoods: &[RegionReadLikelihood],
    reads: &[SharedBamRecord],
    haplotypes: &[Haplotype],
    mapping: &AlleleHaplotypeMapping,
    event: &VariationEvent,
    config: &HcGenotypingConfig,
    active_start_1based: u64,
    active_end_1based: u64,
) -> Vec<RegionReadLikelihood> {
    // 6R.209: do not apply per_variant_annotation_likelihoods same-QNAME
    // collapse on this loc-loop retainEvidence object. That 6R.180 rule
    // stays on FORMAT-subset / stored-unique callers.
    if likelihoods.is_empty() || haplotypes.is_empty() {
        return Vec::new();
    }
    let rows = region_likelihoods_to_rows(likelihoods, haplotypes.len());
    let marg = marginalize_rows_to_biallelic_alleles(
        &rows,
        &mapping.ref_haplotype_indices,
        &mapping.alt_haplotype_indices,
    );
    let mut allele_object = Vec::with_capacity(marg.len().saturating_mul(2));
    for row in &marg {
        let Some(ri) = row.matrix_read_index() else {
            continue;
        };
        let lls = &row.haplotype_log10_likelihoods;
        allele_object.push(RegionReadLikelihood {
            read_index: crate::bio_ids::ReadIndex::new(ri),
            haplotype_index: HaplotypeIndex::new(0),
            log10_likelihood: lls.first().copied().unwrap_or(f64::NEG_INFINITY),
        });
        allele_object.push(RegionReadLikelihood {
            read_index: crate::bio_ids::ReadIndex::new(ri),
            haplotype_index: HaplotypeIndex::new(1),
            log10_likelihood: lls.get(1).copied().unwrap_or(f64::NEG_INFINITY),
        });
    }
    let retained = likelihood_subset_for_event(
        &allele_object,
        reads,
        event,
        config,
        active_start_1based,
        active_end_1based,
    );
    let keep: HashSet<usize> = retained.iter().map(|c| c.read_index.get()).collect();
    likelihoods
        .iter()
        .filter(|c| keep.contains(&c.read_index.get()))
        .cloned()
        .collect()
}
