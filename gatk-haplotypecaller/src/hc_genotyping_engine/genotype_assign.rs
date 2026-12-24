
// NOTE: helper kept next to assign return sites — call from each Ok(...) path below.

/// GATK 4.4 `createAlleleMapper` haplotype pools for a merged SNP+indel VC.
///
/// Empty overlapping EventMap → REF. Matching event at `loc` → that ALT.
/// Spanning-elsewhere with `emitSpanningDels` → SPAN_DEL (`*`) when that allele is
/// in the merged list (6R.85). Unmatched at-loc events → no pool. Leftovers are
/// **not** dumped into REF (6R.84).
/// 6R.287 forensic capture. Production genotyping does not read this.
#[derive(Debug, Clone)]
pub struct Forensic6r287AlleleRow {
    pub qname: String,
    pub flags: u16,
    pub alleles: Vec<f64>,
}

/// Haplotype values for one read, before and after the global floor.
#[derive(Debug, Clone)]
pub struct Forensic6r287FirstRead {
    pub read_index: usize,
    pub qname: String,
    pub flags: u16,
    pub best: f64,
    pub floor: f64,
    pub before: Vec<f64>,
    pub after: Vec<f64>,
    pub alleles: Vec<f64>,
}

/// Result of the 6R.287 counterfactual at one merged site.
#[derive(Debug, Clone)]
pub struct Forensic6r287Capture {
    pub n_reads: usize,
    pub n_haps: usize,
    pub alleles: Vec<String>,
    pub hap_allele: Vec<String>,
    pub ref_hap_index: usize,
    pub n_floor_lifts: usize,
    pub allele_sums: Vec<f64>,
    pub merged_gls: Vec<f64>,
    pub merged_continuous_pl: Vec<f64>,
    pub merged_pl: Vec<i32>,
    pub subset_gls: Vec<f64>,
    pub subset_continuous_pl: Vec<f64>,
    pub subset_pl: Vec<i32>,
    pub rows: Vec<Forensic6r287AlleleRow>,
    pub first: Option<Forensic6r287FirstRead>,
}

struct Forensic6r287Request {
    loc: u64,
    qname: String,
}

thread_local! {
    static FORENSIC_6R287_REQUEST: RefCell<Option<Forensic6r287Request>> =
        const { RefCell::new(None) };
    static FORENSIC_6R287_PARTIAL: RefCell<Option<Forensic6r287Capture>> =
        const { RefCell::new(None) };
    static FORENSIC_6R287_CAPTURE: RefCell<Option<Forensic6r287Capture>> =
        const { RefCell::new(None) };
}

/// 6R.288: one read's haplotype-likelihood vector, before and after a
/// test-only substitution, plus the PL that substitution emitted.
#[derive(Clone, Debug)]
pub struct Forensic6r288Report {
    pub read_index: usize,
    pub flags: u16,
    pub qname: String,
    pub before: Vec<f64>,
    pub after: Vec<f64>,
    pub subset_continuous_pl: Vec<f64>,
    pub subset_pl: Vec<i32>,
}

#[derive(Clone)]
struct Forensic6r288Request {
    loc: u64,
    qname: String,
    flags: u16,
    values: Vec<f64>,
}

thread_local! {
    static FORENSIC_6R288_REQUEST: RefCell<Option<Forensic6r288Request>> =
        const { RefCell::new(None) };
    static FORENSIC_6R288_REPORT: RefCell<Option<Forensic6r288Report>> =
        const { RefCell::new(None) };
}

/// Outcome of 6R.61 merged genotyping + 6R.62 unused-ALT subset.
///
/// `NotApplicable` falls through to the biallelic prefer-indel walk.
/// `MergedNoEmit` means the colocated merge applied but unused-ALT subset left only REF
/// — do **not** genotype T/C independently (that would recreate the 6R.60 lifecycle).
enum ColocatedMergeGenotype {
    NotApplicable,
    MergedNoEmit,
    Call(GenotypedSiteCall),
}

/// 6R.64 forensic snapshot of colocated SNP+indel merge numerics.
///
/// Does not change production genotyping. Captured from the live merge path and
/// also via [`audit_colocated_snp_indel_merge_numerics`]. Includes the Java
/// annotation-time AD remarginalize (`DepthPerAlleleBySample` on remaining alleles).
#[derive(Debug, Clone)]
pub struct ColocatedMergeNumerics {
    pub loc: u64,
    pub long_ref: String,
    pub alts: Vec<String>,
    pub n_reads: usize,
    pub pool_sizes: Vec<usize>,
    pub merged_pl: Vec<i32>,
    pub merged_gls: Vec<f64>,
    pub merged_ad: Vec<i32>,
    pub assigned_gt: Vec<i32>,
    pub subset_pl: Vec<i32>,
    pub subset_ad_permuted: Vec<i32>,
    pub subset_ad_remarginalized: Vec<i32>,
    pub n_uninformative_3way: usize,
    /// Unique PairHMM read indices in the region matrix (6R.65 A).
    pub n_pairhmm_reads: usize,
    /// Alignment-overlap retainEvidence before QNAME collapse (Java default HC).
    pub n_overlap_before_qname_dedupe: usize,
    pub n_overlap_unique_qnames: usize,
    pub n_qnames_with_multiple_overlapping_reads: usize,
    /// 6-PL / unused-ALT 3-PL if QNAME collapse is skipped (diagnostic counterfactual).
    pub merged_pl_no_qname_dedupe: Vec<i32>,
    pub subset_pl_no_qname_dedupe: Vec<i32>,
    pub merged_ad_no_qname_dedupe: Vec<i32>,
    /// DepthPerAlleleBySample remarg on overlap-retained reads (no QNAME collapse).
    pub subset_ad_remarginalized_no_qname: Vec<i32>,
    /// Unused-ALT permute of 4-way AD on overlap-retained reads (no QNAME collapse).
    pub subset_ad_permuted_no_qname: Vec<i32>,
    /// Keep indices into the merged allele matrix for remaining call alleles (REF + kept ALTs).
    pub remaining_keep_indices: Vec<usize>,
    /// Production merged-allele matrix rows used for AD (6R.101). Match by (QNAME, flags).
    pub ad_row_read_index: Vec<usize>,
    pub ad_row_qname: Vec<String>,
    pub ad_row_flags: Vec<u16>,
    pub ad_row_lls: Vec<Vec<f64>>,
    pub n_haps: usize,
    pub n_haps_with_multiple_events_at_loc: usize,
    /// Distinct EventMap alleles at `loc` (`ref>alt` → hap count).
    pub hap_event_signatures_at_loc: Vec<(String, usize)>,
    pub n_cache_events: usize,
    pub cache_starts_near_loc: Vec<(u64, usize)>,
    pub nearest_event_start_below: Option<u64>,
    pub nearest_event_start_above: Option<u64>,
    pub java_style_pool_sizes: Vec<usize>,
    pub n_haps_unassigned_java: usize,
    pub n_haps_in_multiple_java_alts: usize,
    pub n_haps_rust_ref_but_java_unassigned: usize,
    pub merged_pl_java_style_pools: Vec<i32>,
    pub subset_pl_java_style_pools: Vec<i32>,
    pub n_allele_floor_clips: usize,
    pub merged_pl_no_allele_floor: Vec<i32>,
    pub subset_pl_no_allele_floor: Vec<i32>,
}

thread_local! {
    static COLOCATED_MERGE_NUMERICS: RefCell<Vec<ColocatedMergeNumerics>> =
        const { RefCell::new(Vec::new()) };
}

fn unique_likelihood_read_indices(ll: &[RegionReadLikelihood]) -> HashSet<usize> {
    ll.iter().map(|e| e.read_index.get()).collect()
}

/// GATK 4.4 `createAlleleMapper` EventMap walk: unmatched events leave the hap in **no** pool.
/// Dual alt membership is allowed. Leftover unmatched haps are **not** dumped into REF.
pub(crate) fn java_create_allele_mapper_pools(
    n_haps: usize,
    hap_events: &crate::event_map::PerHaplotypeVariationEvents,
    loc: u64,
    long_ref: &str,
    alts: &[String],
    emit_spanning: bool,
) -> (Vec<Vec<HaplotypeIndex>>, usize, usize) {
    let loc_pos = GenomePosition::new_1based(loc);
    let mut pools: Vec<Vec<HaplotypeIndex>> = vec![Vec::new(); 1 + alts.len()];
    let mut n_unassigned = 0usize;
    let mut n_multi = 0usize;
    for i in 0..n_haps {
        let spanning = overlapping_events(hap_events.events_for(i), loc);
        if spanning.is_empty() {
            pools[0].push(HaplotypeIndex::new(i));
            continue;
        }
        let mut in_alt = vec![false; alts.len()];
        let mut in_ref = false;
        for ev in &spanning {
            if ev.start_1based == loc_pos {
                if ev.ref_allele.len() == long_ref.len() {
                    if let Some(ai) = alts.iter().position(|a| a == &ev.alt_allele) {
                        in_alt[ai] = true;
                    }
                } else if ev.ref_allele.len() < long_ref.len() {
                    if let Some(remapped) =
                        remap_alt_onto_longer_ref(&ev.ref_allele, &ev.alt_allele, long_ref)
                    {
                        if let Some(ai) = alts.iter().position(|a| a == &remapped) {
                            in_alt[ai] = true;
                        }
                    }
                }
            } else if emit_spanning {
                if let Some(ai) = alts.iter().position(|a| a == "*") {
                    in_alt[ai] = true;
                }
                break;
            } else {
                in_ref = true;
                break;
            }
        }
        let n_alts_hit = in_alt.iter().filter(|&&b| b).count();
        if n_alts_hit > 1 {
            n_multi += 1;
        }
        let any = in_ref || n_alts_hit > 0;
        if !any {
            n_unassigned += 1;
            continue;
        }
        if in_ref {
            pools[0].push(HaplotypeIndex::new(i));
        }
        for (ai, hit) in in_alt.iter().enumerate() {
            if *hit {
                pools[ai + 1].push(HaplotypeIndex::new(i));
            }
        }
    }
    (pools, n_unassigned, n_multi)
}

