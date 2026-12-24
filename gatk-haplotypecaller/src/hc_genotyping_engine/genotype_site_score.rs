/// L13-B: PairHMM → biallelic GL / informative-AD score stage.
/// Owns marginalize + normalize + [`genotype_from_marginalized_rows`] (via the former
/// `genotype_from_allele_mapping` body). Called after [`SiteMap`] and before [`SiteReshape`].
pub(crate) struct SiteScore;

/// Typed ALT haplotype index pool for biallelic marginalize (L13-C4).
#[derive(Debug, Clone)]
pub(crate) struct AltHapSubset(pub Vec<HaplotypeIndex>);

impl AltHapSubset {
    pub(crate) fn as_slice(&self) -> &[HaplotypeIndex] {
        &self.0
    }
}

thread_local! {
    static LAST_ROWS_CACHE_HIT: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    static LAST_SITE_SCORE_INNER: std::cell::RefCell<Option<SiteScoreInnerTrace>> =
        const { std::cell::RefCell::new(None) };
    static LAST_ROWS_CACHE_LOOKUP: std::cell::RefCell<Option<RegionLikelihoodRowsLookupTrace>> =
        const { std::cell::RefCell::new(None) };
    static LAST_INSERT_SPARSE: std::cell::Cell<u64> = const { std::cell::Cell::new(0) };
    static LAST_INSERT_HAD: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    static ROWS_CACHE_LOOKUP_LOG: std::cell::RefCell<Vec<RegionLikelihoodRowsLookupTrace>> =
        const { std::cell::RefCell::new(Vec::new()) };
    /// 0 = production, 1 = disable (always rebuild), 2 = content-hash key.
    static ROWS_CACHE_DIAGNOSTIC: std::cell::Cell<u8> = const { std::cell::Cell::new(0) };
}

/// 6R.224 investigation-only: last `with_region_likelihood_rows` lookup key + input identity.
/// Production HIT/MISS rules are unchanged; this only records the last invocation.
#[derive(Debug, Clone, Copy)]
pub struct RegionLikelihoodRowsLookupTrace {
    pub hit: bool,
    pub input_ptr: usize,
    pub input_len: usize,
    pub n_haps: usize,
    pub input_sparse_hash: u64,
    pub input_read_set_hash: u64,
    pub input_n_unique_reads: usize,
    pub stored_ptr: Option<usize>,
    pub stored_len: Option<usize>,
    pub stored_n_haps: Option<usize>,
    pub stored_n_rows: Option<usize>,
    /// HIT and input sparse-cell hash equals the last inserted population.
    pub legitimate_hit: bool,
    /// HIT but input sparse-cell hash differs from the last inserted population.
    pub invalid_alias: bool,
}

fn hash_sparse_likelihoods(likelihoods: &[RegionReadLikelihood]) -> (u64, u64, usize) {
    use std::collections::hash_map::DefaultHasher;
    use std::hash::{Hash, Hasher};
    let mut sparse = DefaultHasher::new();
    let mut reads = std::collections::BTreeSet::new();
    for rl in likelihoods {
        let ri = rl.read_index.get();
        ri.hash(&mut sparse);
        rl.haplotype_index.get().hash(&mut sparse);
        ((rl.log10_likelihood * 1e9).round() as i64).hash(&mut sparse);
        reads.insert(ri);
    }
    let mut rs = DefaultHasher::new();
    for ri in &reads {
        ri.hash(&mut rs);
    }
    (sparse.finish(), rs.finish(), reads.len())
}

pub(crate) fn record_region_likelihood_rows_lookup(
    key: (usize, usize, usize),
    hit: bool,
    likelihoods: &[RegionReadLikelihood],
    stored: Option<&(Vec<(usize, usize, u64)>, usize, Vec<ReadLikelihoodRow>)>,
) {
    let (sparse, read_set, n_unique) = hash_sparse_likelihoods(likelihoods);
    let last = LAST_INSERT_SPARSE.get();
    let had = LAST_INSERT_HAD.get();
    let legitimate_hit = hit && had && sparse == last;
    let invalid_alias = hit && had && sparse != last;
    if !hit {
        LAST_INSERT_SPARSE.set(sparse);
        LAST_INSERT_HAD.set(true);
    }
    let trace = RegionLikelihoodRowsLookupTrace {
        hit,
        input_ptr: key.0,
        input_len: key.1,
        n_haps: key.2,
        input_sparse_hash: sparse,
        input_read_set_hash: read_set,
        input_n_unique_reads: n_unique,
        stored_ptr: stored.map(|s| s.0.len()),
        stored_len: stored.map(|s| s.0.len()),
        stored_n_haps: stored.map(|s| s.1),
        stored_n_rows: stored.map(|s| s.2.len()),
        legitimate_hit,
        invalid_alias,
    };
    LAST_ROWS_CACHE_LOOKUP.with(|slot| {
        *slot.borrow_mut() = Some(trace);
    });
    ROWS_CACHE_LOOKUP_LOG.with(|log| {
        log.borrow_mut().push(trace);
    });
}

/// Exact sparse-cell identity used as the production TLS cache key (6R.226).
/// Each cell is `(read_index, haplotype_index, log10_likelihood.to_bits())`.
/// This is equality of the production sparse population, not a hash.
pub(crate) fn sparse_population_identity(
    likelihoods: &[RegionReadLikelihood],
) -> Vec<(usize, usize, u64)> {
    likelihoods
        .iter()
        .map(|rl| {
            (
                rl.read_index.get(),
                rl.haplotype_index.get(),
                rl.log10_likelihood.to_bits(),
            )
        })
        .collect()
}

/// Diagnostic disable: rebuild without touching the production slot.
pub(crate) fn diagnostic_rows_cache_bypass(
    likelihoods: &[RegionReadLikelihood],
    n_haplotypes: usize,
) -> Option<Vec<ReadLikelihoodRow>> {
    if ROWS_CACHE_DIAGNOSTIC.get() != 1 {
        return None;
    }
    LAST_ROWS_CACHE_HIT.set(false);
    let rows = region_likelihoods_to_rows_uncached(likelihoods, n_haplotypes);
    record_region_likelihood_rows_lookup(
        (
            likelihoods.as_ptr() as usize,
            likelihoods.len(),
            n_haplotypes,
        ),
        false,
        likelihoods,
        None,
    );
    Some(rows)
}

pub(crate) fn diagnostic_rows_cache_key(
    likelihoods: &[RegionReadLikelihood],
    n_haplotypes: usize,
) -> (usize, usize, usize) {
    if ROWS_CACHE_DIAGNOSTIC.get() == 2 {
        let (sparse, _, _) = hash_sparse_likelihoods(likelihoods);
        return (sparse as usize, likelihoods.len(), n_haplotypes);
    }
    (
        likelihoods.as_ptr() as usize,
        likelihoods.len(),
        n_haplotypes,
    )
}

/// 6R.223 investigation-only: SiteScore inner snapshot (dense rows → 52×2 → AD/PL).
/// Production genotype math is unchanged; this only records the last invocation.
#[derive(Debug, Clone)]
pub struct SiteScoreInnerTrace {
    pub cache_hit: bool,
    pub dense_n_rows: usize,
    pub dense_n_cols: usize,
    pub dense_hash: u64,
    pub marg_n_rows: usize,
    pub marg_n_cols: usize,
    pub marg_hash: u64,
    /// Stable `(read_index, REF×1e9, ALT×1e9)` allele-likelihood cells.
    pub marg: Vec<(usize, i64, i64)>,
    pub ad: Vec<i32>,
    pub pl: Vec<i32>,
    /// Snapshot of the `with_region_likelihood_rows` lookup that fed this SiteScore.
    pub lookup: Option<RegionLikelihoodRowsLookupTrace>,
}

impl SiteScore {
}
