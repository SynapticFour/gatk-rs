//! [`HcGenotypingConfig`] — GATK 4.4 HaplotypeCaller genotyping arguments.

/// Default GATK `informativeReadOverlapMargin` (bases).
pub const DEFAULT_INFORMATIVE_READ_OVERLAP_MARGIN: i32 = 2;

/// HC genotyping configuration for `assignGenotypeLikelihoods` / `calculateGenotypes`.
/// # Java equivalence
/// GATK `HaplotypeCallerArgumentCollection` genotyping slice.
#[derive(Debug, Clone)]
pub struct HcGenotypingConfig {
    /// GATK `informativeReadOverlapMargin`.
    pub informative_read_overlap_margin: i32,
    /// GATK `disableSpanningEventGenotyping` (default false → spanning enabled).
    pub disable_spanning_event_genotyping: bool,
    /// GATK 4.4 `standardConfidenceForCalling` (30), used by `passesEmitThreshold`.
    pub stand_emit_confidence: f64,
}

impl Default for HcGenotypingConfig {
    fn default() -> Self {
        Self::strict_java()
    }
}

impl HcGenotypingConfig {
    /// GATK 4.4 defaults.
    pub fn strict_java() -> Self {
        Self {
            informative_read_overlap_margin: DEFAULT_INFORMATIVE_READ_OVERLAP_MARGIN,
            disable_spanning_event_genotyping: false,
            stand_emit_confidence: crate::genotype_gvcfs::DEFAULT_STAND_CALL_CONF,
        }
    }
}
