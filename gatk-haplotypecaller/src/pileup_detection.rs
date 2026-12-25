//! GATK `PileupDetectionArgumentCollection`.
//! Standard Illumina `HaplotypeCaller` runs with `usePileupDetection=false`. When false, Java does
//! not call `processPileupAlleles`; assembly variation comes from haplotype CIGARs only.

/// GATK `PileupDetectionArgumentCollection.usePileupDetection` default for HC.
pub const GATK_HC_USE_PILEUP_DETECTION_DEFAULT: bool = false;

/// GATK `PileupDetectionArgumentCollection` (only the default, `usePileupDetection=false`, is
/// implemented: `processPileupAlleles` is not ported).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PileupDetectionConfig {
    pub use_pileup_detection: bool,
}

impl Default for PileupDetectionConfig {
    fn default() -> Self {
        Self::gatk_haplotype_caller_defaults()
    }
}

impl PileupDetectionConfig {
    /// GATK 4.4 default HC — pileup detection off.
    pub fn gatk_haplotype_caller_defaults() -> Self {
        Self {
            use_pileup_detection: GATK_HC_USE_PILEUP_DETECTION_DEFAULT,
        }
    }
}
