/// L11-B / L12-C: sole production entry for strict-Java site finalize.
/// Pipeline: [`SiteMap`] → [`SiteScore`] → [`SiteReshape`] → this finalize → filter.
/// Emit-gated PL/AD policy for production lands here →
/// [`finalize_strict_java_variation_genotype_java`]. Harness/parity uses
/// [`finalize_strict_java_variation_genotype_parity`] behind cfg.
pub(crate) struct GenotypeFinalize;

impl GenotypeFinalize {
}

