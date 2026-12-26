//! HC output mode emission decisions.

use crate::genotyping::EmitMode;
use gatk_common::GatkResult;
use std::io::Write;

pub fn dump_emit_mode_decision_tsv(
    mode: EmitMode,
    has_variant: bool,
    locus_count: usize,
    out: &mut impl Write,
) -> GatkResult<()> {
    // Per locus: VCF skips reference loci, GVCF folds them into blocks, BP_RESOLUTION writes
    // each one; a variant locus is written in every mode.
    let decision = match (mode, has_variant) {
        (_, true) => "EmitVariantOnly",
        (EmitMode::Vcf, false) => "Skip",
        (EmitMode::Gvcf, false) => "EmitReferenceBlock",
        (EmitMode::BpResolution, false) => "EmitReferenceSite",
    };
    let (blocks, sites) = match mode {
        EmitMode::Vcf => (0, 0),
        EmitMode::Gvcf => (locus_count, 0),
        EmitMode::BpResolution => (0, locus_count),
    };
    writeln!(
        out,
        "emit_mode\t{}",
        match mode {
            EmitMode::Vcf => "VCF",
            EmitMode::Gvcf => "GVCF",
            EmitMode::BpResolution => "BP_RESOLUTION",
        }
    )?;
    writeln!(out, "has_variant\t{has_variant}")?;
    writeln!(out, "locus_decision\t{decision}")?;
    writeln!(out, "no_var_emit_blocks\t{}", blocks)?;
    writeln!(out, "no_var_emit_sites\t{}", sites)?;
    Ok(())
}

/// J-D05 — DRAGEN output-mode branch scaffold (off on default HC).
pub fn dump_dragen_mode_branch_tsv(out: &mut impl Write) -> GatkResult<()> {
    writeln!(out, "dragen_mode_active\tfalse")?;
    writeln!(out, "emit_mode_default\tVCF")?;
    writeln!(out, "read_shard_dragen_pipeline\tfalse")?;
    Ok(())
}
