/// L12-C: AD/PL reshape stage between PairHMM genotyping and [`GenotypeFinalize`].
/// Owns the Class-A / A2 / A3 family that used to sit inline in
/// `try_genotype_variation_event`. Orchestration still decides *when* to call this;
/// reshape policy lives here.
pub struct SiteReshape;

impl SiteReshape {
}

/// 6R.158 Case E: the generic sparse helper is unchanged (not the A3 caller).
#[cfg(test)]
#[test]
fn forensic_6r158_case_e_sparse_helper_unchanged() {
    let Ok(shaped) =
        sparse_snp_genotype_from_read_depths(22, 24, &HcGenotypingConfig::strict_java())
    else {
        assert!(false, "sparse helper should succeed");
        return;
    };
    assert_eq!(best_pl_index(&shaped.format.pl), 1);
    assert_eq!(shaped.format.pl_as_i32(), vec![81, 0, 36]);
    assert_eq!(shaped.format.ad_as_i32(), vec![22, 24]);
    assert_eq!(shaped.format.gq.as_i32(), 36);
    assert_eq!(shaped.format.dp.as_i32(), 46);
    assert_eq!(SparsePlShape::from_pileup_depths(22, 24), SparsePlShape::Het);
}

