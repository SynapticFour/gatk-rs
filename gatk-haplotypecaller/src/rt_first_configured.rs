//! Diagnostic RT before_remove extract on configured k-mers (retired Peak-RSS skip).
//!
//! Production assemble no longer uses a successful extract to bypass SeqGraph
//! (Java 4.4 `assembleKmerGraphsAndHaplotypeCall`). Kept so holdouts can measure
//! whether RT configured alts *would* have succeeded.

use crate::assembly::AssemblyRead;
use crate::cigar::{Cigar, CigarOperator};
use crate::haplotype::Haplotype;
use crate::read_threading_assembler::{
    finalize_assembly_haplotypes, haplotypes_have_alt_bases, just_reference_result,
    AssemblyResult, AssemblyStatus,
    ReadThreadingAssemblerArgs,
};
use gatk_common::{GatkError, GatkResult};

#[cfg(test)]
mod tests {
    use super::*;
    use crate::assembly::AssemblyRead;
    use crate::read_threading_assembler::{AssemblyScoringContext, ReadThreadingAssemblerArgs};

    fn dummy_read(len: usize) -> AssemblyRead {
        AssemblyRead {
            bases: vec![b'A'; len],
            base_quals: vec![30; len],
        }
    }

    /// 6R.54 characterization (coordinate-free).
    ///
    /// Java 4.4 `assembleKmerGraphsAndHaplotypeCall` always runs SeqGraph
    /// `findBestPaths` (ReadThreadingAssembler.java ~213–228). Rust's RT-first
    /// shortcut is not a Java helper. Without `scoring`, it must not fire.
    #[test]
    fn rt_first_does_not_run_without_scoring_seqgraph_is_the_java_path() {
        let args = ReadThreadingAssemblerArgs::default();
        assert!(args.scoring.is_none());
        let reference = dummy_read(80);
        let reads = [dummy_read(80)];
        let out = try_rt_configured_alts_before_seq_graph(&reference, &reads, &args).unwrap();
        assert!(
            out.is_none(),
            "Java has no RT-before-SeqGraph skip; scoring=None must fall through"
        );
    }

    /// Java 4.4 `generateSeqGraph = !useLinkedDeBruijnGraph` with default `false`.
    #[test]
    fn default_use_seq_graph_matches_java_generate_seq_graph() {
        assert!(
            ReadThreadingAssemblerArgs::default().use_seq_graph,
            "Java default HC always enters assembleKmerGraphsAndHaplotypeCall"
        );
    }

    /// Documents when the retired Peak-RSS helper is eligible to *extract* RT alts.
    /// Production no longer skips SeqGraph on that extract (6R.56).
    #[test]
    fn rt_first_eligible_only_on_production_kmer_set_with_non_p12_scoring() {
        let mut args = ReadThreadingAssemblerArgs::default();
        args.scoring = Some(AssemblyScoringContext {
            padded_reference_start_1based: 1000,
            active_start_1based: 1100,
            active_end_1based: 1200,
            contig: "synth".into(),
        });
        let production_kmer_set =
            args.kmer_sizes.iter().any(|&k| k >= 25) && !args.kmer_sizes.iter().any(|&k| k < 10);
        assert!(
            production_kmer_set,
            "default k=[10,25] is the production set the retired helper could probe"
        );
    }

    fn greedy_unique_k25(len: usize) -> Vec<u8> {
        const K: usize = 25;
        let mut s: Vec<u8> = (0..K).map(|i| b"ACGT"[i % 4]).collect();
        let mut seen = std::collections::HashSet::new();
        seen.insert(s.clone());
        while s.len() < len {
            let mut placed = false;
            for &b in &[b'A', b'C', b'G', b'T'] {
                s.push(b);
                let km = s[s.len() - K..].to_vec();
                if seen.insert(km) {
                    placed = true;
                    break;
                }
                s.pop();
            }
            assert!(placed, "could not extend unique k=25 sequence");
        }
        s
    }

    fn assembly_read(bases: &[u8]) -> AssemblyRead {
        AssemblyRead {
            bases: bases.to_vec(),
            base_quals: vec![30; bases.len()],
        }
    }

    /// 6R.56: Java 4.4 always runs SeqGraph `findBestPaths` on default HC.
    /// RT configured alts may succeed; that success must not terminate assemble.
    #[test]
    fn rt_configured_alt_success_does_not_skip_seq_graph() {
        let ref_bases = greedy_unique_k25(80);
        let snp = 40usize;
        let alt_base = if ref_bases[snp] == b'A' { b'C' } else { b'A' };
        let mut alt_bases = ref_bases.clone();
        alt_bases[snp] = alt_base;
        let snp2 = 55usize;
        let alt2 = if ref_bases[snp2] == b'T' { b'G' } else { b'T' };
        alt_bases[snp2] = alt2;

        let reference = assembly_read(&ref_bases);
        let mut reads = Vec::new();
        for _ in 0..6 {
            reads.push(assembly_read(&alt_bases));
        }
        for _ in 0..2 {
            reads.push(assembly_read(&ref_bases));
        }

        let mut args = ReadThreadingAssemblerArgs::default();
        args.dangling_java_exact = true;
        args.scoring = Some(AssemblyScoringContext {
            padded_reference_start_1based: 1,
            active_start_1based: 10,
            active_end_1based: 70,
            contig: "synth".into(),
        });

        let rt = try_rt_configured_alts_before_seq_graph(&reference, &reads, &args).unwrap();
        assert!(
            rt.is_some(),
            "RT configured extract must succeed so the test exercises the retired skip"
        );

        crate::read_threading_assembler::seq_graph_assemble_probe::reset();
        let assembled =
            crate::read_threading_assembler::assemble_from_ref_and_reads(&reference, &reads, &args)
                .unwrap();
        assert!(
            crate::read_threading_assembler::seq_graph_assemble_probe::get() >= 1,
            "Java 4.4 assembleKmerGraphsAndHaplotypeCall must still run SeqGraph"
        );
        assert!(
            assembled.haplotypes.len() >= 2,
            "assembled haplotypes must include ref+alt"
        );
        let has_snp1 = assembled
            .haplotypes
            .iter()
            .any(|h| h.bases.get(snp) == Some(&alt_base));
        assert!(has_snp1, "first SNP must survive SeqGraph assemble");
        // 6R.238: Java `refIndexToMerge == 0` is a no-splice sentinel. The previous
        // saturating-sub mapped that zero onto path index 1 and could emit snp2 via a
        // non-Java dangling-tail merge. SeqGraph still ran (probe above); snp2 emission
        // is not the skip-detection oracle.
    }
}
