//! Observe-only per-read dump of FORMAT AD votes (`GATK_RS_AD_READ_DUMP=<path>`).
//!
//! Counterpart of the Java `ad-annotation-call` dump (`HcParityAdAnnotationDump`, 6R.91): for
//! every AD computation it writes one line per read with the read name, the per-allele log10
//! likelihoods, the best allele, the confidence and whether the read was informative. Comparing
//! both dumps read by read shows whether a read Java counts is missing from Rust's matrix,
//! uninformative in Rust, or assigned to another allele.
//!
//! Never changes a result. When the variable is unset every entry point returns after one
//! cached check.
//!
//! Line format (tab separated):
//! `site  source  qname  best  confidence  informative  lls  start  end  cigar`
//! where `site` is `contig:pos:ref:alt[,alt...]` of the event being genotyped, `source` names
//! the function that computed the AD, and `lls` is the comma-separated allele log10 likelihoods.
//! `start end cigar` are the read's alignment (1-based, after any realignment) as the AD
//! computation saw it; empty when the read index has no record.

use crate::genotyping::ReadLikelihoodRow;
use crate::shared_bam::SharedBamRecord;
use std::cell::RefCell;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::sync::{Mutex, OnceLock};

static SINK: OnceLock<Option<Mutex<BufWriter<File>>>> = OnceLock::new();

thread_local! {
    static SITE: RefCell<(String, Vec<String>, Vec<String>)> =
        const { RefCell::new((String::new(), Vec::new(), Vec::new())) };
}

fn sink() -> Option<&'static Mutex<BufWriter<File>>> {
    SINK.get_or_init(|| {
        let path = std::env::var_os("GATK_RS_AD_READ_DUMP")?;
        match File::create(&path) {
            Ok(f) => Some(Mutex::new(BufWriter::new(f))),
            Err(e) => {
                eprintln!("GATK_RS_AD_READ_DUMP: cannot create {path:?}: {e}");
                None
            }
        }
    })
    .as_ref()
}

/// True when the dump is on.
pub fn enabled() -> bool {
    sink().is_some()
}

/// Sets the event being genotyped on this thread and the read names behind `read_index`.
pub fn set_site(
    contig: &str,
    pos_1based: u64,
    ref_allele: &str,
    alts: &[&str],
    reads: &[SharedBamRecord],
) {
    if !enabled() {
        return;
    }
    SITE.with(|s| {
        let mut s = s.borrow_mut();
        s.0 = format!("{contig}:{pos_1based}:{ref_allele}:{}", alts.join(","));
        s.1 = reads
            .iter()
            .map(|r| String::from_utf8_lossy(r.qname()).into_owned())
            .collect();
        s.2 = reads
            .iter()
            .map(|r| format!("{}\t{}\t{}", r.pos() + 1, r.cigar().end_pos(), r.cigar()))
            .collect();
    });
}

/// Records one AD computation. `allele_columns` selects the row columns that are alleles
/// (REF first); `threshold` is the informative margin used.
pub fn record(source: &str, rows: &[ReadLikelihoodRow], allele_columns: &[usize], threshold: f64) {
    let Some(sink) = sink() else {
        return;
    };
    SITE.with(|s| {
        let s = s.borrow();
        let mut out = String::new();
        for row in rows {
            let lls: Vec<f64> = allele_columns
                .iter()
                .map(|&c| {
                    row.haplotype_log10_likelihoods
                        .get(c)
                        .copied()
                        .unwrap_or(f64::NEG_INFINITY)
                })
                .collect();
            let (mut best, mut best_ll, mut second) =
                (0usize, f64::NEG_INFINITY, f64::NEG_INFINITY);
            for (i, &ll) in lls.iter().enumerate() {
                if ll > best_ll {
                    second = best_ll;
                    best_ll = ll;
                    best = i;
                } else if ll > second {
                    second = ll;
                }
            }
            let conf = best_ll - second;
            let qname =
                s.1.get(row.read_index)
                    .map(String::as_str)
                    .filter(|q| !q.is_empty())
                    .unwrap_or(row.read_id.as_str());
            let lls_txt: Vec<String> = lls.iter().map(|v| format!("{v:.6}")).collect();
            let coords =
                s.2.get(row.read_index)
                    .map(String::as_str)
                    .unwrap_or("\t\t");
            out.push_str(&format!(
                "{}\t{source}\t{qname}\t{best}\t{conf:.6}\t{}\t{}\t{coords}\n",
                s.0,
                conf > threshold,
                lls_txt.join(",")
            ));
        }
        if let Ok(mut w) = sink.lock() {
            let _ = w.write_all(out.as_bytes());
            let _ = w.flush();
        }
    });
}
