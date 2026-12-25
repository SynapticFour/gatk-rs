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

use std::fs::File;
use std::io::{BufWriter, Write};
use std::sync::{Mutex, OnceLock};

static SINK: OnceLock<Option<Mutex<BufWriter<File>>>> = OnceLock::new();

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

/// One read of an AD computation: name, per-allele log10 likelihoods (REF first) and the
/// read's alignment as the computation saw it.
pub struct DumpRead<'a> {
    pub qname: &'a str,
    pub lls: Vec<f64>,
    pub start_1based: u64,
    pub end_1based: u64,
    pub cigar: String,
}

/// Writes one AD computation (`site` = `contig:pos:ref:alt[,alt...]`; a `ref` of `REGION`
/// marks the reads evaluated in the region rather than a call).
pub fn record(site: &str, source: &str, reads: &[DumpRead<'_>], threshold: f64) {
    let Some(sink) = sink() else {
        return;
    };
    let mut out = String::new();
    for r in reads {
        let (mut best, mut best_ll, mut second) = (0usize, f64::NEG_INFINITY, f64::NEG_INFINITY);
        for (i, &ll) in r.lls.iter().enumerate() {
            if ll > best_ll {
                second = best_ll;
                best_ll = ll;
                best = i;
            } else if ll > second {
                second = ll;
            }
        }
        let conf = if r.lls.len() > 1 {
            best_ll - second
        } else {
            0.0
        };
        let lls: Vec<String> = r.lls.iter().map(|v| format!("{v:.6}")).collect();
        out.push_str(&format!(
            "{site}\t{source}\t{}\t{best}\t{conf:.6}\t{}\t{}\t{}\t{}\t{}\n",
            r.qname,
            r.lls.len() > 1 && conf > threshold,
            lls.join(","),
            r.start_1based,
            r.end_1based,
            r.cigar
        ));
    }
    if let Ok(mut w) = sink.lock() {
        let _ = w.write_all(out.as_bytes());
        let _ = w.flush();
    }
}
