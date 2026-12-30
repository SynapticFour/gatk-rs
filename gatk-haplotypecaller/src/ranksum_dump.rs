//! Observe-only per-read dump of the rank-sum inputs (`GATK_RS_RANKSUM_DUMP=<path>`).
//!
//! Counterpart of the Java `ranksum-annotation-call` dump (`HcParityRankSumDump`): for every
//! annotated call it writes one line per read of the annotation likelihoods with the best-allele
//! class, whether the read is informative and the ReadPosRankSum, BaseQRankSum and MQRankSum
//! elements. Comparing both dumps read by read shows which read enters a rank-sum list on one
//! side only, or with another value.
//!
//! Never changes a result. When the variable is unset every entry point returns after one
//! cached check.
//!
//! Line format (tab separated):
//! `ranksum  contig:pos  vc_end  qname  flags  class  informative  readpos  baseq  mq  start  cigar`
//! with `class` one of `ref`, `alt`, `other`, and `NA` for an element the read does not give.

use std::fs::File;
use std::io::{BufWriter, Write};
use std::sync::{Mutex, OnceLock};

static SINK: OnceLock<Option<Mutex<BufWriter<File>>>> = OnceLock::new();

fn sink() -> Option<&'static Mutex<BufWriter<File>>> {
    SINK.get_or_init(|| {
        let path = std::env::var_os("GATK_RS_RANKSUM_DUMP")?;
        match File::create(&path) {
            Ok(f) => Some(Mutex::new(BufWriter::new(f))),
            Err(e) => {
                eprintln!("GATK_RS_RANKSUM_DUMP: cannot create {path:?}: {e}");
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

/// One read of a rank-sum computation.
pub struct RankSumRead<'a> {
    pub qname: &'a [u8],
    pub flags: u16,
    pub class: &'static str,
    pub informative: bool,
    pub read_pos: Option<f64>,
    pub base_q: Option<f64>,
    pub mq: Option<u8>,
    pub start_1based: i64,
    pub cigar: String,
}

fn opt(v: Option<f64>) -> String {
    v.map_or_else(|| "NA".to_string(), |x| format!("{x}"))
}

/// Writes the reads of one annotated call.
pub fn record(contig: &str, pos_1based: u64, vc_end_1based: i32, reads: &[RankSumRead<'_>]) {
    let Some(sink) = sink() else {
        return;
    };
    let mut out = String::new();
    for r in reads {
        out.push_str(&format!(
            "ranksum\t{contig}:{pos_1based}\t{vc_end_1based}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
            String::from_utf8_lossy(r.qname),
            r.flags,
            r.class,
            r.informative,
            opt(r.read_pos),
            opt(r.base_q),
            r.mq.map_or_else(|| "NA".to_string(), |m| m.to_string()),
            r.start_1based,
            r.cigar
        ));
    }
    if let Ok(mut w) = sink.lock() {
        let _ = w.write_all(out.as_bytes());
        let _ = w.flush();
    }
}
