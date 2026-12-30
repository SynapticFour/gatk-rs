//! `GATK_RS_GENOTYPER_DEBUG=<file>`: the subset of Java's `--debug-genotyper-output`
//! (`HaplotypeCallerGenotypingDebugger`) that locates genotyping-input divergences:
//!
//! - `assemblyRegion: <contig>:<start>-<end>` per region that reaches genotyping;
//! - `read <i>: <name> cigar: <cigar> mapQ: <q> loc: [<start>-<end>] unclippedloc: [..] length:<n>`
//!   for the likelihood evidence after realignment (Java `HaplotypeCallerEngine.callRegion`);
//! - `Event at: [VC HC @ <contig>:<pos> ...] with <n> reads and 0 disqualified` plus the
//!   read-allele matrix rows (`<name> <log10>...`) of the reads kept by `retainEvidence`.
//!
//! A region's lines are buffered per thread and appended under a lock, so parallel regions do
//! not interleave. Diagnostic only; output is not used by the caller.

use rust_htslib::bam::Record;
use std::cell::RefCell;
use std::io::Write;
use std::sync::{Mutex, OnceLock};

fn sink() -> Option<&'static Mutex<std::fs::File>> {
    static SINK: OnceLock<Option<Mutex<std::fs::File>>> = OnceLock::new();
    SINK.get_or_init(|| {
        let path = std::env::var_os("GATK_RS_GENOTYPER_DEBUG")?;
        std::fs::File::create(path).ok().map(Mutex::new)
    })
    .as_ref()
}

thread_local! {
    static BUF: RefCell<Option<String>> = const { RefCell::new(None) };
    /// Lines produced before the region block starts (PairHMM read disqualification).
    static PENDING: RefCell<String> = const { RefCell::new(String::new()) };
}

/// Java `AlleleLikelihoods.filterPoorlyModeledEvidence` debug line for a dropped read, plus a
/// gatk-rs-only `read-ll:` line for every scored read (best log10 likelihood and threshold).
pub(crate) fn read_disqualification(
    name: &[u8],
    idx: usize,
    best: f64,
    threshold: f64,
    kept: bool,
) {
    if !enabled() {
        return;
    }
    let name = String::from_utf8_lossy(name);
    PENDING.with(|p| {
        let mut p = p.borrow_mut();
        if !kept {
            p.push_str(&format!(
                "disqualified read: {idx} {name} with max likelihood {best} and threshold {threshold}\n"
            ));
        }
        p.push_str(&format!("read-ll: {name} {best} {threshold}\n"));
    });
}

pub(crate) fn enabled() -> bool {
    sink().is_some()
}

fn unclipped(rec: &Record) -> (i64, i64) {
    let start = rec.pos() + 1;
    let end = i64::from(crate::read_unclip::alignment_end_1based(rec));
    let cig = rec.cigar();
    let lead: i64 = cig
        .iter()
        .take_while(|c| matches!(c.char(), 'S' | 'H'))
        .map(|c| i64::from(c.len()))
        .sum();
    let trail: i64 = cig
        .iter()
        .rev()
        .take_while(|c| matches!(c.char(), 'S' | 'H'))
        .map(|c| i64::from(c.len()))
        .sum();
    (start - lead, end + trail)
}

/// Starts a region block with its realigned likelihood evidence.
pub(crate) fn begin_region(contig: &str, start: u64, end: u64, reads: &[(&Record, Vec<f64>)]) {
    if !enabled() {
        return;
    }
    let mut s = format!("assemblyRegion: {contig}:{start}-{end}\n");
    s.push_str(&PENDING.with(|p| std::mem::take(&mut *p.borrow_mut())));
    for (i, (r, scores)) in reads.iter().enumerate() {
        let (us, ue) = unclipped(r);
        s.push_str(&format!(
            "read {i}: {} cigar: {} mapQ: {} loc: [{}-{}] unclippedloc: [{us}-{ue}] length:{}\n",
            String::from_utf8_lossy(r.qname()),
            r.cigar(),
            r.mapq(),
            r.pos() + 1,
            crate::read_unclip::alignment_end_1based(r),
            r.seq_len(),
        ));
        // Java: one `,score` per haplotype of the (normalized, filtered) likelihood matrix.
        for v in scores {
            s.push_str(&format!(",{v}"));
        }
        s.push('\n');
    }
    BUF.with(|b| *b.borrow_mut() = Some(s));
}

/// Java `AssemblyRegionTrimmer.trim` debug line (the padded span reads and haplotypes are trimmed to).
pub(crate) fn trimmed_span(contig: &str, start: u64, end: u64) {
    if !enabled() {
        return;
    }
    let line = format!("Padded and trimmed the region to this span: {contig}:{start}-{end}\n");
    PENDING.with(|p| p.borrow_mut().push_str(&line));
}

/// Drop lines left by a region that ended before its genotyper block began.
pub(crate) fn reset_pending() {
    if enabled() {
        PENDING.with(|p| p.borrow_mut().clear());
    }
}

/// `createGraph` steps for one k-mer (compared with the Java harness `pk` lines).
pub(crate) fn kmer_graph_steps(kmer: usize, fields: &str) {
    if !enabled() {
        return;
    }
    let line = format!("rust-pk: k={kmer}\t{fields}\n");
    PENDING.with(|p| p.borrow_mut().push_str(&line));
}

/// gatk-rs-only: one `ReadThreadingAssembler.assemble` k-mer attempt and its outcome.
pub(crate) fn kmer_attempt(kmer: usize, allow_lc: bool, allow_nu: bool, outcome: &str) {
    if !enabled() {
        return;
    }
    let line =
        format!("rust-kmer: k={kmer} allow_lc={allow_lc} allow_nu={allow_nu} outcome={outcome}\n");
    PENDING.with(|p| p.borrow_mut().push_str(&line));
}

/// gatk-rs-only: `findBestPaths` outcome per graph (why k-best paths did not become haplotypes).
pub(crate) fn extract_summary(
    kmer: usize,
    paths: usize,
    dup: usize,
    sw_none: usize,
    short: usize,
    ref_len: usize,
    kept: usize,
) {
    if !enabled() {
        return;
    }
    let line = format!(
        "rust-extract: kmer={kmer} paths={paths} dup={dup} sw_none={sw_none} short={short} reflen_mismatch={ref_len} kept={kept}\n"
    );
    PENDING.with(|p| p.borrow_mut().push_str(&line));
}

/// gatk-rs-only: one in-region trim variant with its padding (Java harness `6R253 pad` analogue).
pub(crate) fn trim_padding(
    start: u64,
    end: u64,
    ref_allele: &str,
    alt: &str,
    is_indel: bool,
    padding: u32,
) {
    if !enabled() {
        return;
    }
    let line = format!(
        "rust-trimpad: start={start} end={end} ref={ref_allele} alts={alt} isIndel={is_indel} padding={padding}\n"
    );
    PENDING.with(|p| p.borrow_mut().push_str(&line));
}

/// gatk-rs-only: the trimmed haplotypes used for PairHMM (SIZE_AND_BASE_ORDER), compared with the
/// Java harness `hap-trim-at-loc` trimmed set.
/// Realignment choice per read: best haplotype and the candidates within the informative
/// threshold (`hap:log10L:priority`), for the tie-break comparison with Java's realigned reads.
pub(crate) fn realign_choice(qname: &[u8], best: usize, tied: &[String]) {
    if !enabled() {
        return;
    }
    let line = format!(
        "rust-realign {} best={best} tied={}\n",
        String::from_utf8_lossy(qname),
        tied.join(",")
    );
    PENDING.with(|p| p.borrow_mut().push_str(&line));
}

/// The steps of one read's realignment (`createReadAlignedToRef`): read→haplotype SW cigar,
/// read→ref cigar before and after `leftAlignIndels`, and the last reference / read bases.
pub(crate) fn realign_cigars(qname: &[u8], flags: u16, steps: &str) {
    if !enabled() {
        return;
    }
    let line = format!(
        "rust-realign-cigar {}/{flags} {steps}\n",
        String::from_utf8_lossy(qname)
    );
    PENDING.with(|p| p.borrow_mut().push_str(&line));
}

pub(crate) fn trimmed_haplotypes(haps: &[crate::haplotype::Haplotype]) {
    if !enabled() {
        return;
    }
    let mut out = String::new();
    for (i, h) in haps.iter().enumerate() {
        let cigar = h
            .cigar
            .as_ref()
            .map(|c| c.to_gatk_string())
            .unwrap_or_else(|| ".".into());
        out.push_str(&format!(
            "rust-hap {i}: ref={} cigar={cigar} seq={}\n",
            h.is_reference,
            String::from_utf8_lossy(&h.bases)
        ));
    }
    PENDING.with(|p| p.borrow_mut().push_str(&out));
}

/// Java `PairHMMLikelihoodCalculationEngine.computeReadLikelihoods` debug lines: each PairHMM
/// read (no `length:`) and its processed base qualities (`Arrays.toString(byte[])`).
pub(crate) fn pairhmm_read(idx: usize, r: &Record, quals: &[u8]) {
    if !enabled() {
        return;
    }
    let (us, ue) = unclipped(r);
    let q: Vec<String> = quals.iter().map(|q| (*q as i8).to_string()).collect();
    let line = format!(
        "read {idx}: {} cigar: {} mapQ: {} loc: [{}-{}] unclippedloc: [{us}-{ue}]\n[{}]\n",
        String::from_utf8_lossy(r.qname()),
        r.cigar(),
        r.mapq(),
        r.pos() + 1,
        crate::read_unclip::alignment_end_1based(r),
        q.join(", ")
    );
    PENDING.with(|p| p.borrow_mut().push_str(&line));
}

/// One genotyped event: the reads `retainEvidence` kept, with their allele likelihoods.
pub(crate) fn event(
    contig: &str,
    pos: u64,
    alleles: &[String],
    haps_per_allele: &[Vec<usize>],
    rows: &[(&[u8], &[f64])],
) {
    BUF.with(|b| {
        if let Some(s) = b.borrow_mut().as_mut() {
            s.push_str(&format!(
                "Event at: [VC HC @ {contig}:{pos} alleles=[{}]] with {} reads and 0 disqualified\n",
                alleles.join(", "),
                rows.len()
            ));
            // Java `haplotype alleles key`: allele -> likelihood columns of its haplotypes.
            s.push_str("haplotype alleles key:\n");
            for (a, haps) in alleles.iter().zip(haps_per_allele) {
                let h: Vec<String> = haps.iter().map(|h| h.to_string()).collect();
                s.push_str(&format!("Allele: {a} Haps: {}\n", h.join(", ")));
            }
            s.push_str("Read-allele matrix:\n");
            for (name, vals) in rows {
                s.push_str(&String::from_utf8_lossy(name));
                for v in *vals {
                    s.push_str(&format!(" {v}"));
                }
                s.push('\n');
            }
        }
    });
}

/// Appends the region block to the file.
pub(crate) fn end_region() {
    let Some(sink) = sink() else {
        return;
    };
    if let Some(s) = BUF.with(|b| b.borrow_mut().take()) {
        if let Ok(mut f) = sink.lock() {
            let _ = f.write_all(s.as_bytes());
        }
    }
}
