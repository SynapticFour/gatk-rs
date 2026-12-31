//! Base quality score recalibration: GATK 4.4 `BaseRecalibrator` and `ApplyBQSR` with their
//! default arguments (base substitutions, no BAQ, standard covariates).

pub mod covariates;
pub mod datum;
pub mod engine;
pub mod quantize;
pub mod report;

use covariates::{
    context_from_key, cycle_from_key, key_from_context_str, key_from_cycle, CovariateArgs,
};
use datum::RecalDatum;
use engine::{
    finalize_tables, passes_bqsr_read_filters, process_read, transform_read, EngineConfig,
    RecalTables, Site,
};
use report::{Cell, Table};
use rust_htslib::bam::{self, Read};
use std::collections::{BTreeMap, HashMap};
use std::io::BufRead;
use std::path::Path;

/// One `@RG` line: the covariate key is PU when present, else ID (`ReadGroupCovariate.getID`).
#[derive(Debug, Clone)]
struct ReadGroup {
    id: String,
    pu: Option<String>,
    pl: Option<String>,
}

fn header_read_groups(header: &bam::HeaderView) -> Vec<ReadGroup> {
    let text = String::from_utf8_lossy(header.as_bytes()).to_string();
    let mut out = Vec::new();
    for line in text.lines() {
        if !line.starts_with("@RG\t") {
            continue;
        }
        let mut rg = ReadGroup {
            id: String::new(),
            pu: None,
            pl: None,
        };
        for f in line.split('\t').skip(1) {
            if let Some(v) = f.strip_prefix("ID:") {
                rg.id = v.to_string();
            } else if let Some(v) = f.strip_prefix("PU:") {
                rg.pu = Some(v.to_string());
            } else if let Some(v) = f.strip_prefix("PL:") {
                rg.pl = Some(v.to_string());
            }
        }
        out.push(rg);
    }
    out
}

fn read_rg_id(rec: &bam::Record) -> Option<String> {
    match rec.aux(b"RG") {
        Ok(bam::record::Aux::String(s)) => Some(s.to_string()),
        _ => None,
    }
}

/// `ReadUtils.resetOriginalBaseQualities`: qualities from the OQ tag when present.
fn reset_original_base_qualities(rec: &mut bam::Record) {
    let oq = match rec.aux(b"OQ") {
        Ok(bam::record::Aux::String(s)) => {
            s.as_bytes().iter().map(|&c| c - 33).collect::<Vec<u8>>()
        }
        _ => return,
    };
    if oq.len() != rec.seq_len() {
        return;
    }
    set_quals(rec, &oq);
}

fn set_quals(rec: &mut bam::Record, quals: &[u8]) {
    let qname = rec.qname().to_vec();
    let cigar = rec.cigar().take();
    let seq = rec.seq().as_bytes();
    rec.set(&qname, Some(&cigar), &seq, quals);
}

/// Known sites: start/end (1-based) per contig, sorted by start, with the longest span.
#[derive(Default)]
pub struct KnownSites {
    by_contig: HashMap<String, (Vec<Site>, i64)>,
}

impl KnownSites {
    /// Reads VCF (plain or gzip) records; the end is INFO END when given, else POS + |REF| - 1.
    pub fn load(paths: &[&Path]) -> Result<Self, String> {
        let mut ks = KnownSites::default();
        for p in paths {
            // htslib's BGZF reader reads plain and (b)gzip-compressed files alike.
            let f = rust_htslib::bgzf::Reader::from_path(p)
                .map_err(|e| format!("{}: {e}", p.display()))?;
            let reader = std::io::BufReader::new(f);
            for line in reader.lines() {
                let line = line.map_err(|e| e.to_string())?;
                if line.starts_with('#') || line.is_empty() {
                    continue;
                }
                let mut it = line.splitn(9, '\t');
                let (Some(chrom), Some(pos), Some(_id), Some(r)) =
                    (it.next(), it.next(), it.next(), it.next())
                else {
                    continue;
                };
                let info = it.nth(3).unwrap_or(".");
                let start: i64 = pos
                    .parse()
                    .map_err(|_| format!("bad POS in {}", p.display()))?;
                let end = info
                    .split(';')
                    .find_map(|kv| kv.strip_prefix("END=").and_then(|v| v.parse::<i64>().ok()))
                    .unwrap_or(start + r.len() as i64 - 1);
                let e = ks
                    .by_contig
                    .entry(chrom.to_string())
                    .or_insert((Vec::new(), 0));
                e.0.push(Site { start, end });
                e.1 = e.1.max(end - start);
            }
        }
        for (sites, _) in ks.by_contig.values_mut() {
            sites.sort_by_key(|s| (s.start, s.end));
        }
        Ok(ks)
    }

    /// Sites overlapping `[start, end]` (`FeatureContext.getValues` over the read).
    fn overlapping(&self, contig: &str, start: i64, end: i64) -> Vec<Site> {
        let Some((sites, max_span)) = self.by_contig.get(contig) else {
            return Vec::new();
        };
        let hi = sites.partition_point(|s| s.start <= end);
        let lo = sites.partition_point(|s| s.start < start - max_span);
        sites[lo..hi]
            .iter()
            .filter(|s| s.end >= start)
            .copied()
            .collect()
    }
}

pub struct BaseRecalibratorArgs<'a> {
    pub input: &'a Path,
    pub reference: &'a Path,
    pub known_sites: Vec<&'a Path>,
    pub output: &'a Path,
    pub use_original_qualities: bool,
}

const COVARIATE_NAMES: &str =
    "ReadGroupCovariate,QualityScoreCovariate,ContextCovariate,CycleCovariate";

/// `BaseRecalibrator`: one pass over the reads, then the report.
pub fn run_base_recalibrator(a: &BaseRecalibratorArgs<'_>) -> Result<(), String> {
    let mut reader = bam::Reader::from_path(a.input).map_err(|e| e.to_string())?;
    let header = reader.header().clone();
    let rgs = header_read_groups(&header);
    if rgs.is_empty() {
        return Err("Number of read groups must be >= 1, but is 0".into());
    }
    // `ReadGroupCovariate`: keys in header order, deduplicated by covariate ID.
    let mut rg_keys: Vec<String> = Vec::new();
    let mut key_of_id: HashMap<String, i32> = HashMap::new();
    let mut platform_of_id: HashMap<String, Option<String>> = HashMap::new();
    for rg in &rgs {
        let cov_id = rg.pu.clone().unwrap_or_else(|| rg.id.clone());
        let k = match rg_keys.iter().position(|x| *x == cov_id) {
            Some(i) => i as i32,
            None => {
                rg_keys.push(cov_id);
                rg_keys.len() as i32 - 1
            }
        };
        key_of_id.insert(rg.id.clone(), k);
        platform_of_id.insert(rg.id.clone(), rg.pl.clone());
    }
    let known = KnownSites::load(&a.known_sites)?;
    let fasta = rust_htslib::faidx::Reader::from_path(a.reference).map_err(|e| e.to_string())?;
    let cfg = EngineConfig::default();
    let mut tables = RecalTables::default();
    let tid_names: Vec<String> = (0..header.target_count())
        .map(|t| String::from_utf8_lossy(header.tid2name(t)).to_string())
        .collect();
    let mut rec = bam::Record::new();
    while let Some(r) = reader.read(&mut rec) {
        r.map_err(|e| e.to_string())?;
        if !passes_bqsr_read_filters(&rec) {
            continue;
        }
        let contig = &tid_names[rec.tid() as usize];
        let rg_id = read_rg_id(&rec).ok_or_else(|| {
            format!(
                "read {} has no read group",
                String::from_utf8_lossy(rec.qname())
            )
        })?;
        let rg_key = *key_of_id
            .get(&rg_id)
            .ok_or_else(|| format!("read group {rg_id} is not in the header"))?;
        // `parsePlatformForRead` without --default-platform.
        if platform_of_id
            .get(&rg_id)
            .and_then(|p| p.as_ref())
            .is_none()
        {
            return Err(format!(
                "The input .bam file contains reads with no platform information. First observed at read with name = {}",
                String::from_utf8_lossy(rec.qname())
            ));
        }
        let sites = known.overlapping(contig, rec.pos() + 1, rec.cigar().end_pos());
        let mut original = rec.clone();
        if a.use_original_qualities {
            reset_original_base_qualities(&mut original);
        }
        let t = transform_read(&original);
        if t.seq_len() == 0 {
            continue;
        }
        let start0 = t.pos() as usize;
        let end1 = t.cigar().end_pos() as usize;
        let ref_bases = if end1 > start0 {
            fasta
                .fetch_seq(contig, start0, end1 - 1)
                .map_err(|e| e.to_string())?
                .to_vec()
        } else {
            Vec::new()
        };
        process_read(&mut tables, &t, rg_key, &ref_bases, &sites, &cfg)?;
    }
    finalize_tables(&mut tables);
    let quant = quantize::QuantizationInfo::from_tables(&mut tables, 16);
    let text = build_report(&mut tables, &quant, &rg_keys, &cfg.covariates);
    std::fs::write(a.output, text).map_err(|e| format!("{}: {e}", a.output.display()))
}

fn arguments_table() -> Table {
    let mut t = Table::new(
        "Arguments",
        "Recalibration argument collection values used in this run",
        &[("Argument", "%s"), ("Value", "")],
    );
    let rows: [(&str, &str); 17] = [
        ("covariate", COVARIATE_NAMES),
        ("no_standard_covs", "false"),
        ("run_without_dbsnp", "false"),
        ("solid_recal_mode", "SET_Q_ZERO"),
        ("solid_nocall_strategy", "THROW_EXCEPTION"),
        ("mismatches_context_size", "2"),
        ("indels_context_size", "3"),
        ("mismatches_default_quality", "-1"),
        ("deletions_default_quality", "45"),
        ("insertions_default_quality", "45"),
        ("maximum_cycle_value", "500"),
        ("low_quality_tail", "2"),
        ("default_platform", "null"),
        ("force_platform", "null"),
        ("quantizing_levels", "16"),
        ("recalibration_report", "null"),
        ("binary_tag_name", "null"),
    ];
    for (k, v) in rows {
        t.rows.push(vec![Cell::Str(k.into()), Cell::Str(v.into())]);
    }
    t
}

fn build_report(
    tables: &mut RecalTables,
    quant: &quantize::QuantizationInfo,
    rg_keys: &[String],
    _cov: &CovariateArgs,
) -> String {
    let mut q = Table::new(
        "Quantized",
        "Quality quantization map",
        &[
            ("QualityScore", "%d"),
            ("Count", "%d"),
            ("QuantizedScore", "%d"),
        ],
    );
    for (qual, (&count, &qq)) in quant.counts.iter().zip(quant.quantized.iter()).enumerate() {
        q.rows.push(vec![
            Cell::Long(qual as i64),
            Cell::Long(count),
            Cell::Long(i64::from(qq)),
        ]);
    }
    let rg_name = |k: i32| Cell::Str(rg_keys[k as usize].clone());
    let mut t0 = Table::new(
        "RecalTable0",
        "",
        &[
            ("ReadGroup", "%s"),
            ("EventType", "%s"),
            ("EmpiricalQuality", "%.4f"),
            ("EstimatedQReported", "%.4f"),
            ("Observations", "%d"),
            ("Errors", "%.2f"),
        ],
    );
    for (&(rg, _ev), d) in tables.read_group.iter_mut() {
        t0.rows.push(vec![
            rg_name(rg),
            Cell::Str("M".into()),
            Cell::Double(d.empirical_quality(), 4),
            Cell::Double(d.estimated_q_reported(), 4),
            Cell::Long(d.num_observations()),
            Cell::Double(d.num_mismatches(), 2),
        ]);
    }
    let mut t1 = Table::new(
        "RecalTable1",
        "",
        &[
            ("ReadGroup", "%s"),
            ("QualityScore", "%d"),
            ("EventType", "%s"),
            ("EmpiricalQuality", "%.4f"),
            ("Observations", "%d"),
            ("Errors", "%.2f"),
        ],
    );
    for (&(rg, qs, _ev), d) in tables.quality.iter_mut() {
        t1.rows.push(vec![
            rg_name(rg),
            Cell::Long(i64::from(qs)),
            Cell::Str("M".into()),
            Cell::Double(d.empirical_quality(), 4),
            Cell::Long(d.num_observations()),
            Cell::Double(d.num_mismatches(), 2),
        ]);
    }
    let mut t2 = Table::new(
        "RecalTable2",
        "",
        &[
            ("ReadGroup", "%s"),
            ("QualityScore", "%d"),
            ("CovariateValue", "%s"),
            ("CovariateName", "%s"),
            ("EventType", "%s"),
            ("EmpiricalQuality", "%.4f"),
            ("Observations", "%d"),
            ("Errors", "%.2f"),
        ],
    );
    for (&(rg, qs, ck, _ev), d) in tables.context.iter_mut() {
        t2.rows.push(vec![
            rg_name(rg),
            Cell::Long(i64::from(qs)),
            Cell::Str(context_from_key(ck)),
            Cell::Str("Context".into()),
            Cell::Str("M".into()),
            Cell::Double(d.empirical_quality(), 4),
            Cell::Long(d.num_observations()),
            Cell::Double(d.num_mismatches(), 2),
        ]);
    }
    for (&(rg, qs, ck, _ev), d) in tables.cycle.iter_mut() {
        t2.rows.push(vec![
            rg_name(rg),
            Cell::Long(i64::from(qs)),
            Cell::Str(cycle_from_key(ck).to_string()),
            Cell::Str("Cycle".into()),
            Cell::Str("M".into()),
            Cell::Double(d.empirical_quality(), 4),
            Cell::Long(d.num_observations()),
            Cell::Double(d.num_mismatches(), 2),
        ]);
    }
    report::write_report(&[arguments_table(), q, t0, t1, t2])
}

/// The tables of a recalibration report, keyed by read-group name.
pub struct RecalibrationReport {
    /// Read-group covariate value → table index.
    rg_index: HashMap<String, usize>,
    read_group: HashMap<usize, RecalDatum>,
    quality: HashMap<(usize, i32), RecalDatum>,
    context: HashMap<(usize, i32, i32), RecalDatum>,
    cycle: HashMap<(usize, i32, i32), RecalDatum>,
    pub quantized: Vec<u8>,
}

impl RecalibrationReport {
    fn rg(&mut self, name: &str) -> usize {
        let n = self.rg_index.len();
        *self.rg_index.entry(name.to_string()).or_insert(n)
    }
}

fn col(t: &report::ParsedTable, name: &str) -> Result<usize, String> {
    t.columns
        .iter()
        .position(|c| c == name)
        .ok_or_else(|| format!("{}: no column {name}", t.name))
}

fn num<T: std::str::FromStr>(s: &str) -> Result<T, String> {
    s.parse()
        .map_err(|_| format!("bad number '{s}' in recalibration report"))
}

impl RecalibrationReport {
    pub fn read(path: &Path) -> Result<Self, String> {
        let text = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
        let tables = report::parse_report(&text)?;
        let get = |n: &str| {
            tables
                .iter()
                .find(|t| t.name == n)
                .ok_or_else(|| format!("report has no {n} table"))
        };
        let mut r = RecalibrationReport {
            rg_index: HashMap::new(),
            read_group: HashMap::new(),
            quality: HashMap::new(),
            context: HashMap::new(),
            cycle: HashMap::new(),
            quantized: Vec::new(),
        };
        let qt = get("Quantized")?;
        let (qc, qv) = (col(qt, "QualityScore")?, col(qt, "QuantizedScore")?);
        let mut quant = vec![0u8; qt.rows.len()];
        for row in &qt.rows {
            let q: usize = num(&row[qc])?;
            if q < quant.len() {
                quant[q] = num(&row[qv])?;
            }
        }
        r.quantized = quant;
        let t0 = get("RecalTable0")?;
        let (rg, est, obs, err) = (
            col(t0, "ReadGroup")?,
            col(t0, "EstimatedQReported")?,
            col(t0, "Observations")?,
            col(t0, "Errors")?,
        );
        for row in &t0.rows {
            let d = RecalDatum::from_report(num(&row[obs])?, num(&row[err])?, num(&row[est])?);
            let i = r.rg(&row[rg]);
            r.read_group.insert(i, d);
        }
        let t1 = get("RecalTable1")?;
        let (rg, qs, obs, err) = (
            col(t1, "ReadGroup")?,
            col(t1, "QualityScore")?,
            col(t1, "Observations")?,
            col(t1, "Errors")?,
        );
        for row in &t1.rows {
            let q: i32 = num(&row[qs])?;
            // `RecalibrationReport.parseQualityScoreTable`: the estimated quality is the
            // reported quality itself.
            let d = RecalDatum::from_report(num(&row[obs])?, num(&row[err])?, f64::from(q));
            let i = r.rg(&row[rg]);
            r.quality.insert((i, q), d);
        }
        let t2 = get("RecalTable2")?;
        let (rg, qs, cv, cn, obs, err) = (
            col(t2, "ReadGroup")?,
            col(t2, "QualityScore")?,
            col(t2, "CovariateValue")?,
            col(t2, "CovariateName")?,
            col(t2, "Observations")?,
            col(t2, "Errors")?,
        );
        for row in &t2.rows {
            let q: i32 = num(&row[qs])?;
            let d = RecalDatum::from_report(num(&row[obs])?, num(&row[err])?, f64::from(q));
            let i = r.rg(&row[rg]);
            match row[cn].as_str() {
                "Context" => {
                    r.context.insert((i, q, key_from_context_str(&row[cv])), d);
                }
                "Cycle" => {
                    let c: i32 = num(&row[cv])?;
                    r.cycle.insert((i, q, key_from_cycle(c, i32::MAX)?), d);
                }
                other => return Err(format!("unknown covariate {other} in RecalTable2")),
            }
        }
        Ok(r)
    }
}

pub struct ApplyBqsrArgs<'a> {
    pub input: &'a Path,
    pub bqsr_recal_file: &'a Path,
    pub output: &'a Path,
    pub static_quantized_quals: Vec<u8>,
    pub round_down_quantized: bool,
    pub use_original_qualities: bool,
    pub emit_original_quals: bool,
    pub command_line: String,
}

/// `BQSRReadTransformer.hierarchicalBayesianQualityEstimate`.
fn hierarchical_estimate(
    epsilon: f64,
    rg: &mut RecalDatum,
    qs: Option<&mut RecalDatum>,
    covs: [Option<&mut RecalDatum>; 2],
) -> f64 {
    let global_delta_q = rg.empirical_quality_with_prior(epsilon) - epsilon;
    let delta_q_reported = match qs {
        Some(d) => {
            d.empirical_quality_with_prior(global_delta_q + epsilon) - (global_delta_q + epsilon)
        }
        None => 0.0,
    };
    let conditional_prior2 = delta_q_reported + global_delta_q + epsilon;
    let mut delta_cov = 0.0;
    for d in covs.into_iter().flatten() {
        delta_cov += d.empirical_quality_with_prior(conditional_prior2) - conditional_prior2;
    }
    conditional_prior2 + delta_cov
}

/// `QualityUtils.qualToProb(int)` through the byte cache.
fn qual_to_prob(q: usize) -> f64 {
    1.0 - datum::qual_to_error_prob(q as f64)
}

/// `BQSRReadTransformer.constructStaticQuantizedMapping`.
fn static_quantized_mapping(quals: &[u8], round_down: bool) -> Vec<u8> {
    const MAX_QUAL: usize = 254;
    const MIN_USABLE: usize = 6;
    let mut mapping = vec![0u8; MAX_QUAL];
    let mut sorted: Vec<usize> = quals.iter().map(|&q| q as usize).collect();
    sorted.sort_unstable();
    for (i, m) in mapping.iter_mut().enumerate().take(MIN_USABLE) {
        *m = i as u8;
    }
    if sorted.len() == 1 {
        for m in mapping.iter_mut().skip(MIN_USABLE) {
            *m = sorted[0] as u8;
        }
        return mapping;
    }
    let mut previous = MIN_USABLE;
    let mut previous_prob = qual_to_prob(previous);
    for &next in &sorted {
        let next_prob = qual_to_prob(next);
        for (i, m) in mapping.iter_mut().enumerate().take(next).skip(previous) {
            if round_down {
                *m = previous as u8;
            } else {
                let p = qual_to_prob(i);
                *m = if p - previous_prob > next_prob - p {
                    next as u8
                } else {
                    previous as u8
                };
            }
        }
        previous = next;
        previous_prob = next_prob;
    }
    for m in mapping.iter_mut().skip(previous) {
        *m = previous as u8;
    }
    mapping
}

/// `ApplyBQSR`: recalibrates every read's base qualities with the report's tables.
pub fn run_apply_bqsr(a: &ApplyBqsrArgs<'_>) -> Result<(), String> {
    let mut report = RecalibrationReport::read(a.bqsr_recal_file)?;
    let mut reader = bam::Reader::from_path(a.input).map_err(|e| e.to_string())?;
    let header_view = reader.header().clone();
    let rgs = header_read_groups(&header_view);
    let cov_id_of: HashMap<String, String> = rgs
        .iter()
        .map(|rg| {
            (
                rg.id.clone(),
                rg.pu.clone().unwrap_or_else(|| rg.id.clone()),
            )
        })
        .collect();
    let mut header = bam::Header::from_template(&header_view);
    let mut pg = bam::header::HeaderRecord::new(b"PG");
    pg.push_tag(b"ID", "GATK ApplyBQSR");
    pg.push_tag(b"VN", "4.4.0.0");
    pg.push_tag(b"CL", &a.command_line);
    pg.push_tag(b"PN", "GATK ApplyBQSR");
    header.push_record(&pg);
    let mut writer =
        bam::Writer::from_path(a.output, &header, bam::Format::Bam).map_err(|e| e.to_string())?;
    // `noQuantization` (`--quantize-quals 0`, the default): identity below MAX_SAM_QUAL_SCORE.
    let mut quantized = report.quantized.clone();
    for (i, q) in quantized.iter_mut().enumerate().take(93) {
        *q = i as u8;
    }
    let static_map = if a.static_quantized_quals.is_empty() {
        None
    } else {
        Some(static_quantized_mapping(
            &a.static_quantized_quals,
            a.round_down_quantized,
        ))
    };
    let cov_args = CovariateArgs::default();
    let mut rec = bam::Record::new();
    while let Some(r) = reader.read(&mut rec) {
        r.map_err(|e| e.to_string())?;
        if a.use_original_qualities {
            reset_original_base_qualities(&mut rec);
        }
        if a.emit_original_quals && rec.aux(b"OQ").is_err() {
            let oq: String = rec.qual().iter().map(|&q| (q + 33) as char).collect();
            rec.push_aux(b"OQ", bam::record::Aux::String(&oq))
                .map_err(|e| e.to_string())?;
        }
        let _ = rec.remove_aux(b"BI");
        let _ = rec.remove_aux(b"BD");
        if let Some(rg_id) = read_rg_id(&rec) {
            if let Some(cov_id) = cov_id_of.get(&rg_id) {
                recalibrate_read(
                    &mut rec,
                    cov_id,
                    &mut report,
                    &quantized,
                    static_map.as_deref(),
                    &cov_args,
                )?;
            }
        }
        writer.write(&rec).map_err(|e| e.to_string())?;
    }
    Ok(())
}

fn recalibrate_read(
    rec: &mut bam::Record,
    cov_id: &str,
    report: &mut RecalibrationReport,
    quantized: &[u8],
    static_map: Option<&[u8]>,
    cov_args: &CovariateArgs,
) -> Result<(), String> {
    let n = rec.seq_len();
    if n == 0 {
        return Ok(());
    }
    let Some(&id) = report.rg_index.get(cov_id) else {
        return Ok(());
    };
    let RecalibrationReport {
        read_group,
        quality,
        context,
        cycle,
        ..
    } = report;
    let Some(rg_datum) = read_group.get_mut(&id) else {
        return Ok(());
    };
    let keys = covariates::compute_keys(rec, 0, cov_args)?;
    let mut quals = rec.qual().to_vec();
    let epsilon = rg_datum.estimated_q_reported();
    for offset in 0..n {
        if quals[offset] < engine::PRESERVE_QSCORES_LESS_THAN {
            continue;
        }
        let k = keys[offset];
        let q = k[1];
        // The datums live in the tables and cache their empirical quality on first use, as
        // Java's `RecalDatum.getEmpiricalQuality(prior)` does.
        let qs = quality.get_mut(&(id, q));
        let ctx = if k[2] >= 0 {
            context.get_mut(&(id, q, k[2]))
        } else {
            None
        };
        let cyc = if k[3] >= 0 {
            cycle.get_mut(&(id, q, k[3]))
        } else {
            None
        };
        let d = hierarchical_estimate(epsilon, rg_datum, qs, [ctx, cyc]);
        // `getRecalibratedQual`: `boundQual(fastRound(d), MAX_RECALIBRATED_Q_SCORE)`.
        let rounded = if d > 0.0 {
            (d + 0.5) as i32
        } else {
            (d - 0.5) as i32
        };
        let bounded = rounded.clamp(1, i32::from(datum::MAX_RECALIBRATED_Q_SCORE)) as usize;
        let recal = quantized[bounded];
        quals[offset] = match static_map {
            Some(m) => m[recal as usize],
            None => recal,
        };
    }
    set_quals(rec, &quals);
    Ok(())
}

#[allow(dead_code)]
fn _unused(_: BTreeMap<(), ()>) {}
