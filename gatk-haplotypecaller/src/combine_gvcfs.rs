//! CombineGVCFs: merge single- or multi-sample gVCFs into one multi-sample gVCF.
//!
//! A port of GATK 4.4 `CombineGVCFs` on `MultiVariantWalkerGroupedOnStart`, streaming:
//! - the inputs are read in step, in the order htsjdk's `MergingIterator` gives (a
//!   `java.util.PriorityQueue` of the inputs, compared by contig and start only);
//! - records are grouped by start and handed to `apply`, which closes earlier states at the
//!   intermediate stop sites (`createIntermediateVariants`) and at the new start
//!   (`mergeWithNewVCs` / `endPreviousStates`);
//! - stopped contexts with a real ALT allele go through the reference-confidence merger
//!   ([`crate::ref_confidence_merger`]), the others become one reference block
//!   (`referenceBlockMerge`).
//!
//! Values are carried as the text the inputs hold and written the way htsjdk's `VCFEncoder`
//! writes them; merged INFO values (medians, `RAW_MQandDP` sums, `DP`) are formatted like
//! Java's `Integer`/`Double`/`String` attributes.

use crate::ref_confidence_merger::{
    merge_reference_confidence, MergeAllele, MergeGenotype, MergeVcInput, NON_REF_ALLELE,
};
use gatk_common::java_number_format::format_vcf_double;
use gatk_common::{GatkError, GatkResult};
use gatk_core::io::vcf::htsjdk_genotype_key_order;
use gatk_core::reference::{parse_intervals_cli_string, ReferenceWindowCache, SequenceDictionary};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::io::{BufRead, BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::rc::Rc;

/// CLI / library options for CombineGVCFs.
#[derive(Debug, Clone)]
pub struct CombineGvcfsArgs {
    pub reference: PathBuf,
    pub variant_paths: Vec<PathBuf>,
    pub output: PathBuf,
    /// Optional `-L` interval string (same grammar as HaplotypeCaller).
    pub intervals: Option<String>,
}

// ---------------------------------------------------------------------------------------
// Variant contexts as read
// ---------------------------------------------------------------------------------------

/// One sample column: the FORMAT keys of its row and their text values.
#[derive(Debug, Clone)]
pub(crate) struct Gt {
    pub(crate) name: Rc<str>,
    pub(crate) fields: Vec<(Rc<str>, String)>,
}

impl Gt {
    pub(crate) fn get(&self, key: &str) -> Option<&str> {
        self.fields
            .iter()
            .find(|(k, _)| &**k == key)
            .map(|(_, v)| v.as_str())
    }
    pub(crate) fn has(&self, key: &str) -> bool {
        self.get(key).is_some_and(|v| v != ".")
    }
    /// Ploidy and phasing of the GT field (diploid unphased when absent).
    pub(crate) fn ploidy_phased(&self) -> (usize, bool) {
        match self.get("GT") {
            Some(gt) if gt != "." => (
                gt.split(['/', '|']).count(),
                gt.contains('|') && !gt.contains('/'),
            ),
            Some(_) => (1, false),
            None => (2, false),
        }
    }
    pub(crate) fn int_list(&self, key: &str) -> Option<Vec<i32>> {
        let v = self.get(key)?;
        if v == "." {
            return None;
        }
        v.split(',').map(|x| x.parse::<i32>().ok()).collect()
    }
}

#[derive(Debug, Clone)]
pub(crate) struct Vc {
    pub(crate) contig: Rc<str>,
    pub(crate) contig_idx: usize,
    pub(crate) start: u64,
    pub(crate) end: u64,
    pub(crate) id: String,
    /// REF first.
    pub(crate) alleles: Vec<String>,
    /// INFO in file order; `None` for a flag.
    pub(crate) info: Vec<(String, Option<String>)>,
    pub(crate) genotypes: Vec<Gt>,
    pub(crate) source: usize,
}

impl Vc {
    pub(crate) fn n_alleles(&self) -> usize {
        self.alleles.len()
    }
    pub(crate) fn sample_names(&self) -> impl Iterator<Item = &Rc<str>> {
        self.genotypes.iter().map(|g| &g.name)
    }
    pub(crate) fn info(&self, key: &str) -> Option<&str> {
        self.info
            .iter()
            .find(|(k, _)| k == key)
            .and_then(|(_, v)| v.as_deref())
    }
}

// ---------------------------------------------------------------------------------------
// Input
// ---------------------------------------------------------------------------------------

pub(crate) struct Header {
    pub(crate) meta: Vec<String>,
    pub(crate) samples: Vec<Rc<str>>,
    pub(crate) info_types: HashMap<String, String>,
}

pub(crate) struct Input {
    pub(crate) lines: Box<dyn BufRead>,
    pub(crate) header: Header,
    pub(crate) source: usize,
    pub(crate) peeked: Option<Vc>,
    pub(crate) buf: String,
    pub(crate) line_no: u64,
    pub(crate) path: PathBuf,
}

pub(crate) fn open_text(path: &Path) -> GatkResult<Box<dyn BufRead>> {
    let file = std::fs::File::open(path)
        .map_err(|e| GatkError::io(format!("open {}", path.display()), e))?;
    let gz = path
        .extension()
        .and_then(|e| e.to_str())
        .is_some_and(|e| e.eq_ignore_ascii_case("gz"));
    let r: Box<dyn Read> = if gz {
        Box::new(flate2::read::MultiGzDecoder::new(file))
    } else {
        Box::new(file)
    };
    Ok(Box::new(BufReader::with_capacity(1 << 20, r)))
}

fn header_id(line: &str) -> Option<&str> {
    let rest = line.split_once("<ID=")?.1;
    Some(rest.split([',', '>']).next().unwrap_or(rest))
}

fn header_type(line: &str) -> Option<&str> {
    let rest = line.split_once(",Type=")?.1;
    Some(rest.split([',', '>']).next().unwrap_or(rest))
}

impl Input {
    pub(crate) fn open(path: &Path, source: usize) -> GatkResult<Self> {
        let mut lines = open_text(path)?;
        let mut meta = Vec::new();
        let samples;
        let mut info_types = HashMap::new();
        let mut buf = String::new();
        let mut line_no = 0;
        loop {
            buf.clear();
            let n = lines
                .read_line(&mut buf)
                .map_err(|e| GatkError::io(format!("read {}", path.display()), e))?;
            if n == 0 {
                return Err(GatkError::argument(format!(
                    "{}: no #CHROM header line",
                    path.display()
                )));
            }
            line_no += 1;
            let line = buf.trim_end_matches(['\n', '\r']);
            if let Some(rest) = line.strip_prefix("#CHROM") {
                samples = rest.split('\t').skip(9).map(Rc::from).collect();
                break;
            }
            if line.starts_with("##INFO=") {
                if let (Some(id), Some(t)) = (header_id(line), header_type(line)) {
                    info_types.insert(id.to_string(), t.to_string());
                }
            }
            meta.push(line.to_string());
        }
        buf.clear();
        Ok(Input {
            lines,
            header: Header {
                meta,
                samples,
                info_types,
            },
            source,
            peeked: None,
            buf,
            line_no,
            path: path.to_path_buf(),
        })
    }

    pub(crate) fn read(
        &mut self,
        dict: &SequenceDictionary,
        contigs: &ContigNames,
    ) -> GatkResult<Option<Vc>> {
        loop {
            self.buf.clear();
            let n = self
                .lines
                .read_line(&mut self.buf)
                .map_err(|e| GatkError::io(format!("read {}", self.path.display()), e))?;
            if n == 0 {
                return Ok(None);
            }
            self.line_no += 1;
            let line = self.buf.trim_end_matches(['\n', '\r']);
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            return parse_record(line, &self.header.samples, self.source, dict, contigs)
                .map(Some)
                .map_err(|e| {
                    GatkError::argument(format!("{}:{}: {e}", self.path.display(), self.line_no))
                });
        }
    }
}

/// Interned contig names, in dictionary order.
pub(crate) struct ContigNames {
    pub(crate) names: Vec<Rc<str>>,
    pub(crate) index: HashMap<String, usize>,
}

fn parse_record(
    line: &str,
    samples: &[Rc<str>],
    source: usize,
    _dict: &SequenceDictionary,
    contigs: &ContigNames,
) -> Result<Vc, String> {
    let f: Vec<&str> = line.split('\t').collect();
    if f.len() < 8 {
        return Err("fewer than 8 columns".into());
    }
    let contig_idx = *contigs
        .index
        .get(f[0])
        .ok_or_else(|| format!("contig {} is not in the reference dictionary", f[0]))?;
    let start: u64 = f[1].parse().map_err(|_| format!("bad POS {}", f[1]))?;
    let mut alleles = vec![f[3].to_string()];
    if f[4] != "." {
        alleles.extend(f[4].split(',').map(str::to_string));
    }
    let mut info = Vec::new();
    if f[7] != "." {
        for kv in f[7].split(';') {
            match kv.split_once('=') {
                Some((k, v)) => info.push((k.to_string(), Some(v.to_string()))),
                None => info.push((kv.to_string(), None)),
            }
        }
    }
    let end = info
        .iter()
        .find(|(k, _)| k == "END")
        .and_then(|(_, v)| v.as_deref())
        .and_then(|v| v.parse::<u64>().ok())
        .unwrap_or(start + f[3].len() as u64 - 1);
    let mut genotypes = Vec::with_capacity(samples.len());
    if f.len() > 9 {
        let keys: Vec<Rc<str>> = f[8].split(':').map(Rc::from).collect();
        for (i, name) in samples.iter().enumerate() {
            let col = f.get(9 + i).copied().unwrap_or(".");
            let vals: Vec<&str> = col.split(':').collect();
            let fields = keys
                .iter()
                .enumerate()
                .map(|(j, k)| (k.clone(), vals.get(j).copied().unwrap_or(".").to_string()))
                .collect();
            genotypes.push(Gt {
                name: name.clone(),
                fields,
            });
        }
    }
    Ok(Vc {
        contig: contigs.names[contig_idx].clone(),
        contig_idx,
        start,
        end,
        id: f[2].to_string(),
        alleles,
        info,
        genotypes,
        source,
    })
}

// ---------------------------------------------------------------------------------------
// htsjdk MergingIterator over java.util.PriorityQueue
// ---------------------------------------------------------------------------------------

/// `java.util.PriorityQueue` (binary heap, `siftUp` / `siftDown` as in the JDK) of input
/// indices keyed by the peeked record's (contig, start). Ties keep heap order, exactly as
/// `MergingIterator` returns them.
struct JavaPriorityQueue {
    heap: Vec<usize>,
}

impl JavaPriorityQueue {
    fn key(inputs: &[Input], i: usize) -> (usize, u64) {
        let v = inputs[i]
            .peeked
            .as_ref()
            .expect("queued input has a record");
        (v.contig_idx, v.start)
    }
    fn offer(&mut self, inputs: &[Input], x: usize) {
        let mut k = self.heap.len();
        self.heap.push(x);
        let kx = Self::key(inputs, x);
        while k > 0 {
            let parent = (k - 1) >> 1;
            let e = self.heap[parent];
            if kx >= Self::key(inputs, e) {
                break;
            }
            self.heap[k] = e;
            k = parent;
        }
        self.heap[k] = x;
    }
    fn poll(&mut self, inputs: &[Input]) -> Option<usize> {
        if self.heap.is_empty() {
            return None;
        }
        let result = self.heap[0];
        let x = self.heap.pop().expect("non-empty");
        let n = self.heap.len();
        if n > 0 {
            let kx = Self::key(inputs, x);
            let mut k = 0;
            let half = n >> 1;
            while k < half {
                let mut child = 2 * k + 1;
                let mut c = self.heap[child];
                let right = child + 1;
                if right < n && Self::key(inputs, c) > Self::key(inputs, self.heap[right]) {
                    child = right;
                    c = self.heap[child];
                }
                if kx <= Self::key(inputs, c) {
                    break;
                }
                self.heap[k] = c;
                k = child;
            }
            self.heap[k] = x;
        }
        Some(result)
    }
}

// ---------------------------------------------------------------------------------------
// Reference
// ---------------------------------------------------------------------------------------

pub(crate) struct Reference {
    pub(crate) cache: ReferenceWindowCache,
    pub(crate) dict: SequenceDictionary,
    pub(crate) contig: Option<(usize, Vec<u8>)>,
    pub(crate) names: Rc<ContigNames>,
}

impl Reference {
    pub(crate) fn contig_bases(&mut self, idx: usize) -> GatkResult<&[u8]> {
        if self.contig.as_ref().map(|(i, _)| *i) != Some(idx) {
            let name = self.names.names[idx].clone();
            let len = self.dict.contig(&name).map(|c| c.length).unwrap_or(0);
            let bytes = self
                .cache
                .get_interval_bytes(&self.dict, &name, 1, len)?
                .to_ascii_uppercase();
            self.contig = Some((idx, bytes));
        }
        Ok(&self.contig.as_ref().expect("loaded").1)
    }
    /// Base at a 1-based position; 0 past the contig ends (Java `Arrays.copyOfRange` pads with 0).
    pub(crate) fn base(&mut self, idx: usize, pos: u64) -> GatkResult<u8> {
        let b = self.contig_bases(idx)?;
        Ok(if pos >= 1 && (pos as usize) <= b.len() {
            b[pos as usize - 1]
        } else {
            0
        })
    }
}

// ---------------------------------------------------------------------------------------
// Output records
// ---------------------------------------------------------------------------------------

/// A Java attribute value: written as `Integer.toString`, `VCFEncoder.formatVCFDouble` or as is.
#[derive(Debug, Clone)]
pub(crate) enum Attr {
    Int(i64),
    Double(f64),
    Str(String),
}

impl Attr {
    pub(crate) fn write(&self) -> String {
        match self {
            Attr::Int(i) => i.to_string(),
            Attr::Double(d) => format_vcf_double(*d),
            Attr::Str(s) => s.clone(),
        }
    }
}

struct OutGt {
    name: Rc<str>,
    /// FORMAT fields except GT, in the input's order.
    fields: Vec<(Rc<str>, String)>,
    ploidy: usize,
    phased: bool,
}

struct OutRecord {
    contig: Rc<str>,
    start: u64,
    id: String,
    alleles: Vec<String>,
    info: BTreeMap<String, Attr>,
    genotypes: Vec<OutGt>,
}

/// GT set to no-call, every other field kept (`makeGenotypeCall(SET_TO_NO_CALL)` on a
/// `GenotypeBuilder(g)`).
fn no_call_genotype(g: &Gt, pl: Option<&[i32]>, ad: Option<&[i32]>) -> OutGt {
    let (ploidy, phased) = g.ploidy_phased();
    let fields = g
        .fields
        .iter()
        .filter(|(k, _)| &**k != "GT")
        .map(|(k, v)| {
            let v = match (&**k, pl, ad) {
                ("PL", Some(pl), _) => join_ints(pl),
                ("AD", _, Some(ad)) => join_ints(ad),
                _ => v.clone(),
            };
            (k.clone(), v)
        })
        .collect();
    OutGt {
        name: g.name.clone(),
        fields,
        ploidy,
        phased,
    }
}

fn join_ints(v: &[i32]) -> String {
    let mut s = String::new();
    for (i, x) in v.iter().enumerate() {
        if i > 0 {
            s.push(',');
        }
        s.push_str(&x.to_string());
    }
    s
}

struct Writer {
    out: Box<dyn Write>,
    samples: Vec<Rc<str>>,
    line: String,
}

impl Writer {
    fn write(&mut self, r: &OutRecord) -> GatkResult<()> {
        let l = &mut self.line;
        l.clear();
        l.push_str(&r.contig);
        l.push('\t');
        l.push_str(&r.start.to_string());
        l.push('\t');
        l.push_str(&r.id);
        l.push('\t');
        l.push_str(&r.alleles[0]);
        l.push('\t');
        if r.alleles.len() > 1 {
            l.push_str(&r.alleles[1..].join(","));
        } else {
            l.push('.');
        }
        l.push_str("\t.\t.\t");
        if r.info.is_empty() {
            l.push('.');
        } else {
            for (i, (k, v)) in r.info.iter().enumerate() {
                if i > 0 {
                    l.push(';');
                }
                l.push_str(k);
                l.push('=');
                l.push_str(&v.write());
            }
        }
        // Last genotype of a sample wins (GenotypesContext sample-name map).
        let mut by_name: HashMap<&str, &OutGt> = HashMap::new();
        for g in &r.genotypes {
            by_name.insert(&g.name, g);
        }
        let mut keys: Vec<String> = vec!["GT".to_string()];
        let mut seen: HashSet<&str> = HashSet::new();
        for g in &r.genotypes {
            for (k, v) in &g.fields {
                if v != "." && seen.insert(k) {
                    keys.push(k.to_string());
                }
            }
        }
        let keys = htsjdk_genotype_key_order(&keys);
        l.push('\t');
        l.push_str(&keys.join(":"));
        for s in &self.samples {
            l.push('\t');
            let mut vals: Vec<String> = Vec::with_capacity(keys.len());
            match by_name.get(&**s) {
                Some(g) => {
                    for k in &keys {
                        if k == "GT" {
                            let sep = if g.phased { "|" } else { "/" };
                            vals.push(vec!["."; g.ploidy].join(sep));
                        } else {
                            vals.push(
                                g.fields
                                    .iter()
                                    .find(|(fk, _)| &**fk == k)
                                    .map(|(_, v)| v.clone())
                                    .unwrap_or_else(|| ".".to_string()),
                            );
                        }
                    }
                }
                None => vals.push("./.".to_string()),
            }
            // htsjdk drops trailing missing values.
            while vals.len() > 1 && vals.last().is_some_and(|v| v == ".") {
                vals.pop();
            }
            l.push_str(&vals.join(":"));
        }
        l.push('\n');
        self.out
            .write_all(l.as_bytes())
            .map_err(|e| GatkError::io("write combined gVCF", e))
    }
}

// ---------------------------------------------------------------------------------------
// The walker
// ---------------------------------------------------------------------------------------

struct Combiner<'a> {
    reference: &'a mut Reference,
    writer: &'a mut Writer,
    info_types: &'a HashMap<String, String>,
    intervals: Option<&'a HashMap<usize, Vec<(u64, u64)>>>,
    overlapping: Vec<Vc>,
    samples: HashSet<Rc<str>>,
    /// (contig index, position) of the last written record.
    prev_pos: Option<(usize, u64)>,
    ref_after_prev_pos: u8,
}

impl Combiner<'_> {
    fn within_interval(&self, contig: usize, pos: u64) -> bool {
        match self.intervals {
            None => true,
            Some(m) => m
                .get(&contig)
                .is_some_and(|v| v.iter().any(|&(s, e)| s <= pos && pos <= e)),
        }
    }

    /// `CombineGVCFs.apply(List<VariantContext>, ReferenceContext, ...)`.
    fn apply(&mut self, group: Vec<Vc>) -> GatkResult<()> {
        let contig = group[0].contig_idx;
        let min_start = group.iter().map(|v| v.start).min().expect("group");
        if !self.overlapping.is_empty() {
            let first = &self.overlapping[0];
            let (last_contig, last_start) = match self.prev_pos {
                Some((c, p)) if c == first.contig_idx => (c, p),
                _ => (first.contig_idx, first.start),
            };
            let end = if last_contig == contig {
                min_start - 1
            } else {
                self.overlapping
                    .iter()
                    .map(|v| v.end)
                    .max()
                    .expect("non-empty")
            };
            self.create_intermediate_variants(last_contig, last_start, end)?;
        }
        self.merge_with_new_vcs(group)
    }

    /// `createIntermediateVariants(intervalToClose)` (no band breaking: the default 0).
    fn create_intermediate_variants(
        &mut self,
        contig: usize,
        start: u64,
        end: u64,
    ) -> GatkResult<()> {
        let mut stops: Vec<u64> = Vec::new();
        for vc in &self.overlapping {
            if vc.n_alleles() > 2 {
                stops.extend(vc.start..=vc.end);
            } else if vc.end <= end {
                stops.push(vc.end);
            }
        }
        stops.sort_unstable();
        stops.dedup();
        for stop in stops {
            if stop <= end && stop >= start && self.within_interval(contig, stop) {
                let ref_bases = [
                    self.reference.base(contig, stop)?,
                    self.reference.base(contig, stop + 1)?,
                ];
                self.end_previous_states(contig, stop, &ref_bases, &[], true)?;
            }
        }
        Ok(())
    }

    /// `mergeWithNewVCs`.
    fn merge_with_new_vcs(&mut self, vcs: Vec<Vc>) -> GatkResult<()> {
        if vcs.is_empty() {
            return Ok(());
        }
        let contig = vcs[0].contig_idx;
        let loc_start = vcs.iter().map(|v| v.start).min().expect("non-empty");
        if !self.okay_to_skip(&vcs, loc_start) && loc_start > 1 {
            // Reference window [start-1, end+1] with padding 1, then bases from index 1.
            let window_start = loc_start.saturating_sub(1).max(1);
            let b0 = self.reference.base(contig, window_start + 1)?;
            let b1 = self.reference.base(contig, window_start + 2)?;
            self.end_previous_states(contig, loc_start - 1, &[b0, b1], &vcs, false)?;
        }
        self.overlapping.extend(vcs);
        for vc in &self.overlapping {
            for s in vc.sample_names() {
                self.samples.insert(s.clone());
            }
        }
        Ok(())
    }

    /// `okayToSkipThisSite`: the new contexts start right after the last written position
    /// and bring no sample that is already open.
    fn okay_to_skip(&self, vcs: &[Vc], loc_start: u64) -> bool {
        let intersects = vcs
            .iter()
            .flat_map(|v| v.sample_names())
            .any(|s| self.samples.contains(s));
        matches!(self.prev_pos, Some((_, p)) if loc_start == p + 1) && !intersects
    }

    fn is_after(&self, contig: usize, pos: u64) -> bool {
        match self.prev_pos {
            None => true,
            Some((c, p)) => contig > c || (contig == c && pos > p),
        }
    }

    /// `endPreviousStates(pos, refBases, variantContexts, forceOutputAtCurrentPosition)`.
    fn end_previous_states(
        &mut self,
        contig: usize,
        pos: u64,
        ref_bases: &[u8; 2],
        new_vcs: &[Vc],
        force: bool,
    ) -> GatkResult<()> {
        let new_samples: HashSet<&Rc<str>> =
            new_vcs.iter().flat_map(|v| v.sample_names()).collect();
        let ref_base = ref_bases[0];
        let ref_next_base = if force { ref_bases[1] } else { ref_base };
        let mut stopped: Vec<Vc> = Vec::new();
        let mut i = self.overlapping.len();
        while i > 0 {
            i -= 1;
            let vc = &self.overlapping[i];
            if vc.start <= pos || vc.contig_idx != contig {
                stopped.push(vc.clone());
                let all_new = vc.sample_names().all(|s| new_samples.contains(s));
                if vc.end == pos || (!new_vcs.is_empty() && !force && all_new) {
                    let removed = self.overlapping.remove(i);
                    for s in removed.sample_names() {
                        self.samples.remove(s);
                    }
                }
            }
        }
        if !stopped.is_empty() && self.is_after(contig, pos) {
            let closing_contig = stopped[0].contig_idx;
            let rec = if stopped.iter().any(|v| v.n_alleles() > 2) {
                self.merge_variant(&stopped, pos, ref_base)?
            } else {
                Some(self.reference_block_merge(&stopped, pos))
            };
            if let Some(rec) = rec {
                self.writer.write(&rec)?;
            }
            self.prev_pos = Some((closing_contig, pos));
            self.ref_after_prev_pos = ref_next_base;
        }
        Ok(())
    }

    /// `referenceBlockMerge(vcs, end)`.
    fn reference_block_merge(&self, vcs: &[Vc], end: u64) -> OutRecord {
        let first = &vcs[0];
        let (start, ref_allele) = match self.prev_pos {
            Some((c, p)) if c == first.contig_idx && first.start < p + 1 => {
                (p + 1, (self.ref_after_prev_pos as char).to_string())
            }
            _ => (first.start, first.alleles[0].clone()),
        };
        let mut info = BTreeMap::new();
        if end != start {
            info.insert("END".to_string(), Attr::Str(end.to_string()));
        }
        let genotypes = vcs
            .iter()
            .flat_map(|vc| vc.genotypes.iter().map(|g| no_call_genotype(g, None, None)))
            .collect();
        OutRecord {
            contig: first.contig.clone(),
            start,
            id: ".".to_string(),
            alleles: vec![ref_allele, NON_REF_ALLELE.to_string()],
            info,
            genotypes,
        }
    }

    /// `ReferenceConfidenceVariantContextMerger.merge(vcs, loc, refBase, false, false)`.
    fn merge_variant(&self, vcs: &[Vc], loc: u64, ref_base: u8) -> GatkResult<Option<OutRecord>> {
        let inputs: Vec<MergeVcInput> = vcs.iter().map(to_merge_input).collect();
        let contig_name = vcs[0].contig.clone();
        let Some(merged) =
            merge_reference_confidence(&contig_name, loc, &inputs, Some(ref_base), false, false)?
        else {
            return Ok(None);
        };
        // Genotypes, in the order of the contexts and their samples.
        let mut genotypes = Vec::new();
        let mut k = 0;
        for vc in vcs {
            for g in &vc.genotypes {
                let m = &merged.genotypes[k];
                k += 1;
                genotypes.push(no_call_genotype(g, m.pl.as_deref(), m.ad.as_deref()));
            }
        }
        let (ids, info) = merge_attributes(vcs, loc, self.info_types);
        Ok(Some(OutRecord {
            contig: contig_name,
            start: loc,
            id: ids,
            alleles: merged.alleles,
            info,
            genotypes,
        }))
    }
}

/// `ReferenceConfidenceVariantContextMerger.merge` attributes: rsIDs and INFO of the contexts
/// that start at `loc` (RAW_MQandDP summed, other numeric values by upper median), DP from
/// every context (`calculateVCDepth`), stale keys removed.
pub(crate) fn merge_attributes(
    vcs: &[Vc],
    loc: u64,
    info_types: &HashMap<String, String>,
) -> (String, BTreeMap<String, Attr>) {
    // rsIDs and attributes of the contexts that start here.
    let mut ids: Vec<&str> = Vec::new();
    let mut depth: i64 = 0;
    let mut raw_mq: Option<(i64, i64)> = None;
    let mut values: Vec<(String, Vec<Attr>)> = Vec::new();
    for vc in vcs {
        depth += vc_depth(vc);
        if vc.start != loc {
            continue;
        }
        if vc.id != "." && !ids.contains(&vc.id.as_str()) {
            ids.push(&vc.id);
        }
        for (key, value) in &vc.info {
            if key == "RAW_MQandDP" {
                // RMSMappingQuality.combineRawData: sums of squares and depths.
                if let Some(v) = value {
                    let mut it = v
                        .split(',')
                        .map(|x| x.parse::<f64>().map(|d| d as i64).unwrap_or(0));
                    let (a, b) = (it.next().unwrap_or(0), it.next().unwrap_or(0));
                    let acc = raw_mq.get_or_insert((0, 0));
                    acc.0 += a;
                    acc.1 += b;
                }
                continue;
            }
            let slot = match values.iter().position(|(k, _)| k == key) {
                Some(p) => p,
                None => {
                    values.push((key.clone(), Vec::new()));
                    values.len() - 1
                }
            };
            let text = value.as_deref().unwrap_or("true");
            for part in text.split(['[', ',', ']']).filter(|p| !p.is_empty()) {
                if let Some(a) = parse_numeric(info_types.get(key).map(String::as_str), part) {
                    values[slot].1.push(a);
                }
            }
        }
    }
    let mut info: BTreeMap<String, Attr> = BTreeMap::new();
    if let Some((a, b)) = raw_mq {
        info.insert("RAW_MQandDP".to_string(), Attr::Str(format!("{a},{b}")));
    }
    for (key, mut vals) in values {
        match vals.len() {
            0 => {}
            1 => {
                info.insert(key, vals.pop().expect("one"));
            }
            n => {
                vals.sort_by(java_compare);
                info.insert(key, vals.swap_remove(n / 2));
            }
        }
    }
    if depth > 0 {
        info.insert("DP".to_string(), Attr::Str(depth.to_string()));
    }
    for stale in ["AC", "AF", "AN", "MLEAC", "MLEAF", "END", "ECNT"] {
        info.remove(stale);
    }
    let id = if ids.is_empty() {
        ".".to_string()
    } else {
        ids.join(",")
    };
    (id, info)
}

/// `Comparable.compareTo` of the parsed values (`Integer` or `Double`, as the header says).
fn java_compare(a: &Attr, b: &Attr) -> std::cmp::Ordering {
    match (a, b) {
        (Attr::Int(x), Attr::Int(y)) => x.cmp(y),
        (Attr::Double(x), Attr::Double(y)) => java_double_compare(*x, *y),
        (Attr::Int(x), Attr::Double(y)) => java_double_compare(*x as f64, *y),
        (Attr::Double(x), Attr::Int(y)) => java_double_compare(*x, *y as f64),
        _ => std::cmp::Ordering::Equal,
    }
}

/// `Double.compare`: -0.0 < 0.0, NaN above everything.
fn java_double_compare(x: f64, y: f64) -> std::cmp::Ordering {
    match (x.is_nan(), y.is_nan()) {
        (true, true) => std::cmp::Ordering::Equal,
        (true, false) => std::cmp::Ordering::Greater,
        (false, true) => std::cmp::Ordering::Less,
        _ => x.total_cmp(&y),
    }
}

/// `parseNumericInfoAttributeValue`: the header type decides Integer or Double; a value of
/// another type is not numeric and is left out.
pub(crate) fn parse_numeric(header_type: Option<&str>, s: &str) -> Option<Attr> {
    match header_type {
        Some("Integer") => s.parse::<i64>().ok().map(Attr::Int),
        Some("Float") => s.parse::<f64>().ok().map(Attr::Double),
        Some(_) => None,
        None => {
            if s.contains('.') {
                s.parse::<f64>().ok().map(Attr::Double)
            } else {
                s.parse::<i64>().ok().map(Attr::Int)
            }
        }
    }
}

/// `calculateVCDepth`: INFO DP, else the sum of MIN_DP (or DP) over the genotypes.
fn vc_depth(vc: &Vc) -> i64 {
    if let Some(dp) = vc.info("DP") {
        return dp.parse().unwrap_or(0);
    }
    vc.genotypes
        .iter()
        .map(|g| {
            if let Some(v) = g.get("MIN_DP").filter(|v| *v != ".") {
                v.parse().unwrap_or(0)
            } else {
                g.get("DP").and_then(|v| v.parse().ok()).unwrap_or(0)
            }
        })
        .sum()
}

fn to_merge_input(vc: &Vc) -> MergeVcInput {
    MergeVcInput {
        source: vc.source.to_string(),
        start: vc.start,
        alleles: vc
            .alleles
            .iter()
            .enumerate()
            .map(|(i, a)| MergeAllele {
                bases: a.clone(),
                is_reference: i == 0,
            })
            .collect(),
        genotypes: vc
            .genotypes
            .iter()
            .map(|g| MergeGenotype {
                sample: g.name.to_string(),
                pl: if g.has("PL") { g.int_list("PL") } else { None },
                ad: if g.has("AD") { g.int_list("AD") } else { None },
            })
            .collect(),
    }
}

// ---------------------------------------------------------------------------------------
// Driver
// ---------------------------------------------------------------------------------------

/// Merged `-L` intervals per contig index (inclusive, 1-based).
pub(crate) fn resolve_intervals(
    dict: &SequenceDictionary,
    names: &ContigNames,
    intervals: Option<&str>,
) -> GatkResult<Option<HashMap<usize, Vec<(u64, u64)>>>> {
    let Some(iv) = intervals else {
        return Ok(None);
    };
    let mut map: HashMap<usize, Vec<(u64, u64)>> = HashMap::new();
    for spec in parse_intervals_cli_string(dict, iv)? {
        let idx = *names
            .index
            .get(&spec.contig)
            .ok_or_else(|| GatkError::argument(format!("unknown contig {}", spec.contig)))?;
        let len = dict.contig(&spec.contig).map(|c| c.length).unwrap_or(0);
        map.entry(idx)
            .or_default()
            .push((spec.start.unwrap_or(1), spec.end.unwrap_or(len)));
    }
    for v in map.values_mut() {
        v.sort_unstable();
        let mut merged: Vec<(u64, u64)> = Vec::new();
        for &(s, e) in v.iter() {
            match merged.last_mut() {
                Some(last) if s <= last.1 + 1 => last.1 = last.1.max(e),
                _ => merged.push((s, e)),
            }
        }
        *v = merged;
    }
    Ok(Some(map))
}

pub(crate) fn overlaps_intervals(map: Option<&HashMap<usize, Vec<(u64, u64)>>>, vc: &Vc) -> bool {
    match map {
        None => true,
        Some(m) => m
            .get(&vc.contig_idx)
            .is_some_and(|v| v.iter().any(|&(s, e)| vc.start <= e && s <= vc.end)),
    }
}

fn write_header(
    out: &mut dyn Write,
    inputs: &[Input],
    samples: &[Rc<str>],
    args: &CombineGvcfsArgs,
) -> GatkResult<()> {
    let mut lines: Vec<String> = Vec::new();
    let mut seen: HashSet<String> = HashSet::new();
    for input in inputs {
        for l in &input.header.meta {
            if l.starts_with("##fileformat") {
                continue;
            }
            if seen.insert(l.clone()) {
                lines.push(l.clone());
            }
        }
    }
    let dp = "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Approximate read depth; some reads may have been filtered\">";
    if !lines.iter().any(|l| l.starts_with("##INFO=<ID=DP,")) {
        lines.push(dp.to_string());
    }
    lines.push(format!(
        "##GATKCommandLine=<ID=CombineGVCFs,CommandLine=\"gatk-rs CombineGVCFs --output {} --reference {}\",Version=\"gatk-rs {}\">",
        args.output.display(),
        args.reference.display(),
        env!("CARGO_PKG_VERSION")
    ));
    // htsjdk writes the header lines sorted (`getMetaDataInSortedOrder`), fileformat first.
    lines.sort();
    let mut text = String::from("##fileformat=VCFv4.2\n");
    for l in lines {
        text.push_str(&l);
        text.push('\n');
    }
    text.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT");
    for s in samples {
        text.push('\t');
        text.push_str(s);
    }
    text.push('\n');
    out.write_all(text.as_bytes())
        .map_err(|e| GatkError::io("write combined gVCF header", e))
}

pub fn run_combine_gvcfs(args: &CombineGvcfsArgs) -> GatkResult<()> {
    if args.variant_paths.is_empty() {
        return Err(GatkError::argument(
            "CombineGVCFs requires at least one -V input",
        ));
    }
    let dict = SequenceDictionary::from_fasta_path(&args.reference)?;
    let names = Rc::new(ContigNames {
        names: dict.contig_names().map(Rc::from).collect(),
        index: dict
            .contig_names()
            .enumerate()
            .map(|(i, n)| (n.to_string(), i))
            .collect(),
    });
    let intervals = resolve_intervals(&dict, &names, args.intervals.as_deref())?;

    let mut inputs = Vec::with_capacity(args.variant_paths.len());
    for (i, p) in args.variant_paths.iter().enumerate() {
        inputs.push(Input::open(p, i)?);
    }
    let mut samples: Vec<Rc<str>> = inputs
        .iter()
        .flat_map(|i| i.header.samples.iter().cloned())
        .collect();
    samples.sort();
    samples.dedup();
    let mut info_types: HashMap<String, String> = HashMap::new();
    for i in &inputs {
        for (k, v) in &i.header.info_types {
            info_types.entry(k.clone()).or_insert_with(|| v.clone());
        }
    }

    let file = std::fs::File::create(&args.output)
        .map_err(|e| GatkError::io(format!("create {}", args.output.display()), e))?;
    let sink: Box<dyn Write> = if args
        .output
        .extension()
        .and_then(|e| e.to_str())
        .is_some_and(|e| e.eq_ignore_ascii_case("gz"))
    {
        Box::new(flate2::write::GzEncoder::new(
            BufWriter::with_capacity(1 << 20, file),
            flate2::Compression::default(),
        ))
    } else {
        Box::new(BufWriter::with_capacity(1 << 20, file))
    };
    let mut writer = Writer {
        out: sink,
        samples: samples.clone(),
        line: String::new(),
    };
    write_header(&mut writer.out, &inputs, &samples, args)?;

    let mut reference = Reference {
        cache: ReferenceWindowCache::new(args.reference.clone(), 1),
        dict: dict.clone(),
        contig: None,
        names: names.clone(),
    };

    // MergingIterator: each non-empty input enters the queue in argument order.
    let mut queue = JavaPriorityQueue { heap: Vec::new() };
    for i in 0..inputs.len() {
        inputs[i].peeked = next_in_intervals(&mut inputs[i], &dict, &names, intervals.as_ref())?;
        if inputs[i].peeked.is_some() {
            queue.offer(&inputs, i);
        }
    }

    let mut combiner = Combiner {
        reference: &mut reference,
        writer: &mut writer,
        info_types: &info_types,
        intervals: intervals.as_ref(),
        overlapping: Vec::new(),
        samples: HashSet::new(),
        prev_pos: None,
        ref_after_prev_pos: b'N',
    };

    // MultiVariantWalkerGroupedOnStart: group records that start at the same position.
    let mut current: Vec<Vc> = Vec::new();
    let mut last_order: Option<(usize, u64)> = None;
    while let Some(i) = queue.poll(&inputs) {
        let vc = inputs[i].peeked.take().expect("queued");
        inputs[i].peeked = next_in_intervals(&mut inputs[i], &dict, &names, intervals.as_ref())?;
        if inputs[i].peeked.is_some() {
            queue.offer(&inputs, i);
        }
        if let Some(prev) = last_order {
            if (vc.contig_idx, vc.start) < prev {
                return Err(GatkError::argument(format!(
                    "{}: records are not sorted at {}:{}",
                    inputs[i].path.display(),
                    vc.contig,
                    vc.start
                )));
            }
        }
        last_order = Some((vc.contig_idx, vc.start));
        if let Some(first) = current.first() {
            if first.contig_idx != vc.contig_idx
                || vc.start > current.last().expect("non-empty").start
            {
                combiner.apply(std::mem::take(&mut current))?;
            }
        }
        current.push(vc);
    }
    if !current.is_empty() {
        combiner.apply(current)?;
    }
    // onTraversalSuccess: finish the last blocks.
    if !combiner.overlapping.is_empty() {
        let first = &combiner.overlapping[0];
        let (c, s) = (first.contig_idx, first.start);
        let e = combiner
            .overlapping
            .iter()
            .map(|v| v.end)
            .max()
            .expect("non-empty");
        combiner.create_intermediate_variants(c, s, e)?;
    }
    writer
        .out
        .flush()
        .map_err(|e| GatkError::io("flush combined gVCF", e))?;
    Ok(())
}

pub(crate) fn next_in_intervals(
    input: &mut Input,
    dict: &SequenceDictionary,
    names: &ContigNames,
    intervals: Option<&HashMap<usize, Vec<(u64, u64)>>>,
) -> GatkResult<Option<Vc>> {
    while let Some(vc) = input.read(dict, names)? {
        if overlaps_intervals(intervals, &vc) {
            return Ok(Some(vc));
        }
    }
    Ok(None)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used)]
mod tests {
    use super::*;

    /// chr1, 40 bases: position p holds REF[p - 1].
    const REF: &str = "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT";

    fn header(sample: &str) -> String {
        format!(
            "##fileformat=VCFv4.2\n\
             ##contig=<ID=chr1,length=40>\n\
             ##INFO=<ID=END,Number=1,Type=Integer,Description=\"Stop\">\n\
             ##INFO=<ID=DP,Number=1,Type=Integer,Description=\"DP\">\n\
             ##INFO=<ID=BaseQRankSum,Number=1,Type=Float,Description=\"B\">\n\
             ##INFO=<ID=RAW_MQandDP,Number=2,Type=Integer,Description=\"R\">\n\
             ##INFO=<ID=MLEAC,Number=A,Type=Integer,Description=\"M\">\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}\n"
        )
    }

    fn run(inputs: &[(&str, &str)]) -> Vec<String> {
        let dir = tempfile::tempdir().unwrap();
        let fa = dir.path().join("ref.fa");
        std::fs::write(&fa, format!(">chr1\n{REF}\n")).unwrap();
        std::fs::write(
            dir.path().join("ref.fa.fai"),
            format!("chr1\t{}\t6\t{}\t{}\n", REF.len(), REF.len(), REF.len() + 1),
        )
        .unwrap();
        let mut paths = Vec::new();
        for (name, body) in inputs {
            let p = dir.path().join(format!("{name}.g.vcf"));
            std::fs::write(&p, format!("{}{body}", header(name))).unwrap();
            paths.push(p);
        }
        let out = dir.path().join("out.g.vcf");
        run_combine_gvcfs(&CombineGvcfsArgs {
            reference: fa,
            variant_paths: paths,
            output: out.clone(),
            intervals: None,
        })
        .unwrap();
        std::fs::read_to_string(out)
            .unwrap()
            .lines()
            .filter(|l| !l.starts_with('#'))
            .map(str::to_string)
            .collect()
    }

    #[test]
    fn overlapping_blocks_split_where_java_splits() {
        let out = run(&[
            ("A", "chr1\t1\t.\tA\t<NON_REF>\t.\t.\tEND=10\tGT:DP:GQ:MIN_DP:PL\t0/0:10:30:9:0,30,300\n"),
            ("B", "chr1\t5\t.\tA\t<NON_REF>\t.\t.\tEND=15\tGT:DP:GQ:MIN_DP:PL\t0/0:12:36:11:0,36,360\n"),
        ]);
        assert_eq!(
            out,
            vec![
                "chr1\t1\t.\tA\t<NON_REF>\t.\t.\tEND=4\tGT:DP:GQ:MIN_DP:PL\t./.:10:30:9:0,30,300\t./.",
                "chr1\t5\t.\tA\t<NON_REF>\t.\t.\tEND=10\tGT:DP:GQ:MIN_DP:PL\t./.:10:30:9:0,30,300\t./.:12:36:11:0,36,360",
                "chr1\t11\t.\tG\t<NON_REF>\t.\t.\tEND=15\tGT:DP:GQ:MIN_DP:PL\t./.\t./.:12:36:11:0,36,360",
            ]
        );
    }

    #[test]
    fn snp_merges_against_a_reference_block() {
        let out = run(&[
            (
                "A",
                "chr1\t1\t.\tA\t<NON_REF>\t.\t.\tEND=4\tGT:DP:GQ:MIN_DP:PL\t0/0:8:24:8:0,24,240\n\
                 chr1\t5\trs1\tA\tG,<NON_REF>\t50.00\t.\tBaseQRankSum=-1.5;DP=20;MLEAC=1,0;RAW_MQandDP=72000,20\tGT:AD:DP:GQ:PL:SB\t0/1:10,10,0:20:99:500,0,400,530,430,960:5,5,5,5\n\
                 chr1\t6\t.\tC\t<NON_REF>\t.\t.\tEND=10\tGT:DP:GQ:MIN_DP:PL\t0/0:8:24:8:0,24,240\n",
            ),
            ("B", "chr1\t1\t.\tA\t<NON_REF>\t.\t.\tEND=10\tGT:DP:GQ:MIN_DP:PL\t0/0:12:3:11:0,3,30\n"),
        ]);
        assert_eq!(
            out,
            vec![
                "chr1\t1\t.\tA\t<NON_REF>\t.\t.\tEND=4\tGT:DP:GQ:MIN_DP:PL\t./.:8:24:8:0,24,240\t./.:12:3:11:0,3,30",
                "chr1\t5\trs1\tA\tG,<NON_REF>\t.\t.\tBaseQRankSum=-1.500e+00;DP=31;RAW_MQandDP=72000,20\tGT:AD:DP:GQ:MIN_DP:PL:SB\t./.:10,10,0:20:99:.:500,0,400,530,430,960:5,5,5,5\t./.:.:12:3:11:0,3,30,3,30,30",
                "chr1\t6\t.\tC\t<NON_REF>\t.\t.\tEND=10\tGT:DP:GQ:MIN_DP:PL\t./.:8:24:8:0,24,240\t./.:12:3:11:0,3,30",
            ]
        );
    }
}
