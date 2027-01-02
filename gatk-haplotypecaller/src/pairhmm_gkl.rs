//! Scalar port of the Intel GKL PairHMM (`avx-pairhmm-template.h`, `Context.h`,
//! `IntelPairHmm.cc`), the kernel GATK's `--pair-hmm-implementation FASTEST_AVAILABLE`
//! uses on AVX hosts: every read/haplotype pair is computed in `float`
//! (`INITIAL_CONSTANT = 2^120`) and recomputed in `double` (`2^1020`) only when the float
//! result is below `MIN_ACCEPTED = 1e-28f`.
//!
//! The AVX code walks anti-diagonals in stripes, but every cell is the same IEEE expression
//! with the same operand order, so a row-major scalar walk gives bit-identical values (no FMA
//! contraction in Rust). Per cell (row `r` = read base, column `c` = haplotype base):
//!
//! ```text
//! M[r][c] = (((M[r-1][c-1]*pMM + X[r-1][c-1]*pGAPM) + Y[r-1][c-1]*pGAPM) * distm
//! X[r][c] =   M[r-1][c]*pMX   + X[r-1][c]*pXX          (insertion: consumes a read base)
//! Y[r][c] =   M[r][c-1]*pMY   + Y[r][c-1]*pYY          (deletion: consumes a hap base)
//! Y[0][c] = INITIAL_CONSTANT / haplen,  result = Σ_c M[R][c] + Σ_c X[R][c]
//! ```
//!
//! `distm` is `1 - ph2pr[q]` on a match (equal base codes, or `N` on either side) and
//! `ph2pr[q] / 3` otherwise. Base codes follow GKL `ConvertChar` (A, C, T, G, N; any other
//! byte is code 0).

use std::sync::OnceLock;

const MAX_QUAL: usize = 254;
const MAX_JACOBIAN_TOLERANCE: f64 = 8.0;
const JACOBIAN_LOG_TABLE_STEP: f64 = 0.0001;
const JACOBIAN_LOG_TABLE_INV_STEP: f64 = 1.0 / JACOBIAN_LOG_TABLE_STEP;
const JACOBIAN_LOG_TABLE_SIZE: usize =
    (MAX_JACOBIAN_TOLERANCE / JACOBIAN_LOG_TABLE_STEP) as usize + 1;
const MM_TABLE_SIZE: usize = ((MAX_QUAL + 1) * (MAX_QUAL + 2)) >> 1;
/// `pairhmm_common.h` `MIN_ACCEPTED`.
const MIN_ACCEPTED: f32 = 1e-28;
const AMBIG_CHAR: u8 = 4;

/// Numeric type of one GKL context (`Context<float>` / `Context<double>`).
trait Num:
    Copy
    + PartialOrd
    + std::ops::Add<Output = Self>
    + std::ops::Sub<Output = Self>
    + std::ops::Mul<Output = Self>
    + std::ops::Div<Output = Self>
{
    const ZERO: Self;
    const ONE: Self;
    fn from_f64(v: f64) -> Self;
    fn from_usize(v: usize) -> Self;
    fn to_f64(self) -> f64;
    fn is_infinite(self) -> bool;
    /// `fastRound` (truncating casts in the context's precision).
    fn fast_round(self) -> i64;
    /// `self * a + b` with one rounding (the FMA GCC emits in GKL's AVX-512 kernels).
    fn mul_add(self, a: Self, b: Self) -> Self;
}

impl Num for f32 {
    #[inline(always)]
    fn mul_add(self, a: Self, b: Self) -> Self {
        f32::mul_add(self, a, b)
    }
    const ZERO: Self = 0.0;
    const ONE: Self = 1.0;
    fn from_f64(v: f64) -> Self {
        v as f32
    }
    fn from_usize(v: usize) -> Self {
        v as f32
    }
    fn to_f64(self) -> f64 {
        self as f64
    }
    fn is_infinite(self) -> bool {
        f32::is_infinite(self)
    }
    fn fast_round(self) -> i64 {
        if self > 0.0 {
            (self + 0.5) as i64
        } else {
            (self - 0.5) as i64
        }
    }
}

impl Num for f64 {
    #[inline(always)]
    fn mul_add(self, a: Self, b: Self) -> Self {
        f64::mul_add(self, a, b)
    }
    const ZERO: Self = 0.0;
    const ONE: Self = 1.0;
    fn from_f64(v: f64) -> Self {
        v
    }
    fn from_usize(v: usize) -> Self {
        v as f64
    }
    fn to_f64(self) -> f64 {
        self
    }
    fn is_infinite(self) -> bool {
        f64::is_infinite(self)
    }
    fn fast_round(self) -> i64 {
        if self > 0.0 {
            (self + 0.5) as i64
        } else {
            (self - 0.5) as i64
        }
    }
}

/// Static members of `ContextBase<NUMBER>` plus the precision-specific constants.
struct Context<T> {
    ph2pr: [T; 128],
    jacobian: Vec<T>,
    mm: Vec<T>,
    initial_constant: T,
}

impl<T: Num> Context<T> {
    fn build(ph2pr: [T; 128], initial_constant: T) -> Self {
        // initializeJacobianLogTable (double math, cast to NUMBER).
        let jacobian: Vec<T> = (0..JACOBIAN_LOG_TABLE_SIZE)
            .map(|k| T::from_f64((1.0 + 10f64.powf(-(k as f64) * JACOBIAN_LOG_TABLE_STEP)).log10()))
            .collect();
        let mut ctx = Context {
            ph2pr,
            jacobian,
            mm: Vec::new(),
            initial_constant,
        };
        // initializeMatchToMatchProb.
        // GKL `Context.h` uses this truncated 1/ln(10), not LOG10_E; the tables must match it.
        #[allow(clippy::approx_constant)]
        const INV_LN10: f64 = 0.434294;
        let mut mm = vec![T::ZERO; MM_TABLE_SIZE];
        let mut offset = 0usize;
        for i in 0..=MAX_QUAL {
            for j in 0..=i {
                let a = T::from_f64(-0.1) * T::from_usize(i);
                let b = T::from_f64(-0.1) * T::from_usize(j);
                let log10_sum = ctx.approximate_log10_sum_log10(a, b).to_f64();
                let mm_log10 = (-(10f64.powf(log10_sum)).min(1.0)).ln_1p() * INV_LN10;
                mm[offset + j] = T::from_f64(10f64.powf(mm_log10));
            }
            offset += i + 1;
        }
        ctx.mm = mm;
        ctx
    }

    fn approximate_log10_sum_log10(&self, small: T, big: T) -> T {
        let (small, big) = if small > big {
            (big, small)
        } else {
            (small, big)
        };
        if small.is_infinite() || big.is_infinite() {
            return big;
        }
        let diff = big - small;
        if diff >= T::from_f64(MAX_JACOBIAN_TOLERANCE) {
            return big;
        }
        let ind = (diff * T::from_f64(JACOBIAN_LOG_TABLE_INV_STEP)).fast_round() as usize;
        big + self.jacobian[ind]
    }

    /// `set_mm_prob` (quals are `& 127`, so the `MAX_QUAL < maxQual` branch is unreachable).
    fn mm_prob(&self, ins: usize, del: usize) -> T {
        let (min_q, max_q) = if ins <= del { (ins, del) } else { (del, ins) };
        self.mm[((max_q * (max_q + 1)) >> 1) + min_q]
    }
}

fn float_context() -> &'static Context<f32> {
    static CTX: OnceLock<Context<f32>> = OnceLock::new();
    CTX.get_or_init(|| {
        let mut ph2pr = [0f32; 128];
        for (x, p) in ph2pr.iter_mut().enumerate() {
            *p = 10f32.powf(-(x as f32) / 10.0);
        }
        Context::build(ph2pr, 2f32.powi(120))
    })
}

fn double_context() -> &'static Context<f64> {
    static CTX: OnceLock<Context<f64>> = OnceLock::new();
    CTX.get_or_init(|| {
        let mut ph2pr = [0f64; 128];
        for (x, p) in ph2pr.iter_mut().enumerate() {
            *p = 10f64.powf(-(x as f64) / 10.0);
        }
        Context::build(ph2pr, 2f64.powi(1020))
    })
}

/// GKL `ConvertChar::get`.
#[inline]
fn base_code(b: u8) -> u8 {
    match b {
        b'C' => 1,
        b'T' => 2,
        b'G' => 3,
        b'N' => AMBIG_CHAR,
        _ => 0,
    }
}

/// `compute_full_prob_*` for one read/haplotype pair: the linear (scaled) sum.
#[inline(always)]
fn compute_full_prob<T: Num, const FUSED: bool>(
    ctx: &Context<T>,
    read: &[u8],
    quals: &[u8],
    ins: &[u8],
    del: &[u8],
    gcp: &[u8],
    hap: &[u8],
) -> T {
    let rows = read.len();
    let cols = hap.len();
    let hap_codes: Vec<u8> = hap.iter().map(|&b| base_code(b)).collect();
    let init_y = ctx.initial_constant / T::from_usize(cols);
    // Previous row (r-1) and current row (r), columns 0..=cols.
    let mut m_prev = vec![T::ZERO; cols + 1];
    let mut x_prev = vec![T::ZERO; cols + 1];
    let mut y_prev = vec![init_y; cols + 1];
    let mut m_cur = vec![T::ZERO; cols + 1];
    let mut x_cur = vec![T::ZERO; cols + 1];
    let mut y_cur = vec![T::ZERO; cols + 1];
    let three = T::from_f64(3.0);
    for r in 0..rows {
        let i = (ins[r] & 127) as usize;
        let d = (del[r] & 127) as usize;
        let c = (gcp[r] & 127) as usize;
        let p_mm = ctx.mm_prob(i, d);
        let p_gapm = T::ONE - ctx.ph2pr[c];
        let p_mx = ctx.ph2pr[i];
        let p_xx = ctx.ph2pr[c];
        let p_my = ctx.ph2pr[d];
        let p_yy = ctx.ph2pr[c];
        let distm_raw = ctx.ph2pr[(quals[r] & 127) as usize];
        let one_minus_distm = T::ONE - distm_raw;
        let distm = distm_raw / three;
        let rc = base_code(read[r]);
        m_cur[0] = T::ZERO;
        x_cur[0] = T::ZERO;
        y_cur[0] = T::ZERO;
        for col in 1..=cols {
            let hc = hap_codes[col - 1];
            let is_match = rc == hc || rc == AMBIG_CHAR || hc == AMBIG_CHAR;
            let dist = if is_match { one_minus_distm } else { distm };
            if FUSED {
                // GKL AVX-512 kernels (GCC contracts each `a*b + c*d` into `fma(c, d, a*b)`).
                let mm = y_prev[col - 1].mul_add(
                    p_gapm,
                    x_prev[col - 1].mul_add(p_gapm, m_prev[col - 1] * p_mm),
                );
                m_cur[col] = mm * dist;
                x_cur[col] = x_prev[col].mul_add(p_xx, m_prev[col] * p_mx);
                y_cur[col] = y_cur[col - 1].mul_add(p_yy, m_cur[col - 1] * p_my);
            } else {
                m_cur[col] = (((m_prev[col - 1] * p_mm) + (x_prev[col - 1] * p_gapm))
                    + (y_prev[col - 1] * p_gapm))
                    * dist;
                x_cur[col] = (m_prev[col] * p_mx) + (x_prev[col] * p_xx);
                y_cur[col] = (m_cur[col - 1] * p_my) + (y_cur[col - 1] * p_yy);
            }
        }
        std::mem::swap(&mut m_prev, &mut m_cur);
        std::mem::swap(&mut x_prev, &mut x_cur);
        std::mem::swap(&mut y_prev, &mut y_cur);
    }
    let mut sum_m = T::ZERO;
    let mut sum_x = T::ZERO;
    for col in 1..=cols {
        sum_m = sum_m + m_prev[col];
        sum_x = sum_x + x_prev[col];
    }
    sum_m + sum_x
}

/// [`compute_full_prob`] in double with fused cells, compiled with FMA: each `mul_add` is one
/// `vfmadd` instead of a call to libm's `fma`. Both round once, so the results are the same
/// bits; only the speed differs (the double retry of reads whose float result underflows).
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "fma")]
unsafe fn compute_full_prob_f64_fused_fma(
    ctx: &Context<f64>,
    read: &[u8],
    quals: &[u8],
    ins: &[u8],
    del: &[u8],
    gcp: &[u8],
    hap: &[u8],
) -> f64 {
    compute_full_prob::<f64, true>(ctx, read, quals, ins, del, gcp, hap)
}

/// The double retry with GKL's cell arithmetic for this CPU (fused on AVX-512).
fn compute_full_prob_f64(
    ctx: &Context<f64>,
    read: &[u8],
    quals: &[u8],
    ins: &[u8],
    del: &[u8],
    gcp: &[u8],
    hap: &[u8],
) -> f64 {
    if gkl_avx512() {
        #[cfg(target_arch = "x86_64")]
        {
            // SAFETY: `gkl_avx512` checked FMA.
            return unsafe {
                compute_full_prob_f64_fused_fma(ctx, read, quals, ins, del, gcp, hap)
            };
        }
        #[allow(unreachable_code)]
        return compute_full_prob::<f64, true>(ctx, read, quals, ins, del, gcp, hap);
    }
    compute_full_prob::<f64, false>(ctx, read, quals, ins, del, gcp, hap)
}

const LANES: usize = 8;

/// [`compute_full_prob`] in float for up to [`LANES`] haplotypes at once, one per lane. Every
/// lane evaluates the same per-cell expression in the same operand order, so each lane is
/// bit-identical to the scalar kernel. Columns past a lane's own haplotype length are computed
/// but never feed smaller columns (all dependencies point to larger `c`) and are not summed.
#[inline(always)]
fn compute_full_prob_f32_lanes(
    ctx: &Context<f32>,
    read: &[u8],
    quals: &[u8],
    ins: &[u8],
    del: &[u8],
    gcp: &[u8],
    haps: &[&[u8]],
) -> [f32; LANES] {
    debug_assert!(!haps.is_empty() && haps.len() <= LANES);
    let rows = read.len();
    let mut lens = [0usize; LANES];
    for (l, h) in haps.iter().enumerate() {
        lens[l] = h.len();
    }
    let cols = lens.iter().copied().max().unwrap_or(0);
    // Hap codes per column, per lane (padding never matches anything but is unused).
    let mut codes = vec![[0u8; LANES]; cols + 1];
    for (l, h) in haps.iter().enumerate() {
        for (c, &b) in h.iter().enumerate() {
            codes[c + 1][l] = base_code(b);
        }
    }
    let mut init_y = [0f32; LANES];
    for l in 0..LANES {
        init_y[l] = if lens[l] > 0 {
            ctx.initial_constant / (lens[l] as f32)
        } else {
            0.0
        };
    }
    let z = [0f32; LANES];
    let mut m_prev = vec![z; cols + 1];
    let mut x_prev = vec![z; cols + 1];
    let mut y_prev = vec![init_y; cols + 1];
    let mut m_cur = vec![z; cols + 1];
    let mut x_cur = vec![z; cols + 1];
    let mut y_cur = vec![z; cols + 1];
    for r in 0..rows {
        let i = (ins[r] & 127) as usize;
        let d = (del[r] & 127) as usize;
        let c = (gcp[r] & 127) as usize;
        let p_mm = ctx.mm_prob(i, d);
        let p_gapm = 1.0f32 - ctx.ph2pr[c];
        let p_mx = ctx.ph2pr[i];
        let p_xx = ctx.ph2pr[c];
        let p_my = ctx.ph2pr[d];
        let p_yy = ctx.ph2pr[c];
        let distm_raw = ctx.ph2pr[(quals[r] & 127) as usize];
        let one_minus_distm = 1.0f32 - distm_raw;
        let distm = distm_raw / 3.0f32;
        let rc = base_code(read[r]);
        m_cur[0] = z;
        x_cur[0] = z;
        y_cur[0] = z;
        for col in 1..=cols {
            let hc = codes[col];
            let (mp, xp, yp) = (m_prev[col - 1], x_prev[col - 1], y_prev[col - 1]);
            let (mu, xu) = (m_prev[col], x_prev[col]);
            let (ml, yl) = (m_cur[col - 1], y_cur[col - 1]);
            let mut mo = z;
            let mut xo = z;
            let mut yo = z;
            for l in 0..LANES {
                let is_match = rc == hc[l] || rc == AMBIG_CHAR || hc[l] == AMBIG_CHAR;
                let dist = if is_match { one_minus_distm } else { distm };
                mo[l] = (((mp[l] * p_mm) + (xp[l] * p_gapm)) + (yp[l] * p_gapm)) * dist;
                xo[l] = (mu[l] * p_mx) + (xu[l] * p_xx);
                yo[l] = (ml[l] * p_my) + (yl[l] * p_yy);
            }
            m_cur[col] = mo;
            x_cur[col] = xo;
            y_cur[col] = yo;
        }
        std::mem::swap(&mut m_prev, &mut m_cur);
        std::mem::swap(&mut x_prev, &mut x_cur);
        std::mem::swap(&mut y_prev, &mut y_cur);
    }
    let mut sum_m = z;
    let mut sum_x = z;
    for col in 1..=cols {
        for l in 0..LANES {
            if col <= lens[l] {
                sum_m[l] += m_prev[col][l];
                sum_x[l] += x_prev[col][l];
            }
        }
    }
    let mut out = z;
    for l in 0..LANES {
        out[l] = sum_m[l] + sum_x[l];
    }
    out
}

/// AVX version of [`compute_full_prob_f32_lanes`]: the same IEEE single-precision mul/add
/// sequence per lane (`_mm256_mul_ps` / `_mm256_add_ps`, no FMA), with the match test
/// precomputed as one lane mask per (read base code, column).
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx")]
unsafe fn compute_full_prob_f32_lanes_avx(
    ctx: &Context<f32>,
    read: &[u8],
    quals: &[u8],
    ins: &[u8],
    del: &[u8],
    gcp: &[u8],
    haps: &[&[u8]],
) -> [f32; LANES] {
    // SAFETY: the caller checked AVX.
    unsafe { lanes_avx_impl::<false>(ctx, read, quals, ins, del, gcp, haps) }
}

/// [`compute_full_prob_f32_lanes_avx`] with GKL's AVX-512 cell arithmetic (FMA).
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx,fma")]
unsafe fn compute_full_prob_f32_lanes_avx_fma(
    ctx: &Context<f32>,
    read: &[u8],
    quals: &[u8],
    ins: &[u8],
    del: &[u8],
    gcp: &[u8],
    haps: &[&[u8]],
) -> [f32; LANES] {
    // SAFETY: the caller checked AVX and FMA.
    unsafe { lanes_avx_impl::<true>(ctx, read, quals, ins, del, gcp, haps) }
}

#[cfg(target_arch = "x86_64")]
#[inline(always)]
unsafe fn lanes_avx_impl<const FUSED: bool>(
    ctx: &Context<f32>,
    read: &[u8],
    quals: &[u8],
    ins: &[u8],
    del: &[u8],
    gcp: &[u8],
    haps: &[&[u8]],
) -> [f32; LANES] {
    use std::arch::x86_64::*;
    let rows = read.len();
    let mut lens = [0usize; LANES];
    for (l, h) in haps.iter().enumerate() {
        lens[l] = h.len();
    }
    let cols = lens.iter().copied().max().unwrap_or(0);
    let stride = cols + 1;
    let mut mask_bits = vec![[0u32; LANES]; 5 * stride];
    for (l, h) in haps.iter().enumerate() {
        for (c, &b) in h.iter().enumerate() {
            let hc = base_code(b);
            for code in 0..5u8 {
                if code == hc || code == AMBIG_CHAR || hc == AMBIG_CHAR {
                    mask_bits[code as usize * stride + c + 1][l] = u32::MAX;
                }
            }
        }
    }
    let masks: Vec<__m256> = mask_bits
        .iter()
        .map(|m| _mm256_castsi256_ps(_mm256_loadu_si256(m.as_ptr() as *const __m256i)))
        .collect();
    let mut init_y = [0f32; LANES];
    for l in 0..LANES {
        if lens[l] > 0 {
            init_y[l] = ctx.initial_constant / (lens[l] as f32);
        }
    }
    let z = _mm256_setzero_ps();
    let mut m_prev = vec![z; stride];
    let mut x_prev = vec![z; stride];
    let mut y_prev = vec![_mm256_loadu_ps(init_y.as_ptr()); stride];
    let mut m_cur = vec![z; stride];
    let mut x_cur = vec![z; stride];
    let mut y_cur = vec![z; stride];
    for r in 0..rows {
        let i = (ins[r] & 127) as usize;
        let d = (del[r] & 127) as usize;
        let c = (gcp[r] & 127) as usize;
        let p_mm = _mm256_set1_ps(ctx.mm_prob(i, d));
        let p_gapm = _mm256_set1_ps(1.0f32 - ctx.ph2pr[c]);
        let p_mx = _mm256_set1_ps(ctx.ph2pr[i]);
        let p_xx = _mm256_set1_ps(ctx.ph2pr[c]);
        let p_my = _mm256_set1_ps(ctx.ph2pr[d]);
        let p_yy = _mm256_set1_ps(ctx.ph2pr[c]);
        let distm_raw = ctx.ph2pr[(quals[r] & 127) as usize];
        let v_match = _mm256_set1_ps(1.0f32 - distm_raw);
        let v_mismatch = _mm256_set1_ps(distm_raw / 3.0f32);
        let row_masks = &masks[base_code(read[r]) as usize * stride..][..stride];
        m_cur[0] = z;
        x_cur[0] = z;
        y_cur[0] = z;
        for col in 1..=cols {
            let dist = _mm256_blendv_ps(v_mismatch, v_match, row_masks[col]);
            if FUSED {
                let t = _mm256_fmadd_ps(
                    x_prev[col - 1],
                    p_gapm,
                    _mm256_mul_ps(m_prev[col - 1], p_mm),
                );
                m_cur[col] = _mm256_mul_ps(_mm256_fmadd_ps(y_prev[col - 1], p_gapm, t), dist);
                x_cur[col] = _mm256_fmadd_ps(x_prev[col], p_xx, _mm256_mul_ps(m_prev[col], p_mx));
                y_cur[col] =
                    _mm256_fmadd_ps(y_cur[col - 1], p_yy, _mm256_mul_ps(m_cur[col - 1], p_my));
                continue;
            }
            m_cur[col] = _mm256_mul_ps(
                _mm256_add_ps(
                    _mm256_add_ps(
                        _mm256_mul_ps(m_prev[col - 1], p_mm),
                        _mm256_mul_ps(x_prev[col - 1], p_gapm),
                    ),
                    _mm256_mul_ps(y_prev[col - 1], p_gapm),
                ),
                dist,
            );
            x_cur[col] = _mm256_add_ps(
                _mm256_mul_ps(m_prev[col], p_mx),
                _mm256_mul_ps(x_prev[col], p_xx),
            );
            y_cur[col] = _mm256_add_ps(
                _mm256_mul_ps(m_cur[col - 1], p_my),
                _mm256_mul_ps(y_cur[col - 1], p_yy),
            );
        }
        std::mem::swap(&mut m_prev, &mut m_cur);
        std::mem::swap(&mut x_prev, &mut x_cur);
        std::mem::swap(&mut y_prev, &mut y_cur);
    }
    // Per-lane sums over that lane's own columns, ascending, as in the kernel.
    let mut sum_m = [0f32; LANES];
    let mut sum_x = [0f32; LANES];
    let mut mbuf = [0f32; LANES];
    let mut xbuf = [0f32; LANES];
    for col in 1..=cols {
        _mm256_storeu_ps(mbuf.as_mut_ptr(), m_prev[col]);
        _mm256_storeu_ps(xbuf.as_mut_ptr(), x_prev[col]);
        for l in 0..LANES {
            if col <= lens[l] {
                sum_m[l] += mbuf[l];
                sum_x[l] += xbuf[l];
            }
        }
    }
    let mut out = [0f32; LANES];
    for l in 0..LANES {
        out[l] = sum_m[l] + sum_x[l];
    }
    out
}

/// GKL `is_avx512_supported` (AVX-512 F, DQ, BW and VL, OS support included): Java then runs
/// `compute_full_prob_avx512{s,d}`, whose cells GCC compiles with FMA.
fn gkl_avx512() -> bool {
    static AVX512: OnceLock<bool> = OnceLock::new();
    *AVX512.get_or_init(|| {
        #[cfg(target_arch = "x86_64")]
        {
            is_x86_feature_detected!("avx512f")
                && is_x86_feature_detected!("avx512dq")
                && is_x86_feature_detected!("avx512bw")
                && is_x86_feature_detected!("avx512vl")
                && is_x86_feature_detected!("fma")
        }
        #[cfg(not(target_arch = "x86_64"))]
        {
            false
        }
    })
}

fn float_lanes(
    ctx: &Context<f32>,
    read: &[u8],
    quals: &[u8],
    ins: &[u8],
    del: &[u8],
    gcp: &[u8],
    haps: &[&[u8]],
) -> [f32; LANES] {
    #[cfg(target_arch = "x86_64")]
    {
        if gkl_avx512() {
            // SAFETY: AVX-512F implies AVX and FMA (checked by `gkl_avx512`).
            return unsafe {
                compute_full_prob_f32_lanes_avx_fma(ctx, read, quals, ins, del, gcp, haps)
            };
        }
        if is_x86_feature_detected!("avx") {
            // SAFETY: AVX is available on this CPU (checked above).
            return unsafe {
                compute_full_prob_f32_lanes_avx(ctx, read, quals, ins, del, gcp, haps)
            };
        }
    }
    compute_full_prob_f32_lanes(ctx, read, quals, ins, del, gcp, haps)
}

/// GKL's `initNative` runs the PairHMM with flush-to-zero on (`_MM_SET_FLUSH_ZERO_MODE(
/// _MM_FLUSH_ZERO_ON)`; denormals-are-zero stays off): a subnormal result becomes 0. This guard
/// sets MXCSR.FTZ for the kernel and restores the previous MXCSR when dropped, so the rest of
/// gatk-rs keeps IEEE gradual underflow. Besides matching Java, it avoids the microcode assist
/// Intel CPUs take for every subnormal result (reads whose likelihoods underflow).
#[cfg(target_arch = "x86_64")]
struct FlushToZero {
    saved: u32,
}

#[cfg(target_arch = "x86_64")]
impl FlushToZero {
    const FTZ: u32 = 1 << 15;

    fn on() -> Self {
        let mut saved: u32 = 0;
        // SAFETY: `stmxcsr` / `ldmxcsr` read and write this thread's SSE control register; x86-64
        // always has SSE, and only the FTZ bit is changed.
        unsafe {
            std::arch::asm!("stmxcsr [{}]", in(reg) &mut saved, options(nostack, preserves_flags));
            let with_ftz = saved | Self::FTZ;
            std::arch::asm!("ldmxcsr [{}]", in(reg) &with_ftz, options(nostack, readonly, preserves_flags));
        }
        Self { saved }
    }
}

#[cfg(target_arch = "x86_64")]
impl Drop for FlushToZero {
    fn drop(&mut self) {
        // SAFETY: restores the value read in `on` on the same thread.
        unsafe {
            std::arch::asm!("ldmxcsr [{}]", in(reg) &self.saved, options(nostack, readonly, preserves_flags));
        }
    }
}

/// `computeLikelihoodsNative` for one read: log10 likelihood per haplotype, with GKL's FTZ.
pub fn score_haps_gkl(
    read_bases: &[u8],
    read_quals: &[u8],
    haplotypes: &[&[u8]],
    insertion_gop: &[u8],
    deletion_gop: &[u8],
    overall_gcp: &[u8],
) -> Vec<f64> {
    #[cfg(target_arch = "x86_64")]
    let _ftz = FlushToZero::on();
    score_haps_gkl_inner(
        read_bases,
        read_quals,
        haplotypes,
        insertion_gop,
        deletion_gop,
        overall_gcp,
    )
}

fn score_haps_gkl_inner(
    read_bases: &[u8],
    read_quals: &[u8],
    haplotypes: &[&[u8]],
    insertion_gop: &[u8],
    deletion_gop: &[u8],
    overall_gcp: &[u8],
) -> Vec<f64> {
    let fctx = float_context();
    // `g_ctxf.LOG10_INITIAL_CONSTANT = log10f(INITIAL_CONSTANT)` and `log10f(result)`: glibc's
    // log10f, computed in software so the host libm cannot change the last bit.
    let log10_init_f = crate::glibc_log10f::log10f(fctx.initial_constant);
    // Float pass, LANES haplotypes at a time (empty inputs score 0 as before).
    let mut float_results = vec![0f32; haplotypes.len()];
    if !read_bases.is_empty() {
        let idx: Vec<usize> = (0..haplotypes.len())
            .filter(|&h| !haplotypes[h].is_empty())
            .collect();
        for chunk in idx.chunks(LANES) {
            let haps: Vec<&[u8]> = chunk.iter().map(|&h| haplotypes[h]).collect();
            let lanes = float_lanes(
                fctx,
                read_bases,
                read_quals,
                insertion_gop,
                deletion_gop,
                overall_gcp,
                &haps,
            );
            for (k, &h) in chunk.iter().enumerate() {
                float_results[h] = lanes[k];
            }
        }
    }
    haplotypes
        .iter()
        .enumerate()
        .map(|(h, hap)| {
            if read_bases.is_empty() || hap.is_empty() {
                return 0.0;
            }
            let rf = float_results[h];
            if rf < MIN_ACCEPTED {
                let dctx = double_context();
                let rd = compute_full_prob_f64(
                    dctx,
                    read_bases,
                    read_quals,
                    insertion_gop,
                    deletion_gop,
                    overall_gcp,
                    hap,
                );
                rd.log10() - dctx.initial_constant.log10()
            } else {
                (crate::glibc_log10f::log10f(rf) - log10_init_f) as f64
            }
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The FMA-compiled double kernel returns the same bits as the portable `mul_add` one.
    #[cfg(target_arch = "x86_64")]
    #[test]
    fn fused_double_kernel_with_fma_matches_portable_bits() {
        if !is_x86_feature_detected!("fma") {
            return;
        }
        let ctx = double_context();
        let mut seed = 0x9e3779b97f4a7c15u64;
        let mut next = move || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        let bases = b"ACGTN";
        let mut fast_total = std::time::Duration::ZERO;
        let mut slow_total = std::time::Duration::ZERO;
        for _ in 0..200 {
            let rl = 20 + (next() % 130) as usize;
            let hl = 20 + (next() % 300) as usize;
            let read: Vec<u8> = (0..rl).map(|_| bases[(next() % 4) as usize]).collect();
            let mut hap: Vec<u8> = (0..hl).map(|_| bases[(next() % 5) as usize]).collect();
            // Reuse part of the read so some alignments are good.
            let off = (next() as usize) % hl.saturating_sub(rl).max(1);
            for (k, &b) in read.iter().enumerate() {
                if off + k < hl && next() % 5 != 0 {
                    hap[off + k] = b;
                }
            }
            let quals: Vec<u8> = (0..rl).map(|_| 2 + (next() % 40) as u8).collect();
            let ins: Vec<u8> = (0..rl).map(|_| 30 + (next() % 20) as u8).collect();
            let del: Vec<u8> = (0..rl).map(|_| 30 + (next() % 20) as u8).collect();
            let gcp = vec![10u8; rl];
            let t0 = std::time::Instant::now();
            let slow = compute_full_prob::<f64, true>(ctx, &read, &quals, &ins, &del, &gcp, &hap);
            slow_total += t0.elapsed();
            let t1 = std::time::Instant::now();
            // SAFETY: FMA checked above.
            let fast = unsafe {
                compute_full_prob_f64_fused_fma(ctx, &read, &quals, &ins, &del, &gcp, &hap)
            };
            fast_total += t1.elapsed();
            assert_eq!(slow.to_bits(), fast.to_bits(), "read {rl} hap {hl}");
        }
        eprintln!("fused double: portable {slow_total:?}, fma {fast_total:?}");
    }

    /// The guard sets FTZ for the kernel only and restores MXCSR afterwards.
    #[cfg(target_arch = "x86_64")]
    #[test]
    fn flush_to_zero_is_scoped_to_the_kernel() {
        fn mxcsr() -> u32 {
            let mut v: u32 = 0;
            // SAFETY: reads this thread's MXCSR.
            unsafe { std::arch::asm!("stmxcsr [{}]", in(reg) &mut v, options(nostack)) };
            v
        }
        let before = mxcsr();
        {
            let _g = FlushToZero::on();
            assert_ne!(mxcsr() & FlushToZero::FTZ, 0);
            // A subnormal product is flushed.
            let tiny = std::hint::black_box(1.0e-30f32);
            assert_eq!(std::hint::black_box(tiny * 1.0e-10f32), 0.0);
        }
        assert_eq!(mxcsr(), before);
        let tiny = std::hint::black_box(1.0e-30f32);
        assert_ne!(std::hint::black_box(tiny * 1.0e-10f32), 0.0);
    }

    #[cfg(target_arch = "x86_64")]
    #[test]
    #[ignore]
    fn measure_flush_to_zero_on_underflowing_reads() {
        let mut seed = 0x0bad_5eed_1234_5678u64;
        let mut next = move || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        let bases = b"ACGT";
        let mut cases = Vec::new();
        for _ in 0..400 {
            let rl = 100 + (next() % 51) as usize;
            let read: Vec<u8> = (0..rl).map(|_| bases[(next() % 4) as usize]).collect();
            let haps: Vec<Vec<u8>> = (0..8)
                .map(|_| {
                    let hl = 200 + (next() % 200) as usize;
                    let mut h: Vec<u8> = (0..hl).map(|_| bases[(next() % 4) as usize]).collect();
                    // Partly matching: likelihoods from good to underflowing.
                    let keep = next() % 100;
                    let off = (next() as usize) % (hl - rl);
                    for (k, &b) in read.iter().enumerate() {
                        if next() % 100 < keep {
                            h[off + k] = b;
                        }
                    }
                    h
                })
                .collect();
            let quals: Vec<u8> = (0..rl).map(|_| 10 + (next() % 30) as u8).collect();
            cases.push((read, haps, quals));
        }
        let run = |ftz: bool| {
            let t = std::time::Instant::now();
            let mut out = Vec::new();
            for (read, haps, quals) in &cases {
                let hr: Vec<&[u8]> = haps.iter().map(|h| h.as_slice()).collect();
                let ins = vec![45u8; read.len()];
                let gcp = vec![10u8; read.len()];
                out.push(if ftz {
                    score_haps_gkl(read, quals, &hr, &ins, &ins, &gcp)
                } else {
                    score_haps_gkl_inner(read, quals, &hr, &ins, &ins, &gcp)
                });
            }
            (t.elapsed(), out)
        };
        let (t_off, off) = run(false);
        let (t_on, on) = run(true);
        let n = off.iter().map(Vec::len).sum::<usize>();
        let differ = off
            .iter()
            .flatten()
            .zip(on.iter().flatten())
            .filter(|(a, b)| a.to_bits() != b.to_bits())
            .count();
        eprintln!("gradual underflow {t_off:?}, FTZ {t_on:?}; {differ}/{n} results differ");
    }

    #[test]
    fn identical_alignments_tie_exactly_in_float() {
        // A read matching both haplotypes at the same offsets with far-away differences:
        // in float the distant contributions vanish, so the two values are bit-identical.
        let read = b"ACGTACGTAGCTAGCTAGGATCCA";
        let quals = vec![30u8; read.len()];
        let gop = vec![45u8; read.len()];
        let gcp = vec![10u8; read.len()];
        let mut h1 = b"TTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT".to_vec();
        h1.extend_from_slice(read);
        h1.extend_from_slice(b"GGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGG");
        let mut h2 = h1.clone();
        h2[2] = b'A';
        let s = score_haps_gkl(read, &quals, &[&h1, &h2], &gop, &gop, &gcp);
        assert_eq!(s[0].to_bits(), s[1].to_bits());
        // Sanity: a perfect match scores near log10(1/haplen) + per-base match terms.
        assert!(s[0] < 0.0 && s[0] > -5.0, "{}", s[0]);
    }

    #[test]
    fn lanes_are_bit_identical_to_scalar() {
        // Pseudo-random reads/haplotypes of different lengths, including N and other bytes.
        let mut seed = 12345u64;
        let mut rnd = |m: u64| {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (seed >> 33) % m
        };
        let alphabet = b"ACGTNACGTRACGT";
        for _ in 0..20 {
            let rl = 5 + rnd(60) as usize;
            let read: Vec<u8> = (0..rl).map(|_| alphabet[rnd(14) as usize]).collect();
            let quals: Vec<u8> = (0..rl).map(|_| 2 + rnd(40) as u8).collect();
            let ins: Vec<u8> = (0..rl).map(|_| 30 + rnd(20) as u8).collect();
            let del: Vec<u8> = (0..rl).map(|_| 30 + rnd(20) as u8).collect();
            let gcp: Vec<u8> = (0..rl).map(|_| 10).collect();
            let haps: Vec<Vec<u8>> = (0..11)
                .map(|_| {
                    let hl = 1 + rnd(90) as usize;
                    (0..hl).map(|_| alphabet[rnd(14) as usize]).collect()
                })
                .collect();
            let refs: Vec<&[u8]> = haps.iter().map(|h| h.as_slice()).collect();
            let fctx = float_context();
            for chunk in refs.chunks(LANES) {
                let lanes = float_lanes(fctx, &read, &quals, &ins, &del, &gcp, chunk);
                for (k, h) in chunk.iter().enumerate() {
                    let scalar = if gkl_avx512() {
                        compute_full_prob::<f32, true>(fctx, &read, &quals, &ins, &del, &gcp, h)
                    } else {
                        compute_full_prob::<f32, false>(fctx, &read, &quals, &ins, &del, &gcp, h)
                    };
                    assert_eq!(lanes[k].to_bits(), scalar.to_bits());
                }
            }
        }
    }

    #[test]
    fn fused_cells_round_once_per_product_pair() {
        // The AVX-512 arithmetic differs from the AVX one only by the fused roundings.
        let read = b"ACGTTGCAAGGCTTAACGATCGATCGGA";
        let quals: Vec<u8> = (0..read.len()).map(|i| 12 + (i as u8 * 7 % 30)).collect();
        let gop = vec![45u8; read.len()];
        let gcp = vec![10u8; read.len()];
        let hap = b"GGACGTTGCATGGCTTAACGTTATCGATCGGAT";
        let ctx = float_context();
        let plain = compute_full_prob::<f32, false>(ctx, read, &quals, &gop, &gop, &gcp, hap);
        let fused = compute_full_prob::<f32, true>(ctx, read, &quals, &gop, &gop, &gcp, hap);
        assert!(((plain - fused) / plain).abs() < 1e-5);
        #[cfg(target_arch = "x86_64")]
        if is_x86_feature_detected!("avx") && is_x86_feature_detected!("fma") {
            let lanes = unsafe {
                compute_full_prob_f32_lanes_avx_fma(ctx, read, &quals, &gop, &gop, &gcp, &[hap])
            };
            assert_eq!(lanes[0].to_bits(), fused.to_bits());
        }
    }

    #[test]
    fn float_and_double_contexts_agree_closely() {
        let read = b"ACGTTGCAAGGCTTAACG";
        let quals: Vec<u8> = (0..read.len()).map(|i| 20 + (i as u8 % 15)).collect();
        let gop = vec![45u8; read.len()];
        let gcp = vec![10u8; read.len()];
        let hap = b"GGACGTTGCATGGCTTAACGTT";
        let f =
            compute_full_prob::<f32, false>(float_context(), read, &quals, &gop, &gop, &gcp, hap);
        let d =
            compute_full_prob::<f64, false>(double_context(), read, &quals, &gop, &gop, &gcp, hap);
        let lf = (f.log10() - float_context().initial_constant.log10()) as f64;
        let ld = d.log10() - double_context().initial_constant.log10();
        assert!((lf - ld).abs() < 1e-4, "{lf} vs {ld}");
    }
}
