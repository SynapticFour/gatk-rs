//! `log10f` as the GATK 4.4 container's glibc computes it, in software.
//!
//! GKL turns each float PairHMM result into a log10 likelihood with
//! `log10f(result) - log10f(2^120)` (`IntelPairHmm.cc`). That `log10f` comes from the libm of
//! the process: glibc's fdlibm-derived `__ieee754_log10f` (`e_log10f.c`) over the table-driven
//! `__logf` of glibc 2.27+ (`e_logf.c`, `e_logf_data.c`). The host libm of a Rust process can
//! differ from it in the last bit on some CPUs (ifunc variants), which moved single
//! likelihoods by one float ulp. Computing it here makes the result independent of the host.

/// `__logf_data.tab`: `{invc, logc}` per subinterval (`LOGF_TABLE_BITS = 4`).
const LOGF_TAB: [(f64, f64); 16] = [
    (
        f64::from_bits(0x3ff661ec79f8f3be),
        f64::from_bits(0xbfd57bf7808caade),
    ),
    (
        f64::from_bits(0x3ff571ed4aaf883d),
        f64::from_bits(0xbfd2bef0a7c06ddb),
    ),
    (
        f64::from_bits(0x3ff49539f0f010b0),
        f64::from_bits(0xbfd01eae7f513a67),
    ),
    (
        f64::from_bits(0x3ff3c995b0b80385),
        f64::from_bits(0xbfcb31d8a68224e9),
    ),
    (
        f64::from_bits(0x3ff30d190c8864a5),
        f64::from_bits(0xbfc6574f0ac07758),
    ),
    (
        f64::from_bits(0x3ff25e227b0b8ea0),
        f64::from_bits(0xbfc1aa2bc79c8100),
    ),
    (
        f64::from_bits(0x3ff1bb4a4a1a343f),
        f64::from_bits(0xbfba4e76ce8c0e5e),
    ),
    (
        f64::from_bits(0x3ff12358f08ae5ba),
        f64::from_bits(0xbfb1973c5a611ccc),
    ),
    (
        f64::from_bits(0x3ff0953f419900a7),
        f64::from_bits(0xbfa252f438e10c1e),
    ),
    (1.0, 0.0),
    (
        f64::from_bits(0x3fee608cfd9a47ac),
        f64::from_bits(0x3faaa5aa5df25984),
    ),
    (
        f64::from_bits(0x3feca4b31f026aa0),
        f64::from_bits(0x3fbc5e53aa362eb4),
    ),
    (
        f64::from_bits(0x3feb2036576afce6),
        f64::from_bits(0x3fc526e57720db08),
    ),
    (
        f64::from_bits(0x3fe9c2d163a1aa2d),
        f64::from_bits(0x3fcbc2860d224770),
    ),
    (
        f64::from_bits(0x3fe886e6037841ed),
        f64::from_bits(0x3fd1058bc8a07ee1),
    ),
    (
        f64::from_bits(0x3fe767dcf5534862),
        f64::from_bits(0x3fd4043057b6ee09),
    ),
];
const LOGF_LN2: f64 = f64::from_bits(0x3fe62e42fefa39ef);
const LOGF_POLY: [f64; 3] = [
    f64::from_bits(0xbfd00ea348b88334),
    f64::from_bits(0x3fd5575b0be00b6a),
    f64::from_bits(0xbfdffffef20a4123),
];

/// glibc `__logf` for a positive finite `x` (the only inputs the PairHMM produces).
pub fn logf(x: f32) -> f32 {
    let mut ix = x.to_bits();
    if ix == 0x3f80_0000 {
        return 0.0;
    }
    if ix.wrapping_sub(0x0080_0000) >= 0x7f80_0000 - 0x0080_0000 {
        if ix.wrapping_mul(2) == 0 {
            return f32::NEG_INFINITY;
        }
        if ix == 0x7f80_0000 {
            return x;
        }
        if (ix & 0x8000_0000) != 0 || ix.wrapping_mul(2) >= 0xff00_0000 {
            return f32::NAN;
        }
        // Subnormal: normalize.
        ix = (x * f32::from_bits(0x4b00_0000)).to_bits(); // 0x1p23f
        ix = ix.wrapping_sub(23 << 23);
    }
    const OFF: u32 = 0x3f33_0000;
    let tmp = ix.wrapping_sub(OFF);
    let i = ((tmp >> (23 - 4)) % 16) as usize;
    let k = (tmp as i32) >> 23;
    let iz = ix.wrapping_sub(tmp & (0x1ff << 23));
    let (invc, logc) = LOGF_TAB[i];
    let z = f32::from_bits(iz) as f64;
    let r = z * invc - 1.0;
    let y0 = logc + k as f64 * LOGF_LN2;
    let r2 = r * r;
    let mut y = LOGF_POLY[1] * r + LOGF_POLY[2];
    y = LOGF_POLY[0] * r2 + y;
    y = y * r2 + (y0 + r);
    y as f32
}

/// glibc `__ieee754_log10f` (`e_log10f.c`) for a positive finite `x`.
pub fn log10f(x: f32) -> f32 {
    const TWO25: f32 = 3.355_443_2e7;
    let ivln10 = f32::from_bits(0x3ede_5bd9);
    let log10_2hi = f32::from_bits(0x3e9a_2080);
    let log10_2lo = f32::from_bits(0x3554_27db);
    let mut x = x;
    let mut hx = x.to_bits() as i32;
    let mut k: i32 = 0;
    if hx < 0x0080_0000 {
        if (hx & 0x7fff_ffff) == 0 {
            return f32::NEG_INFINITY;
        }
        if hx < 0 {
            return f32::NAN;
        }
        k -= 25;
        x *= TWO25;
        hx = x.to_bits() as i32;
    }
    if hx >= 0x7f80_0000 {
        return x + x;
    }
    k += (hx >> 23) - 127;
    let i = ((k as u32) & 0x8000_0000) >> 31;
    hx = (hx & 0x007f_ffff) | ((0x7f - i as i32) << 23);
    let y = (k + i as i32) as f32;
    let xr = f32::from_bits(hx as u32);
    let z = y * log10_2lo + ivln10 * logf(xr);
    z + y * log10_2hi
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn known_values() {
        assert_eq!(log10f(1.0), 0.0);
        assert_eq!(log10f(10.0), 1.0);
        assert_eq!(log10f(2f32.powi(120)).to_bits(), 36.1236f32.to_bits());
    }
}
