//! Java's `Math.log10` on integers, bit-exact and independent of the host libm.
//!
//! GATK takes `MathUtils.log10(int)` (= `Math.log10`) of edge multiplicities when it scores
//! k-best haplotype paths. On x86-64 HotSpot `Math.log10` is an intrinsic (Intel LIBM code in
//! `macroAssembler_x86_log10.cpp`), which differs in the last bit from glibc's `log10` for
//! about 1.8 % of the integers. Path scores that tie up to that bit then order differently,
//! and at the 128-haplotype cap a different set of paths is kept.
//!
//! Here: the HotSpot stub itself ([`crate::hotspot_log10`]), and fdlibm's `__ieee754_log10`
//! (what `StrictMath.log10` computes) in software.

/// Java `Math.round(double)` (JDK 17): the exact `floor(x + 1/2)`, ties toward positive
/// infinity, NaN to 0, saturating at the `long` range.
///
/// Not `(x + 0.5).floor()`: for `x = 0.49999999999999994` that sum rounds to `1.0`, while
/// Java gives 0. Not `f64::round` either, which rounds negative ties away from zero.
pub fn round(x: f64) -> i64 {
    const SIGNIFICAND_WIDTH: i64 = 53;
    const EXP_BIAS: i64 = 1023;
    const EXP_BIT_MASK: i64 = 0x7FF0_0000_0000_0000;
    const SIGNIF_BIT_MASK: i64 = 0x000F_FFFF_FFFF_FFFF;
    let bits = x.to_bits() as i64;
    let biased_exp = (bits & EXP_BIT_MASK) >> (SIGNIFICAND_WIDTH - 1);
    let shift = (SIGNIFICAND_WIDTH - 2 + EXP_BIAS) - biased_exp;
    if (shift & -64) == 0 {
        let mut r = (bits & SIGNIF_BIT_MASK) | (SIGNIF_BIT_MASK + 1);
        if bits < 0 {
            r = -r;
        }
        ((r >> shift) + 1) >> 1
    } else {
        // `(long) a`: NaN to 0, saturating.
        x as i64
    }
}

fn hi(x: f64) -> i32 {
    (x.to_bits() >> 32) as i32
}

fn lo(x: f64) -> u32 {
    x.to_bits() as u32
}

fn with_hi(x: f64, h: i32) -> f64 {
    f64::from_bits(((h as u32 as u64) << 32) | lo(x) as u64)
}

/// fdlibm `__ieee754_log` (e_log.c).
fn fdlibm_log(mut x: f64) -> f64 {
    let ln2_hi = f64::from_bits(0x3FE6_2E42_FEE0_0000);
    let ln2_lo = f64::from_bits(0x3DEA_39EF_3579_3C76);
    let two54 = f64::from_bits(0x4350_0000_0000_0000);
    let lg1 = f64::from_bits(0x3FE5_5555_5555_5593);
    let lg2 = f64::from_bits(0x3FD9_9999_9997_FA04);
    let lg3 = f64::from_bits(0x3FD2_4924_9422_9359);
    let lg4 = f64::from_bits(0x3FCC_71C5_1D8E_78AF);
    let lg5 = f64::from_bits(0x3FC7_4664_96CB_03DE);
    let lg6 = f64::from_bits(0x3FC3_9A09_D078_C69F);
    let lg7 = f64::from_bits(0x3FC2_F112_DF3E_5244);
    let mut hx = hi(x);
    let lx = lo(x);
    let mut k: i32 = 0;
    if hx < 0x0010_0000 {
        if ((hx & 0x7fff_ffff) as u32 | lx) == 0 {
            return f64::NEG_INFINITY;
        }
        if hx < 0 {
            return f64::NAN;
        }
        k -= 54;
        x *= two54;
        hx = hi(x);
    }
    if hx >= 0x7ff0_0000 {
        return x + x;
    }
    k += (hx >> 20) - 1023;
    hx &= 0x000f_ffff;
    let i = (hx + 0x95f64) & 0x0010_0000;
    x = with_hi(x, hx | (i ^ 0x3ff0_0000));
    k += i >> 20;
    let f = x - 1.0;
    if (0x000f_ffff & (2 + hx)) < 3 {
        if f == 0.0 {
            if k == 0 {
                return 0.0;
            }
            let dk = k as f64;
            return dk * ln2_hi + dk * ln2_lo;
        }
        let r = f * f * (0.5 - 0.333_333_333_333_333_33 * f);
        if k == 0 {
            return f - r;
        }
        let dk = k as f64;
        return dk * ln2_hi - ((r - dk * ln2_lo) - f);
    }
    let s = f / (2.0 + f);
    let dk = k as f64;
    let z = s * s;
    let mut i = hx - 0x6147a;
    let w = z * z;
    let j = 0x6b851 - hx;
    let t1 = w * (lg2 + w * (lg4 + w * lg6));
    let t2 = z * (lg1 + w * (lg3 + w * (lg5 + w * lg7)));
    i |= j;
    let r = t2 + t1;
    if i > 0 {
        let hfsq = 0.5 * f * f;
        if k == 0 {
            f - (hfsq - s * (hfsq + r))
        } else {
            dk * ln2_hi - ((hfsq - (s * (hfsq + r) + dk * ln2_lo)) - f)
        }
    } else if k == 0 {
        f - s * (f - r)
    } else {
        dk * ln2_hi - ((s * (f - r) - dk * ln2_lo) - f)
    }
}

/// fdlibm `__ieee754_log10` (e_log10.c), i.e. Java's `StrictMath.log10`.
pub fn strict_log10(mut x: f64) -> f64 {
    let two54 = f64::from_bits(0x4350_0000_0000_0000);
    let ivln10 = f64::from_bits(0x3FDB_CB7B_1526_E50E);
    let log10_2hi = f64::from_bits(0x3FD3_4413_509F_6000);
    let log10_2lo = f64::from_bits(0x3D59_FEF3_11F1_2B36);
    let mut hx = hi(x);
    let lx = lo(x);
    let mut k: i32 = 0;
    if hx < 0x0010_0000 {
        if ((hx & 0x7fff_ffff) as u32 | lx) == 0 {
            return f64::NEG_INFINITY;
        }
        if hx < 0 {
            return f64::NAN;
        }
        k -= 54;
        x *= two54;
        hx = hi(x);
    }
    if hx >= 0x7ff0_0000 {
        return x + x;
    }
    k += (hx >> 20) - 1023;
    let i = ((k as u32) & 0x8000_0000) >> 31;
    hx = (hx & 0x000f_ffff) | ((0x3ff - i as i32) << 20);
    let y = (k + i as i32) as f64;
    x = with_hi(x, hx);
    let z = y * log10_2lo + ivln10 * fdlibm_log(x);
    z + y * log10_2hi
}

/// Java `Math.log10` as a method, for code ported from GATK: `x.java_log10()` is what
/// `Math.log10(x)` returns on x86-64 HotSpot. `f64::log10` goes to the host libm, which
/// differs from HotSpot in the last bit for a few percent of inputs.
pub trait JavaLog10 {
    fn java_log10(self) -> f64;
}

impl JavaLog10 for f64 {
    #[inline]
    fn java_log10(self) -> f64 {
        crate::hotspot_log10::hotspot_log10(self)
    }
}

/// Java `Math.log10(n)` on x86-64 HotSpot for a non-negative integer `n`.
pub fn log10_int(n: u64) -> f64 {
    crate::hotspot_log10::hotspot_log10(n as f64)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn round_matches_java_math_round() {
        // Values checked against JDK 17 `Math.round(double)`.
        let pred = f64::from_bits(0.5f64.to_bits() - 1); // 0.49999999999999994
        assert_eq!(round(pred), 0);
        assert_eq!((pred + 0.5).floor(), 1.0, "the naive form rounds this up");
        assert_eq!(round(0.5), 1);
        assert_eq!(round(2.5), 3);
        assert_eq!(round(-0.5), 0);
        assert_eq!(round(-2.5), -2);
        assert_eq!(round(-2.5000000000000004), -3);
        assert_eq!(round(-pred), 0);
        assert_eq!(round(f64::NAN), 0);
        assert_eq!(round(1e300), i64::MAX);
        assert_eq!(round(-1e300), i64::MIN);
        assert_eq!(round(4503599627370497.0), 4503599627370497);
        assert_eq!(round(0.0), 0);
        assert_eq!(round(-0.0), 0);
    }

    #[test]
    fn small_values() {
        assert_eq!(strict_log10(1.0), 0.0);
        assert_eq!(strict_log10(10.0), 1.0);
        assert_eq!(strict_log10(1000.0), 3.0);
        assert_eq!(log10_int(0), f64::NEG_INFINITY);
        assert!((strict_log10(2.0) - std::f64::consts::LOG10_2).abs() < 1e-16);
    }

    #[test]
    fn matches_hotspot_math_log10_on_every_integer_up_to_131072() {
        // `MathLog10Exceptions`: h = h * 1000003 + doubleToRawLongBits(Math.log10(i)), i = 1..n.
        let mut h: i64 = 0;
        for i in 1..=131_072u64 {
            h = h
                .wrapping_mul(1_000_003)
                .wrapping_add(log10_int(i).to_bits() as i64);
        }
        assert_eq!(h, 0x046f_044c_3735_d19c);
    }
}
