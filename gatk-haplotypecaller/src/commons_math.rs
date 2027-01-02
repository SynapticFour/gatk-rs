//! Apache Commons Math 3.5 (the version GATK 4.4.0.0 pins) functions Mutect2 uses: `FastMath.log`,
//! `log1p`, `exp`, `floor` and `Gamma.logGamma`, `digamma`, `trigamma`. Commons Math is pure Java
//! with IEEE double arithmetic throughout, so these are line-for-line ports that reproduce it
//! bit for bit on any target (no fused multiply-add; Rust does not contract).

// Literals are kept as written in the Java source.
#![allow(clippy::excessive_precision, clippy::unreadable_literal)]

use crate::fastmath_tables::{EXP_FRAC_A, EXP_FRAC_B, EXP_INT_A, EXP_INT_B, LN_MANT};

const LN_2_A: f64 = 0.693147063255310059;
const LN_2_B: f64 = 1.17304635250823482e-7;
const HEX_40000000: f64 = 1_073_741_824.0;
const TWO_POWER_52: f64 = 4_503_599_627_370_496.0;
const EXP_INT_TABLE_MAX_INDEX: i32 = 750;

const LN_QUICK_COEF: [[f64; 2]; 9] = [
    [1.0, 5.669184079525E-24],
    [-0.25, -0.25],
    [0.3333333134651184, 1.986821492305628E-8],
    [-0.25, -6.663542893624021E-14],
    [0.19999998807907104, 1.1921056801463227E-8],
    [-0.1666666567325592, -7.800414592973399E-9],
    [0.1428571343421936, 5.650007086920087E-9],
    [-0.12502530217170715, -7.44321345601866E-11],
    [0.11113807559013367, 9.219544613762692E-9],
];

const LN_HI_PREC_COEF: [[f64; 2]; 6] = [
    [1.0, -6.032174644509064E-23],
    [-0.25, -0.25],
    [0.3333333134651184, 1.9868161777724352E-8],
    [-0.2499999701976776, -2.957007209750105E-8],
    [0.19999954104423523, 1.5830993332061267E-10],
    [-0.16624879837036133, -2.6033824355191673E-8],
];

/// `FastMath.PI`.
pub const FASTMATH_PI: f64 = 105_414_357.0 / 33_554_432.0 + 1.984187159361080883e-9;

/// `y = x` split into a 30-bit head and the rest, then `a * b` accumulated the way `FastMath.log`
/// does it in its polynomial loops (`aa`, `ab` → `ya`, `yb`).
#[inline]
fn split_mul(ya: f64, yb: f64, xa: f64, xb: f64) -> (f64, f64) {
    let aa = ya * xa;
    let ab = ya * xb + yb * xa + yb * xb;
    let tmp = aa * HEX_40000000;
    let ya = aa + tmp - tmp;
    (ya, aa - ya + ab)
}

#[inline]
fn split_add(ya: f64, yb: f64, c: [f64; 2]) -> (f64, f64) {
    let aa = ya + c[0];
    let ab = yb + c[1];
    let tmp = aa * HEX_40000000;
    let ya = aa + tmp - tmp;
    (ya, aa - ya + ab)
}

/// `FastMath.log(x, hiPrec)`: the result, and `hiPrec` when `hi_prec` is set.
fn log_inner(x: f64, hi_prec: bool) -> (f64, [f64; 2]) {
    if x == 0.0 {
        return (f64::NEG_INFINITY, [f64::NEG_INFINITY, 0.0]);
    }
    let mut bits = x.to_bits() as i64;
    if ((bits as u64 & 0x8000_0000_0000_0000) != 0 || x.is_nan()) && x != 0.0 {
        return (f64::NAN, [f64::NAN, 0.0]);
    }
    if x == f64::INFINITY {
        return (f64::INFINITY, [f64::INFINITY, 0.0]);
    }
    let mut exp = ((bits >> 52) as i32) - 1023;
    if (bits & 0x7ff0_0000_0000_0000) == 0 {
        // Subnormal: normalize.
        bits <<= 1;
        while (bits & 0x0010_0000_0000_0000) == 0 {
            exp -= 1;
            bits <<= 1;
        }
    }
    if (exp == -1 || exp == 0) && x < 1.01 && x > 0.99 && !hi_prec {
        let xa = x - 1.0;
        let tmp = xa * HEX_40000000;
        let aa = xa + tmp - tmp;
        let ab = xa - aa;
        let (xa, xb) = (aa, ab);
        let last = LN_QUICK_COEF[LN_QUICK_COEF.len() - 1];
        let (mut ya, mut yb) = (last[0], last[1]);
        for c in LN_QUICK_COEF[..LN_QUICK_COEF.len() - 1].iter().rev() {
            (ya, yb) = split_mul(ya, yb, xa, xb);
            (ya, yb) = split_add(ya, yb, *c);
        }
        (ya, yb) = split_mul(ya, yb, xa, xb);
        return (ya + yb, [0.0; 2]);
    }
    let lnm = LN_MANT[((bits & 0x000f_fc00_0000_0000) >> 42) as usize];
    let numer = (bits & 0x3ff_ffff_ffff) as f64;
    let denom = TWO_POWER_52 + (bits & 0x000f_fc00_0000_0000) as f64;
    let epsilon = numer / denom;
    let (lnza, lnzb);
    if hi_prec {
        let tmp = epsilon * HEX_40000000;
        let aa = epsilon + tmp - tmp;
        let ab = epsilon - aa;
        let xa = aa;
        let mut xb = ab;
        let aa = numer - xa * denom - xb * denom;
        xb += aa / denom;
        let last = LN_HI_PREC_COEF[LN_HI_PREC_COEF.len() - 1];
        let (mut ya, mut yb) = (last[0], last[1]);
        for c in LN_HI_PREC_COEF[..LN_HI_PREC_COEF.len() - 1].iter().rev() {
            (ya, yb) = split_mul(ya, yb, xa, xb);
            (ya, yb) = split_add(ya, yb, *c);
        }
        let aa = ya * xa;
        let ab = ya * xb + yb * xa + yb * xb;
        lnza = aa + ab;
        lnzb = -(lnza - aa - ab);
    } else {
        let mut z = -0.16624882440418567;
        z = z * epsilon + 0.19999954120254515;
        z = z * epsilon + -0.2499999997677497;
        z = z * epsilon + 0.3333333333332802;
        z = z * epsilon + -0.5;
        z = z * epsilon + 1.0;
        z *= epsilon;
        lnza = z;
        lnzb = 0.0;
    }
    let e = f64::from(exp);
    let mut a = LN_2_A * e;
    let mut b = 0.0;
    for term in [lnm[0], lnza, LN_2_B * e, lnm[1], lnzb] {
        let c = a + term;
        let d = -(c - a - term);
        a = c;
        b += d;
    }
    (a + b, [a, b])
}

/// `FastMath.log(x)`.
pub fn fastmath_log(x: f64) -> f64 {
    log_inner(x, false).0
}

/// `FastMath.log1p(x)`.
pub fn fastmath_log1p(x: f64) -> f64 {
    if x == -1.0 {
        return f64::NEG_INFINITY;
    }
    if x == f64::INFINITY {
        return f64::INFINITY;
    }
    if x > 1e-6 || x < -1e-6 {
        let xpa = 1.0 + x;
        let xpb = -(xpa - 1.0 - x);
        let (lores, hi) = log_inner(xpa, true);
        if lores.is_infinite() {
            return lores;
        }
        let fx1 = xpb / xpa;
        let epsilon = 0.5 * fx1 + 1.0;
        epsilon * fx1 + hi[1] + hi[0]
    } else {
        let y = (x * (1.0 / 3.0) - 0.5) * x + 1.0;
        y * x
    }
}

/// `FastMath.exp(x)` (`exp(x, 0.0, null)`).
pub fn fastmath_exp(x: f64) -> f64 {
    let mut int_val = x as i32; // Java `(int)`: truncating, saturating, NaN -> 0
    if x < 0.0 {
        if x < -746.0 {
            return 0.0;
        }
        if int_val < -709 {
            return fastmath_exp(x + 40.19140625) / 285_040_095_144_011_776.0;
        }
        if int_val == -709 {
            return fastmath_exp(x + 1.494140625) / 4.455505956692756620;
        }
        int_val -= 1;
    } else if int_val > 709 {
        return f64::INFINITY;
    }
    let idx = (EXP_INT_TABLE_MAX_INDEX + int_val) as usize;
    let int_part_a = EXP_INT_A[idx];
    let int_part_b = EXP_INT_B[idx];
    let int_frac = ((x - f64::from(int_val)) * 1024.0) as i32;
    let frac_part_a = EXP_FRAC_A[int_frac as usize];
    let frac_part_b = EXP_FRAC_B[int_frac as usize];
    let epsilon = x - (f64::from(int_val) + f64::from(int_frac) / 1024.0);
    let mut z = 0.04168701738764507;
    z = z * epsilon + 0.1666666505023083;
    z = z * epsilon + 0.5000000000042687;
    z = z * epsilon + 1.0;
    z = z * epsilon + -3.940510424527919E-20;
    let temp_a = int_part_a * frac_part_a;
    let temp_b = int_part_a * frac_part_b + int_part_b * frac_part_a + int_part_b * frac_part_b;
    let temp_c = temp_b + temp_a;
    temp_c * z + temp_b + temp_a
}

/// `FastMath.floor(x)`.
pub fn fastmath_floor(x: f64) -> f64 {
    if x.is_nan() {
        return x;
    }
    if x >= TWO_POWER_52 || x <= -TWO_POWER_52 {
        return x;
    }
    let mut y = x as i64;
    if x < 0.0 && (y as f64) != x {
        y -= 1;
    }
    if y == 0 {
        return x * y as f64;
    }
    y as f64
}

/// `Gamma.GAMMA` (Euler–Mascheroni).
pub const EULER_GAMMA: f64 = 0.577215664901532860606512090082;
const LANCZOS_G: f64 = 607.0 / 128.0;
const LANCZOS: [f64; 15] = [
    0.99999999999999709182,
    57.156235665862923517,
    -59.597960355475491248,
    14.136097974741747174,
    -0.49191381609762019978,
    0.33994649984811888699e-4,
    0.46523628927048575665e-4,
    -0.98374475304879564677e-4,
    0.15808870322491248884e-3,
    -0.21026444172410488319e-3,
    0.21743961811521264320e-3,
    -0.16431810653676389022e-3,
    0.84418223983852743293e-4,
    -0.26190838401581408670e-4,
    0.36899182659531622704e-5,
];
const C_LIMIT: f64 = 49.0;
const S_LIMIT: f64 = 1e-5;

const A0: f64 = 0.611609510448141581788E-08;
const A1: f64 = 0.624730830116465516210E-08;
const B: [f64; 8] = [
    0.203610414066806987300E+00,
    0.266205348428949217746E-01,
    0.493944979382446875238E-03,
    -0.851419432440314906588E-05,
    -0.643045481779353022248E-05,
    0.992641840672773722196E-06,
    -0.607761895722825260739E-07,
    0.195755836614639731882E-09,
];
const P: [f64; 7] = [
    0.6116095104481415817861E-08,
    0.6871674113067198736152E-08,
    0.6820161668496170657918E-09,
    0.4686843322948848031080E-10,
    0.1572833027710446286995E-11,
    -0.1249441572276366213222E-12,
    0.4343529937408594255178E-14,
];
const Q: [f64; 4] = [
    0.3056961078365221025009E+00,
    0.5464213086042296536016E-01,
    0.4956830093825887312020E-02,
    0.2692369466186361192876E-03,
];
const C_NEG: f64 = -0.422784335098467139393487909917598E+00;
/// `INV_GAMMA1P_M1_C0` .. `C13`.
const C: [f64; 14] = [
    0.577215664901532860606512090082402E+00,
    -0.655878071520253881077019515145390E+00,
    -0.420026350340952355290039348754298E-01,
    0.166538611382291489501700795102105E+00,
    -0.421977345555443367482083012891874E-01,
    -0.962197152787697356211492167234820E-02,
    0.721894324666309954239501034044657E-02,
    -0.116516759185906511211397108401839E-02,
    -0.215241674114950972815729963053648E-03,
    0.128050282388116186153198626328164E-03,
    -0.201348547807882386556893914210218E-04,
    -0.125049348214267065734535947383309E-05,
    0.113302723198169588237412962033074E-05,
    -0.205633841697760710345015413002057E-06,
];

/// `Gamma.lanczos(x)`.
pub fn lanczos(x: f64) -> f64 {
    let mut sum = 0.0;
    for i in (1..LANCZOS.len()).rev() {
        sum += LANCZOS[i] / (x + i as f64);
    }
    sum + LANCZOS[0]
}

/// `Gamma.invGamma1pm1(x)`, for `-0.5 <= x <= 1.5` (Java throws outside; callers stay inside).
pub fn inv_gamma1pm1(x: f64) -> f64 {
    debug_assert!((-0.5..=1.5).contains(&x), "invGamma1pm1({x})");
    let t = if x <= 0.5 { x } else { (x - 0.5) - 0.5 };
    if t < 0.0 {
        let a = A0 + t * A1;
        let mut b = B[7];
        for k in (0..7).rev() {
            b = B[k] + t * b;
        }
        b = 1.0 + t * b;
        let mut c = C[13] + t * (a / b);
        for k in (1..13).rev() {
            c = C[k] + t * c;
        }
        c = C_NEG + t * c;
        if x > 0.5 {
            t * c / x
        } else {
            x * ((c + 0.5) + 0.5)
        }
    } else {
        let mut p = P[6];
        for k in (0..6).rev() {
            p = P[k] + t * p;
        }
        let mut q = Q[3];
        for k in (0..3).rev() {
            q = Q[k] + t * q;
        }
        q = 1.0 + t * q;
        let mut c = C[13] + (p / q) * t;
        for k in (0..13).rev() {
            c = C[k] + t * c;
        }
        if x > 0.5 {
            (t / x) * ((c - 0.5) - 0.5)
        } else {
            x * c
        }
    }
}

/// `Gamma.logGamma1p(x)`.
pub fn log_gamma1p(x: f64) -> f64 {
    -fastmath_log1p(inv_gamma1pm1(x))
}

/// `Gamma.logGamma(x)`.
pub fn log_gamma(x: f64) -> f64 {
    if x.is_nan() || x <= 0.0 {
        f64::NAN
    } else if x < 0.5 {
        log_gamma1p(x) - fastmath_log(x)
    } else if x <= 2.5 {
        log_gamma1p((x - 0.5) - 0.5)
    } else if x <= 8.0 {
        let n = fastmath_floor(x - 1.5) as i32;
        let mut prod = 1.0;
        for i in 1..=n {
            prod *= x - f64::from(i);
        }
        log_gamma1p(x - f64::from(n + 1)) + fastmath_log(prod)
    } else {
        let half_log_2_pi = 0.5 * fastmath_log(2.0 * FASTMATH_PI);
        let sum = lanczos(x);
        let tmp = x + LANCZOS_G + 0.5;
        ((x + 0.5) * fastmath_log(tmp)) - tmp + half_log_2_pi + fastmath_log(sum / x)
    }
}

/// `Gamma.digamma(x)`.
pub fn digamma(x: f64) -> f64 {
    if x > 0.0 && x <= S_LIMIT {
        return -EULER_GAMMA - 1.0 / x;
    }
    if x >= C_LIMIT {
        let inv = 1.0 / (x * x);
        return fastmath_log(x)
            - 0.5 / x
            - inv * ((1.0 / 12.0) + inv * (1.0 / 120.0 - inv / 252.0));
    }
    digamma(x + 1.0) - 1.0 / x
}

/// `Gamma.trigamma(x)`.
pub fn trigamma(x: f64) -> f64 {
    if x > 0.0 && x <= S_LIMIT {
        return 1.0 / (x * x);
    }
    if x >= C_LIMIT {
        let inv = 1.0 / (x * x);
        return 1.0 / x + inv / 2.0 + inv / x * (1.0 / 6.0 - inv * (1.0 / 30.0 + inv / 42.0));
    }
    trigamma(x + 1.0) + 1.0 / (x * x)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn close_to_libm() {
        for &x in &[
            1e-300, 1e-10, 0.3, 0.995, 1.0, 1.007, 2.0, 10.0, 1e10, 1e300,
        ] {
            let (a, b) = (fastmath_log(x), x.ln());
            assert!(
                (a - b).abs() <= 2.0 * f64::EPSILON * b.abs().max(1e-300),
                "log {x}"
            );
        }
        for &x in &[-740.0, -20.0, -1e-3, 0.0, 0.5, 1.0, 30.0, 700.0] {
            let (a, b) = (fastmath_exp(x), x.exp());
            assert!((a - b).abs() <= 2.0 * f64::EPSILON * b, "exp {x}");
        }
        assert_eq!(fastmath_log(1.0), 0.0);
        assert_eq!(fastmath_exp(0.0), 1.0);
        assert!((log_gamma(5.0) - 24f64.ln()).abs() < 1e-14);
        assert!((log_gamma(0.5) - std::f64::consts::PI.sqrt().ln()).abs() < 1e-14);
        // Commons Math 3.5 adds the 1/(120 x^4) term with the wrong sign (error ~3e-9 at the
        // x = 49 switch); GATK sees that value, so the port keeps it.
        assert!((digamma(1.0) + EULER_GAMMA).abs() < 5e-9);
        assert!((trigamma(1.0) - std::f64::consts::PI.powi(2) / 6.0).abs() < 1e-12);
    }

    /// Lines `<op> <x> <result>` (raw bits, hex) from Commons Math 3.5 on the JVM; ops `fmlog`,
    /// `fmlog1p`, `fmexp`, `lgamma`, `digamma`, `trigamma`. See `scripts/parity/java/JavaMathFixture.java`.
    #[test]
    #[ignore]
    fn matches_commons_math_fixture() {
        let path = std::env::var("GATK_RS_JAVA_MATH_FIXTURE").expect("fixture path");
        let text = std::fs::read_to_string(path).expect("fixture");
        let fns: [(&str, fn(f64) -> f64); 6] = [
            ("fmlog", fastmath_log),
            ("fmlog1p", fastmath_log1p),
            ("fmexp", fastmath_exp),
            ("lgamma", log_gamma),
            ("digamma", digamma),
            ("trigamma", trigamma),
        ];
        let mut bad = 0usize;
        for (op, func) in fns {
            let mut n = 0usize;
            let mut b = 0usize;
            for line in text.lines() {
                let mut it = line.split(' ');
                if it.next() != Some(op) {
                    continue;
                }
                let x = f64::from_bits(u64::from_str_radix(it.next().unwrap(), 16).unwrap());
                let want = u64::from_str_radix(it.next().unwrap(), 16).unwrap();
                let got = func(x).to_bits();
                n += 1;
                // NaN payloads are not compared.
                if got != want && !(f64::from_bits(got).is_nan() && f64::from_bits(want).is_nan()) {
                    if b < 5 {
                        eprintln!("{op} x={x:e} got={got:x} want={want:x}");
                    }
                    b += 1;
                }
            }
            eprintln!("{op}: {b}/{n} differ");
            assert!(n > 0, "no {op} lines");
            bad += b;
        }
        assert_eq!(bad, 0);
    }
}
