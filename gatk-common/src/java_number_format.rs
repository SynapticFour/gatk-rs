//! Java number formatting as GATK writes it into VCFs.
//!
//! `String.format("%.Nf")` / `"%.Ne"` in Java round the *shortest* decimal representation of the
//! double (the digits of `Double.toString`) half-up, so `String.format("%.2f", 1.005)` is `1.01`
//! (Rust's `format!` rounds the exact binary value and gives `1.00`).

/// Shortest round-trip digits and decimal exponent: value = 0.d1d2d3... × 10^exp.
fn shortest_digits(d: f64) -> (Vec<u8>, i32) {
    let s = format!("{:e}", d.abs()); // e.g. "1.005e0"
    let (mant, exp) = s.split_once('e').unwrap_or((&s, "0"));
    let exp: i32 = exp.parse().unwrap_or(0);
    let digits: Vec<u8> = mant
        .bytes()
        .filter(|b| b.is_ascii_digit())
        .map(|b| b - b'0')
        .collect();
    (digits, exp + 1)
}

/// Round digit vector (value 0.d... × 10^exp) half-up to keep `keep` digits; returns new
/// digits (length `keep`, possibly grown by carry) and exponent.
fn round_half_up(mut digits: Vec<u8>, mut exp: i32, keep: i64) -> (Vec<u8>, i32) {
    if keep < 0 {
        return (vec![0], exp);
    }
    let keep = keep as usize;
    if digits.len() <= keep {
        digits.resize(keep, 0);
        return (digits, exp);
    }
    let round_up = digits[keep] >= 5;
    digits.truncate(keep);
    if round_up {
        let mut i = keep;
        loop {
            if i == 0 {
                digits.insert(0, 1);
                exp += 1;
                digits.truncate(keep.max(1));
                if keep == 0 {
                    digits = vec![1];
                }
                break;
            }
            i -= 1;
            if digits[i] == 9 {
                digits[i] = 0;
            } else {
                digits[i] += 1;
                break;
            }
        }
    }
    (digits, exp)
}

/// Java `String.format("%.{decimals}f", d)`.
pub fn java_fixed(d: f64, decimals: usize) -> String {
    if !d.is_finite() {
        return if d.is_nan() {
            "NaN".into()
        } else if d > 0.0 {
            "Infinity".into()
        } else {
            "-Infinity".into()
        };
    }
    let neg = d.is_sign_negative() && d != 0.0;
    if d == 0.0 {
        // Java keeps the sign of negative zero: String.format("%.2f", -0.0) is "-0.00".
        let sign = if d.is_sign_negative() { "-" } else { "" };
        return if decimals == 0 {
            format!("{sign}0")
        } else {
            format!("{sign}0.{}", "0".repeat(decimals))
        };
    }
    let (digits, exp) = shortest_digits(d);
    // number of digits to keep = digits before the point (exp) + decimals
    let keep = exp as i64 + decimals as i64;
    let (digits, exp) = if keep < 0 {
        (Vec::new(), exp)
    } else if keep == 0 {
        // only rounding decides between 0 and 1 unit of the last decimal
        if digits[0] >= 5 {
            (vec![1], exp + 1)
        } else {
            (Vec::new(), exp)
        }
    } else {
        round_half_up(digits, exp, keep)
    };
    let mut int_part = String::new();
    let mut frac_part = String::new();
    // value = 0.digits × 10^exp
    let total_int = exp.max(0) as usize;
    for i in 0..total_int {
        int_part.push((b'0' + digits.get(i).copied().unwrap_or(0)) as char);
    }
    if int_part.is_empty() {
        int_part.push('0');
    }
    for k in 0..decimals {
        // digit index for 10^-(k+1): position exp + k
        let idx = exp as i64 + k as i64;
        let dg = if idx >= 0 {
            digits.get(idx as usize).copied().unwrap_or(0)
        } else {
            0
        };
        frac_part.push((b'0' + dg) as char);
    }
    let body = if decimals == 0 {
        int_part
    } else {
        format!("{int_part}.{frac_part}")
    };
    let all_zero = body.bytes().all(|b| b == b'0' || b == b'.');
    if neg && !all_zero {
        format!("-{body}")
    } else if neg {
        format!("-{body}")
    } else {
        body
    }
}

/// Java `String.format("%.{decimals}e", d)` (exponent with at least two digits).
pub fn java_sci(d: f64, decimals: usize) -> String {
    if d == 0.0 || !d.is_finite() {
        return format!("{:.*}e+00", decimals, d);
    }
    let neg = d < 0.0;
    let (digits, exp) = shortest_digits(d);
    let (digits, exp) = round_half_up(digits, exp, decimals as i64 + 1);
    let e = exp - 1;
    let mut s = String::new();
    if neg {
        s.push('-');
    }
    s.push((b'0' + digits[0]) as char);
    if decimals > 0 {
        s.push('.');
        for i in 1..=decimals {
            s.push((b'0' + digits.get(i).copied().unwrap_or(0)) as char);
        }
    }
    s.push('e');
    s.push(if e < 0 { '-' } else { '+' });
    s.push_str(&format!("{:02}", e.abs()));
    s
}

/// htsjdk `VCFEncoder.formatVCFDouble`.
pub fn format_vcf_double(d: f64) -> String {
    // Every comparison is false for NaN, so Java takes `%.2f`, which prints "NaN".
    if d.is_nan() {
        return "NaN".into();
    }
    if d < 1.0 {
        if d < 0.01 {
            if d.abs() >= 1e-20 {
                java_sci(d, 3)
            } else {
                "0.00".into()
            }
        } else {
            java_fixed(d, 3)
        }
    } else {
        java_fixed(d, 2)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn negative_zero_keeps_its_sign_like_java() {
        assert_eq!(java_fixed(-0.0, 2), "-0.00");
        assert_eq!(java_fixed(0.0, 2), "0.00");
        assert_eq!(java_fixed(-0.0, 0), "-0");
    }

    #[test]
    fn fixed_rounds_shortest_digits_half_up() {
        assert_eq!(java_fixed(1.005, 2), "1.01");
        assert_eq!(java_fixed(0.125, 2), "0.13");
        assert_eq!(java_fixed(11.402827631634569, 2), "11.40");
        assert_eq!(java_fixed(0.6931471805599454, 3), "0.693");
        assert_eq!(java_fixed(-1.2670757512664443, 3), "-1.267");
        assert_eq!(java_fixed(9.9996, 3), "10.000");
        assert_eq!(java_fixed(0.0004, 3), "0.000");
        assert_eq!(java_fixed(0.0005, 3), "0.001");
        assert_eq!(java_fixed(60.0, 2), "60.00");
        assert_eq!(java_fixed(3.0103, 4), "3.0103");
    }

    #[test]
    fn vcf_double_matches_htsjdk() {
        assert_eq!(format_vcf_double(0.5), "0.500");
        assert_eq!(format_vcf_double(1.0), "1.00");
        assert_eq!(format_vcf_double(0.001234), "1.234e-03");
        assert_eq!(format_vcf_double(0.0), "0.00");
    }
}
