//! HotSpot's `Math.exp` intrinsic on x86-64 (`MacroAssembler::fast_exp`, Intel LIBM code in
//! `src/hotspot/cpu/x86/macroAssembler_x86_exp.cpp`, JDK 17, the `_LP64` variant), instruction by
//! instruction, like [`crate::hotspot_log10`]. The stub has no hardware approximations, so the
//! port is exact on any target.
//!
//! Registers are `[u64; 2]` lanes; `pd`/`sd` helpers below do what the SSE2 instruction of the
//! same name does (scalar forms keep the upper lane).

type R = [u64; 2];

fn f(v: u64) -> f64 {
    f64::from_bits(v)
}
fn b(v: f64) -> u64 {
    v.to_bits()
}
fn mem(t: &[u32], dword: usize) -> R {
    [
        u64::from(t[dword]) | (u64::from(t[dword + 1]) << 32),
        u64::from(t[dword + 2]) | (u64::from(t[dword + 3]) << 32),
    ]
}
fn splat(v: u64) -> R {
    [v, v]
}
fn mulpd(a: R, o: R) -> R {
    [b(f(a[0]) * f(o[0])), b(f(a[1]) * f(o[1]))]
}
fn addpd(a: R, o: R) -> R {
    [b(f(a[0]) + f(o[0])), b(f(a[1]) + f(o[1]))]
}
fn subpd(a: R, o: R) -> R {
    [b(f(a[0]) - f(o[0])), b(f(a[1]) - f(o[1]))]
}
fn mulsd(a: R, o: R) -> R {
    [b(f(a[0]) * f(o[0])), a[1]]
}
fn addsd(a: R, o: R) -> R {
    [b(f(a[0]) + f(o[0])), a[1]]
}
fn subsd(a: R, o: R) -> R {
    [b(f(a[0]) - f(o[0])), a[1]]
}
fn unpckhpd(a: R) -> R {
    [a[1], a[1]]
}
fn paddq(a: R, o: R) -> R {
    [a[0].wrapping_add(o[0]), a[1].wrapping_add(o[1])]
}
fn dwords(a: R) -> [u32; 4] {
    [
        a[0] as u32,
        (a[0] >> 32) as u32,
        a[1] as u32,
        (a[1] >> 32) as u32,
    ]
}
fn from_dwords(d: [u32; 4]) -> R {
    [
        u64::from(d[0]) | (u64::from(d[1]) << 32),
        u64::from(d[2]) | (u64::from(d[3]) << 32),
    ]
}
fn paddd(a: R, o: R) -> R {
    let (x, y) = (dwords(a), dwords(o));
    from_dwords([0, 1, 2, 3].map(|i| x[i].wrapping_add(y[i])))
}
fn psubd(a: R, o: R) -> R {
    let (x, y) = (dwords(a), dwords(o));
    from_dwords([0, 1, 2, 3].map(|i| x[i].wrapping_sub(y[i])))
}
/// `psllq x, count` with the count from a register: counts above 63 clear the lanes.
fn psllq(a: R, n: u64) -> R {
    if n > 63 {
        [0, 0]
    } else {
        [a[0] << n, a[1] << n]
    }
}
fn psrlq(a: R, n: u64) -> R {
    if n > 63 {
        [0, 0]
    } else {
        [a[0] >> n, a[1] >> n]
    }
}
fn psrad31(a: R) -> R {
    from_dwords(dwords(a).map(|d| ((d as i32) >> 31) as u32))
}
fn pshufd(a: R, imm: u32) -> R {
    let d = dwords(a);
    from_dwords([0, 1, 2, 3].map(|i| d[((imm >> (2 * i)) & 3) as usize]))
}
fn xor(a: R, o: R) -> R {
    [a[0] ^ o[0], a[1] ^ o[1]]
}
fn and(a: R, o: R) -> R {
    [a[0] & o[0], a[1] & o[1]]
}
fn or(a: R, o: R) -> R {
    [a[0] | o[0], a[1] | o[1]]
}
fn pextrw3(a: R) -> u32 {
    ((a[0] >> 48) & 0xffff) as u32
}

const SHIFTER: u64 = 0x4338_0000_0000_0000;
const MMASK: u64 = 0xffff_ffc0;
const BIAS: u64 = 0xffc0;
const EBIAS: u64 = 0x3ff0_0000_0000_0000;

/// `Math.exp(x)` as HotSpot computes it on x86-64.
pub fn hotspot_exp(x: f64) -> f64 {
    let bits = x.to_bits();
    let mut x0: R = splat(bits); // unpcklpd(xmm0, xmm0)
    let mut x1 = mem(&CV, 0);
    let mut x6 = splat(SHIFTER);
    let mut x2 = mem(&CV, 4);
    let mut x3 = mem(&CV, 8);
    let mut eax = pextrw3(x0) & 32767;
    let mut edx = 16527u32.wrapping_sub(eax);
    eax = eax.wrapping_sub(15504);
    edx |= eax;
    if edx >= 0x8000_0000 {
        return special(x, bits);
    }
    x1 = mulpd(x1, x0);
    x1 = addpd(x1, x6);
    let mut x7 = x1;
    x1 = subpd(x1, x6);
    x2 = mulpd(x2, x1);
    let mut x4 = mem(&CV, 16);
    x3 = mulpd(x3, x1);
    let mut x5 = mem(&CV, 20);
    x0 = subpd(x0, x2);
    eax = x7[0] as u32;
    let mut ecx = (eax & 63) << 4;
    eax = ((eax as i32) >> 6) as u32;
    edx = eax;
    x7 = and(x7, splat(MMASK));
    x7 = paddq(x7, splat(BIAS));
    x7 = psllq(x7, 46);
    x0 = subpd(x0, x3);
    x2 = mem(&TBL_ADDR, (ecx / 4) as usize);
    x4 = mulpd(x4, x0);
    x6 = x0;
    x1 = x0;
    x6 = mulpd(x6, x6);
    x0 = mulpd(x0, x6);
    x5 = addpd(x5, x4);
    x0 = mulsd(x0, x6);
    x6 = mulpd(x6, mem(&CV, 12));
    x1 = addsd(x1, x2);
    x2 = unpckhpd(x2);
    x0 = mulpd(x0, x5);
    x1 = addsd(x1, x0);
    x2 = or(x2, x7);
    x0 = unpckhpd(x0);
    x0 = addsd(x0, x1);
    x0 = addsd(x0, x6);
    edx = edx.wrapping_add(894);
    if edx <= 1916 {
        x0 = mulsd(x0, x2);
        x0 = addsd(x0, x2);
        return f(x0[0]);
    }
    // L_2TAG_PACKET_1_0_2: results near the underflow or overflow threshold.
    x3 = [0, 0];
    x4 = splat(u64::MAX);
    edx = (-1022i32).wrapping_sub(eax as i32) as u32;
    x4 = psllq(x4, u64::from(edx));
    ecx = eax;
    eax = ((eax as i32) >> 1) as u32;
    x3[0] = (x3[0] & !(0xffffu64 << 48)) | (u64::from(eax & 0xffff) << 48);
    x6 = splat(EBIAS);
    x3 = psllq(x3, 4);
    x2 = psubd(x2, x3);
    x0 = mulsd(x0, x2);
    if (edx as i32) > 52 {
        // L_2TAG_PACKET_2_0_2
        x3 = paddd(x3, x6);
        x0 = addpd(x0, x2);
        x0 = mulsd(x0, x3);
        return f(x0[0]);
    }
    x4 = and(x4, x2);
    x3 = paddd(x3, x6);
    x2 = subsd(x2, x4);
    x0 = addsd(x0, x2);
    if (ecx as i32) >= 1023 {
        // L_2TAG_PACKET_3_0_2 (the overflow check only sets the error code).
        x0 = addsd(x0, x4);
        x0 = mulsd(x0, x3);
        return f(x0[0]);
    }
    ecx = pextrw3(x0) & 32768;
    edx |= ecx;
    if edx == 0 {
        // L_2TAG_PACKET_4_0_2
        x0 = addsd(x0, x4);
        x0 = mulsd(x0, x3);
        return f(x0[0]);
    }
    x6 = x0;
    x0 = addsd(x0, x4);
    x0 = mulsd(x0, x3);
    if pextrw3(x0) & 32752 != 0 {
        return f(x0[0]);
    }
    // L_2TAG_PACKET_5_0_2: subnormal result, rounded once from the two parts.
    x6 = mulsd(x6, x3);
    x4 = mulsd(x4, x3);
    x0 = x6;
    x6 = xor(x6, x4);
    x6 = psrad31(x6);
    x6 = pshufd(x6, 85);
    x0 = psllq(x0, 1);
    x0 = psrlq(x0, 1);
    x0 = xor(x0, x6);
    x6 = psrlq(x6, 63);
    x0 = paddq(x0, x6);
    x0 = paddq(x0, x4);
    f(x0[0])
}

/// `L_2TAG_PACKET_0_0_2` onward: |x| < 2^-54 or |x| >= 1024, inf and NaN.
fn special(x: f64, bits: u64) -> f64 {
    let hi = (bits >> 32) as u32;
    let lo = bits as u32;
    let abs_hi = hi & 0x7fff_ffff;
    if abs_hi < 1_083_179_008 {
        return x + 1.0;
    }
    // L_2TAG_PACKET_8_0_2
    if abs_hi < 0x7ff0_0000 {
        if hi >= 0x8000_0000 {
            let m = f64::from_bits(0x0010_0000_0000_0000); // XMIN
            return m * m;
        }
        let m = f64::from_bits(0x7fef_ffff_ffff_ffff); // XMAX
        return m * m;
    }
    // L_2TAG_PACKET_9_0_2
    if abs_hi > 0x7ff0_0000 || lo != 0 {
        return x + x;
    }
    if hi != 0x7ff0_0000 {
        return 0.0;
    }
    f64::INFINITY
}

const CV: [u32; 24] = [
    0x652b82fe, 0x40571547, 0x652b82fe, 0x40571547, 0xfefa0000, 0x3f862e42, 0xfefa0000, 0x3f862e42,
    0xbc9e3b3a, 0x3d1cf79a, 0xbc9e3b3a, 0x3d1cf79a, 0xfffffffe, 0x3fdfffff, 0xfffffffe, 0x3fdfffff,
    0xe3289860, 0x3f56c15c, 0x555b9e25, 0x3fa55555, 0xc090cf0f, 0x3f811115, 0x55548ba1, 0x3fc55555,
];

const TBL_ADDR: [u32; 256] = [
    0x00000000, 0x00000000, 0x00000000, 0x00000000, 0x0e03754d, 0x3cad7bbf, 0x3e778060, 0x00002c9a,
    0x3567f613, 0x3c8cd252, 0xd3158574, 0x000059b0, 0x61e6c861, 0x3c60f74e, 0x18759bc8, 0x00008745,
    0x5d837b6c, 0x3c979aa6, 0x6cf9890f, 0x0000b558, 0x702f9cd1, 0x3c3ebe3d, 0x32d3d1a2, 0x0000e3ec,
    0x1e63bcd8, 0x3ca3516e, 0xd0125b50, 0x00011301, 0x26f0387b, 0x3ca4c554, 0xaea92ddf, 0x0001429a,
    0x62523fb6, 0x3ca95153, 0x3c7d517a, 0x000172b8, 0x3f1353bf, 0x3c8b898c, 0xeb6fcb75, 0x0001a35b,
    0x3e3a2f5f, 0x3c9aecf7, 0x3168b9aa, 0x0001d487, 0x44a6c38d, 0x3c8a6f41, 0x88628cd6, 0x0002063b,
    0xe3a8a894, 0x3c968efd, 0x6e756238, 0x0002387a, 0x981fe7f2, 0x3c80472b, 0x65e27cdd, 0x00026b45,
    0x6d09ab31, 0x3c82f7e1, 0xf51fdee1, 0x00029e9d, 0x720c0ab3, 0x3c8b3782, 0xa6e4030b, 0x0002d285,
    0x4db0abb6, 0x3c834d75, 0x0a31b715, 0x000306fe, 0x5dd3f84a, 0x3c8fdd39, 0xb26416ff, 0x00033c08,
    0xcc187d29, 0x3ca12f8c, 0x373aa9ca, 0x000371a7, 0x738b5e8b, 0x3ca7d229, 0x34e59ff6, 0x0003a7db,
    0xa72a4c6d, 0x3c859f48, 0x4c123422, 0x0003dea6, 0x259d9205, 0x3ca8b846, 0x21f72e29, 0x0004160a,
    0x60c2ac12, 0x3c4363ed, 0x6061892d, 0x00044e08, 0xdaa10379, 0x3c6ecce1, 0xb5c13cd0, 0x000486a2,
    0xbb7aafb0, 0x3c7690ce, 0xd5362a27, 0x0004bfda, 0x9b282a09, 0x3ca083cc, 0x769d2ca6, 0x0004f9b2,
    0xc1aae707, 0x3ca509b0, 0x569d4f81, 0x0005342b, 0x18fdd78e, 0x3c933505, 0x36b527da, 0x00056f47,
    0xe21c5409, 0x3c9063e1, 0xdd485429, 0x0005ab07, 0x2b64c035, 0x3c9432e6, 0x15ad2148, 0x0005e76f,
    0x99f08c0a, 0x3ca01284, 0xb03a5584, 0x0006247e, 0x0073dc06, 0x3c99f087, 0x82552224, 0x00066238,
    0x0da05571, 0x3c998d4d, 0x667f3bcc, 0x0006a09e, 0x86ce4786, 0x3ca52bb9, 0x3c651a2e, 0x0006dfb2,
    0x206f0dab, 0x3ca32092, 0xe8ec5f73, 0x00071f75, 0x8e17a7a6, 0x3ca06122, 0x564267c8, 0x00075feb,
    0x461e9f86, 0x3ca244ac, 0x73eb0186, 0x0007a114, 0xabd66c55, 0x3c65ebe1, 0x36cf4e62, 0x0007e2f3,
    0xbbff67d0, 0x3c96fe9f, 0x994cce12, 0x00082589, 0x14c801df, 0x3c951f14, 0x9b4492ec, 0x000868d9,
    0xc1f0eab4, 0x3c8db72f, 0x422aa0db, 0x0008ace5, 0x59f35f44, 0x3c7bf683, 0x99157736, 0x0008f1ae,
    0x9c06283c, 0x3ca360ba, 0xb0cdc5e4, 0x00093737, 0x20f962aa, 0x3c95e8d1, 0x9fde4e4f, 0x00097d82,
    0x2b91ce27, 0x3c71affc, 0x82a3f090, 0x0009c491, 0x589a2ebd, 0x3c9b6d34, 0x7b5de564, 0x000a0c66,
    0x9ab89880, 0x3c95277c, 0xb23e255c, 0x000a5503, 0x6e735ab3, 0x3c846984, 0x5579fdbf, 0x000a9e6b,
    0x92cb3387, 0x3c8c1a77, 0x995ad3ad, 0x000ae89f, 0xdc2d1d96, 0x3ca22466, 0xb84f15fa, 0x000b33a2,
    0xb19505ae, 0x3ca1112e, 0xf2fb5e46, 0x000b7f76, 0x0a5fddcd, 0x3c74ffd7, 0x904bc1d2, 0x000bcc1e,
    0x30af0cb3, 0x3c736eae, 0xdd85529c, 0x000c199b, 0xd10959ac, 0x3c84e08f, 0x2e57d14b, 0x000c67f1,
    0x6c921968, 0x3c676b2c, 0xdcef9069, 0x000cb720, 0x36df99b3, 0x3c937009, 0x4a07897b, 0x000d072d,
    0xa63d07a7, 0x3c74a385, 0xdcfba487, 0x000d5818, 0xd5c192ac, 0x3c8e5a50, 0x03db3285, 0x000da9e6,
    0x1c4a9792, 0x3c98bb73, 0x337b9b5e, 0x000dfc97, 0x603a88d3, 0x3c74b604, 0xe78b3ff6, 0x000e502e,
    0x92094926, 0x3c916f27, 0xa2a490d9, 0x000ea4af, 0x41aa2008, 0x3c8ec3bc, 0xee615a27, 0x000efa1b,
    0x31d185ee, 0x3c8a64a9, 0x5b6e4540, 0x000f5076, 0x4d91cd9d, 0x3c77893b, 0x819e90d8, 0x000fa7c1,
];

#[cfg(test)]
mod tests {
    use super::hotspot_exp;

    #[test]
    fn special_values() {
        assert_eq!(hotspot_exp(0.0), 1.0);
        assert_eq!(hotspot_exp(-0.0), 1.0);
        assert_eq!(hotspot_exp(f64::INFINITY), f64::INFINITY);
        assert_eq!(hotspot_exp(f64::NEG_INFINITY).to_bits(), 0);
        assert!(hotspot_exp(f64::NAN).is_nan());
        assert_eq!(hotspot_exp(1000.0), f64::INFINITY);
        assert_eq!(hotspot_exp(-1000.0), 0.0);
        assert_eq!(hotspot_exp(1.0e-300), 1.0);
    }

    /// The stub is within one ulp of the true value; compare with libm across the whole range,
    /// the near-overflow and subnormal-result paths included.
    #[test]
    fn within_one_ulp_of_libm() {
        let mut x = -745.5f64;
        while x < 710.0 {
            let (a, e) = (hotspot_exp(x), x.exp());
            let d = (a.to_bits() as i64 - e.to_bits() as i64).abs();
            assert!(d <= 1, "x={x:e} hotspot={a:e} libm={e:e}");
            x += 0.01234567;
        }
    }

    /// Lines `exp <x> <Math.exp(x)>` (raw bits, hex) from HotSpot; see
    /// [`crate::hotspot_log::tests::matches_hotspot_fixture`].
    #[test]
    #[ignore]
    fn matches_hotspot_fixture() {
        let path = std::env::var("GATK_RS_JAVA_MATH_FIXTURE").expect("fixture path");
        let text = std::fs::read_to_string(path).expect("fixture");
        let (mut n, mut bad) = (0usize, 0usize);
        for line in text.lines().filter(|l| l.starts_with("exp ")) {
            let v: Vec<u64> = line[4..]
                .split(' ')
                .map(|h| u64::from_str_radix(h, 16).expect("hex"))
                .collect();
            let got = hotspot_exp(f64::from_bits(v[0])).to_bits();
            n += 1;
            if got != v[1] {
                if bad < 10 {
                    eprintln!("x={:e} got={got:x} want={:x}", f64::from_bits(v[0]), v[1]);
                }
                bad += 1;
            }
        }
        assert!(n > 0, "no exp lines in the fixture");
        assert_eq!(bad, 0, "{bad}/{n} differ");
    }
}
