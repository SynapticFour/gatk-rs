//! HotSpot's `Math.log` intrinsic on x86-64 (`MacroAssembler::fast_log`, Intel LIBM code in
//! `src/hotspot/cpu/x86/macroAssembler_x86_log.cpp`, JDK 17, the `_LP64` variant), instruction by
//! instruction, like [`crate::hotspot_log10`].
//!
//! GATK runs on HotSpot, where `Math.log` is this stub, not fdlibm (`StrictMath.log`); the two
//! can differ in the last bit. Mutect2 computes in natural-log space (activity log odds, Dirichlet
//! posteriors, TLOD), so a bit-exact port is needed there. The stub starts from `rcpps`, a
//! hardware approximation; Java and gatk-rs run on the same machine, so the real instruction is
//! used (see [`crate::hotspot_log10::rcpps`]).

use crate::hotspot_log10::X;

/// `Math.log(x)` as HotSpot computes it on x86-64.
pub fn hotspot_log(x: f64) -> f64 {
    let bits = x.to_bits();
    let hw = (bits >> 48) as u32;
    // `subl(eax, 16); cmpl(eax, 32736); jcc(aboveEqual, L_2TAG_PACKET_0_0_2)`: the special path
    // for exponents outside [1, 2046] (zero, subnormals, inf, NaN) and negative numbers.
    if hw.wrapping_sub(16) >= 32736 {
        return special(x, bits, hw);
    }
    core(bits, hw.wrapping_sub(16), 16352)
}

/// `0 * inf` (`L_2TAG_PACKET_6_0_2`) on x86: the default quiet NaN has the sign bit set.
fn x86_default_nan() -> f64 {
    f64::from_bits(0xfff8_0000_0000_0000)
}

/// `L_2TAG_PACKET_0_0_2` onward for the inputs the main path does not take.
fn special(x: f64, bits: u64, hw: u32) -> f64 {
    // `addl(eax, 16); cmpl(eax, 32768); jcc(aboveEqual, L_2TAG_PACKET_2_0_2)`: sign bit set.
    if hw >= 32768 {
        // L_2TAG_PACKET_2_0_2: -0 gives -inf; a negative NaN returns x + x (L_2TAG_PACKET_4);
        // every other negative number (and -inf) gives NaN.
        let hi = (bits >> 32) as u32;
        let lo = bits as u32;
        let ecx = hi.wrapping_add(hi);
        if ecx >= 0xffe0_0000 {
            // L_2TAG_PACKET_5_0_2: `jcc(above)` after `cmpl(ecx, -2097152)`, then `cmpl(edx, 0)`.
            if ecx > 0xffe0_0000 || lo > 0 {
                return x + x;
            }
            return x86_default_nan(); // -inf
        }
        if (lo | ecx) == 0 {
            return f64::NEG_INFINITY; // -0
        }
        return x86_default_nan();
    }
    if hw >= 16 {
        // Exponent field all ones (hw in [32752, 32768)): +inf, or NaN: `addsd(xmm0, xmm0)`.
        return x + x;
    }
    // L_2TAG_PACKET_3_0_2: zero or subnormal.
    if x == 0.0 {
        return f64::NEG_INFINITY;
    }
    // Scale by 2^128 (`pinsrw(xmm1, 18416, 3)`), then the main path with ecx = 18416 and no
    // `subl(eax, 16)`.
    let scaled = x * f64::from_bits(18416u64 << 48);
    let sb = scaled.to_bits();
    core(sb, (sb >> 48) as u32, 18416)
}

/// The main path from `por(xmm0, xmm2)` to `B1_5`, with `eax` and `ecx` as the stub has them
/// when it jumps to `L_2TAG_PACKET_1_0_2`.
fn core(bits: u64, mut eax: u32, ecx: u32) -> f64 {
    let mut xmm0 = X([bits, 0]);
    let mut xmm2 = X([0x3ff0_0000_0000_0000, 0]);
    let mut xmm3 = X([0x77f0_0000_0000_0000, 0]);
    let mut xmm4 = X::movd(32768);
    let mut xmm5 = X([0xffff_e000_0000_0000, 0]);
    let mut xmm1 = xmm0;
    xmm0 = xmm0.or(xmm2);
    xmm0 = xmm0.psrlq(27);
    xmm0 = xmm0.psrld(2);
    xmm0 = xmm0.rcpps();
    xmm1 = xmm1.psllq(12);
    let mut xmm6 = xmm5.pshufd(228);
    xmm1 = xmm1.psrlq(12);
    // L_2TAG_PACKET_1_0_2
    xmm0 = xmm0.paddd(xmm4);
    xmm1 = xmm1.or(xmm3);
    let mut edx = xmm0.dwords()[0];
    xmm0 = xmm0.psllq(29);
    xmm5 = xmm5.and(xmm1);
    xmm0 = xmm0.and(xmm6);
    xmm1 = xmm1.subsd(xmm5);
    xmm5 = xmm5.mulpd(xmm0);
    eax &= 32752;
    eax = eax.wrapping_sub(ecx);
    let mut xmm7 = X::zero().cvtsi2sd(eax);
    xmm1 = xmm1.mulsd(xmm0);
    xmm6 = X([X::mem64(&LOG2_LOG, 0).to_bits(), 0]);
    xmm3 = X::mem(&COEFF_LOG, 0);
    xmm5 = xmm5.subsd(xmm2);
    edx &= 16_711_680;
    edx >>= 12;
    xmm0 = X::mem(&L_TBL_LOG, (edx / 4) as usize);
    xmm4 = X::mem(&COEFF_LOG, 4);
    xmm1 = xmm1.addsd(xmm5);
    xmm2 = X::mem(&COEFF_LOG, 8);
    xmm6 = xmm6.mulsd(xmm7);
    // `movddup(xmm5, xmm1)` (SSE3; the non-SSE3 branch `movlhps` gives the same value).
    xmm5 = xmm1.pshufd(68);
    xmm7 = xmm7.mulsd_m(X::mem64(&LOG2_LOG, 2));
    xmm3 = xmm3.mulsd(xmm1);
    xmm0 = xmm0.addsd(xmm6);
    xmm4 = xmm4.mulpd(xmm5);
    xmm5 = xmm5.mulpd(xmm5);
    xmm6 = xmm0.pshufd(68);
    xmm0 = xmm0.addsd(xmm1);
    xmm4 = xmm4.addpd(xmm2);
    xmm3 = xmm3.mulpd(xmm5);
    xmm6 = xmm6.subsd(xmm0);
    xmm4 = xmm4.mulsd(xmm1);
    xmm2 = xmm0.pshufd(238);
    xmm1 = xmm1.addsd(xmm6);
    xmm5 = xmm5.mulsd(xmm5);
    xmm7 = xmm7.addsd(xmm2);
    xmm4 = xmm4.addpd(xmm3);
    xmm1 = xmm1.addsd(xmm7);
    xmm4 = xmm4.mulpd(xmm5);
    xmm1 = xmm1.addsd(xmm4);
    xmm5 = xmm4.pshufd(238);
    xmm1 = xmm1.addsd(xmm5);
    xmm0 = xmm0.addsd(xmm1);
    xmm0.lo()
}

const L_TBL_LOG: [u32; 516] = [
    0xfefa3800, 0x3fe62e42, 0x93c76730, 0x3d2ef357, 0xaa241800, 0x3fe5ee82, 0x0cda46be, 0x3d220238,
    0x5c364800, 0x3fe5af40, 0xac10c9fb, 0x3d2dfa63, 0x26bb8c00, 0x3fe5707a, 0xff3303dd, 0x3d09980b,
    0x26867800, 0x3fe5322e, 0x5d257531, 0x3d05ccc4, 0x835a5000, 0x3fe4f45a, 0x6d93b8fb, 0xbd2e6c51,
    0x6f970c00, 0x3fe4b6fd, 0xed4c541c, 0x3cef7115, 0x27e8a400, 0x3fe47a15, 0xf94d60aa, 0xbd22cb6a,
    0xf2f92400, 0x3fe43d9f, 0x481051f7, 0xbcfd984f, 0x2125cc00, 0x3fe4019c, 0x30f0c74c, 0xbd26ce79,
    0x0c36c000, 0x3fe3c608, 0x7cfe13c2, 0xbd02b736, 0x17197800, 0x3fe38ae2, 0xbb5569a4, 0xbd218b7a,
    0xad9d8c00, 0x3fe35028, 0x9527e6ac, 0x3d10b83f, 0x44340800, 0x3fe315da, 0xc5a0ed9c, 0xbd274e93,
    0x57b0e000, 0x3fe2dbf5, 0x07b9dc11, 0xbd17a6e5, 0x6d0ec000, 0x3fe2a278, 0xe797882d, 0x3d206d2b,
    0x1134dc00, 0x3fe26962, 0x05226250, 0xbd0b61f1, 0xd8bebc00, 0x3fe230b0, 0x6e48667b, 0x3d12fc06,
    0x5fc61800, 0x3fe1f863, 0xc9fe81d3, 0xbd2a7242, 0x49ae6000, 0x3fe1c078, 0xed70e667, 0x3cccacde,
    0x40f23c00, 0x3fe188ee, 0xf8ab4650, 0x3d14cc4e, 0xf6f29800, 0x3fe151c3, 0xa293ae49, 0xbd2edd97,
    0x23c75c00, 0x3fe11af8, 0xbb9ddcb2, 0xbd258647, 0x8611cc00, 0x3fe0e489, 0x07801742, 0x3d1c2998,
    0xe2d05400, 0x3fe0ae76, 0x887e7e27, 0x3d1f486b, 0x0533c400, 0x3fe078bf, 0x41edf5fd, 0x3d268122,
    0xbe760400, 0x3fe04360, 0xe79539e0, 0xbd04c45f, 0xe5b20800, 0x3fe00e5a, 0xb1727b1c, 0xbd053ba3,
    0xaf7a4800, 0x3fdfb358, 0x3c164935, 0x3d0085fa, 0xee031800, 0x3fdf4aa7, 0x6f014a8b, 0x3d12cde5,
    0x56b41000, 0x3fdee2a1, 0x5a470251, 0x3d2f27f4, 0xc3ddb000, 0x3fde7b42, 0x5372bd08, 0xbd246550,
    0x1a272800, 0x3fde148a, 0x07322938, 0xbd1326b2, 0x484c9800, 0x3fddae75, 0x60dc616a, 0xbd1ea42d,
    0x46def800, 0x3fdd4902, 0xe9a767a8, 0x3d235baf, 0x18064800, 0x3fdce42f, 0x3ec7a6b0, 0xbd0797c3,
    0xc7455800, 0x3fdc7ff9, 0xc15249ae, 0xbd29b6dd, 0x693fa000, 0x3fdc1c60, 0x7fe8e180, 0x3d2cec80,
    0x1b80e000, 0x3fdbb961, 0xf40a666d, 0x3d27d85b, 0x04462800, 0x3fdb56fa, 0x2d841995, 0x3d109525,
    0x5248d000, 0x3fdaf529, 0x52774458, 0xbd217cc5, 0x3c8ad800, 0x3fda93ed, 0xbea77a5d, 0x3d1e36f2,
    0x0224f800, 0x3fda3344, 0x7f9d79f5, 0x3d23c645, 0xea15f000, 0x3fd9d32b, 0x10d0c0b0, 0xbd26279e,
    0x43135800, 0x3fd973a3, 0xa502d9f0, 0xbd152313, 0x635bf800, 0x3fd914a8, 0x2ee6307d, 0xbd1766b5,
    0xa88b3000, 0x3fd8b639, 0xe5e70470, 0xbd205ae1, 0x776dc800, 0x3fd85855, 0x3333778a, 0x3d2fd56f,
    0x3bd81800, 0x3fd7fafa, 0xc812566a, 0xbd272090, 0x687cf800, 0x3fd79e26, 0x2efd1778, 0x3d29ec7d,
    0x76c67800, 0x3fd741d8, 0x49dc60b3, 0x3d2d8b09, 0xe6af1800, 0x3fd6e60e, 0x7c222d87, 0x3d172165,
    0x3e9c6800, 0x3fd68ac8, 0x2756eba0, 0x3d20a0d3, 0x0b3ab000, 0x3fd63003, 0xe731ae00, 0xbd2db623,
    0xdf596000, 0x3fd5d5bd, 0x08a465dc, 0xbd0a0b2a, 0x53c8d000, 0x3fd57bf7, 0xee5d40ef, 0x3d1faded,
    0x0738a000, 0x3fd522ae, 0x8164c759, 0x3d2ebe70, 0x9e173000, 0x3fd4c9e0, 0x1b0ad8a4, 0xbd2e2089,
    0xc271c800, 0x3fd4718d, 0x0967d675, 0xbd2f27ce, 0x23d5e800, 0x3fd419b4, 0xec90e09d, 0x3d08e436,
    0x77333000, 0x3fd3c252, 0xb606bd5c, 0x3d183b54, 0x76be1000, 0x3fd36b67, 0xb0f177c8, 0x3d116ecd,
    0xe1d36000, 0x3fd314f1, 0xd3213cb8, 0xbd28e27a, 0x7cdc9000, 0x3fd2bef0, 0x4a5004f4, 0x3d2a9cfa,
    0x1134d800, 0x3fd26962, 0xdf5bb3b6, 0x3d2c93c1, 0x6d0eb800, 0x3fd21445, 0xba46baea, 0x3d0a87de,
    0x635a6800, 0x3fd1bf99, 0x5147bdb7, 0x3d2ca6ed, 0xcbacf800, 0x3fd16b5c, 0xf7a51681, 0x3d2b9acd,
    0x8227e800, 0x3fd1178e, 0x63a5f01c, 0xbd2c210e, 0x67616000, 0x3fd0c42d, 0x163ceae9, 0x3d27188b,
    0x604d5800, 0x3fd07138, 0x16ed4e91, 0x3cf89cdb, 0x5626c800, 0x3fd01eae, 0x1485e94a, 0xbd16f08c,
    0x6cb3b000, 0x3fcf991c, 0xca0cdf30, 0x3d1bcbec, 0xe4dd0000, 0x3fcef5ad, 0x65bb8e11, 0xbcca2115,
    0xffe71000, 0x3fce530e, 0x6041f430, 0x3cc21227, 0xb0d49000, 0x3fcdb13d, 0xf715b035, 0xbd2aff2a,
    0xf2656000, 0x3fcd1037, 0x75b6f6e4, 0xbd084a7e, 0xc6f01000, 0x3fcc6ffb, 0xc5962bd2, 0xbcf1ec72,
    0x383be000, 0x3fcbd087, 0x595412b6, 0xbd2d4bc4, 0x575bd000, 0x3fcb31d8, 0x4eace1aa, 0xbd0c358d,
    0x3c8ae000, 0x3fca93ed, 0x50562169, 0xbd287243, 0x07089000, 0x3fc9f6c4, 0x6865817a, 0x3d29904d,
    0xdcf70000, 0x3fc95a5a, 0x58a0ff6f, 0x3d07f228, 0xeb390000, 0x3fc8beaf, 0xaae92cd1, 0xbd073d54,
    0x6551a000, 0x3fc823c1, 0x9a631e83, 0x3d1e0ddb, 0x85445000, 0x3fc7898d, 0x70914305, 0xbd1c6610,
    0x8b757000, 0x3fc6f012, 0xe59c21e1, 0xbd25118d, 0xbe8c1000, 0x3fc6574e, 0x2c3c2e78, 0x3d19cf8b,
    0x6b544000, 0x3fc5bf40, 0xeb68981c, 0xbd127023, 0xe4a1b000, 0x3fc527e5, 0xe5697dc7, 0x3d2633e8,
    0x8333b000, 0x3fc4913d, 0x54fdb678, 0x3d258379, 0xa5993000, 0x3fc3fb45, 0x7e6a354d, 0xbd2cd1d8,
    0xb0159000, 0x3fc365fc, 0x234b7289, 0x3cc62fa8, 0x0c868000, 0x3fc2d161, 0xcb81b4a1, 0x3d039d6c,
    0x2a49c000, 0x3fc23d71, 0x8fd3df5c, 0x3d100d23, 0x7e23f000, 0x3fc1aa2b, 0x44389934, 0x3d2ca78e,
    0x8227e000, 0x3fc1178e, 0xce2d07f2, 0x3d21ef78, 0xb59e4000, 0x3fc08598, 0x7009902c, 0xbd27e5dd,
    0x39dbe000, 0x3fbfe891, 0x4fa10afd, 0xbd2534d6, 0x830a2000, 0x3fbec739, 0xafe645e0, 0xbd2dc068,
    0x63844000, 0x3fbda727, 0x1fa71733, 0x3d1a8940, 0x01bc4000, 0x3fbc8858, 0xc65aacd3, 0x3d2646d1,
    0x8dad6000, 0x3fbb6ac8, 0x2bf768e5, 0xbd139080, 0x40b1c000, 0x3fba4e76, 0xb94407c8, 0xbd0e42b6,
    0x5d594000, 0x3fb9335e, 0x3abd47da, 0x3d23115c, 0x2f40e000, 0x3fb8197e, 0xf96ffdf7, 0x3d0f80dc,
    0x0aeac000, 0x3fb700d3, 0xa99ded32, 0x3cec1e8d, 0x4d97a000, 0x3fb5e95a, 0x3c5d1d1e, 0xbd2c6906,
    0x5d208000, 0x3fb4d311, 0x82f4e1ef, 0xbcf53a25, 0xa7d1e000, 0x3fb3bdf5, 0xa5db4ed7, 0x3d2cc85e,
    0xa4472000, 0x3fb2aa04, 0xae9c697d, 0xbd20b6e8, 0xd1466000, 0x3fb1973b, 0x560d9e9b, 0xbd25325d,
    0xb59e4000, 0x3fb08598, 0x7009902c, 0xbd17e5dd, 0xc006c000, 0x3faeea31, 0x4fc93b7b, 0xbd0e113e,
    0xcdddc000, 0x3faccb73, 0x47d82807, 0xbd1a68f2, 0xd0fb0000, 0x3faaaef2, 0x353bb42e, 0x3d20fc1a,
    0x149fc000, 0x3fa894aa, 0xd05a267d, 0xbd197995, 0xf2d4c000, 0x3fa67c94, 0xec19afa2, 0xbd029efb,
    0xd42e0000, 0x3fa466ae, 0x75bdfd28, 0xbd2c1673, 0x2f8d0000, 0x3fa252f3, 0xe021b67b, 0x3d283e9a,
    0x89e74000, 0x3fa0415d, 0x5cf1d753, 0x3d0111c0, 0xec148000, 0x3f9c63d2, 0x3f9eb2f3, 0x3d2578c6,
    0x28c90000, 0x3f984925, 0x325a0c34, 0xbd2aa0ba, 0x25980000, 0x3f9432a9, 0x928637fe, 0x3d098139,
    0x58938000, 0x3f902056, 0x06e2f7d2, 0xbd23dc5b, 0xa3890000, 0x3f882448, 0xda74f640, 0xbd275577,
    0x75890000, 0x3f801015, 0x999d2be8, 0xbd10c76b, 0x59580000, 0x3f700805, 0xcb31c67b, 0x3d2166af,
    0x00000000, 0x00000000, 0x00000000, 0x80000000,
];

const LOG2_LOG: [u32; 4] = [0xfefa3800, 0x3fa62e42, 0x93c76730, 0x3ceef357];

const COEFF_LOG: [u32; 12] = [
    0x92492492, 0x3fc24924, 0x00000000, 0xbfd00000, 0x3d6fb175, 0xbfc5555e, 0x55555555, 0x3fd55555,
    0x9999999a, 0x3fc99999, 0x00000000, 0xbfe00000,
];

#[cfg(test)]
mod tests {
    use super::hotspot_log;

    #[test]
    fn special_values() {
        assert_eq!(hotspot_log(1.0).to_bits(), 0.0f64.to_bits());
        assert_eq!(hotspot_log(0.0), f64::NEG_INFINITY);
        assert_eq!(hotspot_log(-0.0), f64::NEG_INFINITY);
        assert!(hotspot_log(-1.0).is_nan());
        assert!(hotspot_log(f64::NEG_INFINITY).is_nan());
        assert!(hotspot_log(f64::NAN).is_nan());
        assert_eq!(hotspot_log(f64::INFINITY), f64::INFINITY);
    }

    /// The stub is correctly rounded or off by at most one ulp; compare with the libm value.
    #[test]
    fn within_one_ulp_of_libm() {
        let mut x = 1.0e-310f64;
        while x < 1.0e300 {
            for &y in &[x, x * 1.37, x * 2.9, 1.0 + x.min(1.0) * 1.0e-3] {
                let (a, b) = (hotspot_log(y), y.ln());
                let d = (a.to_bits() as i64 - b.to_bits() as i64).abs();
                assert!(d <= 1, "x={y:e} hotspot={a:e} libm={b:e}");
            }
            x *= 3.7;
        }
    }

    /// Lines of `x Math.log(x)` as raw bit patterns in hex, written by HotSpot (the GATK 4.4.0.0
    /// JVM; `scripts/parity/java/JavaMathFixture.java`). Run with
    /// `GATK_RS_JAVA_MATH_FIXTURE=path cargo test -- --ignored`.
    #[test]
    #[ignore]
    fn matches_hotspot_fixture() {
        let path = std::env::var("GATK_RS_JAVA_MATH_FIXTURE").expect("fixture path");
        let text = std::fs::read_to_string(path).expect("fixture");
        let (mut n, mut bad) = (0usize, 0usize);
        for line in text.lines().filter(|l| l.starts_with("log ")) {
            let f: Vec<u64> = line[4..]
                .split(' ')
                .map(|h| u64::from_str_radix(h, 16).expect("hex"))
                .collect();
            let got = hotspot_log(f64::from_bits(f[0])).to_bits();
            n += 1;
            if got != f[1] {
                if bad < 10 {
                    eprintln!("x={:e} got={got:x} want={:x}", f64::from_bits(f[0]), f[1]);
                }
                bad += 1;
            }
        }
        assert!(n > 0, "no log lines in the fixture");
        assert_eq!(bad, 0, "{bad}/{n} differ");
    }
}
