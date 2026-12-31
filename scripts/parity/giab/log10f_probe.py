#!/usr/bin/env python3
"""Probe libm's log10f / logf on this host: for each (java, rust) pair of float log10
likelihoods from the per-read compare, list the floats r with log10f(r) - log10f(2^120)
equal to the Rust value and say for how many the Java value comes out instead.

Run on two hosts (the runner and the GATK container) to see whether a libm difference
explains 1-ulp likelihood differences. Prints the libm results for a fixed sample too.
"""
import ctypes
import ctypes.util
import struct

libm = ctypes.CDLL(ctypes.util.find_library("m") or "libm.so.6")
libm.log10f.restype = ctypes.c_float
libm.log10f.argtypes = [ctypes.c_float]
libm.logf.restype = ctypes.c_float
libm.logf.argtypes = [ctypes.c_float]


def f32(x):
    return struct.unpack("f", struct.pack("f", x))[0]


def bits(x):
    return struct.unpack("I", struct.pack("f", x))[0]


def frombits(b):
    return struct.unpack("f", struct.pack("I", b))[0]


CASES = [(-5.258888244628906, -5.258886337280273), (-5.453758239746094, -5.453760147094727),
         (-1.8092536926269531, -1.8092498779296875), (-5.178134918212891, -5.178136825561523),
         (-4.898719787597656, -4.898721694946289), (-2.246936798095703, -2.2469406127929688),
         (-5.918388366699219, -5.918390274047852)]


def main():
    big = f32(2.0 ** 120)
    lc = libm.log10f(big)
    print(f"log10f(2^120) = {lc!r}")
    h = 0
    for k in range(20000):
        r = frombits(0x70000000 + k * 977)
        h = (h * 1000003 + bits(libm.log10f(r)) + 7 * bits(libm.logf(r))) & 0xFFFFFFFF
    print(f"libm fingerprint {h:08x}")
    # Functions GKL's Context tables use: powf (float ph2pr), pow / log10 / log1p (double).
    libm.powf.restype = ctypes.c_float
    libm.powf.argtypes = [ctypes.c_float, ctypes.c_float]
    for name in ("pow",):
        getattr(libm, name).restype = ctypes.c_double
        getattr(libm, name).argtypes = [ctypes.c_double, ctypes.c_double]
    for name in ("log10", "log1p", "log"):
        getattr(libm, name).restype = ctypes.c_double
        getattr(libm, name).argtypes = [ctypes.c_double]
    hp = 0
    for i in range(128):
        hp = (hp * 1000003 + bits(libm.powf(10.0, f32(-i / 10.0)))) & 0xFFFFFFFF
    print(f"powf ph2pr fingerprint {hp:08x}")
    hd = 0
    for k in range(80001):
        v = libm.log10(1.0 + libm.pow(10.0, -k * 0.0001))
        hd = (hd * 1000003 + (struct.unpack("Q", struct.pack("d", v))[0] & 0xFFFFFFFF)) & 0xFFFFFFFF
    for k in range(1, 5000):
        x = k * 1e-4
        for v in (libm.log1p(-x), libm.log10(x), libm.log(x), libm.pow(10.0, -x)):
            hd = (hd * 1000003 + (struct.unpack("Q", struct.pack("d", v))[0] & 0xFFFFFFFF)) & 0xFFFFFFFF
    print(f"double pow/log10/log1p fingerprint {hd:08x}")
    for xj, xr in CASES:
        target = f32(f32(xr) + lc)
        b0 = bits(f32(10.0 ** target))
        rust_ok = java_ok = 0
        for db in range(-800, 800):
            r = frombits(b0 + db)
            v = f32(f32(libm.log10f(r)) - lc)
            rust_ok += v == f32(xr)
            java_ok += v == f32(xj)
        print(f"java {xj} rust {xr}: r giving rust {rust_ok}, r giving java {java_ok}")


if __name__ == "__main__":
    main()
