#!/usr/bin/env python3
"""GKL PairHMM Context tables computed with this host's libm (Context.h, GKL 0.8.8).

Writes a little-endian binary with, in order: ph2pr float[128], ph2pr double[128],
jacobian float[80001], jacobian double[80001], matchToMatch float[32640],
matchToMatch double[32640], LOG10_INITIAL_CONSTANT double. With --compare FILE, prints how
many entries of each table differ from FILE instead.

  python3 gkl_tables.py out.bin            # e.g. inside the GATK container
  python3 gkl_tables.py host.bin --compare out.bin
"""
import ctypes
import ctypes.util
import struct
import sys

m = ctypes.CDLL(ctypes.util.find_library("m") or "libm.so.6")
for n in ("pow",):
    getattr(m, n).restype = ctypes.c_double
    getattr(m, n).argtypes = [ctypes.c_double, ctypes.c_double]
for n in ("log10", "log1p", "ldexp"):
    pass
m.log10.restype = ctypes.c_double
m.log10.argtypes = [ctypes.c_double]
m.log1p.restype = ctypes.c_double
m.log1p.argtypes = [ctypes.c_double]
m.powf.restype = ctypes.c_float
m.powf.argtypes = [ctypes.c_float, ctypes.c_float]

MAX_QUAL = 254
STEP = 0.0001
INV_STEP = 1.0 / STEP
SIZE = int(8.0 / STEP) + 1


def f32(x):
    return struct.unpack("f", struct.pack("f", x))[0]


def tables():
    ph2pr_f = [m.powf(10.0, f32(f32(-float(x)) / 10.0)) for x in range(128)]
    ph2pr_d = [m.pow(10.0, -float(x) / 10.0) for x in range(128)]
    jac_d_raw = [m.log10(1.0 + m.pow(10.0, -float(k) * STEP)) for k in range(SIZE)]
    jac = {"f": [f32(v) for v in jac_d_raw], "d": jac_d_raw}
    mm = {}
    for prec in ("f", "d"):
        cv = f32 if prec == "f" else (lambda v: v)
        jt = jac[prec]

        def approx(small, big):
            if small > big:
                small, big = big, small
            diff = cv(big - small)
            if diff >= cv(8.0):
                return big
            t = cv(diff * cv(INV_STEP))
            ind = int(cv(t + cv(0.5))) if t > 0 else int(cv(t - cv(0.5)))
            return cv(big + jt[ind])

        out = []
        for i in range(MAX_QUAL + 1):
            for j in range(i + 1):
                s = approx(cv(cv(-0.1) * cv(float(i))), cv(cv(-0.1) * cv(float(j))))
                l = m.log1p(-min(1.0, m.pow(10.0, s))) * 0.434294
                out.append(cv(m.pow(10.0, l)))
        mm[prec] = out
    log10_init_d = m.log10(2.0 ** 1020)
    return ph2pr_f, ph2pr_d, jac["f"], jac["d"], mm["f"], mm["d"], log10_init_d


def pack(t):
    pf, pd, jf, jd, mf, md, li = t
    return (struct.pack(f"<{len(pf)}f", *pf) + struct.pack(f"<{len(pd)}d", *pd)
            + struct.pack(f"<{len(jf)}f", *jf) + struct.pack(f"<{len(jd)}d", *jd)
            + struct.pack(f"<{len(mf)}f", *mf) + struct.pack(f"<{len(md)}d", *md)
            + struct.pack("<d", li))


def main():
    t = tables()
    data = pack(t)
    open(sys.argv[1], "wb").write(data)
    if len(sys.argv) > 3 and sys.argv[2] == "--compare":
        other = open(sys.argv[3], "rb").read()
        names = [("ph2pr_f", 128, "f"), ("ph2pr_d", 128, "d"), ("jac_f", SIZE, "f"), ("jac_d", SIZE, "d"),
                 ("mm_f", 32640, "f"), ("mm_d", 32640, "d"), ("log10_init_d", 1, "d")]
        off = 0
        for name, n, ty in names:
            w = 4 if ty == "f" else 8
            a = struct.unpack(f"<{n}{ty}", data[off:off + n * w])
            b = struct.unpack(f"<{n}{ty}", other[off:off + n * w])
            d = [k for k in range(n) if struct.pack(ty, a[k]) != struct.pack(ty, b[k])]
            print(f"{name}: {len(d)} of {n} differ" + (f" (first {d[:5]})" if d else ""))
            off += n * w


if __name__ == "__main__":
    main()
