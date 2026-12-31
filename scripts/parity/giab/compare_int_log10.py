#!/usr/bin/env python3
"""Compare Java Math.log10(i) bits (one hex per line, i = 1..N) with this host's libm log10."""
import math
import struct
import sys

n = d = 0
first = []
for i, line in enumerate(open(sys.argv[1]), 1):
    j = int(line.strip(), 16)
    h = struct.unpack("<Q", struct.pack("<d", math.log10(i)))[0]
    n += 1
    if j != h:
        d += 1
        if len(first) < 10:
            first.append(i)
print(f"Math.log10 vs host log10 on 1..{n}: {d} differ; first {first}")
