#!/usr/bin/env python3
"""Independent cross-check by direct enumeration (no moment expansion):
builds the explicit set head u stage0 u stage1 (u stage2 optional), writes it for the
C brute-force 3-AP checker, and computes the harmonic sum by per-term floor/ceil at 1e60."""
import json, itertools, sys
from verify_mixed_radix_stages import expand, qw
W = json.load(open("witness_stages_0_19.json"))["stages"]
NST = int(sys.argv[1]) if len(sys.argv) > 1 else 2
def enum_block(ds, r):
    vals = [(0, 0)]; w = 1
    for p, c in ds:
        vals = [(v + d * w, s + qw(d, c)) for v, s in vals for d in range(p) if s + qw(d, c) <= r]
        w *= 2 * p - 1
    return sorted(v for v, s in vals if s == r)
Z = [1 + sum(((m >> i) & 1) * 3 ** i for i in range(16)) for m in range(1 << 16)]
z = max(Z); SC = 10 ** 60
lo = sum(SC // v for v in Z); hi = sum(-(-SC // v) for v in Z)
for e in W[:NST]:
    T = enum_block(expand(e["digits"]), e["r"]); vmin = T[0]; T0 = [v - vmin for v in T]; t = T0[-1]
    assert len(T) == e["card"]
    if e["M"] == 3:
        m = max(z, t); offs = [m + z + 1, 3*m + 2*t + z + 3, 3*m + 4*t + z + 4]
    else:
        offs = [max(2 * z, z + t + 1)]
    new = [a + u for a in offs for u in T0]
    lo += sum(SC // v for v in new); hi += sum(-(-SC // v) for v in new)
    Z += new; z = max(Z)
    print(f"stage {e['stage']}: |Z|={len(Z)} max={z}  H in [{lo}, {hi}] x1e-60")
Z.sort(); assert len(set(Z)) == len(Z)
open(f"set_stages_0_{NST-1}.txt", "w").write("\n".join(map(str, Z)) + "\n")
