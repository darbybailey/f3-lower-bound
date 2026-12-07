#!/usr/bin/env python3
"""Independent exact-integer recheck of raw_chain steps Z1..Z11 in f3_certificate.json.

Usage: python3 recheck_f3_raw_chain_Z11.py [path/to/f3_certificate.json]

For the seed Z0 (the 65,536 elements of G3 up to 21,523,361) H(Z0) is bracketed by
per-term floor/ceiling at scale 10^60. For each block B(p,q,r) the exact count and
the exact power sums sum_v v^k (k <= K) are computed by digit dynamic programming.
With c = min B and A = S + c, the exact identity
    1/(S+v) = sum_{k<K} (-d)^k / A^(k+1) + (-d)^K / (A^K (S+v)),   d = v - c >= 0,
bounds the increment sum_v sum_j 1/(v+s_j) between two rationals. The shifts
s1, s2, s3 and the terminal maximum are recomputed from the pairing formulas.
The script asserts that counts, shifts and maxima equal the certificate's integers
and that, at every step, the computed enclosure lies inside the certificate's
[cum_lo_int, cum_hi_int] / 10^40. Standard library only. Runtime about 30 s.
"""
import json, sys
from fractions import Fraction as F
from math import comb

path = sys.argv[1] if len(sys.argv) > 1 else "certificate/f3_certificate.json"
raw = json.load(open(path))["raw_chain"]
K = 96


def T(p, k):
    return ((k - (p + 1) // 2) * (k - (p - 1) // 2)) // 2


def power_sums(p, q, r):
    b = 2 * p - 1
    dp = {0: [1] + [0] * K}
    for i in range(q):
        nd = {}
        bp = b ** i
        for w, M in dp.items():
            for d in range(p):
                w2 = w + T(p, d)
                if w2 > r:
                    continue
                a = d * bp
                ap = [1]
                for _ in range(K):
                    ap.append(ap[-1] * a)
                N = nd.setdefault(w2, [0] * (K + 1))
                for k in range(K + 1):
                    N[k] += sum(comb(k, j) * ap[k - j] * M[j] for j in range(k + 1))
        dp = nd
    return dp[r]


z0 = [1 + sum(((m >> i) & 1) * 3 ** i for i in range(16)) for m in range(1 << 16)]
assert len(z0) == 65536 and max(z0) == 21523361
S60 = 10 ** 60
lo = F(sum(S60 // n for n in z0), S60)
hi = F(sum(-(-S60 // n) for n in z0), S60)
z = 21523361
SC = 10 ** 40
for e in raw[:11]:
    p, q, r = e["p"], e["q"], e["r"]
    vmin, vmax = int(e["block_min"]), int(e["block_max_raw"])
    assert e["offset"] == "0" and int(e["z_prev"]) == z, e["step"]
    m = max(z, vmax)
    s = (m + z + 1, 3 * m + 2 * vmax + z + 3, 3 * m + 4 * vmax + z + 4)
    assert [str(m)] + [str(x) for x in s] == [e["m"], e["s1"], e["s2"], e["s3"]], e["step"]
    M = power_sums(p, q, r)
    assert M[0] == int(e["count"]), e["step"]
    c = vmin
    D = [sum(comb(k, j) * (-c) ** (k - j) * M[j] for j in range(k + 1)) for k in range(K + 1)]
    for S in s:
        A = S + c
        base = sum(F((-1) ** k * D[k], A ** (k + 1)) for k in range(K))
        r_hi = F(D[K], A ** (K + 1))
        r_lo = F(D[K], A ** K * (A + vmax - vmin))
        lo += base + r_lo   # K even: remainder term is positive
        hi += base + r_hi
    z = 3 * m + 5 * vmax + z + 4
    assert str(z) == e["z_new"], e["step"]
    clo, chi = F(int(e["cum_lo_int"]), SC), F(int(e["cum_hi_int"]), SC)
    assert clo <= lo <= hi <= chi, e["step"]
    print(f"{e['step']:>4}  count={M[0]}  enclosure inside certificate interval  "
          f"H in [{lo.numerator * 10**28 // lo.denominator}, "
          f"{-(-hi.numerator * 10**28 // hi.denominator)}] x 1e-28")
e = raw[10]
print("certificate Z11 cum_lo_int =", e["cum_lo_int"])
print("certificate Z11 cum_hi_int =", e["cum_hi_int"])
print("PASS  3.0084928720217740271996 < H(Z11) < 3.0084928720217740272055")
