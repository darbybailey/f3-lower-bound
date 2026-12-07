#!/usr/bin/env python3
"""Exact-integer verifier for the mixed-radix Behrend chain, stages 0..N-1
(witness transcribed from the Gemini report of 2026-12-05, Section 5 table).

Construction (fully determined by witness_stages_0_19.json):
  * Head Z0 = {1 + sum_{i<16} e_i 3^i : e_i in {0,1}}  (65,536 elements, max 21,523,361).
  * Block T(D, r): digits (p_i, c_i) listed LSB -> MSB, base b_i = 2 p_i - 1,
    place weights w_i = prod_{j<i} b_j, weight q_i(d) = (d - c_i)(d - c_i - 1)/2,
    T = { sum d_i w_i : 0 <= d_i < p_i, sum q_i(d_i) = r },  zero-shifted: T0 = T - min T,
    so T0 is in [0, t] with t = max T - min T.
  * Stage with M = 3 (stage 0): Wroblewski pairing offsets with m = max(z, t):
        s1 = m+z+1, s2 = 3m+2t+z+3, s3 = 3m+4t+z+4;  Z <- Z u (T0+s1) u (T0+s2) u (T0+s3).
  * Stage with M = 1: a = max(2z, z+t+1);  Z <- Z u (T0 + a).
  z always denotes max Z.

3-AP-freeness:
  * Each T is 3-AP-free (Lemma 1 of the f3 paper, mixed-radix form: digit sums
    d_i + d'_i <= 2p_i - 2 < b_i, so x + w = 2y holds digitwise, and
    q(x_i) + q(w_i) - 2 q(y_i) = (x_i - w_i)^2 / 4 forces x = w).
  * Mixed progressions are excluded by an exact interval-hull check on the
    containing intervals of the components, run below for every stage
    (no real x<y<w with x+w=2y can have terms in two or more distinct hulls).
    For M=3 the old set is split into its own hull [1,z] only.

Harmonic sum: head enclosed by per-term floor/ceil at scale 10^60; for each block
the exact power sums D_k = sum_{u in T0} u^k (k <= K) are computed by digit DP and
the exact identity 1/(a+u) = sum_{k<K} (-u)^k/a^(k+1) + (-u)^K/(a^K (a+u)) (K even)
gives a rational enclosure. Standard library only. No floating point.
"""
import json, sys
from math import comb
from multiprocessing import Pool

K = int(sys.argv[2]) if len(sys.argv) > 2 else 64
assert K % 2 == 0
SC = 10 ** 60

def expand(digits):
    out = []
    for p, c, m in digits:
        out += [(p, c)] * m
    return out

def qw(d, c):
    v = (d - c) * (d - c - 1)
    assert v % 2 == 0 and v >= 0
    return v // 2

def block_stats(ds, r):
    st = {0: (1, 0, 0)}; w = 1
    for p, c in ds:
        assert 0 <= c < p
        ns = {}
        for s, (n, lo, hi) in st.items():
            for d in range(p):
                s2 = s + qw(d, c)
                if s2 > r: continue
                if s2 in ns:
                    N, L, H = ns[s2]; ns[s2] = (N + n, min(L, lo + d * w), max(H, hi + d * w))
                else:
                    ns[s2] = (n, lo + d * w, hi + d * w)
        st = ns; w *= 2 * p - 1
    return st[r]

def power_sums(ds, r, K):
    """D[k] = sum over v in T of v^k, k = 0..K (raw, not shifted)."""
    C = [[comb(k, j) for j in range(k + 1)] for k in range(K + 1)]
    dp = {0: [1] + [0] * K}; w = 1
    for p, c in ds:
        groups = {}
        for d in range(p):
            groups.setdefault(qw(d, c), []).append(d * w)
        S = {}
        for qv, vals in groups.items():
            pw = [len(vals)] + [0] * K
            cur = list(vals)
            for e in range(1, K + 1):
                pw[e] = sum(cur); cur = [x * y for x, y in zip(cur, vals)]
            S[qv] = pw
        nd = {}
        for s, M in dp.items():
            for qv, pw in S.items():
                s2 = s + qv
                if s2 > r: continue
                N = nd.setdefault(s2, [0] * (K + 1))
                for k in range(K + 1):
                    Ck = C[k]
                    N[k] += sum(Ck[j] * pw[k - j] * M[j] for j in range(k + 1) if M[j])
        dp = nd; w *= 2 * p - 1
    return dp[r]

def shifted(D, c, K):
    # sum (v - c)^k
    return [sum(comb(k, j) * (-c) ** (k - j) * D[j] for j in range(k + 1)) for k in range(K + 1)]

def enclose(Du, a, t, K):
    """Return (lo_num, hi_num, den) with sum_u 1/(a+u) in [lo,hi]; scaled to SC as floor/ceil ints."""
    num = sum((-1) ** k * Du[k] * a ** (K - k) for k in range(K))   # over a^K... careful
    # base = sum_k (-1)^k Du[k] / a^(k+1) = num / a^(K)  * (1/a)  -> num / a^(K+1)
    den = a ** (K + 1)
    base_lo_num = num * (a + t) + Du[K] * a          # base + Du[K]/(a^K (a+t)) over den*(a+t)
    lo = (base_lo_num * SC) // (den * (a + t))
    hi = -((-(num + Du[K]) * SC) // den)              # base + Du[K]/a^(K+1)
    return lo, hi

def stage_job(args):
    e, z, K = args
    ds = expand(e["digits"]); r = e["r"]
    n, vmin, vmax = block_stats(ds, r); t = vmax - vmin
    D = power_sums(ds, r, K)
    assert D[0] == n
    Du = shifted(D, vmin, K)
    if e["M"] == 3:
        m = max(z, t); offs = [m + z + 1, 3*m + 2*t + z + 3, 3*m + 4*t + z + 4]
    else:
        offs = [max(2 * z, z + t + 1)]
    lo = hi = 0
    for a in offs:
        l, h = enclose(Du, a, t, K); lo += l; hi += h
    return e["stage"], n, vmin, vmax, t, offs, lo, hi

def hull_ok(H):
    """H: list of (lo,hi) integer hulls, pairwise disjoint, sorted. Exact check: no real
    x<y<w with x+w=2y and terms in >= 2 distinct hulls."""
    n = len(H)
    for i in range(n):
        for j in range(i, n):
            for k in range(j, n):
                if i == j == k: continue
                (li, hi), (lj, hj), (lk, hk) = H[i], H[j], H[k]
                if i == j:      # x<y in Hi, w in Hk (k>i): w = 2y-x ranges up to 2hi-li
                    if 2 * hi - li >= lk: return False
                elif j == k:    # x in Hi, y<w in Hj: x = 2y-w >= 2lj-hj
                    if 2 * lj - hj <= hi: return False
                else:
                    if li + lk <= 2 * hj and hi + hk >= 2 * lj: return False
    return True

def cond_W(H):
    """Window separation, Condition (W) of Kiichi-Shiori-Rin (2026-10-03), Theorem 3.1:
    for all (i,j,k) in I^3 not all equal, [l_i+l_k, r_i+r_k] and [2 l_j, 2 r_j] are disjoint."""
    n = len(H)
    for i in range(n):
        for j in range(n):
            for k in range(n):
                if i == j == k: continue
                lo, hi = H[i][0] + H[k][0], H[i][1] + H[k][1]
                if not (hi < 2 * H[j][0] or lo > 2 * H[j][1]): return False
    return True

def main():
    W = json.load(open(sys.argv[1] if len(sys.argv) > 1 else "witness_stages_0_19.json"))
    stages = W["stages"]
    z0 = [1 + sum(((m >> i) & 1) * 3 ** i for i in range(16)) for m in range(1 << 16)]
    assert len(set(z0)) == 65536 and max(z0) == 21523361 and min(z0) == 1
    head_lo = sum(SC // v for v in z0); head_hi = sum(-(-SC // v) for v in z0)
    # z chain and hull checks (cheap)
    z = 21523361; jobs = []; zs = []
    for e in stages:
        ds = expand(e["digits"]); n, vmin, vmax = block_stats(ds, e["r"]); t = vmax - vmin
        if e["M"] == 3:
            m = max(z, t); offs = [m + z + 1, 3*m + 2*t + z + 3, 3*m + 4*t + z + 4]
        else:
            offs = [max(2 * z, z + t + 1)]
        H = [(1, z)] + [(a, a + t) for a in offs]
        assert all(H[i][1] < H[i + 1][0] for i in range(len(H) - 1))
        assert hull_ok(H), e["stage"]
        assert cond_W(H), e["stage"]
        jobs.append((e, z, K)); z = offs[-1] + t; zs.append(z)
    with Pool(min(8, len(jobs))) as P:
        res = sorted(P.map(stage_job, jobs, chunksize=1))
    lo, hi = head_lo, head_hi
    print(f"K={K}  head H(Z0) in [{head_lo}, {head_hi}] x 1e-60")
    out = []
    for (st, n, vmin, vmax, t, offs, l, h), e, zn in zip(res, stages, zs):
        lo += l; hi += h
        chk = (n == e["card"], vmin == e["min"], vmax == e["max"], offs[0] == e["first_offset"])
        g = e["cum_lower"]; gi = int(g.replace(".", "")) * 10 ** (60 - (len(g) - 2))
        cmp = "ours>=Gemini" if lo >= gi else "OURS<GEMINI"
        print(f"stage {st:2d} card={n} min={vmin} max={vmax} offs={offs} z={zn} "
              f"params={'OK' if all(chk) else 'MISMATCH'+str(chk)} hull=OK condW=OK")
        print(f"         cum in [{lo // 10**30}.., {hi // 10**30}..] x1e-30  width={hi-lo} x1e-60  vs Gemini {g}: {cmp}")
        out.append({"stage": st, "card": n, "min": vmin, "max": vmax, "t": t, "offsets": [str(a) for a in offs],
                    "z_new": str(zn), "cum_lo_1e60": str(lo), "cum_hi_1e60": str(hi), "gemini_cum_lower": g})
    json.dump({"K": K, "scale": "1e60", "head_lo_1e60": str(head_lo), "head_hi_1e60": str(head_hi), "stages": out},
              open("certificate_stages_0_19_K%d.json" % K, "w"), indent=1)
    s = str(lo); print("FINAL lower  3." + s[1:31] if len(s) == 61 else s)
    s = str(hi); print("FINAL upper  3." + s[1:31] if len(s) == 61 else s)

if __name__ == "__main__":
    main()
