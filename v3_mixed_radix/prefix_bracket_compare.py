#!/usr/bin/env python3
"""Explains the gap between Gemini's printed stage floors and our exact enclosure.
Re-implements the prefix-leaf lower bracket (Kiichi-Shiori-Rin 2026, Sec. 6.1):
split each block on its top k digits; each prefix P with completion count cnt and
maximal tail R contributes cnt/(a+P+R) to the lower bound. k is the smallest value
whose leaf count reaches the leaf count Gemini printed for that stage.
Exact rationals, floor at 1e60. Compares with certificate_stages_0_19_K96.json."""
import json
from fractions import Fraction as F
from verify_mixed_radix_stages import expand, qw
W = json.load(open("witness_stages_0_19.json"))["stages"]
C = json.load(open("certificate_stages_0_19_K96.json"))
SC = 10**60
def tail_tables(ds, r):
    # for low positions 0..j-1: dict weight -> (count, maxval)
    tabs = [{0: (1, 0)}]; w = 1
    for p, c in ds:
        prev = tabs[-1]; nt = {}
        for s, (n, mx) in prev.items():
            for d in range(p):
                s2 = s + qw(d, c)
                if s2 > r: continue
                N, M = nt.get(s2, (0, -1)); nt[s2] = (N + n, max(M, mx + d * w))
        tabs.append(nt); w *= 2 * p - 1
    return tabs
def prefix_lower(ds, r, k, a, vmin):
    q = len(ds); tabs = tail_tables(ds, r)
    ws = [1]
    for p, c in ds: ws.append(ws[-1] * (2 * p - 1))
    low = tabs[q - k]; tot = F(0); leaves = 0
    for digs in __import__("itertools").product(*[range(ds[i][0]) for i in range(q - k, q)]):
        sw = sum(qw(d, ds[q - k + j][1]) for j, d in enumerate(digs))
        if r - sw not in low: continue
        n, R = low[r - sw]; P = sum(d * ws[q - k + j] for j, d in enumerate(digs))
        tot += F(n, a + P - vmin + R); leaves += 1
    return tot, leaves
lo = int(C["head_lo_1e60"]); out = []
for w, c in zip(W, C["stages"]):
    ds = expand(w["digits"]); offs = [int(x) for x in c["offsets"]]
    for k in range(1, len(ds) + 1):
        s, lv = F(0), 0
        for a in offs:
            t_, l_ = prefix_lower(ds, w["r"], k, a, c["min"]); s += t_; lv += l_
        if lv >= w["leaves"] or k == len(ds): break
    lo += s.numerator * SC // s.denominator
    ours = int(c["cum_lo_1e60"])
    out.append((c["stage"], k, lv, w["leaves"], lo, ours))
    print(f"stage {c['stage']:2d} k={k} leaves={lv:5d} (Gemini {w['leaves']:5d})  prefix-floor 3.{str(lo)[1:15]}  "
          f"Gemini 3.{w['cum_lower'][2:]}  exact-enclosure-lower 3.{str(ours)[1:15]}  gap(exact-prefix)={(ours-lo)/SC:.3e}")
