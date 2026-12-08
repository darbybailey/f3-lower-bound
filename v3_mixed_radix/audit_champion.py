#!/usr/bin/env python3
"""
Exact-arithmetic verifier for champion_A_113stages.json
(and champion_B_160stages.json if present).
"""

from __future__ import annotations
from decimal import Decimal
from fractions import Fraction
import json
import os
import time
from typing import Dict, List, Tuple


def t_quad(p: int, k: int, c: int) -> int:
    return (k - c) * (k - c - 1) // 2


def parse_decimal_fraction(val) -> Fraction:
    if isinstance(val, int):
        return Fraction(val, 1)
    if isinstance(val, float):
        return Fraction(Decimal(str(val)))
    s = str(val).strip()
    if "." in s:
        whole, frac = s.split(".", 1)
        sign = -1 if whole.startswith("-") else 1
        digits = (whole.lstrip("+-") + frac).lstrip("0") or "0"
        return Fraction(sign * int(digits), 10 ** len(frac))
    return Fraction(int(s), 1)


def dp_exact(digits: List[Tuple[int, int]], r_target: int):
    """Exact DP returning (count, min_x, max_x, sum_x) at energy r_target."""
    states: Dict[int, List[int]] = {0: [1, 0, 0, 0]}
    mult = 1
    for p, c in digits:
        vals = [(k, t_quad(p, k, c)) for k in range(p)]
        nxt: Dict[int, List[int]] = {}
        for e, (cnt, mn, mx, sm) in states.items():
            for k, v in vals:
                if v > r_target:
                    continue
                ne = e + v
                if ne > r_target:
                    continue
                dm = k * mult
                n_cnt = cnt
                n_mn = mn + dm
                n_mx = mx + dm
                n_sm = sm + cnt * dm
                cur = nxt.get(ne)
                if cur is None:
                    nxt[ne] = [n_cnt, n_mn, n_mx, n_sm]
                else:
                    cur[0] += n_cnt
                    if n_mn < cur[1]:
                        cur[1] = n_mn
                    if n_mx > cur[2]:
                        cur[2] = n_mx
                    cur[3] += n_sm
        states = nxt
        mult *= (2 * p - 1)
    if r_target not in states or states[r_target][0] == 0:
        return None
    cnt, mn, mx, sm = states[r_target]
    return cnt, mn, mx, sm


def leaf_lower_fraction(
    digits: List[Tuple[int, int]],
    r: int,
    a: int,
    min_b: int,
    max_b: int,
    depth: int,
    use_hmam: bool = False,
) -> Fraction:
    """Exact rational lower bound over prefix split of `depth` MSB digits."""
    q = len(digits)
    d = min(depth, q)
    rem_q = q - d
    tail = digits[:rem_q]
    pref = digits[rem_q:]

    t_states: Dict[int, Tuple[int, int]] = {0: (1, 0)}
    mult_t = 1
    base_t = 1
    for p, c in tail:
        vals = [(k, t_quad(p, k, c)) for k in range(p)]
        nxt_t: Dict[int, Tuple[int, int]] = {}
        for e, (cnt, sm) in t_states.items():
            for k, v in vals:
                ne = e + v
                if ne <= r:
                    dm = k * mult_t
                    prev = nxt_t.get(ne)
                    if prev is None:
                        nxt_t[ne] = (cnt, sm + cnt * dm)
                    else:
                        nxt_t[ne] = (prev[0] + cnt, prev[1] + sm + cnt * dm)
        t_states = nxt_t
        mult_t *= (2 * p - 1)
        base_t *= (2 * p - 1)

    tail_span_max = (base_t - 1) // 2
    w_pref: List[int] = []
    cur_w = base_t
    for p, _ in pref:
        w_pref.append(cur_w)
        cur_w *= (2 * p - 1)

    total = Fraction(0, 1)

    def walk(idx: int, val_pref: int, e_pref: int) -> None:
        nonlocal total
        if e_pref > r:
            return
        if idx == d:
            rem_e = r - e_pref
            hit = t_states.get(rem_e)
            if hit is not None:
                cnt, sm_tail = hit
                if cnt > 0:
                    if use_hmam:
                        base_shift = a + val_pref - min_b
                        denom_sum = cnt * base_shift + sm_tail
                        total += Fraction(cnt * cnt, denom_sum)
                    else:
                        s_hi = min(val_pref + tail_span_max, max_b)
                        den = a + s_hi - min_b
                        total += Fraction(cnt, den)
            return
        p, c = pref[idx]
        w_d = w_pref[idx]
        for k in range(p):
            walk(idx + 1, val_pref + k * w_d, e_pref + t_quad(p, k, c))

    walk(0, 0, 0)
    return total


def check_cond_w_all(intervals: List[Tuple[int, int]]) -> None:
    """Verify Condition (W) across all ordered window triples (i <= j <= k, i < k)."""
    n_win = len(intervals)
    for i in range(n_win):
        li, ri = intervals[i]
        for j in range(i, n_win):
            lj, rj = intervals[j]
            two_lj = 2 * lj
            two_rj = 2 * rj
            for k in range(j, n_win):
                if i == k:
                    continue
                lk, rk = intervals[k]
                if not ((ri + rk < two_lj) or (two_rj < li + lk)):
                    raise AssertionError(f"Cond (W) failed on triple ({i}, {j}, {k})")


def audit_json(path: str, max_stages: int | None = None) -> None:
    if not os.path.exists(path):
        print(f"[SKIP] {path} not found")
        return
    t0 = time.time()
    with open(path, "r") as f:
        data = json.load(f)

    stages = data["stages"]
    if max_stages is not None:
        stages = stages[:max_stages]

    intervals: List[Tuple[int, int]] = [(1, int(data["head_z0"]))]
    head_frac = parse_decimal_fraction(data["head_lower_1e100"])
    leaf_sum = head_frac
    hmam_sum = head_frac

    for st in stages:
        digits = [(int(p), int(c)) for p, c in st["digits_lsb_to_msb"]]
        r = int(st["r"])
        depth = int(st["prefix_depth"])
        mn_exp = int(st["min_B"])
        mx_exp = int(st["max_B"])
        cnt_exp = int(st["cardinality"])
        offs = [int(a) for a in st["offsets"]]

        dp_res = dp_exact(digits, r)
        assert dp_res is not None, f"Stage {st['stage']}: empty shell r={r}"
        cnt_dp, mn_dp, mx_dp, _ = dp_res
        assert cnt_dp == cnt_exp, f"Stage {st['stage']}: count {cnt_dp} != {cnt_exp}"
        assert mn_dp == mn_exp and mx_dp == mx_exp, f"Stage {st['stage']}: min/max mismatch"

        t_span = mx_dp - mn_dp
        for a in offs:
            lo_w = a
            hi_w = a + t_span
            assert 1 <= lo_w <= hi_w
            assert lo_w > intervals[-1][1], f"Stage {st['stage']}: window overlap at a={a}"
            intervals.append((lo_w, hi_w))
            leaf_sum += leaf_lower_fraction(digits, r, a, mn_dp, mx_dp, depth, use_hmam=False)
            hmam_sum += leaf_lower_fraction(digits, r, a, mn_dp, mx_dp, depth, use_hmam=True)

    check_cond_w_all(intervals)
    dt = time.time() - t0
    print(f"[PASS] {path}: {len(stages)} stages, {len(intervals)} windows ({dt:.2f}s)")
    print(f"  Claimed LB : {data['lower_bound']}")
    print(f"  Leaf-exact : {float(leaf_sum):.24f}")
    print(f"  HM-AM exact: {float(hmam_sum):.24f}")


if __name__ == "__main__":
    audit_json("champion_A_113stages.json", max_stages=None)
    audit_json("champion_B_160stages.json", max_stages=None)