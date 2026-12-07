---
title: "Improved Computational Lower Bounds for $f(3)$: Wróblewski Pairing and Mixed-Radix Behrend Blocks"
author: "Darby Bailey McDonough"
orcid: "0000-0003-4072-6191"
affiliation: "Pip Projects, Inc. · Digital Sidewalk Lab · Independent Researcher"
doi: "to be assigned at publication (new version after 10.5281/zenodo.24486265)"
previous-version-doi: "10.5281/zenodo.24486265"
concept-doi: "10.5281/zenodo.19722201"
v1-doi: "10.5281/zenodo.19722202"
version: "3.0"
date: "December 2026"
license: "CC BY 4.0"
---

# Improved Computational Lower Bounds for $f(3)$: Wróblewski Pairing and Mixed-Radix Behrend Blocks

**August 2026 revision:** analytic Jensen extension of the pairing chain through $Z_{32}$\
**November 2026 corrections (v2.1, folded into this version):** proof of Theorem 1 rebased on the exact-integer interval certificate; publication status, the description of Walker's search, and the reproducibility notes corrected.\
**December 2026 extension (v3.0):** mixed-radix Behrend blocks and a twenty-stage chain give the new Theorem 4, $f(3)\ge 3.0085748053179328135$. The prior result of Kiichi, Shiori and Rin (3 October 2026), omitted from version 2.0, is now cited (§6, §9). Theorems 1–3 are retained unchanged.

Darby Bailey McDonough\
Pip Projects, Inc. · Digital Sidewalk Lab · Independent Researcher\
ORCID: 0000-0003-4072-6191

Preprint — April 2026, revised August 2026 (v2), corrected November 2026 (v2.1), extended December 2026 (v3.0)\
CC BY 4.0

Correspondence: ORCID 0000-0003-4072-6191\
This version (3.0) DOI: assigned at publication; concept DOI 10.5281/zenodo.19722201 resolves to the latest version\
Version 2.0 DOI: 10.5281/zenodo.24486265\
Canonical v1 DOI: 10.5281/zenodo.19722202 (concept 10.5281/zenodo.19722201)\
GitHub: https://github.com/darbybailey/f3-lower-bound/

Keywords: additive combinatorics; arithmetic progressions; harmonic sums; certified computation; Behrend construction; mixed-radix blocks; Wróblewski pairing; window separation; Jensen inequality; exact rational certificate; Erdős problem 169

---

## Abstract

We report the lower bound
$$f(3)\ge 3.0085748053179328135,$$
obtained from an explicit finite $3$-AP-free set: Wróblewski's Szekeres head (the $65{,}536$ integers $n\le 21{,}523{,}361$ for which $n-1$ has only ternary digits $0$ and $1$) followed by twenty stages of *mixed-radix* Behrend blocks, in which each digit position carries its own radix $p_i$, base $2p_i-1$ and quadratic centre $c_i$. The blocks are glued by the window-separation condition of Kiichi, Shiori and Rin (2026) with one or three translates per stage. Every block, offset and maximum of the set is recomputed from its digit specification, every placement is checked against the window-separation condition in exact integers, and the harmonic sum is enclosed in exact rational arithmetic to width $4.2\times10^{-33}$ (Theorem 4, §6). Two independent cross-checks agree: direct enumeration of the set through stage 3, and an exhaustive $3$-AP search over that set ($2{,}215{,}936$ elements, zero progressions). The first sixteen stages alone give $H>3.0085456657$.

The previous best bound we know of is $f(3)\ge 3.0085385$, machine-checked in Lean 4, with the finer exact-integer value $3.008538522178115$, due to Kiichi, Shiori and Rin (manuscript of 3 October 2026). Chronology: version 1.0 of this paper ($f(3)\ge 3.0084928720$) was published on Zenodo on 24 April 2026, before that work, which was first posted on 26 September 2026. Version 2.0 ($f(3)\ge 3.008500858304852623$) was deposited on 24 November 2026, after it, with a lower bound, and did not cite it; this version corrects that omission (§9). Theorem 4 exceeds the finer value $3.008538522178115$ by $3.628\times10^{-5}$ in exact arithmetic; it is not Lean-checked. Theorem 4 is certified by standard-library Python programs; **it is not formalized in Lean 4.** The block schedule was found in a Google Gemini session run by the author on 5 December 2026 and was used only as input data: every number in Theorem 4 was recomputed from it here. Longer schedules described in that session are not claimed, because their stage data were not available to recompute (§6.5).

The earlier theorems of this paper are retained without change, as follows.

Version 2 reported the lower bound
$$f(3)\ge 3.008500858304852623,$$
obtained from a finite explicit $3$-AP-free subset of the positive integers. The April 2026 version of this paper established the certified computational bound
$$f(3)\ge 3.0084928720$$
at the pairing step $Z_{11}$, by a C+Python enumeration of Wróblewski's recursive pairing of Behrend sphere blocks. In this version that theorem rests on the exact-integer interval certificate of 24 July 2026, which gives $3.0084928720217740271996<H(Z_{11})<3.0084928720217740272055$; the floating-point error bound printed in earlier versions is corrected in §3.3 and is no longer used in the proof. Supporting streamed values at $Z_{12}$ and $Z_{13}$ were $H=3.0084948386$ and $H=3.0084958842$. The construction in that version used $p=6$ through $Z_{13}$.

The present August 2026 revision retains the $Z_{11}$ theorem and records two subsequent extensions of the same pairing construction. First, an interval-certified adaptive chain $Z_{14}$--$Z_{23}$ (certificate of 24 July 2026) yields
$$f(3)\ge 3.008500752707.$$
An outward-rounded moment-certificate checkpoint at $Z_{24}$, consumed as exact integers, gives the machine-interval lower
$$H\ge 3.008500791468429.$$
There is no $Z_{24}$ JSON file in the packet; $Z_{24}$ is not a Jensen step. Second, eight exact-rational Jensen steps $Z_{25}$--$Z_{32}$ on even-$p$ blocks produce the $18$-place downward truncation above. No floating-point value enters the arithmetic of that last theorem.

The number is a finite-construction certificate. It is not a proof that the block schedule is globally optimal. The block search used local/IMR-style continuation screening over scale-compatible $(p,q,r)$ families; that screening is a search method only and is not imported as a theorem.

---

## 1. The problem

For $k\ge 3$, define
$$
f(k)=\sup\Bigl\{\sum_{n\in A}\frac1n:A\subseteq\mathbb{N}^+,\ A\text{ is $k$-AP-free}\Bigr\}.
$$
A set $A\subseteq\mathbb{N}^+$ is $k$-AP-free if it contains no $k$-term arithmetic progression. The finiteness of $f(3)$ was proved by Bloom and Sisask (2020) as a consequence of their density bounds on $3$-AP-free sets; the explicit value of $f(3)$ remains unknown.

The best published numerical lower bound prior to the April 2026 version of this paper was $f(3)\ge 3.00849$ (Wróblewski 1984, *Mathematics of Computation* 43, 261–262). That paper used the recursive pairing of Behrend sphere blocks which is followed here. On 3 October 2026 Kiichi, Shiori and Rin gave $f(3)\ge 3.0085385$ (Lean 4) by gluing Wróblewski's blocks above the same head with a dynamic-programming choice of stages; that result exceeds Theorems 1–3 below and is the immediate predecessor of Theorem 4 (§6, §9).

The April 2026 theorem of the present work is $f(3)\ge 3.0084928720$, a strict improvement of Wróblewski's printed bound, certified at $Z_{11}$. The August 2026 revision does not withdraw that theorem. It extends the same pairing to a longer explicit chain and replaces later streamed floating-point increments by interval-certified and then exact-rational lower bounds.

---

## 2. Construction

We follow Wróblewski (1984). The two lemmas below are the same ingredients used for the $p=6$ chain in the April text; they are written here at the generality required by the later adaptive and Jensen steps. The pairing theorem itself is classical. The interval form and the even-$p$ mean identity are recorded because they are the statements used by the implementation.

### 2.1. Behrend sphere blocks

For integers $p\ge 2$ and $0\le k<p$, define the weight
$$
T_p(k)=\frac{\bigl(k-\lfloor(p+1)/2\rfloor\bigr)\bigl(k-\lfloor(p-1)/2\rfloor\bigr)}{2}.
$$
For integers $q\ge 1$ and $r\ge 0$, the Behrend block $B(p,q,r)$ is the set of integers
$$
B(p,q,r)=\Bigl\{\sum_{i=0}^{q-1}d_i(2p-1)^i:0\le d_i<p,\ \sum_{i=0}^{q-1}T_p(d_i)=r\Bigr\}.
$$
Write $b=2p-1$ for the underlying base. When $p$ is even and $h=p/2$, the weights
$$
w_p(k)=\frac{(k-h)(k-h+1)}{2},\qquad 0\le k<p,
$$
coincide with $T_p$. This identity is used by the $Z_{25}$--$Z_{32}$ tables, all of which have even $p$; it was checked directly for $p\in\{4,6,8,64,80\}$.

**Lemma 1 (Block AP-free).** For all integers $p\ge 2$, $q\ge 1$, and $r\ge 0$, the set $B(p,q,r)$ is $3$-AP-free.

*Proof.* Let $\alpha=\lfloor(p+1)/2\rfloor$ and $\beta=\lfloor(p-1)/2\rfloor$, so that $2T_p(k)=(k-\alpha)(k-\beta)$. Expanding gives
$$
2T_p(k)=k^2-(\alpha+\beta)k+\alpha\beta.
$$
Hence, for any integers $x,y,z$,
$$
2\bigl(T_p(x)+T_p(z)-2T_p(y)\bigr)=\bigl(x^2+z^2-2y^2\bigr)-(\alpha+\beta)(x+z-2y).
$$
If $x+z=2y$, the linear term vanishes and
$$
x^2+z^2-2y^2=\frac{(x-z)^2}{2},
$$
so
$$
T_p(x)+T_p(z)-2T_p(y)=\frac{(x-z)^2}{4}.
$$
The right-hand side is a non-negative integer whenever $x+z=2y$ (equivalently, $x-z$ is even). This identity was additionally checked as an integer equality on $20136$ triples with $x+z=2y$ and $0\le x,y,z<p$, including the odd values $p=5,7$ and the even values $p\in\{4,6,8,64,80,172\}$.

Now suppose $x,y,z\in B(p,q,r)$ satisfy $x+z=2y$ as integers, and write each in base $b=2p-1$ with digits in $\{0,\dots,p-1\}$. Digitwise sums satisfy $x_i+z_i\le 2(p-1)=b-1$, so the addition $x+z$ has no carries. Therefore $x+z=2y$ holds digitwise: $x_i+z_i=2y_i$ for every position $i$. Summing the second-difference identity over digits yields
$$
\sum_i\bigl(T_p(x_i)+T_p(z_i)-2T_p(y_i)\bigr)=\sum_i\frac{(x_i-z_i)^2}{4}.
$$
The left-hand side is $r+r-2r=0$ because $x,y,z$ lie on the same level. Each summand on the right is non-negative, so each vanishes, so $x_i=z_i$ for all $i$, so $x=z$, and then $x=y=z$. Thus $B(p,q,r)$ contains no $3$-term arithmetic progression. $\square$

The April text stated the same fact as a convexity proposition: $T_p$ is strictly convex, and for $a\neq c$ in $B$ the midpoint fails the level constraint. The argument above is that proposition written in coordinates, and it does not use evenness of $p$.

### 2.2. Pairing

For finite nonempty $3$-AP-free sets $Z,T\subset\mathbb{N}^+$ write $z=\max Z$, $t=\max T$, and $m=\max(z,t)$. Set
$$
s_1=m+z+1,\qquad s_2=3m+2t+z+3,\qquad s_3=3m+4t+z+4,
$$
and define
$$
\mathrm{pair}(Z,T)=Z\cup(T+s_1)\cup(T+s_2)\cup(T+s_3).
$$
The four components are contained in the intervals
\begin{align*}
I_0&=[1,z],\\
I_1&=[s_1+1,s_1+t]=[m+z+2,\,m+z+t+1],\\
I_2&=[s_2+1,s_2+t]=[3m+2t+z+4,\,3m+3t+z+3],\\
I_3&=[s_3+1,s_3+t]=[3m+4t+z+5,\,3m+5t+z+4].
\end{align*}
These are the containing intervals used by the implementation (and by the later normalized chain, in which each appended block is translated so that its minimum is $1$).

**Lemma 2 (Pairing).** If $Z$ and $T$ are $3$-AP-free, then $\mathrm{pair}(Z,T)$ is $3$-AP-free.

This is Wróblewski (1984, Theorem 1). Each translate $T+s_i$ is $3$-AP-free because $T$ is. The shifts $s_1<s_2<s_3$ are chosen so that a $3$-term progression with terms in two or more distinct components cannot close inside the union. The full case analysis is in Wróblewski (1984). The present paper does not replace that analysis by a computer search.

The interval hull above is recorded because it is the form used in code. If the four intervals admit no mixed $3$-term progression, neither do any subsets placed in those intervals. An interval-hull audit of the implemented shifts found no overlap, no configuration with two terms in one interval and the third in another, and no three-block mixed progression, on a fixed list of pairs including $(z,t)=(64,2512)$ and on $400$ random pairs. That audit is a supporting check of the implemented formulae. It is not a proof of Lemma 2.

**Consequence.** Starting from a $3$-AP-free seed and iteratively pairing with Behrend blocks, the entire chain is $3$-AP-free by induction on Lemmas 1 and 2. No computational search for progressions in the constructed set is required or performed.

### 2.3. Harmonic recurrence

If $Z_{n+1}=\mathrm{pair}(Z_n,B_{n+1})$ and $B_{n+1}$ has been translated into $\{1,\dots,t\}$, the harmonic sum obeys
$$
H(Z_{n+1})=H(Z_n)+\sum_{b\in B_{n+1}}\Bigl(\frac1{b+s_1}+\frac1{b+s_2}+\frac1{b+s_3}\Bigr).
$$
The April computation evaluated the increment by enumerating $B_{n+1}$. The July certificate lower-bounds the increment by an outward-rounded moment expansion. The August steps $Z_{25}$--$Z_{32}$ lower-bound it by Jensen's inequality at the exact mean, in $\mathbb{Q}$.

### 2.4. Even-$p$ Jensen increment

**Proposition 1 (even-$p$ Jensen).** Let $p$ be even, $b=2p-1$, and let $B=B(p,q,r)$ be nonempty. Complementing digits by $d\mapsto p-1-d$ preserves $T_p$ and sends a raw block value $v$ to $(b^q-1)/2-v$. Consequently the mean raw value on the level is
$$
\mathbb{E}[v]=\frac{b^q-1}{4}.
$$
This mean identity was checked by complete enumeration on the slice $p=8$, $q=4$, $r=6$ ($n=224$), where both sides equal $12656$. After translating $B$ so that its minimum is $1$, write $\ell$ for the raw minimum and $\mathrm{off}=\ell-1$, and set
$$
\mu=\frac{b^q-1}{4}-\mathrm{off}.
$$
The map $x\mapsto 1/x$ is convex on $(0,\infty)$. Jensen's inequality therefore gives, for each shift $S>0$,
$$
\sum_{v\in B}\frac1{S+v}\ge\frac{|B|}{S+\mathbb{E}[v]}=\frac{n}{S+\mu},
$$
where $n=|B|$ and the expectation is taken after the same translation. Applying the inequality to $S\in\{s_1,s_2,s_3\}$ produces the exact rational lower bound
$$
\Delta H\ge n\sum_{j=1}^{3}\frac1{s_j+\mu}\in\mathbb{Q}.
$$
No floating-point value is used in this arithmetic.

The hypothesis that $p$ is even is essential for the complement symmetry as stated. Odd $p$ is not used in $Z_{25}$--$Z_{32}$. Lemma 1 itself does not require even $p$.

---

## 3. Computational implementation, $Z_0$--$Z_{13}$

This section is the April 2026 computational record, condensed. It is the basis of Theorem 1 below and is not superseded by later interval or Jensen bounds.

### 3.1. Block sequence through $Z_{11}$

The seed $Z_0$ is the standard greedy $3$-AP-free set
$$
G_3=\{n\in\mathbb{N}^+:\text{the base-$3$ digits of $n-1$ lie in $\{0,1\}$}\},
$$
taking those elements that are at most $21{,}523{,}361$ ($65{,}536$ nodes). Subsequent blocks and node counts are as follows.

| Step | Block | Nodes |
|---|---|---|
| $Z_0$ | $G_3$, elements $\le 21{,}523{,}361$ | $65{,}536$ |
| $Z_1$ | $B(4,9,5)$ | $64{,}512$ |
| $Z_2$ | $B(4,10,5)$ | $258{,}048$ |
| $Z_3$ | $B(6,9,12)$ | $1{,}053{,}696$ |
| $Z_4$ | $B(6,10,13)$ | $5{,}959{,}680$ |
| $Z_5$ | $B(6,11,15)$ | $34{,}174{,}976$ |
| $Z_6$ | $B(6,12,16)$ | $197{,}345{,}280$ |
| $Z_7$ | $B(6,13,17)$ | $1{,}139{,}294{,}208$ |
| $Z_8$ | $B(6,14,18)$ | $6{,}578{,}044{,}928$ |
| $Z_9$ | $B(6,15,20)$ | $38{,}260{,}604{,}928$ |
| $Z_{10}$ | $B(6,16,21)$ | $222{,}697{,}619{,}456$ |
| $Z_{11}$ | $B(6,17,22)$ | $1{,}293{,}635{,}551{,}232$ |

For $n\ge 3$ the $p=6$ radius follows $r_n=\lfloor 4(n+6)/3\rfloor$ with $r_5=15$ (Wróblewski 1984).

### 3.2. Overflow hazards and the C kernel

Three numerical hazards arise at $Z_{12}$ and beyond and do not affect $Z_0$--$Z_{11}$. At $Z_{12}$ the shifts $s_2\approx 1.61\times 10^{19}$ and $s_3\approx 2.17\times 10^{19}$ exceed the $64$-bit signed maximum $9.22\times 10^{18}$. All shift and $z_{\max}$ arithmetic is performed in Python arbitrary-precision integers; shifts are passed to the C kernel as decimal strings and parsed with `strtod()`. Node values at $Z_{13}$ reach approximately $3\times 10^{19}$, beyond exact double representation ($2^{53}\approx 9\times 10^{15}$) and beyond $64$-bit `long`. Internal C arithmetic uses `unsigned __int128`, with a cast to `double` deferred to the final $1.0/(v+s)$ step. With $12$ OpenMP threads, each accumulates a thread-local Kahan sum; the final merge introduces at most approximately $1.6\times 10^{-22}$ absolute error, which is negligible at $10$ decimal places.

Core enumeration (simplified):

```
void go(int pos, int rem, unsigned __int128 val,
        double *H, double *kc, unsigned __int128 *cnt) {
    if (pos == Q) {
        if (rem == 0) {
            (*cnt)++;
            double v = (double)val;    /* sole cast point */
            double x = 1.0/(v+S1)+1.0/(v+S2)+1.0/(v+S3) - *kc;
            double t = *H + x;
            *kc = (t - *H) - x;       /* Kahan compensation */
            *H = t;
        }
        return;
    }
    if (rem > (Q-pos)*MAX_W) return;
    for (int d = 0; d < P; d++) {
        if (Tv[d] > rem) continue;
        go(pos+1, rem-Tv[d],
           val + (unsigned __int128)d * bpow[pos], H, kc, cnt);
    }
}
```

Shifts `S1`, `S2`, and `S3` are read via `strtod()`. `unsigned __int128` is available on GCC $\ge 4.6$ and Clang $\ge 3.1$ on standard $64$-bit platforms.

### 3.3. Floating-point accuracy at $Z_{11}$ and the interval certificate (corrected in v2.1)

Versions 1.0 and 2.0 bounded the floating-point error of the $Z_{11}$ step by $3\varepsilon N\max|t_i|\approx 2.85\times 10^{-21}$, with $N\approx 3.88\times 10^{12}$ additions and $\max|t_i|\approx 2.20\times 10^{-18}$. That formula is not a valid bound for floating-point summation: the rounding error of each addition is proportional to the running partial sum, not to the size of the term being added. The standard bound for recursive summation of $n$ terms is
$$
|E_n|\le\gamma_{n-1}\sum_{i=1}^{n}|x_i|,\qquad \gamma_{n-1}=\frac{(n-1)u}{1-(n-1)u}\approx (n-1)u,
$$
where $u=2^{-53}$ is the unit roundoff (Higham 2002, §4.2, bound (4.4)). For the $Z_{11}$ step, $n-1\approx 3.88\times 10^{12}$ and the terms sum to the step gain, about $3.70\times 10^{-6}$, so this bound is about $1.6\times 10^{-9}$. That supports $H(Z_{11})>3.00849$, but not all ten printed digits of $3.0084928720$. The kernel's per-thread Kahan compensation has a smaller worst-case bound, $(2u+O(nu^2))\sum_i|x_i|$ (Higham 2002, §4.3), but the denominator rounding, the thread merge and the accumulation of $H$ across steps were not given a complete written analysis, so this version does not rely on it.

The ten printed digits are certified instead by exact integer arithmetic. The 24 July 2026 certificate `f3_certificate.json` contains, under `raw_chain`, the un-normalized chain of the April computation: the same seed, blocks, shifts and node counts, and values that agree with the April table in §3.4 to every printed digit. Its step `Z11` records the integer endpoints
$$
\mathtt{cum\_lo\_int}=30084928720217740271996163865657182004922,
$$
$$
\mathtt{cum\_hi\_int}=30084928720217740272054418603155924906812,
$$
read at scale $10^{40}$, so that
$$
3.0084928720217740271996<H(Z_{11})<3.0084928720217740272055.
$$
These endpoints were rechecked for v2.1 by a separately written exact-integer program, included as
`recheck_f3_raw_chain_Z11.py`. For each of $Z_1,\dots,Z_{11}$ it recomputes the node count and the exact power sums of the block by digit dynamic programming, recomputes the shifts and terminal maxima from the pairing formulas of §2.2, and encloses the increment between two rationals using the exact Taylor identity for $1/(S+v)$ with an explicit remainder. Every count, shift and maximum equals the certificate's integer, and at every step the program's enclosure, of width below $10^{-30}$, lies inside the certificate interval.

### 3.4. Verification protocol and streamed results

At $Z_{12}$, the first step requiring overflow safeguards, two independent implementations (single-threaded and $12$-core OpenMP) were required to agree on the exact node count $7{,}563{,}706{,}368{,}000$ and on $H=3.0084948386\pm 10^{-8}$ before continuation. Node-count agreement rules out branch-dropping; agreement in $H$ rules out silent overflow.

| Step | $H$ | Gain | Nodes | Gain ratio |
|---|---|---|---|---|
| $Z_0$ | $3.0042100$ | — | $65{,}536$ | — |
| $Z_1$ | $3.0062834$ | $+0.0020734$ | $64{,}512$ | — |
| $Z_2$ | $3.0072915$ | $+0.0010082$ | $258{,}048$ | $0.4864$ |
| $Z_3$ | $3.0078115$ | $+0.0005199$ | $1{,}053{,}696$ | $0.5156$ |
| $Z_4$ | $3.0081327$ | $+0.0003212$ | $5{,}959{,}680$ | $0.6178$ |
| $Z_5$ | $3.0083053$ | $+0.0001727$ | $34{,}174{,}976$ | $0.5376$ |
| $Z_6$ | $3.0083962$ | $+0.0000909$ | $197{,}345{,}280$ | $0.5261$ |
| $Z_7$ | $3.0084439$ | $+0.0000477$ | $1{,}139{,}294{,}208$ | $0.5247$ |
| $Z_8$ | $3.0084689$ | $+0.0000250$ | $6{,}578{,}044{,}928$ | $0.5249$ |
| $Z_9$ | $3.0084822$ | $+0.0000132$ | $38{,}260{,}604{,}928$ | $0.5296$ |
| $Z_{10}$ | $3.0084892$ | $+0.0000070$ | $222{,}697{,}619{,}456$ | $0.5306$ |
| $Z_{11}$ | $3.0084928720$ | $+0.0000037$ | $1{,}293{,}635{,}551{,}232$ | $0.5312$ |
| $Z_{12}$ | $3.0084948386$ | $+0.0000020$ | $7{,}563{,}706{,}368{,}000$ | $0.5317$ |
| $Z_{13}$ | $3.0084958842$ | $+0.0000010$ | $44{,}239{,}186{,}034{,}688$ | $0.5317$ |

The bound $f(3)\ge 3.0084928720$ is established at $Z_{11}$. Steps $Z_{12}$ and $Z_{13}$ are supporting computations. The April text noted that the $p=6$ gain ratio had stabilized near $0.5317$ and recorded the geometric extrapolation $H_\infty\approx H(Z_{11})+g_{12}/(1-0.5317)\approx 3.0084970$ as a ceiling for that $p=6$ schedule, not as an upper bound on $f(3)$. The later adaptive chain uses larger even $p$ and is not constrained by that $p=6$ figure.

Wall times on an Apple MacBook Pro (Apple M3, $12$-core OpenMP): $Z_{11}$ $6.0$ h (single-threaded C, March 2026); $Z_{12}$ $2.619$ h; $Z_{13}$ $15.1$ h, completed $2026$-$04$-$05$ $02$:$49$:$56$ as recorded in the April text. The $Z_{13}$ checkpoint hash recorded in the April deposit is
`cb371461c83d2a07d6eff58d778c27846dda5f5bda6ac1d8060b80bb08d97da4`.
The streamed $Z_{12}$ gain was $+0.0000019666$; the streamed $Z_{13}$ gain was $+0.0000010455$.


---

## 4. Adaptive extension, $Z_{14}$--$Z_{24}$

Enumeration of $p=6$ blocks becomes impractical past $Z_{13}$. The 24 July 2026 certificate continues the pairing by an interval-certified adaptive schedule: each appended block is a Behrend sphere $B(p,q,r)$ with even $p$ allowed to grow, counts are dual-verified (digit dynamic programming against a generating-function convolution), and endpoints are printed by integer truncation — floor for lowers, ceiling for uppers — never by floating-point division. The chain through $Z_{13}$ in that certificate is a normalized pairing (each block translated so that its minimum is $1$). Those $12$-decimal cumulative lowers are a separate computation from the April IEEE table in §3 and are not a replacement of it. From $Z_{14}$ onward the certificate is the record used here.

### 4.1. Compact Jensen check from the published $Z_{11}$ value

The same certificate records a compact, hand-auditable increment from the published April value $3.0084928720$, using exact-rational Jensen bounds on three blocks:

| Block | Count | Gain lower bound |
|---|---|---|
| $B(6,18,24)$ | $7{,}563{,}706{,}368{,}000$ | $1.9426354533\times 10^{-6}$ |
| $B(6,19,25)$ | $44{,}239{,}186{,}034{,}688$ | $1.0329304755\times 10^{-6}$ |
| $B(28,12,372)$ | $905{,}700{,}370{,}477{,}056$ | $1.7427784961\times 10^{-6}$ |

This is Certificate Theorem 1: $f(3)\ge 3.0084975903$. It is an intermediate check, not the headline of the adaptive chain.

### 4.2. Interval-certified adaptive chain $Z_{14}$--$Z_{23}$

The following schedule is copied from the per-step integer certificate. Every listed count is dual-verified. Cumulative lowers are the certificate's $12$-decimal floor truncations.

| Step | Block | Count | $\mathrm{cum\_lower}$ ($12$ d.p.) |
|---|---|---|---|
| $Z_{14}$ | $B(28,12,372)$ | $905{,}700{,}370{,}477{,}056$ | $3.008497699557$ |
| $Z_{15}$ | $B(36,12,633)$ | $11{,}213{,}058{,}566{,}356{,}992$ | $3.008498838757$ |
| $Z_{16}$ | $B(44,12,930)$ | $83{,}324{,}249{,}853{,}149{,}184$ | $3.008499492524$ |
| $Z_{17}$ | $B(52,12,1320)$ | $442{,}756{,}477{,}229{,}973{,}504$ | $3.008499872235$ |
| $Z_{18}$ | $B(44,13,1026)$ | $3{,}525{,}553{,}663{,}296{,}258{,}048$ | $3.008500179465$ |
| $Z_{19}$ | $B(52,13,1431)$ | $22{,}112{,}064{,}204{,}648{,}570{,}880$ | $3.008500384418$ |
| $Z_{20}$ | $B(44,14,1104)$ | $149{,}432{,}474{,}571{,}740{,}086{,}272$ | $3.008500529887$ |
| $Z_{21}$ | $B(52,14,1531)$ | $1{,}108{,}124{,}557{,}322{,}905{,}321{,}472$ | $3.008500634222$ |
| $Z_{22}$ | $B(60,14,2052)$ | $6{,}171{,}384{,}832{,}138{,}164{,}387{,}840$ | $3.008500699504$ |
| $Z_{23}$ | $B(52,15,1654)$ | $55{,}717{,}204{,}865{,}228{,}008{,}488{,}960$ | $3.008500752707$ |

This is Certificate Theorem 2:
$$f(3)\ge 3.008500752707.$$
Assertions recorded as active at every step of that certificate: dual independent counts; stratified zeroth moments equal to the count; positive expansion centres; the even-$p$ symmetry lemma. The pairing shifts and terminal maxima are stored as exact integers in the certificate; they are omitted from the body.

Already at $Z_{14}$ the $12$-decimal lower $3.008497699557$ lies above the April $p=6$ geometric ceiling $3.0084970$. That is the expected behaviour once $p$ is allowed to grow; it does not affect the April $Z_{11}$ theorem.

### 4.3. The $Z_{24}$ checkpoint

The $29$ August 2026 analytic-extension packet continues from a $Z_{24}$ checkpoint, not from a $Z_{24}$ Jensen JSON file. There is no `Z24_jensen.json` in the packet, and none is claimed.

The checkpoint is an outward-rounded moment-certificate state consumed as exact integers by the verifier `verify_frontier.py`:

- block $B(64,15,2512)$;
- terminal maximum
  $$z=151034783145739756303329159115181;$$
- integer lower endpoint
  $$\ell_{24}=30085007914684292896021976970576819728782,$$
  used as the rational $\ell_{24}/10^{40}$;
- machine-interval lower, $15$ decimal places,
  $$H\ge 3.008500791468429.$$

The $15$-decimal figure is the packet's published truncation of that rational. The theorem in §6 uses the integer pair $(\ell_{24},z)$, not a reconstructed floating-point $H$. The step from $Z_{23}$ to $Z_{24}$ is part of the moment-certificate chain; it is not one of the eight exact-rational Jensen steps.

---

## 5. Analytic Jensen extension, $Z_{25}$--$Z_{32}$

### 5.1. The eight even-$p$ blocks

From the $Z_{24}$ integers the packet appends eight explicit even-$p$ sphere blocks, each paired by Lemma 2 and lower-bounded by Proposition 1:

| Step | Block |
|---|---|
| $Z_{25}$ | $B(80,15,3910)$ |
| $Z_{26}$ | $B(98,15,5878)$ |
| $Z_{27}$ | $B(122,15,9151)$ |
| $Z_{28}$ | $B(108,16,7633)$ |
| $Z_{29}$ | $B(132,16,11464)$ |
| $Z_{30}$ | $B(164,16,17779)$ |
| $Z_{31}$ | $B(144,17,14536)$ |
| $Z_{32}$ | $B(172,17,20803)$ |

All eight values of $p$ are even, so the complement-symmetry mean of Proposition 1 applies. For each step the verifier recomputes the exact count and extrema tables, forms
$$
\mu=\frac{b^q-1}{4}-(\ell-1),\qquad
\mathrm{gain}=n\sum_{j=1}^{3}\frac1{s_j+\mu}\in\mathbb{Q},
$$
and checks the stored numerator and denominator against the corresponding `Z*_jensen.json` record. The new terminal maximum is the pairing formula $z\leftarrow 3m+5t+z+4$. No floating-point value is used in this arithmetic.

Exact node counts stored in those JSON records (and rechecked by the verifier) are collected in the short appendix. The exact rational gains are large fractions; they are stored as `gain_num` / `gain_den` in the packet and are not restated here.

### 5.2. Truncated bound and increment

Starting from $H\leftarrow \ell_{24}/10^{40}$ and adding the eight exact rational gains, the verifier downward-truncates the resulting rational to $18$ decimal places. The packet, and an independent recomputation on $2026$-$08$-$29$, both print
```
PASS
f(3) >= 3.008500858304852623
```
That $18$-place string is the new truncated lower bound. The increment from the $Z_{24}$ $15$-decimal checkpoint to this truncation is
$$
3.008500858304852623-3.008500791468429=6.6836423623\times 10^{-8},
$$
as printed by `z32_increment.py`.

### 5.3. How the verifier is run

From the unpacked analytic-extension directory,
```
python3 verify_frontier.py
```
The script imports `tables` from `fastscan.py`, reads each `Z*_jensen.json` for $k=25,\dots,32$, and asserts equality of count, block minimum, raw maximum, gain numerator and denominator, and the new $z$. It then asserts that the $18$-place truncation equals `3.008500858304852623`. A run in the preparation of this revision reproduced `PASS` and that string.

The block schedule was obtained by local/IMR-style continuation screening over scale-compatible $(p,q,r)$ families, with limited lookahead. That sentence records a search method. The mathematical claim uses only the eight explicit blocks, Lemmas 1 and 2, Proposition 1, and the $Z_{24}$ integers.

### 5.4. Claim boundary

The packet README states the boundary, which this paper adopts without weakening or expanding:

> The number is a finite-construction certificate, not a proof that this schedule is globally optimal. The block search used local/IMR-style continuation screening and limited lookahead over scale-compatible $(p,q,r)$ families. The mathematical claim still rests on the same two construction lemmas as the $Z_{14}$--$Z_{23}$ chain: AP-freeness of $B(p,q,r)$, and the generalized Wróblewski pairing lemma for arbitrary finite $3$-AP-free blocks.

No result of that screening is imported beyond the eight explicit blocks listed above.

---

## 6. Mixed-radix extension (December 2026)

This section is new in version 3.0. It replaces the single-radix blocks of §§2–5 by blocks whose digit positions carry different radices and centres, and replaces the pairing chain by the window-separation gluing of Kiichi, Shiori and Rin (2026, Theorem 3.1). The head is the same.

### 6.1. Mixed-radix blocks

Let $D=((p_0,c_0),\dots,(p_{q-1},c_{q-1}))$ be a list of integer pairs with $p_i\ge 2$ and $0\le c_i<p_i$, listed from the least significant position. Put $b_i=2p_i-1$, $w_0=1$, $w_{i+1}=w_ib_i$, and
$$
Q_i(d)=\frac{(d-c_i)(d-c_i-1)}{2}\qquad(0\le d<p_i),
$$
which is a non-negative integer. For $r\ge 0$ define
$$
T(D,r)=\Bigl\{\sum_{i<q}d_iw_i:\ 0\le d_i<p_i,\ \sum_{i<q}Q_i(d_i)=r\Bigr\}.
$$
With $p_i=p$ and $c_i=\lfloor(p-1)/2\rfloor$ for all $i$ this is $B(p,q,r)$ of §2.1, since then $Q_i=T_p$. For even $p$ the witness below uses $c=p/2-1$ (the symmetric centre, so $Q=T_p$); for odd $p$ it uses $c=(p-3)/2$, one step left of $T_p$'s centre.

**Lemma 1M (mixed-radix block AP-free).** $T(D,r)$ contains no $3$-term arithmetic progression.

*Proof.* Every integer $n$ with $0\le n<w_q$ has a unique expansion $n=\sum_i n_iw_i$ with $0\le n_i<b_i$. If $x,y,z\in T(D,r)$ and $x+z=2y$, then $x_i+z_i\le 2p_i-2<b_i$ and $2y_i\le 2p_i-2<b_i$, so both sides are already in that form and $x_i+z_i=2y_i$ for every $i$. As in Lemma 1, the linear terms cancel: $Q_i(x_i)+Q_i(z_i)-2Q_i(y_i)=(x_i-z_i)^2/4$, whatever $c_i$ is. Summing over $i$, the left side is $r+r-2r=0$, so $x_i=z_i$ for all $i$, and $x=y=z$. $\square$

Kiichi, Shiori and Rin note the same independence from the centre for $B(p,q,r)$. We did not find the mixed-radix form stated elsewhere. We claim nothing for it beyond that, since it is an elementary generalization.

Each block is used zero-shifted: $T_0=T(D,r)-\min T(D,r)\subseteq[0,t]$, with $t=\max T(D,r)-\min T(D,r)$. Counts, minima and maxima are computed exactly by a digit dynamic program over the partial weight $\sum Q_i$.

### 6.2. Gluing by window separation

**Theorem (window separation; Kiichi, Shiori and Rin 2026, Theorem 3.1).** Let $A_m\subseteq[l_m,r_m]$ ($m\in I$) be $3$-AP-free. If for all $(i,j,k)\in I^3$ with $\neg(i=j=k)$
$$
[l_i+l_k,\ r_i+r_k]\cap[2l_j,\ 2r_j]=\emptyset,\tag{W}
$$
then $\bigcup_m A_m$ is $3$-AP-free.

The proof is one line: if $x\in A_i$, $z\in A_k$, $y\in A_j$ and $x+z=2y$, then (W) forces $i=j=k$. It is formalized in Lean by those authors (`APFree.WindowSeparation.apfree_iUnion_of_separated`). It is not formalized here. Instead, (W) is checked in exact integers for the actual windows of every stage, as follows.

Let $Z\subseteq[1,z]$ be the current set, $z=\max Z$, and let $T_0\subseteq[0,t]$ be the next block. A stage appends translates $a_m+T_0$:

* $M=3$: with $m=\max(z,t)$, $(a_1,a_2,a_3)=(m+z+1,\ 3m+2t+z+3,\ 3m+4t+z+4)$. These are the pairing shifts of §2.2.
* $M=1$: $a_1=\max(2z,\ z+t+1)$.

For $M=1$, (W) on the windows $[1,z]$ and $[a,a+t]$ holds exactly when $a\ge 2z$ and $a\ge z+t+1$. The lower end $1$ of the old window is what allows $a=2z$. Kiichi et al. use $\max(2z,z+t)+1$ with the window $[0,z]$. The verifier checks (W) over all $(M+1)^3$ index triples at every stage, using the windows $[1,z]$ and $[a_m,a_m+t]$. A negative-control test confirms that the checker accepts an $M=1$ offset exactly when $a\ge\max(2z,z+t+1)$ (all $3\le z<40$, $1\le t<40$), and accepts the $M=3$ offsets for all $1\le z<60$, $0\le t<60$.

### 6.3. The twenty-stage chain

The head is $Z_0=\{1+\sum_{i<16}e_i3^i:e_i\in\{0,1\}\}$: $|Z_0|=65{,}536$, $\max Z_0=21{,}523{,}361$, and
$$
3.004209955304941726135878\ldots\le H(Z_0)\le 3.004209955304941726135878\ldots
$$
(per-term floor and ceiling at scale $10^{60}$). This is Wróblewski's head and the head of Kiichi et al. Stage $0$ uses $M=3$ with the block $T((4,1)^9,5)$ (that is, $B(4,9,5)$, which has the same cardinality $64{,}512$ as Wróblewski's $B(4,9,4)$). Stages $1$–$19$ use $M=1$. The full list of digit specifications, levels, cardinalities, spans, offsets and certified cumulative lower bounds is in Appendix B, and in machine-readable form in `witness_stages_0_19.json` and `certificate_stages_0_19_K96.json`. Write $Y_n$ for the set after stage $n$.

### 6.4. Exact certification of the harmonic sum

For a block with zero-shifted elements $u\in T_0\subseteq[0,t]$ placed at offset $a>t$, put $D_k=\sum_{u\in T_0}u^k$. The digit dynamic program computes the raw power sums $\sum v^k$ ($k\le K$) as exact integers by binomial convolution, and they are shifted to $D_k$ exactly. For even $K$ the identity
$$
\frac1{a+u}=\sum_{k<K}\frac{(-u)^k}{a^{k+1}}+\frac{u^K}{a^K(a+u)}
$$
gives
$$
\sum_{k<K}\frac{(-1)^kD_k}{a^{k+1}}+\frac{D_K}{a^K(a+t)}\ \le\ \sum_{u\in T_0}\frac1{a+u}\ \le\ \sum_{k<K}\frac{(-1)^kD_k}{a^{k+1}}+\frac{D_K}{a^{K+1}}.
$$
Both ends are exact rationals and are rounded outward to scale $10^{60}$: the lower end of every block, and every head term $1/n$, is replaced by $\lfloor 10^{60}x\rfloor/10^{60}$, so the accumulated lower bound is a sum of floors and never exceeds the true sum; the stated bound is a further downward truncation to $19$ decimals. With $K=96$ the enclosure of $H(Y_{19})$ has width $4.16\times10^{-33}$. This is the same expansion as `recheck_f3_raw_chain_Z11.py` (§3.3), applied to mixed-radix blocks. No floating-point value is used.

Cross-checks, all run on 7 December 2026:

1. **Parameters.** For all twenty stages, the recomputed cardinality, block minimum, block maximum and first offset equal the values printed in the Gemini session report.
2. **Enumeration.** `crosscheck_enumerate.py` builds $Y_0,\dots,Y_3$ element by element and sums $1/n$ with per-term floor and ceiling at scale $10^{60}$. Each enumerated enclosure lies inside the moment enclosure.
3. **Exhaustive $3$-AP search.** `ap3_bruteforce.c` tests every pair $x<w$ of equal parity in $Y_3$ for $(x+w)/2\in Y_3$: $|Y_3|=2{,}215{,}936$, $1{,}227{,}591{,}981{,}056$ pairs, zero progressions (also $Y_1$: $517{,}120$ elements, zero).
4. **Miniatures.** `miniature_selftest.py` brute-forces $196$ random mixed-radix blocks and $200$ random three-stage miniature chains built by the same rules: all are $3$-AP-free.
5. **Comparison with the session's printed values.** At every stage our certified lower bound is at least the cumulative lower bound printed in the session report; at stage 19 the excess is $1.246\times10^{-7}$. The session used the prefix-leaf bracket of Kiichi et al. (§6.1 of their manuscript), in which each prefix of the top digits contributes $\mathrm{cnt}/(a+P+R)$ with $R$ the largest tail, which is a valid but looser lower bound. `prefix_bracket_compare.py` re-implements that bracket with the same leaf count at every stage ($324$ at stage 19); it reproduces the session's printed floors to within $9\times10^{-10}$ at every stage (a small residual we have not traced) and lies $1.238\times10^{-7}$ below our exact enclosure at stage 19. The difference is therefore the looseness of the prefix bracket, not a change in the set.

### 6.5. Provenance and claim boundary

The digit specifications and levels of the twenty stages were produced in a Google Gemini session run by the author on 5 December 2026 (a mixed-radix variant of the Kiichi–Shiori–Rin dynamic program, as described in that session's report). They were transcribed from the report's stage table into `witness_stages_0_19.json`. Nothing else from that session is used. In particular:

* That report also describes longer schedules (111, 113 and 160 stages) with higher claimed bounds. Their stage data after stage 19 are not in the report and were not available to this version. **Those bounds are not stated, claimed or checked here.**
* The report's statements about other literature, the lefttosolve.com platform, integer-programming tests of the head, and ablations are not used here.
* The schedule is not claimed to be optimal. Theorem 4 rests only on Lemma 1M, the window-separation theorem, and the exact computations above.

**Formal status.** Theorem 4 is **not** formalized in Lean 4 or any other proof assistant. The Lean-checked bound of Kiichi, Shiori and Rin ($f(3)\ge3.0085385$) remains the strongest machine-checked bound we know of.

---

## 7. Theorems

**Theorem 4 (December 2026; mixed-radix chain).**
$$f(3)\ge 3.0085748053179328135.$$

*Proof.* $Z_0=1+B(2,16,0)$ is $3$-AP-free (Lemma 1 with $p=2$, translated by $1$). Each block $T(D,r)$ of Appendix B is $3$-AP-free by Lemma 1M, and so is each translate. At every stage the windows $[1,z]$ and $[a_m,a_m+t]$ satisfy (W), as checked in exact integers by `verify_mixed_radix_stages.py`. So by induction and the window-separation theorem, $Y_{19}$ is a finite $3$-AP-free subset of $\mathbb{N}^+$. By §6.4,
$$3.008574805317932813586988815674\ldots\le H(Y_{19}),$$
with the lower end an exact rational rounded down at scale $10^{60}$. Truncation to $19$ decimals gives the statement. $\square$

At stage $15$ the same certificate gives $H(Y_{15})\ge 3.0085456657269606354$, already above $3.008538522178115$.

Theorem 4 is unconditional, in the sense that it uses no checkpoint integer that is not recomputed. It does depend on the correctness of the verifier programs, and on the window-separation theorem as proved by Kiichi, Shiori and Rin (whose one-line proof is given in §6.2). It is not formalized in Lean 4.

**Theorem 1 (April 2026; retained).**
$$f(3)\ge 3.0084928720.$$

*Proof.* By Lemmas 1 and 2 (equivalently, by the convexity proposition and pairing theorem of the April text), $Z_{11}$ is $3$-AP-free. By §3.3, the exact-integer interval certificate (`f3_certificate.json`, `raw_chain`, step `Z11`) gives
$$H(Z_{11})>3.0084928720217740271996>3.0084928720.$$
Since $Z_{11}$ is a finite $3$-AP-free subset of $\mathbb{N}^+$, $f(3)\ge 3.0084928720$. The April floating-point enumeration, whose node count $1{,}293{,}635{,}551{,}232$ equals the certificate's, agrees with this interval to every printed digit and is retained as a cross-check. $\square$

**Theorem 2 (July 2026 certificate).**
Assume Lemmas 1 and 2, the dual-count and integer-truncation assertions of the 24 July 2026 certificate, and the adaptive schedule of §4.2. Then
$$f(3)\ge 3.008500752707.$$

*Proof.* Each block in the schedule is $3$-AP-free by Lemma 1. Each pairing step is $3$-AP-free by Lemma 2. The certificate's per-step integer lower bounds, truncated downward to $12$ decimal places, accumulate to $3.008500752707$ at $Z_{23}$. That number is therefore a harmonic-sum lower bound for an explicit finite $3$-AP-free set. $\square$

**Theorem 3 (August 2026; analytic Jensen extension).**
Assume:

1. Lemma 1: $B(p,q,r)$ is $3$-AP-free for all integers $p\ge 2$, $q\ge 1$, $r\ge 0$;
2. Lemma 2: $\mathrm{pair}(Z,T)$ is $3$-AP-free whenever $Z$ and $T$ are (Wróblewski 1984, Theorem 1);
3. the $Z_{24}$ outward-rounded moment-certificate checkpoint supplies the exact integers
   $$
   \ell_{24}=30085007914684292896021976970576819728782,
   \qquad
   z_{24}=151034783145739756303329159115181,
   $$
   so that the harmonic sum of the finite $3$-AP-free set at that step satisfies
   $$H_{24}\ge \frac{\ell_{24}}{10^{40}},$$
   after pairing with the block $B(64,15,2512)$;
4. the eight subsequent steps use the even-$p$ blocks of §5.1, and the gain of each step is the exact rational of Proposition 1, computed in $\mathbb{Q}$ and stored as the `gain_num` / `gain_den` pair of the corresponding `Z*_jensen.json`.

Then the resulting finite $3$-AP-free set $Z_{32}$ satisfies
$$H(Z_{32})\ge 3.008500858304852623,$$
the $18$-place downward truncation of the exact rational $H_{24}$ plus the eight Jensen gains. Hence
$$f(3)\ge 3.008500858304852623.$$

*Proof.* The set at the $Z_{24}$ checkpoint is $3$-AP-free by Lemmas 1 and 2 applied along the preceding pairing chain, with the checkpoint integers taken as given in hypothesis 3. Each of $Z_{25},\dots,Z_{32}$ is obtained by pairing with a block listed in hypothesis 4, hence is $3$-AP-free by Lemmas 1 and 2. Proposition 1 supplies, for each of those eight steps, an exact rational lower bound on the harmonic increment. Adding those eight rationals to $\ell_{24}/10^{40}$ produces an exact rational lower bound on $H(Z_{32})$. Downward truncation to $18$ decimal places yields $3.008500858304852623$, as asserted by `verify_frontier.py` and independently reprinted on $2026$-$08$-$29$. $\square$

Theorem 3 is conditional on the $Z_{24}$ integers. Those integers are not derived in this file from a $Z_{24}$ JSON artefact, because no such file is in the packet. The claim remains a finite explicit construction bound.

---

## 8. Reproducibility

**December 2026 mixed-radix certificate (Theorem 4).** The directory `v3_mixed_radix/` of this deposit and of the repository contains `witness_stages_0_19.json` (the stage data), `verify_mixed_radix_stages.py` (the verifier), `certificate_stages_0_19_K96.json` and `verify_K96.out` (its output), `crosscheck_enumerate.py`, `ap3_bruteforce.c` with its outputs, `miniature_selftest.py` with its output, `prefix_bracket_compare.py` with its output, and `SHA256SUMS.txt`. Requirements: Python $3.8$ or later (standard library only) and a C compiler with OpenMP for the optional brute-force check. To recheck Theorem 4 (about 90 s on 8 cores):
```
python3 verify_mixed_radix_stages.py witness_stages_0_19.json 96
```
The last two lines printed are
```
FINAL lower  3.008574805317932813586988815674
FINAL upper  3.008574805317932813586988815674
```
(both ends agree to the 30 printed digits). The optional cross-checks are `python3 crosscheck_enumerate.py 4` followed by `./ap3_bruteforce set_stages_0_3.txt`, which prints `three_APs_found=0`.

**April 2026 computational spine.** The public repository https://github.com/darbybailey/f3-lower-bound/ contains the April spine (`f3_lower_bound.py`, the verified $Z_{13}$ checkpoint `z_state.json`, `DEVNOTES.md`, the version 1.0 PDF and `LICENSE`) together with the version 2 materials: the manuscript source in `paper/`, the July certificate in `certificate/`, the unpacked analytic-extension packet in `z32_packet/`, the changelog, `README.md`, `SHA256SUMS.txt` and `CITATION.cff`. Requirements: Python $3.8$ or later (standard library only) and GCC $\ge 4.6$ or Clang $\ge 3.1$. OpenMP is optional; the two implementations agree at the stated $Z_{12}$ checkpoint. Running `python f3_lower_bound.py` compiles the C kernel, reconstructs the $Z_{11}$ shift chain, and resumes from `z_state.json` when that file is present. The canonical v1 deposit is Zenodo $10.5281/\mathrm{zenodo}.19722202$ (concept $10.5281/\mathrm{zenodo}.19722201$). Version 2.0 is published as version DOI $10.5281/\mathrm{zenodo}.24486265$.

**July 2026 certificate.** The file `F3_CERTIFICATE.txt` (24 July 2026) is the integer record of the normalized chain through $Z_{13}$ and the adaptive chain $Z_{14}$--$Z_{23}$. The file's header names a generating program, `f3_certify.py`; that program is not included in this deposit or in the public repository. The certificate's integers can be checked directly: the $Z_{11}$ interval used in Theorem 1 is rechecked by `recheck_f3_raw_chain_Z11.py` (§3.3, included in this deposit and in the repository under `checks/`), and the $12$-decimal lowers in §4.2 are copied from the certificate. The adaptive steps $Z_{14}$--$Z_{23}$ behind Theorem 2 have not been recomputed by a separately written program for this version.

**August 2026 analytic-extension packet.** The packet `f3_lower_frontier_Z32_2026-08-29.zip` has SHA-256
```
120aa0b44fb90065364ec5c533265b1ad9c19c71af8f973396c788726f1d1a86
```
It contains `verify_frontier.py`, `fastscan.py`, `cert_jensen_one.py`, `frontier_summary.json`, `Z25_jensen.json` through `Z32_jensen.json`, and a README. It does not contain a $Z_{24}$ JSON file; `verify_frontier.py` hard-codes $\ell_{24}$ and $z_{24}$. To recheck Theorem 3:
```
python3 verify_frontier.py
```
Expected output:
```
PASS
f(3) >= 3.008500858304852623
```
A supporting increment check, `z32_increment.py`, prints $Z_{32}-Z_{24}=6.6836423623\times 10^{-8}$ from the published truncations. The block-identity and pairing-interval audits used in §2 live with the same date stamp and printed `PASS` on the recorded runs (`T_p` identity on $20136$ triples; pairing hull, zero fail flags).

Version 2.0 was published as version DOI $10.5281/\mathrm{zenodo}.24486265$, a new version of $10.5281/\mathrm{zenodo}.19722202$ under the concept DOI $10.5281/\mathrm{zenodo}.19722201$. This version 3.0 is a further new version under the same concept DOI. It supersedes the unpublished v2.1 corrections, whose text it contains. The analytic-extension packet and the July certificate files are attached to the Zenodo record. The public GitHub default branch holds the $Z_{14}$--$Z_{32}$ materials in `certificate/` and `z32_packet/`.

---

## 9. Prior work

Wróblewski (1984) established $f(3)\ge 3.00849$ using the identical pairing construction on an ODRA 1305 mainframe. The April 2026 version of the present paper extended the $p=6$ computation through $Z_{13}$, added the overflow safeguards required at $Z_{12}$ and beyond, and certified $f(3)\ge 3.0084928720$ at $Z_{11}$. That version is the canonical public record: DOI $10.5281/\mathrm{zenodo}.19722202$.

Walker (2022, rev. 2025, §4) ran a branch-and-bound search over $3$-free digit sets modulo $b$ for every base $b\le 158$, looking for Kempner sets whose harmonic sum exceeds that of the greedy set $G_3$; for $159\le b\le 400$ the search added heuristic pruning (an asserted upper bound on the size of the digit set, and for $317\le b\le 400$ also a bounded number of deviations from a greedy construction). None of these searches found a Kempner set beating $G_3$. Walker does not describe the searches as exhaustive. Wróblewski's construction uses Behrend sphere blocks with level-set constraints on digit sums; Kempner sets restrict digit membership. The two approaches are structurally distinct.

On the upper-bound side, there has been substantial recent progress on $3$-term progression-free sets. Bloom and Sisask (2020) proved quantitative density bounds on $3$-AP-free sets that imply $f(3)<\infty$. Kelley and Meka (2023) obtained substantially stronger quantitative bounds. Bloom and Sisask (2023) gave an exposition and refinement of the Kelley–Meka method. Raghavan (2026) further improved the exponent to $1/6$ up to a $\log\log N$ factor. These works concern upper bounds for $r_3(N)$, not explicit numerical upper bounds for the harmonic sum $f(3)$. To the author's knowledge, no explicit numerical upper bound for $f(3)$ has yet been published.

Kiichi, Shiori and Rin (manuscript of 3 October 2026; posted to the erdosproblems.com thread for problem #169 on 26 September 2026) gave an explicit $3$-AP-free set with $\sum1/a>3.0085385$, machine-checked in Lean 4.33.1 with Mathlib using only the standard axioms. The finer value $3.008538522178115$ is from exact integer arithmetic outside Lean. Their set uses Wróblewski's head and blocks, the window-separation theorem quoted in §6.2, placements with one, two or three translates per stage, and a dynamic program over logarithmic scale to choose 84 stages (160 blocks). Its Lean bundle is dated 1 October 2026 (`principia-src-2026-10-01.tar.gz`). That result predates version 2.0 of this paper and exceeds its Theorem 3. Version 2.0 did not cite it, and that omission is corrected here.

**Chronology.** Version 1.0 of this paper ($f(3)\ge 3.0084928720$, DOI 10.5281/zenodo.19722202) was published on Zenodo on 24 April 2026. Kiichi, Shiori and Rin first posted $f(3)\ge 3.0085385$ on 26 September 2026 (Lean bundle dated 1 October 2026, manuscript dated 3 October 2026). Version 2.0 ($f(3)\ge 3.008500858304852623$, DOI 10.5281/zenodo.24486265) was deposited on 24 November 2026 (UTC); its packet is dated 29 August 2026 and its record's publication-date field reads 29 August 2026, but it was not public before 24 November 2026. Version 3.0 (Theorem 4) exceeds the Kiichi–Shiori–Rin bound in exact arithmetic and is not Lean-checked. Their manuscript does not cite the April 2026 version of this paper either. Theorem 4 uses their gluing theorem and the $M=3$ placement, and changes the blocks to the mixed-radix form of §6.1.

The best explicit lower bound prior to the April 2026 computation remained Wróblewski's construction. The April theorem improved the printed digits to $3.0084928720$. Version 2 recorded a longer explicit chain of the same pairing type. Version 3.0 adds the mixed-radix chain of §6. All of these are finite-construction statements.

Behrend (1946) is the classical source of the sphere-in-the-box construction of which the blocks $B(p,q,r)$ are a discrete form. Higham (2002) is the reference for the floating-point summation bounds discussed in §3.3.

---

## 10. AI collaboration and validation disclosure

The April 2026 text was developed with the assistance of AI systems from OpenAI, Anthropic, Google, and xAI during March–April 2026, used for editorial feedback, code review discussion, literature cross-checking, and reproducibility review. All long production computations, local reruns, smoke tests, checkpoint validation, and final judgment about the April claims were performed by the author in a local Apple MacBook Pro terminal environment.

The August 2026 analytic extension used Grok (xAI) and Gemini (Google) as advisory tools: for discussion of the even-$p$ Jensen increment, for interval-hull and $T_p$-identity audit scripts, and for editorial comments on claim boundaries. Those systems did not author the lemmas, did not supply unsourced numerical claims, and were not treated as a proof assistant of record. All AI-assisted suggestions in both periods were treated as advisory rather than authoritative.

The November 2026 corrections (v2.1) followed a review of the published records by Claude (Anthropic). The corrected text and the exact-integer recheck program `recheck_f3_raw_chain_Z11.py` were drafted with Grok (xAI) assistance and reviewed by the author.

The author conceived the project, directed the research, and takes full responsibility for the final manuscript and all claims. AI assistance was used during development: Gemini proposed the mixed-radix shifted-center generalization and generated the 20-stage witness specification; Grok assisted with independently implementing the exact-arithmetic verifier and drafting/revising the manuscript text.

The author takes full responsibility for the correctness, wording, and scope of all claims. The recursive pairing construction and the proof of $3$-AP-freeness of the pairing are due to Wróblewski (1984). The April computational implementation, overflow safeguards, floating-point error certificate, and the $Z_{11}$ theorem are the contribution of the first version of this paper. The written general forms of Lemmas 1 and 2, Proposition 1, the recording of the July adaptive certificate, the $Z_{24}$ integer checkpoint, and the exact-rational extension through $Z_{32}$ are the contribution of version 2. The window-separation theorem and the $M=3$ / $M=1$ placement templates used in §6 are due to Kiichi, Shiori and Rin (2026). The mixed-radix blocks, Lemma 1M, the twenty-stage witness and its certificate are the contribution of version 3.0.

Author note. This line of inquiry grew out of the author's prior work in audio signal processing, communications systems, and cybernetics, where questions of structure, resonance, and computational constraint motivated the present investigation.

---

## References

1. Wróblewski, J. (1984). A nonaveraging set of integers with a large sum of reciprocals. *Mathematics of Computation*, 43(167), 261–262. https://doi.org/10.2307/2007580
2. Bloom, T., & Sisask, O. (2020). Breaking the logarithmic barrier in Roth's theorem on arithmetic progressions. arXiv:2007.03528. https://arxiv.org/abs/2007.03528
3. Kelley, Z., & Meka, R. (2023). Strong bounds for 3-progressions. FOCS 2023 Best Paper. arXiv:2302.05537. https://arxiv.org/abs/2302.05537
4. Bloom, T. F., & Sisask, O. (2023). The Kelley–Meka bounds for sets free of three-term arithmetic progressions. *Essential Number Theory*, 2(1), 15–44. https://doi.org/10.2140/ent.2023.2.15 (arXiv:2302.07211)
5. Raghavan, R. (2026). Improved bounds for 3-progressions. arXiv:2603.27045. https://arxiv.org/abs/2603.27045
6. Walker, A. (2022, rev. 2025). Integer sets of large harmonic sum which avoid long arithmetic progressions. arXiv:2203.06045. https://arxiv.org/abs/2203.06045
7. Behrend, F. A. (1946). On sets of integers which contain no three terms in arithmetical progression. *Proceedings of the National Academy of Sciences*, 32(12), 331–332. https://doi.org/10.1073/pnas.32.12.331
8. Higham, N. J. (2002). *Accuracy and Stability of Numerical Algorithms* (2nd ed.). SIAM. https://doi.org/10.1137/1.9780898718027
9. Kiichi, Shiori, & Rin (2026, 3 October). Two explicit sets with large reciprocal sum and no 3-term or 4-term arithmetic progression: $f(3)\ge 3.0085385$ and $f(4)\ge 4.4397534742$ for Erdős problem #169, machine-checked in Lean 4. Manuscript, https://computoergosum.com/principia/papers/erdos169-ap-free-reciprocal-sums.pdf (Lean bundle: https://computoergosum.com/en/principia/lean/index.html)
10. Bloom, T. F. Erdős problem #169. https://www.erdosproblems.com/169

---

## Appendix A. Stored $Z_{25}$--$Z_{32}$ counts

Exact node counts from the packet JSON files, rechecked by `verify_frontier.py`. These integers are not used as floating-point data.

| Step | Block | Count |
|---|---|---|
| $Z_{25}$ | $B(80,15,3910)$ | $15{,}062{,}258{,}981{,}484{,}173{,}320{,}028{,}160$ |
| $Z_{26}$ | $B(98,15,5878)$ | $210{,}685{,}685{,}278{,}136{,}881{,}913{,}856{,}000$ |
| $Z_{27}$ | $B(122,15,9151)$ | $3{,}633{,}095{,}646{,}662{,}660{,}213{,}063{,}024{,}640$ |
| $Z_{28}$ | $B(108,16,7633)$ | $77{,}945{,}839{,}849{,}627{,}820{,}343{,}268{,}737{,}024$ |
| $Z_{29}$ | $B(132,16,11464)$ | $1{,}293{,}410{,}754{,}478{,}786{,}391{,}940{,}445{,}634{,}560$ |
| $Z_{30}$ | $B(164,16,17779)$ | $26{,}990{,}593{,}877{,}393{,}764{,}352{,}384{,}963{,}706{,}880$ |
| $Z_{31}$ | $B(144,17,14536)$ | $610{,}989{,}486{,}686{,}452{,}172{,}948{,}206{,}096{,}744{,}448$ |
| $Z_{32}$ | $B(172,17,20803)$ | $8{,}775{,}434{,}006{,}765{,}867{,}312{,}757{,}618{,}212{,}864{,}000$ |

---

## Appendix B. The twenty-stage mixed-radix witness (Theorem 4)

Digit specifications are listed from the least significant position as $(p,c)^{\text{multiplicity}}$. $|T|$ is the block cardinality, $t$ the span of the zero-shifted block, and the last column is the certified lower bound on $H(Y_n)$, truncated to 16 decimals. Exact integers for every entry are in `certificate_stages_0_19_K96.json`.

| Stage | $M$ | Digits $(p,c)$, LSB first | $r$ | $\lvert T\rvert$ | $H(Y_n)\ge$ |
|---|---|---|---|---|---|
| 0 | 3 | $(4,1)^{9}$ | 5 | 64512 | 3.0062833883129483 |
| 1 | 1 | $(4,1)^{10}$ | 5 | 258048 | 3.0068700547490819 |
| 2 | 1 | $(4,1)^{9}$, $(3,0)^{2}$ | 5 | 559104 | 3.0073166446675528 |
| 3 | 1 | $(6,2)^{8}$, $(7,2)$ | 12 | 1139712 | 3.0076270881582054 |
| 4 | 1 | $(4,1)^{11}$, $(3,0)$ | 6 | 2838528 | 3.0078708171209598 |
| 5 | 1 | $(6,2)^{10}$ | 13 | 5959680 | 3.0080424490906796 |
| 6 | 1 | $(10,4)^{3}$, $(8,3)^{6}$ | 26 | 12418560 | 3.0081648257430474 |
| 7 | 1 | $(6,2)^{10}$, $(5,1)$ | 14 | 28876800 | 3.0082618827980867 |
| 8 | 1 | $(8,3)^{9}$, $(10,4)$ | 26 | 69276672 | 3.0083391488104707 |
| 9 | 1 | $(10,4)^{5}$, $(8,3)^{3}$, $(9,3)$, $(8,3)$ | 32 | 147155968 | 3.0083941295563354 |
| 10 | 1 | $(8,3)^{9}$, $(7,2)^{2}$ | 26 | 352338432 | 3.0084383230468478 |
| 11 | 1 | $(12,5)^{6}$, $(10,4)^{4}$ | 48 | 789660672 | 3.0084712603145716 |
| 12 | 1 | $(14,6)^{2}$, $(12,5)^{8}$ | 60 | 1836051456 | 3.0084969172233748 |
| 13 | 1 | $(14,6)^{9}$, $(12,5)$ | 74 | 4422666240 | 3.0085174645047442 |
| 14 | 1 | $(12,5)^{8}$, $(10,4)^{3}$ | 57 | 10466256896 | 3.0085334399465735 |
| 15 | 1 | $(14,6)^{3}$, $(12,5)^{8}$ | 69 | 23927846912 | 3.0085456657269606 |
| 16 | 1 | $(14,6)^{10}$, $(12,5)$ | 83 | 58587359232 | 3.0085557014816092 |
| 17 | 1 | $(16,7)^{7}$, $(14,6)^{4}$ | 102 | 140981204992 | 3.0085636168070974 |
| 18 | 1 | $(17,7)^{10}$, $(15,6)$ | 126 | 335494966784 | 3.0085698111470002 |
| 19 | 1 | $(20,9)^{3}$, $(18,8)^{8}$ | 153 | 818946523136 | 3.0085748053179328 |

Spans, offsets and maxima (exact integers):

| Stage | $t$ | Offset(s) $a_m$ | $\max Y_n$ |
|---|---|---|---|
| 0 | 20176003 | 43046723, 126445453, 166797460 | 186973463 |
| 1 | 141232022 | 373946926 | 515178948 |
| 2 | 504400079 | 1030357896 | 1534757975 |
| 3 | 1392946204 | 3069515950 | 4462462154 |
| 4 | 4943294448 | 9405756603 | 14349051051 |
| 5 | 12968325778 | 28698102102 | 41666427880 |
| 6 | 39063706413 | 83332855760 | 122396562173 |
| 7 | 116716252621 | 244793124346 | 361509376967 |
| 8 | 365185769866 | 726695146834 | 1091880916700 |
| 9 | 1065493041851 | 2183761833400 | 3249254875251 |
| 10 | 3248437773616 | 6498509750502 | 9746947524118 |
| 11 | 9646064458218 | 19493895048236 | 29139959506454 |
| 12 | 28544261405788 | 58279919012908 | 86824180418696 |
| 13 | 87693447187612 | 174517627606309 | 262211074793921 |
| 14 | 268567174092739 | 530778248886661 | 799345422979400 |
| 15 | 770696536503871 | 1598690845958800 | 2369387382462671 |
| 16 | 2367744770675791 | 4738774764925342 | 7106519535601133 |
| 17 | 7310661728215471 | 14417181263816605 | 21727842992032076 |
| 18 | 22207800444118477 | 43935643436150554 | 66143443880269031 |
| 19 | 66789471809035795 | 132932915689304827 | 199722387498340622 |

---

Correspondence: ORCID 0000-0003-4072-6191\
This version (3.0) DOI: assigned at publication; version 2.0 DOI: 10.5281/zenodo.24486265\
Canonical v1 DOI: 10.5281/zenodo.19722202 (concept 10.5281/zenodo.19722201)\
© 2026 Darby Bailey McDonough. CC BY 4.0.

*v2, August 2026; v2.1 corrections, November 2026; v3.0, December 2026.*
