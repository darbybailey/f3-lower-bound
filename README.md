# f(3) Lower Bound — Improved Computational Results

**Version 3.0 (December 2026, draft; version DOI assigned at publication): f(3) ≥ 3.0085748053179328135**

> McDonough, D. B. (2026). *Improved Computational Lower Bounds for f(3):
> Wróblewski Pairing and Mixed-Radix Behrend Blocks.* Preprint, Version 3.0.
> Concept DOI: [10.5281/zenodo.19722201](https://doi.org/10.5281/zenodo.19722201)
> (this always resolves to the latest version).

Version 3.0 proves **f(3) ≥ 3.0085748053179328135** using an explicit finite
3-AP-free set. The set is Wróblewski's Szekeres head followed by **20 verified
stages** of mixed-radix Behrend blocks, glued by the window-separation condition
(W) of Kiichi, Shiori and Rin (2026).

- **Exact arithmetic.** The harmonic sum is enclosed in exact integer and
  rational arithmetic, rounded down only, to a width of 4.16×10⁻³³. (W) is
  checked in exact integers at all 20 stages.
- **Not formalized in Lean 4.**
- **Prior work.** The previous best bound we know of is Kiichi, Shiori and
  Rin's f(3) ≥ 3.0085385. It is Lean-checked and was first posted on
  26 September 2026, with the manuscript dated 3 October 2026.
- **What else v3.0 contains.** It keeps Theorems 1–3 of the earlier versions
  unchanged and folds in the November 2026 v2.1 corrections (see
  `f3_v2.1_CHANGELOG.md`).

| Version | Bound | Basis | DOI |
|---|---|---|---|
| **3.0** (Dec 2026, draft) | **f(3) ≥ 3.0085748053179328135** | 20-stage mixed-radix chain, exact-integer/rational certificate (`v3_mixed_radix/`); not Lean-formalized | assigned at publication (concept [10.5281/zenodo.19722201](https://doi.org/10.5281/zenodo.19722201)) |
| **2.0** (deposited 2026-11-24) | **f(3) ≥ 3.008500858304852623** | Exact-rational Jensen steps Z₂₅–Z₃₂, conditional on the Z₂₄ checkpoint integers | [10.5281/zenodo.24486265](https://doi.org/10.5281/zenodo.24486265) |
| 2.0, Theorem 2 | f(3) ≥ 3.008500752707 | Interval-certified adaptive chain Z₁₄–Z₂₃ (24 July 2026 certificate) | same Version 2.0 record |
| **1.0** (2026-04-24) | **f(3) ≥ 3.0084928720** | C+Python enumeration at Z₁₁; ten digits certified by the exact-integer interval 3.0084928720217740271996 < H(Z₁₁) < 3.0084928720217740272055 | [10.5281/zenodo.19722202](https://doi.org/10.5281/zenodo.19722202) |

**Earlier versions are preserved unchanged.**

- The Version 1.0 computational spine is untouched.
- These Version 2.0 files are byte-identical to the published v2.0 record:
  - the manuscript source `paper/Improved_Computational_Lower_Bound_f3_v2.md`
  - `f3_v2_CHANGELOG.md`
  - the July certificate in `certificate/`
  - the unpacked Z₃₂ packet in `z32_packet/`
- Version 3.0 is added alongside them: `paper/Improved_Computational_Lower_Bound_f3_v3.0.md`,
  `f3_v3.0_CHANGELOG.md` and `v3_mixed_radix/`.
- The typeset PDFs and the Z₃₂ zip are on the Zenodo records. Their checksums
  are listed below.

---

## Version 3.0: mixed-radix chain (`v3_mixed_radix/`)

Run the checker (Python 3.8+, standard library only, about 90 s on 8 cores):

```bash
cd v3_mixed_radix
python3 verify_mixed_radix_stages.py witness_stages_0_19.json 96
```

The last two lines printed are:

    FINAL lower  3.008574805317932813586988815674
    FINAL upper  3.008574805317932813586988815674

Every stage line shows `params=OK hull=OK condW=OK`.

Optional cross-checks:

```bash
python3 crosscheck_enumerate.py 4          # direct enumeration of stages 0–3; writes set_stages_0_3.txt
gcc -O3 -fopenmp -o ap3_bruteforce ap3_bruteforce.c
./ap3_bruteforce set_stages_0_3.txt        # prints three_APs_found=0 (2,215,936 elements)
python3 miniature_selftest.py              # random miniature blocks and chains, brute-forced
python3 prefix_bracket_compare.py          # the looser prefix bracket, for comparison only
```

Files: `witness_stages_0_19.json` (stage data), `verify_mixed_radix_stages.py`
(checker), `certificate_stages_0_19_K96.json` and `verify_K96.out` (its output),
the cross-check scripts with their outputs, and `SHA256SUMS.txt`.

---

## Repository Layout

```
README.md           This file
LICENSE             MIT License
CITATION.cff        Citation metadata (Version 3.0)
f3_lower_bound.py   v1 main script — construction, verification, and extension
z_state.json        v1 verified Z₁₃ checkpoint (resume without recomputing Z₁₂)
DEVNOTES.md         Engineering history, overflow bugs found and fixed, GCP notes
SHA256SUMS.txt      SHA-256 of every file in this repository, by path
paper/Improved_Computational_Lower_Bound_f3.pdf
                    v1 typeset preprint (unchanged)
paper/Improved_Computational_Lower_Bound_f3_v2.md
                    Version 2.0 manuscript source (unchanged)
paper/Improved_Computational_Lower_Bound_f3_v3.0.md
                    Version 3.0 manuscript source
f3_v2_CHANGELOG.md  Version 2.0 vs 1.0 changelog (byte-identical to the Zenodo file)
f3_v2.1_CHANGELOG.md
                    November 2026 v2.1 corrections (folded into Version 3.0)
f3_v3.0_CHANGELOG.md
                    Version 3.0 changelog
certificate/        24 July 2026 interval certificate (Theorems 1 and 2)
  F3_CERTIFICATE.txt
  f3_certificate.json
checks/             v2.1 independent exact-integer recheck of raw-chain Z₁–Z₁₁
  recheck_f3_raw_chain_Z11.py
  recheck_f3_raw_chain_Z11.out
z32_packet/         August 2026 analytic-extension packet (from the Zenodo zip)
  verify_frontier.py
  fastscan.py
  cert_jensen_one.py
  Z25_jensen.json … Z32_jensen.json
  frontier_summary.json
  README.md
  SHA256SUMS.txt
v3_mixed_radix/     Version 3.0 witness, exact checker, certificate, cross-checks
```

The Version 2.0 record is published: Version DOI
[10.5281/zenodo.24486265](https://zenodo.org/records/24486265), concept DOI
[10.5281/zenodo.19722201](https://zenodo.org/doi/10.5281/zenodo.19722201).
`f3_v2_CHANGELOG.md` is the Version 2.0 file exactly as deposited, so it still
calls that DOI reserved. The corrected wording is in `f3_v2.1_CHANGELOG.md`.

---

## Version 2.0: analytic Jensen extension (Z₂₅–Z₃₂)

Starting from the outward-rounded Z₂₄ moment-certificate integers (block
B(64,15,2512); there is no Z₂₄ JSON file), eight explicit even-p sphere blocks
are appended. Complement symmetry gives the exact mean digit value; Jensen's
inequality gives an exact rational lower bound for all three translated copies.
No floating-point value is used in that theorem arithmetic. The downward-truncated
bound is

    f(3) >= 3.008500858304852623.

Verify with:

```bash
cd z32_packet
python3 verify_frontier.py
```

A successful run prints `PASS` and `f(3) >= 3.008500858304852623` (standard
library only). Packet file checksums are in `z32_packet/SHA256SUMS.txt`. The
parent zip on Zenodo has SHA-256

    120aa0b44fb90065364ec5c533265b1ad9c19c71af8f973396c788726f1d1a86  f3_lower_frontier_Z32_2026-08-29.zip

The number is a finite-construction certificate. It is not a proof that the
block schedule is globally optimal.

---

## What is f(3)?

`f(3)` is the supremum of harmonic sums `Σ 1/n` over all 3-AP-free subsets of the
positive integers. Bloom and Sisask (2020) proved `f(3)` is finite; the explicit
value is unknown. The construction here is Wróblewski's (1984) recursive pairing of
Behrend sphere blocks — the AP-free property follows from the pairing theorem by
induction and requires no computational verification.

---

## Requirements (Version 1.0 computational spine)

- Python 3.8+ (standard library only)
- GCC ≥ 4.6 **or** Clang ≥ 3.1 (required for `unsigned __int128`)
- OpenMP (optional, but recommended for multi-core speedup)

**macOS:**
```bash
brew install libomp
```

**Linux / GCP:**
```bash
sudo apt-get install -y gcc libomp-dev
```

The Version 2.0 frontier verifier needs only Python 3 (standard library).

---

## Running the Version 1.0 enumerator

```bash
# Fresh run — builds from Z₁₁, verifies Z₁₂, continues
python f3_lower_bound.py

# Resume from Z₁₃ checkpoint (z_state.json must be in working directory)
python f3_lower_bound.py
```

The script compiles the C kernel automatically on first run.

---

## Verification Checkpoint

At Z₁₂ the script checks two independent implementations agree before continuing:

```
Z_12:  7,563,706,368,000 nodes  2.619h   (12-core OpenMP, Apple M3)
       H    = 3.0084948386
       gain = +0.0000019666
✅ Z12 VERIFIED: H and node count match ground truth
```

If the node count or H value differs, stop. See `DEVNOTES.md` for the overflow bugs
that caused earlier incorrect results.

---

## Version 1.0 results (unchanged)

| Step | H | Gain | Nodes |
|---|---|---|---|
| Z₁₁ ★ | **3.0084928720** | +0.0000036987 | 1,293,635,551,232 |
| Z₁₂ | 3.0084948386 | +0.0000019666 | 7,563,706,368,000 |
| Z₁₃ | 3.0084958842 | +0.0000010455 | 44,239,186,034,688 |

The Version 1.0 lower bound **f(3) ≥ 3.0084928720** is established at Z₁₁.
Z₁₂ and Z₁₃ are supporting data confirming gain ratio stability at 0.5317.

---

## Approximate Wall Times (Apple M3, 12-core OpenMP)

| Step | Nodes | Time |
|---|---|---|
| Z₁₁ | 1.29 × 10¹² | 6.0 h (single-thread) |
| Z₁₂ | 7.56 × 10¹² | 2.619 h |
| Z₁₃ | 4.42 × 10¹³ | 15.1 h |
| Z₁₄ | ~2.56 × 10¹⁴ | ~87 h |

Each step takes approximately 5.8× longer than the previous.

---

## Numerical Certification

Versions 1.0 and 2.0 stated a floating-point error bound of δ_H ≤ 2.85×10⁻²¹ for
Z₁₁. That formula is not a valid summation bound. The standard bound for
recursive summation, γ₍ₙ₋₁₎ Σ|xᵢ| ≈ (n−1)u Σ|xᵢ| (Higham 2002, §4.2), is about
1.6×10⁻⁹ for the Z₁₁ step: enough for 3.00849, not for ten digits.

The v2.1 corrections, carried into Version 3.0, therefore prove f(3) ≥ 3.0084928720 from the 24 July 2026
exact-integer certificate (`certificate/f3_certificate.json`, `raw_chain`,
step `Z11`):

    3.0084928720217740271996 < H(Z₁₁) < 3.0084928720217740272055

Re-check it independently (standard library only, about 30 s):

```bash
python3 checks/recheck_f3_raw_chain_Z11.py
```

It prints `PASS  3.0084928720217740271996 < H(Z11) < 3.0084928720217740272055`.

---

## Checksums

`SHA256SUMS.txt` lists every file in this repository by its path. From the
repository root:

```bash
sha256sum -c SHA256SUMS.txt
```

Files that live only on Zenodo (Version 2.0 record 10.5281/zenodo.24486265):

    7b7a463b378ac00454896119898fb46be7c574627d7989af3b905a451eacf106  Improved_Computational_Lower_Bound_f3_v2.pdf
    120aa0b44fb90065364ec5c533265b1ad9c19c71af8f973396c788726f1d1a86  f3_lower_frontier_Z32_2026-08-29.zip

Verify the unpacked Z₃₂ packet with: `cd z32_packet && sha256sum -c SHA256SUMS.txt`
