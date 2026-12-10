# A finite witness for Erdős 169 at k = 3

Darby Bailey, with the sixteen-stage construction and verifier draft supplied through Gemini and the Lean proof repaired and replayed by Codex.

## Statement

The target uses the Left to Solve definition `OMA.S_erdos_169.f`, the supremum of reciprocal sums of positive integer sets avoiding a nonconstant arithmetic progression of length k. The finite witness here consists of the Szekeres seed and 134 subsequent windows in 113 stages (stages 0 to 112). It contains 531,363,871,587,898,208,585,487,006,851,448,456,220,601,642,837,504 distinct positive integers, all smaller than 10⁶⁵. Its reciprocal sum is at least 300859489450096930894 / 10²⁰. Each group contributes a downward-rounded integer to the numerator. The same witness gives the corollary with numerator 30085948945 and denominator 10¹⁰.

The two final theorems are in `F3BridgeOMA.lean`.

```lean
theorem erdos_169_f3_ge_30085948945 :
    ENNReal.ofReal ((30085948945 : ℝ) / 10^10) ≤ OMA.S_erdos_169.f 3
theorem erdos_169_f3_113stage_exact_floor :
    ENNReal.ofReal ((300859489450096930894 : ℝ) / 10^20) ≤ OMA.S_erdos_169.f 3
```

## Proof

The mixed-radix encoding forces a three-term progression to be a coordinatewise midpoint. The quadratic-energy identity forces the endpoints to coincide inside each window. The window extrema and interval separations exclude all progressions meeting more than one window. For each high-digit prefix, the lower digits are counted by a checked dynamic program. The positive denominators in each such group are bounded above, giving a rational lower bound for the reciprocal sum of that group. The seed calculation is partitioned into subtrees, so each kernel proof handles at most 256 leaves before their exact contributions are added.

All 135 window specifications are in `TableDefs.lean`. They are the witness published as `v3_mixed_radix/champion_A_113stages.json` in https://github.com/darbybailey/f3-lower-bound at commit `9da2783aa7a9f174bb35196058fcbbaae4e4ed02`. All groups are recombined inside Lean. Exact arithmetic outside Lean places the reciprocal sum of this witness between 3.008594894500969743181488 and 3.008595161455811077730524, the two values recorded in that file.

## Prior work

The seed is the Szekeres head used by Wróblewski (1984). The windows are glued by the window-separation condition (W) of Kiichi, Shiori and Rin (2026). Their Lean-checked bound f(3) ≥ 3.0085385 is the best earlier bound we know of.

## Replay

Use Lean 4.33.1 and an initialized Mathlib checkout at `0df444a360eaa60ab8c11dca51a86af692955474` with its build cache. Run this command from the unpacked folder.

```bash
bash replay.sh /absolute/path/to/pinned/mathlib
```

For a new checkout with Elan installed, run `lake exe cache get` inside the unpacked folder, then `bash replay.sh .`. The included Lake manifest pins Mathlib and its dependencies.

The script builds fresh objects in a temporary directory. The original board statement is included at `OMAStatements/S_erdos_169.lean` (Git blob `231abadf031972a203093fb06bf0d9b3daaabe82`). Its open-problem declaration contains the board's own placeholder. The proof uses the definitions of the extremal function and progression, independently of that declaration. The final axiom lists show the dependencies of the two theorems. `replay-113.log` and `final-axioms.log` are the output of one full run.

`F3MixedRadix16.lean` assembles the finite witness and its reciprocal lower bound. `F3BridgeOMA.lean` connects the witness to the board statement. The names `F3MixedRadix16`, `witness16` and `TARGET` are kept from the sixteen-stage version of this proof; the table they refer to now holds all 113 stages. The files in this folder are one modular proof and should be kept together. This proves a bound at one fixed k. The board's main question concerns a limit as k tends to infinity.
