# T26 — Paper B: cross finite nonlocal terms, Table X

Code checks for task T26 of the audit of Paper B: S. Boran, E. O. Kahya, S. Park, arXiv:1704.05880v3
(kinetic–conformal cross part of the one-loop graviton correction to the conformally coupled scalar self-mass-squared
on de Sitter). The analytic derivation is in `../../notes/chapters/T26.tex`; these scripts check it and make the
result reusable. They do not replace it. First draft (printed inputs) and sequential pass (our corrected inputs:
T09-2, T18-1, T19, T20-1, T22 R2/R3, and the dropped f_ζ logarithm found here, T26-2).

Requirements: Python 3.10+ with sympy (tested 1.14.0) and mpmath (1.3.0). No network, no files outside this folder.
Run one script with `cd code/T26 && python3 <script>.py`, or everything sequentially with `python3 run_all.py`
(`python3 run_all.py --compare` reruns and compares with `expected_output/`). Total runtime about 3.5 min; run scripts
one at a time.

## Files

| File | Role | Runtime |
|---|---|---|
| `printed_inputs.py` | Every printed input (first draft), with table/equation and PDF page: Totals of Tables XXI–XXXI (exact in D), operators (90)–(100), nonlocal parts of (145)–(147), Table II, (112). | <1 s |
| `printed_targets.py` | Printed targets, comparison only: Table X (B p. 26), last line of (158) (B p. 24), C's Table III (C v3 p. 11, row 1 = 0 per Erratum item 3). | — |
| `variants_inputs.py` | First-draft variant data (Table II in y-calculus, the +304 reading of the Table XXV constant; the preliminary T22 Totals there are superseded by `corrected_inputs.py`). | — |
| `corrected_inputs.py` | **Sequential pass.** Corrected Totals R2 and R3 (T22, exact in D), the dropped f_ζ logarithm (T26-2), corrected Table II (T19), sign (T20-1), weight κκ̃/κ² (T18-1), corrected (147) (T09-2). | <1 s |
| `derived.py` | `assemble(inputs)` (keys `totals` with c_p1, c0, c1, c2, h0, e, t, logy0; `nonlocal`; `N0`; `tableII`; `cN`; `order`); `corrected_inputs_dict(rep)`; `canonical_rows()`; `classify()` (printed / V0 / corrected, new and inherited parts); `eq158_finite()`; `corrected_outputs()`. Prints the first-draft sections and the sequential pass. | ~1 s |
| `canon.py` | Helper: exact canonical form (aa′)[p²Φ_pp(y) + psΦ_ps(y) + s²Φ_ss(y)] at D = 4 of any table of rows, and the **direct cross kernel of the 24 terms of (104)** (normal part with D = 4 propagators, log part k ln(aa′)). Calculus copied from code/T24/canon.py. | — |
| `rows_D4.py` | Helper: the complete D = 4 coefficient functions f_X from the R2 rows (closed-form propagators); `split()` into the Totals format and the remainder. | — |
| `t22_engine.py`, `t22_printed_inputs.py`, `t22_corrected_rows.py`, `t22_upstream_T20.py` | Verbatim copies of the T22 code (imports renamed): corrected rows R1, R2, R3 and the exact-D series engine. | — |
| `jets.py` | Verbatim copy of code/T24/jets.py: exact pointwise □, ∇² in explicit coordinates by truncated Taylor series. | — |
| `check_01_localization.py` | First draft. The de Sitter □ (55) on functions of y in explicit coordinates equals the y-form (D = 4, 5); the printed nonlocal parts of (145), (146) reproduce 1/y², 1/y³ pointwise at D = 4, the printed (147) does not; D → 4 limits of (143). Expected: every line `True` (the (147) line prints its non-zero residual on purpose). | ~2 s |
| `check_02_family_identity.py` | First draft. Exact pointwise test of Table X at x ≠ x′, family by family (a-structure, power of ∇²). Expected: our rows from the printed inputs pass in all five families; the printed Table X and C's Table III fail. | ~1 s |
| `check_03_coords.py` | First draft. The same test in explicit conformal coordinates at three sample points (brute-force derivatives, 40 digits; no y-form, no splitting of γ3, ε3). Expected: relative residual ~1e-40 for our rows, O(1) for the printed tables. Numerical at sample points, not a proof. | ~75 s |
| `check_04_eq158.py` | First draft. Independent re-derivation of the finite part of (158) exact in D, then D → 4. Expected: coefficients 24, −48, −72 (agree with the print); pointwise residual 0; all exact-D limits equal the D = 4 values. | <1 s |
| `check_05_diagnosis.py` | First draft. Why the printed Table X differs: (A) Table II from (112) needs x-calculus, not the paper's y-calculus; (B) no Totals of the printed form reproduce the (aa′)³ and (aa′)²∇² families; (C) no single input change reproduces more than 3–4 of the 13 rows. | ~1 s |
| `check_06_direct_kernel.py` | **Decisive object.** Direct D = 4 cross kernel from (104): normal and log parts, total Φ_pp = −1536(y+4)/y⁴, Φ_ps = Φ_ss = 0; explicit-coordinate brute force of the 24 terms (3 points, 30 digits); corrected Table II = log part; complete R2 f_X = normal part, Totals format = T22 R2 at D = 4, remainder f_ζ ⊃ −(32/3) ln y only; flat limit = −4κκ̃∂²(∂G·∂G); de Sitter invariance in the physical frame. | ~2 s |
| `check_07_dropped_log_exactD.py` | Exact D (T22 engine): the corrected Totals transcription (R2, R3, all slots); D = 4 limits of the y⁻¹…y² orders of every f_X: only f_ζ ⊃ −(1/24)(H⁴/π⁴) ln y in R2; R1 (paper's decomposition) has y⁰ logs in ζ and ε1. | ~1 min |
| `check_08_corrected_tableX.py` | Pointwise test (canonical forms, exact): corrected Table X in R2, R3 and the canonical representation = direct kernel; modifications fail; R3 − canonical = (3/4)(aa′)²(a−a′)²H⁴[N₂ − 16W²]; printed/V0/C tables and the split new + inherited + dropped log; flat-space limit (printed B Table X has twice the flat kernel); ln x/x content. | ~7 s |
| `check_09_rows_explicit.py` | The corrected rows evaluated in explicit coordinates with jets (independent of canon.py): exact agreement with the direct kernel at two points; R2 without the log and the printed table fail. | ~20 s |
| `run_all.py` | Runs everything sequentially and stores or compares the outputs. | ~3.5 min |

## Conventions

x = y/4; L = ln(x)/x; W = 1/x; Bx = □/H². A row key `(astructure, nBox, nLap)` stands for
astructure·□^nBox·∇^(2 nLap)·H^(4−2 nBox−2 nLap), a-structures p3 = (aa′)³, p2s = (aa′)²(a²+a′²), p2 = (aa′)²,
p1s = (aa′)(a²+a′²), p1 = aa′. Corrected values are coefficient functions in the unit κκ̃H⁴/(4π)⁴ (multiply by
κκ̃/κ² = (D−2)/(8(D−1)) → 1/12 for κ² units; the printed header has κ̃², T18-1). Table X = cN·[finite nonlocal part
of Σ_X X f_X] + Table II with cN = +1 (T20-1).

## Main results (sequential pass)

- Direct D = 4 cross kernel (x ≠ x′, rescaled frame): −iM̃²_cross = −1536 κκ̃ H⁸/(4π)⁴ (aa′)³ (y+4)/y⁴ =
  −(6κκ̃/π⁴)[H²/Δx⁶ + 4/(aa′Δx⁸)]. Pure p² structure; the log part cancels the s-type parts of the normal part; de Sitter
  invariant in the physical frame; flat limit = the flat cross kernel −4κκ̃∂²(∂G·∂G).
- Corrected Table X: R2 (17 rows, pairs with T25's R2 local part), R3 (6 rows) and the canonical (aa′)³-only form
  (aa′)³{2□³/H² L + □²(4L+2W) + H²□(−40L+8W) + H⁴(48L−24W)} (equal to R3 as distributions; pairs with T25's R3 local
  part). All three sum exactly to the direct kernel.
- New: T26-1 (the printed Table X is not the Table X of its own inputs: rows 2–4, 6–9, 11–13 differ from V0, two
  families are impossible for any Totals of the printed form, its kernel contains ln y), T26-2 (the Totals format
  drops f_ζ ⊃ −(1/24)(H⁴/π⁴) ln y in R2; Table X needs −(32/3) ln x in the (aa′)∇⁴ row), T26-3 (row 1: printed 2 ln x/x,
  0 from the printed inputs; Erratum item 3 sets C's entry to 0, which restores the flat-space limit).
- Inherited: Totals (T20–T22), Table II (T19), (147) (T09-2), sign (T20-1), unit κκ̃ (T18-1).
