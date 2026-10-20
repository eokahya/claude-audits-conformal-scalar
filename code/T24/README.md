# T24 — Paper B: kinetic finite nonlocal terms, Table VI

Code for task T24 of the audit of Paper B (S. Boran, E. O. Kahya, S. Park, arXiv:1704.05880v3). The analytic
derivation is in `../../notes/chapters/T24.tex`; these scripts check it independently. First draft (printed
inputs) and sequential pass (our corrected inputs from T15, T16, T17, plus the dropped D = 4 logarithms found here).

Requirements: Python 3.10+, SymPy (tested with 1.14) and mpmath. Run from this folder, one script at a time, e.g.
`cd code/T24 && python3 derived.py`, or everything sequentially with `python3 run_all.py` (about 2.5 min);
`python3 run_all.py --compare` reruns and compares with `expected_output/`.

## Files

| File | Role | Runtime |
|---|---|---|
| `printed_inputs.py` | Every printed input (first draft): Totals of Tables XI–XX (c1, c2, e), (139)–(141), printed nonlocal parts of (145)–(147), operators (90)–(100) split into Table VI prefactor classes, Table I, sign of (103). | <1 s |
| `printed_targets.py` | Printed targets, comparison only: Table VI (14 rows; row 11 keyed as (aa′)²∇²□²/H²) and the finite part of (151). | <1 s |
| `corrected_inputs.py` | **Sequential pass.** Corrected Totals (T17: c1, c2, D = 4 slot (c + l ln(y/4))/y), corrected Table I (T15), s_N = +1 (T16-6); re-reads the stored T17/T15 outputs and checks the transcription. | <1 s |
| `derived.py` | Localization (power rule, (139)–(141), D = 4 nonlocal parts of (145)–(147)); **`assemble(inputs)`**; inputs dictionaries `default_inputs` (printed), `working_inputs` (printed Totals with the two values Table VI evidently used), `corrected_inputs_dict` (sequential pass, with `DROPPED_LOGS`); canonical form `PHI_CORR`, closed form, `canonical_rep_rows()`; (151); `classify()` (printed vs working vs corrected; new / inherited / dropped-log parts); verdicts; `corrected_outputs()`. | ~5 s |
| `canon.py` | Helper: exact canonical form (aa′)[p²Φ_pp(y) + psΦ_ps(y) + s²Φ_ss(y)] at D = 4 of any set of rows, and the **direct kernel of the nine terms of (62)** (normal part with D = 4 propagators, log part k ln(aa′)), by our own chain-rule calculus in (a, a′, y). | — |
| `rows_D4.py` | Helper: the complete D = 4 coefficient functions f_X from the T16 derived rows (formulas copied verbatim from code/T17/corrected_rows.py), closed-form D = 4 propagators; `split()` into the Totals format and the remainder. | — |
| `explicit62.py` | Helper: the kernel of (62) at D = 4 in explicit conformal coordinates (η, η′, r): no y variable, no chain rule in y. | — |
| `t17_engine.py`, `t17_corrected_rows.py` | Verbatim copies of code/T17/engine.py and corrected_rows.py (import line renamed), used for the exact-D check. | — |
| `jets.py` | Helper: exact pointwise □, ∇² in explicit coordinates by truncated Taylor series. | — |
| `check_direct_D4.py` | **Decisive test** (exact, all points): direct kernel of (62); corrected Table I = direct log part; complete f_X = direct normal part; Totals format misses δ[6 ln y] + ζ[−8 ln y] (units N²); corrected Table VI = direct kernel; canonical representation = direct kernel; printed Table VI differs (split new/inherited/dropped-log); representation freedom ε1[g] = γ1[Pg] + γ2[Qg]; flat-space limit. | ~10 s |
| `check_dropped_logs_exactD.py` | The y⁰ ln y terms are the D → 4 limit of the exact-D coefficient functions (T17 series engine): δ 3/128, ζ −1/32 (H⁴/π⁴), all others 0. | ~25 s |
| `check_pointwise_tableVI.py` | Explicit-coordinate pointwise tests (jets): first draft (printed inputs) and sequential pass (corrected rows vs Σ X f_X + Table I, exact; corrected rows vs the kernel of (62) in explicit coordinates, 45 digits). | ~70 s |
| `check_localization.py` | (139)–(141) pointwise; D = 4 nonlocal parts reproduce 1/y², 1/y³, 1/y⁴ exactly (printed (147) fails); add-zero limit. | ~5 s |
| `check_diagnosis.py` | First draft: linear-consistency test of the printed rows against the paper's own scheme for arbitrary Totals (rows 1–3 and the ∇² block are inconsistent for every choice); single changes reproducing rows 2, 6, 7, 8. | ~10 s |
| `check_beta2_local_diagnostic.py` | First draft, diagnostic only, superseded by T23 (local parts). | ~2 s |
| `run_all.py` | Runs everything sequentially and stores or compares outputs. | ~2.5 min |

## Conventions

x = y/4; λ = ln x/x; ω = 1/x. Row key `(prefactor, nBox, nLap)` = prefactor · □^nBox ∇^(2 nLap) H^(4 − 2 nBox − 2 nLap)
acting on a function of x, prefactors aa3 = (aa′)³, aa2s = (aa′)²(a²+a′²), aa2 = (aa′)², aa1s = (aa′)(a²+a′²),
aa1 = aa′. Unit: κ²H⁴/(4π)⁴ (Table VI header) = N², N = H²/(16π²). Table VI = s_N · [nonlocal part of Σ_X X f_X at
D = 4] + Table I, s_N = +1.

## Main results (sequential pass)

- Direct D = 4 kinetic kernel at x ≠ x′ (from (62), definition sign):
  −iM̃²_kin = −(κ²H⁸/(4π)⁴)[384(aa′)³/y³ + 1920(aa′)²(a−a′)²/y⁴] = −(κ²H²/(4π)⁴)[384/Δx⁶ + 1920Δη²/Δx⁸].
  Canonical form Φ_pp = 3840/y⁴ − 384/y³, Φ_ps = −1920/y⁴, Φ_ss = 0. No ln(aa′), no ln y, no flat-space part.
- Corrected Table I (T15) = direct log part; complete T16 coefficient functions = direct normal part (exact).
- New: the Totals format drops the y⁰ logarithms f_δ ⊃ (3/128) ln y, f_ζ ⊃ −(1/32) ln y (H⁴/π⁴); confirmed in exact D.
- Corrected Table VI (representation R, `derived.py`) = direct kernel exactly; so is the canonical representation
  (7 non-∇² rows, all ∇² rows zero).
- Printed rows 1, 5, 11 (coefficient) confirmed; rows 3, 4, 6, 7 differ only by inherited input errors; rows 2, 8,
  9, 10, 12, 13, 14 and the missing row (aa′)(a²+a′²)∇²□²/H² contain new assembly errors; row 11 operator typo;
  rows 13, 14 also lack the dropped logarithms. The printed table has a nonzero flat-space limit.
