# T21 -- Paper B, cross normal parts II: rows (3A), (3C), (4A), (4C) of Tables XXI-XXXI

Paper B = Boran, Kahya, Park, arXiv:1704.05880v3.  Notes: `notes/chapters/T21.tex`.

All scripts are standalone (sympy, mpmath only): `cd code/T21 && python3 <script>`.
`python3 run_all.py` runs everything and refreshes `expected_output/`.

Run the scripts one at a time. The stored output of `<script>.py` is `expected_output/<script>.txt`; compare with
`python3 <script>.py | diff - expected_output/<script>.txt`. Total runtime about 1.5 min (one script after the other).
Note: `run_all.py` overwrites `expected_output/`.

| script | what it checks (plain language) | expected result | runtime |
|---|---|---|---|
| `t21lib.py` | helper module (imported, not run): exact (a, a', y) calculus (d0, d0', Lap, Box), the eleven operators (B 90)-(B 100), power sums `PS` with the zero-constant integral I, structure functions (P, Q, R), the independent brute-force engine `AB`, the row-string evaluator | -- | -- |
| `printed_inputs.py` | lists the printed inputs used, with sources: (B 104) coefficients of terms 3-6, (B 105), (B 113)-(B 120) coefficients, (B 55), (B 73), (B 74), (B 83), (B 85)-(B 87), (B 121), (B 90)-(B 100), (B 130) prefactor | a listing, no verdict | <1 s |
| `printed_targets.py` | lists the printed targets (comparison only): rows (3A), (4A), (3C), (4C) of Tables XXI-XXXI, header coefficients, suspected-typo variants | a listing; last line `C-row anomaly (XXVIII, 4C) contains literal AA2: True` | <1 s |
| `derived.py` | our derived rows (`rows_T34`, `rows_T56`; simplified closed forms of the notes in `rows_closed`) and `assemble(inputs)`, which recomputes rows and header coefficients from an inputs dictionary | headers per operator; `assemble(CORRECTED_INPUTS) rows == assemble(INPUTS) rows: True` | ~2 s |
| `check_identities.py` | every identity used in the derivation: representation vs explicit coordinates, flatness of i Delta_cf, Box/Box', conformal identity, (B 73), (B 74), (B 83), (B 86), (B 87), (B 121), quartic absorption, the T5 split, the principal block, bookkeeping (104) <- (113)-(120) | every line ends with `OK`; `ALL OK` | ~2-20 s |
| `check_derived.py` | our derived rows against an independent brute-force evaluation of terms 3-6 of (B 104), exactly (symbolic D and powers p, q) and numerically at D = 4, 5 | `ALL OK` | ~5-10 s |
| `check_printed.py` | pointwise test of the printed row sets per label, with typo variants; the rows (1A), (7A) serve as controls; residuals listed by power offset and at the physical powers | controls pass; the printed (3A), (3C), (4A), (4C) sets `FAILS` in every variant | ~15 s |
| `compare_rows.py` | row-by-row comparison derived vs printed | identical only for beta2(3A), delta(3A); `different` elsewhere | ~2 s |
| `check_delta.py` | (sequential pass) delta-function content of the derived and printed rows under reading R, against T18's hidden-delta prediction | every line `OK` (rows = exact for every power, both labels) | ~2 s |
| `diag_root.py` | (sequential pass) tests whether dropping the derivatives of (aa')^(D/2-1) (the error found in T16) reproduces the printed sets | `residual nonzero` for every hypothesis H0-H3: no | ~8 s |
| `correction.py` | (sequential pass) exact, localizable completion of the printed (3A)/(4A) rows (gamma1, gamma2, eps2), handed to T22 | completion verified exactly; coefficient tables printed | ~7 s |
| `check_freefit.py` | (sequential pass) exact rank test: can a change of the printed coefficients alone repair the sets? | (3A): no coefficient change repairs it (structures missing); (4A): no repair with 1 or 2 changed atoms. The 3-atom search runs only with `python3 check_freefit.py --full` (about 3 min more; its result, "none", is quoted in the default output) | ~55 s |
| `run_all.py` | runs all of the above, one at a time, and rewrites `expected_output/` | -- | ~1.5 min |

All scripts above were re-run on 20 Oct 2026, one at a time, and reproduce `expected_output/` exactly.

Main results: our rows reproduce the 3rd-6th terms of (B 104) exactly; the printed (3A)/(3C) and
(4A)/(4C) row sets do not (even after the header/typo corrections), while the controls (1A), (7A)
pass with the convention -iM^2 = +kappa~^2 Sum op f (opposite to the printed prefactor of (B 130)).

Sequential pass: the prefactor is kappa kappa~ (T18-1) with sign + (T20-1); the rows are unchanged.
The printed (3A) set cannot be repaired by any change of coefficients (structures missing);
a (4A) repair needs at least four atomic coefficient changes.  T22 should use derived.py rows or
the completion of correction.py.
