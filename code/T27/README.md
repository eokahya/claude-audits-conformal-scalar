# T27 — Paper B: total regulated and renormalized kinetic + cross result (sequential pass)

Paper B = Boran, Kahya, Park, arXiv:1704.05880v3. Targets: (165)–(174) and the Discussion equations
(175)–(179). Chapter: `notes/chapters/T27.tex`.

All scripts are standalone (sympy and mpmath only). Run them from this folder, one at a time, e.g.
`cd code/T27 && python3 derived.py`, or all of them sequentially with `python3 run_all.py` (about 40 s;
`python3 run_all.py --compare` re-runs and compares with the stored outputs). The saved outputs are in
`expected_output/<script>.txt`. Nothing is written outside this folder; `check_11` only *reads* the stored
outputs of `code/T23`, `code/T24`, `code/T25`, `code/T26`.

## Sequential pass (corrected inputs)

| script | purpose | runtime |
|---|---|---|
| `corrected_inputs.py` | corrected outputs of T10 (vertices), T13/T15/T19 (no local ln(aa′)), T18-1 (weight κκ̃/κ²), T23 (kinetic local part, exact T_k, s_k), T25 (cross local part, R3 and R2), T24 (corrected Table VI, rep. R), T26 (corrected Table X: canonical, R3, R2), closed forms of T24/T26 | < 1 s |
| `derived.py` | component form d = K{G T + R(q + p πcot)} with exact Laurent data. (I) step check with the printed inputs (P-step; new errors T27-1…T27-4; variants V1, V2; counterterm residuals). (II) corrected totals in R3 and R2, exact symmetry relations, counterterms and residuals with corrected / printed c2 vertex, Table X weight. (III) classification printed / P-step / corrected. `corrected_outputs()` | ~5 s |
| `check_09_corrected_totals.py` | 90-digit mpmath Laurent data of the corrected totals; sympy series cross-check; Erratum (1), (5) = corrected d1, d5; symmetry relations; no d3 pole | ~3 s |
| `check_10_nonlocal_total.py` | exact canonical forms at D = 4, x ≠ x′: direct kinetic kernel of (62) and direct cross kernel of (104) (code from T24/T26, in `canon.py`); corrected Tables VI and X reproduce them; combined Table VI + (1/12) Table X = direct total = closed form; printed (174) nonlocal part (weights 1/144, 1, 144) differs | ~6 s |
| `check_11_transcription.py` | corrected_inputs.py equals the stored upstream outputs (T23, T24, T25, T26) | < 1 s |
| `canon.py` | helper: canonical-form calculus and the two direct kernels (copied from code/T24/canon.py and code/T26/canon.py, with attribution) | (imported) |
| `run_all.py` | runs everything sequentially | ~40 s |

## First draft (printed inputs), re-run unchanged except check_06

| script | purpose | runtime |
|---|---|---|
| `common.py` | helpers: G, R, P, sympy Laurent data, test-function calculus for local operators (basis E1…E6), flat-measure adjoints | (imported) |
| `printed_inputs.py` | every printed input used, as sympy objects with source and page | < 1 s |
| `printed_targets.py` | the printed targets (165)–(174), for the comparison step only | < 1 s |
| `check_01_sums_and_brackets.py` | printed totals (166)–(170) vs printed kinetic + cross first forms, exactly in D (d3: rK + (D−2) rX) | ~1 s |
| `check_02_laurent_both_forms.py` | exact Laurent data of both printed forms of every d_i; the rule C = −A/2; the π cot poles | ~7 s |
| `check_03_numeric_mpmath.py` | numerical confirmation of the Laurent data (110 digits) | ~5 s |
| `check_04_counterterms_symmetry.py` | vertices from (131)/(135); flat adjoints; x↔x′ symmetry conditions; (171)–(172); symmetry of the ln(aa′) line | ~2 s |
| `check_05_d5_d1_kinematic.py` | every external operator image is symmetric with E5 = 2(D−2) E1 | ~3 s |
| `check_06_tableX_weight.py` | multiplier of (160)–(164); the printed Table X factor under the literal and the common-unit reading | < 1 s |
| `check_07_discussion.py` | (175) = (32); normalization; (179) = T^A + T^B + T^C | < 1 s |
| `check_08_inputs_vs_tables.py` | row sums vs Totals (owners T23/T25) | < 1 s |

## Expected results (see `expected_output/`)

- `derived.py`, `check_09_corrected_totals.py`: corrected total residues (units H^(D−4)/(4π)^(D/2), pole 1/(D−4)) d1 = −1/3,
  d2 = 23/3, d3 = 0 (no pole), d4 = −38/3, d5 = −4/3, d6 (H³a∂0) = 50/3, identical in R3 and R2 (finite parts depend on
  the representation); mpmath agrees with the closed forms to ~1e-35; Erratum Eqs. (1), (5) equal our d1, d5 in R3;
  the symmetry relations hold exactly in D. No ln(aa′) term at D = 4.
- `check_10_nonlocal_total.py`: combined nonlocal kernel (κ² units) Φ_pp = 3328/y⁴ − 512/y³, Φ_ps = −1920/y⁴, Φ_ss = 0,
  i.e. −(κ²/(4π)⁴)[512H²/Δx⁶ + 512/(aa′Δx⁸) + 1920H²Δη²/Δx⁸]; the printed (174) does not reproduce it for any of the
  three readings of the Table X weight (lines `equals corrected total: False` are the intended result).
- `check_11_transcription.py`: `ALL TRANSCRIPTIONS OK: True`.
- First-draft checks: printed Laurent data confirmed numerically (worst deviation ~1e-48, `PASS`); the `False` lines in
  `check_02`, `check_04`, `check_06`, `check_08` mark the printed inconsistencies that are reported as findings
  (second forms of (160)–(164), the printed c2 vertex (133), the Table X weight, row (V, H²∇², α)).

## How to propagate a further corrected input

Edit the relevant dictionary in `corrected_inputs.py` (`KIN_T`, `KIN_S`, `CROSS_T`, `CROSS_S`, `VERTICES_CORRECTED`,
`TABLE_VI_CORR`, `TABLE_X_CORR`, `W_CROSS`) and re-run `derived.py`, `check_09`, `check_10`.
