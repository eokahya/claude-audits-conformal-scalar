# T23 — Paper B: kinetic local terms, Tables III–V and the kinetic d1–d5 (sequential pass)

Code checks for task T23 of the audit of Paper B (S. Boran, E. O. Kahya, S. Park, arXiv:1704.05880v3).
The analytic derivation is in `../../notes/chapters/T23.tex`. These scripts reproduce and check it.

Requirements: Python 3.10+, sympy (tested with 1.14.0) and mpmath (1.3.0). Run each script from this folder,
one at a time:

```
cd code/T23
python3 printed_inputs.py
python3 printed_targets.py
python3 corrected_inputs.py
python3 variant_inputs.py
python3 derived.py
python3 compare_seq.py
python3 check_independent.py
python3 check_identities.py
python3 check_symmetry.py
python3 check_laurent.py
python3 check_slot.py
python3 check_shift.py
```

## Files

| File | Role | Runtime |
|---|---|---|
| `printed_inputs.py` | Printed inputs with sources: Totals of Tables XI–XX (pp. 32–36), local parts of (145)–(147) (p. 20), (148)–(150) (p. 21), operators (90)–(100) (p. 12), (57) (p. 8), (67) (p. 9), local part of (72) (p. 10), counterterms (131)–(136) (pp. 18–19). `DEFAULT_INPUTS` = the printed input set. | <1 s |
| `printed_targets.py` | Printed targets, used only for comparison: local part of (151), Tables III–V, the ln(aa′) line of (152), both forms of (153)–(157). | <1 s |
| `corrected_inputs.py` | Corrected inputs of the sequential pass: T17 corrected Totals (t1, t2 and the exact-D 1/y slot), T13 4-point kernel, T16-14 local addition, T15 local log kernel, T10 vertices. `CORRECTED_INPUTS`. (Transcription compared with T17's own code in the audit scratch area: all entries identical.) | <1 s |
| `variant_inputs.py` | Diagnostic variants of the printed inputs: Table XIX (1/y)^(D−1) term dropped, literal a^(D/2), literal sign of (103). | <1 s |
| `kinlib.py` | Localization engine (identity route through (148)–(150)): local part of X f_X from (t1, t2). | — |
| `derived.py` | `assemble(inputs)` for the printed (step check) and the corrected (sequential) inputs: rows of Tables III–V for all ten operators with the H³a∂0 column, folded rows, Totals, d1–d6 in closed form and Laurent expansion, ln(aa′) terms, row test, shift test, residual after the corrected counterterms. `corrected_outputs()`. | ~6 s |
| `compare_seq.py` | Three-way comparison P (printed) / S (from printed inputs) / C (from corrected inputs) with NEW / INHERITED classification, and the diagnostics of the new errors (row sums, γ1 and ε2 slips, β2, ε3 row, (154) bracket, (155) constant, second forms, γ coefficients, (152) prefactor). | ~15 s |
| `check_independent.py` | Independent operator-on-δ evaluation on test functions (no (148)–(150), no `kinlib.py`, inputs re-typed), for the printed and the corrected Totals. | ~2 min |
| `check_identities.py` | (148)–(150) on test functions; pointwise (138) at D = 3, 4; (140)–(142); δ coefficients (142)→(146); N K/U = 4/(D−2)². | ~1 s |
| `check_symmetry.py` | x↔x′ symmetry of local kernels: rows and Totals (printed inputs and corrected inputs), printed rows, (57), (67), counterterm vertices, corrected local shares. | ~15 s |
| `check_laurent.py` | mpmath (50 digits, Richardson) check of every Laurent coefficient: step d_i, corrected d_i, printed first and second forms. | ~5 s |
| `check_slot.py` | The exact-D 1/y slot of the corrected Totals under α, β2, δ in a Box-first bookkeeping: b-part poles cancel a-part poles; finite representation shift. | ~5 s |
| `check_shift.py` | Shift symmetry φ̃ → φ̃ + c of the kinetic sector: T13 and T15 kernels annihilate constants; corrected pole of d3 = 0; printed and hybrid readings violate it. | ~4 s |

## Main outputs

- Step check (printed inputs): 11 of the 21 printed entries of Tables III–V follow from the printed Totals; (151) has wrong H²∇², H³a∂0, H⁴a² coefficients; the ln(aa′) line of (152) has the coefficients of (57)+(72) but half their prefactor; (154)–(156) contain bookkeeping slips. With the printed inputs the d3 pole is −74/3 (printed −76/3), which violates shift symmetry.
- Sequential result (corrected inputs), units H^(D−4)/(4π)^(D/2):
  d1 = d5 = 0; d2 = 9/(D−4) + 143/6 − 9γ/2; d3 = 265/6 (no pole); d4 = −10/(D−4) − 71/3 + 5γ;
  d6 (H³a∂0) = (D−2) d2 = 18/(D−4) + 170/3 − 9γ; no ∇²□ or H a⁻¹∇²∂0 term; no ln(aa′) term at D = 4.
  The divergence is iκ²[d2 V[P2] + d3 V[P3] + d4 V[P4]]δ^D with V[P2] = H²∂^μ∂_μ (T10-4); the corrected counterterms remove it completely.
- `check_independent.py`, `check_identities.py`, `check_laurent.py`, `check_slot.py`, `check_shift.py`: all `True`.

`expected_output/<script>.txt` holds the output of each script.
