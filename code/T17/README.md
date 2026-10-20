# T17 — Paper B: kinetic Totals of Tables XI–XX

Code checks for task T17 of the audit of Paper B (S. Boran, E. O. Kahya, S. Park, arXiv:1704.05880v3).
The analytic derivation is in `../../notes/chapters/T17.tex`. These scripts check it; they do not replace it.

Requirements: Python 3.10+, sympy (tested with 1.14.0) and mpmath (1.3.0). Run each script from this folder,
one at a time:

```
cd code/T17
python3 derived.py            # corrected Totals (sequential pass) + printed-row Totals
python3 check_port.py         # port of the T16 rows checked against the original T16 code
python3 diagnose_groups.py    # which rows the printed Totals were computed from
python3 compare_seq.py        # printed vs corrected Totals, invariant combinations, 1/y-slot data
python3 check_D4_seq.py       # D=4 check of the corrected Totals; finite-part prescription scan
python3 check_canon_D4.py     # representation-independent D=4 test (canonical form, orders y^-7..y^-5)
# first-draft (printed-row) checks, unchanged:
python3 printed_inputs.py
python3 check_independent.py
python3 check_D4_direct.py
python3 check_numeric.py
python3 check_totals.py
python3 check_subleading_fit.py
python3 check_finite_prescriptions.py
```

## Files

| File | Role | Runtime |
|---|---|---|
| `engine.py` | Exact power-series engine: sums of y^(j+mD/2) with coefficients in QQ(D, P), P = π cot(πD/2); d/dy, canonical I (no constants), products, the propagator series (46)–(48) and F of (32). | — |
| `printed_inputs.py` | Printed rows of Tables XI–XX (pp. 32–36), C_A, C_C of (63). `rows()` = literal rows (first draft). `printed_groups(...)` = rows split into the groups of the header implied by (62) (C_A part, C_A^{-1} part, B, C), with switches for the ledger typo corrections (α factor, XIX C row, XVIII y[BF′]) and the open readings (XIX glyph I¹/I², γ1(B) factor 1/4 or 1/2). | <1 s |
| `printed_targets.py` | The printed Totals (targets; comparison only). | — |
| `corrected_rows.py` | **Sequential pass.** The T16 derived rows (ledger T16-7…T16-12), re-typed verbatim from `code/T16/derived.py` on top of `engine.py`, so that they act on the full propagator series. f_X = C_A f(A) + f(A)\|unit + f(B) − C_C f(C). | ~4 s |
| `t16ref/` | Unmodified copies of `code/T16/{powcalc,opmaps,derived}.py`, used by `check_port.py` and `compare_seq.py`. | — |
| `derived.py` | `assemble(inputs)`: all targets from an inputs dict. `CORRECTED_INPUTS = {'source': 'derived'}` (our corrected rows), `TYPO_CORRECTED_PRINTED` (printed rows with ledger typo corrections, −C_C), `PRINTED_INPUTS` (literal printed rows, header sign). `corrected_outputs()` returns the corrected Totals, including the exact-D 1/y slot a(D), b(D). | ~55 s |
| `check_port.py` | Feeds the same truncated series to the original T16 code (power sums, sympy) and to the port (field arithmetic); every coefficient of every row group agrees. | ~18 s |
| `diagnose_groups.py` | For each Total and each of the 2⁴ choices printed/derived of the four row groups (and the open readings), tests whether the exact-D (1/y)^{D−1}, (1/y)^{D−2} coefficients reproduce the printed Total. | ~20 s |
| `compare_seq.py` | Printed vs corrected Totals (Δ exact in D and at D=4), redundancy-invariant combinations, canonical-form test (opmaps of T16), exact-D 1/y slot of the corrected Totals. | ~17 s |
| `check_canon_D4.py` | Canonical form (T16 opmaps, re-coded at D=4) of sum_X X[f_X] at y^-7, y^-6, y^-5, y^-5 ln y, which depend only on printed data: corrected = 0, printed = (-4, 16, -7); no choice of the 20 finite c_X, l_X repairs it; per-operator: only the Table XIX (1/y)^{D-1} term contributes, (12, 0, -3). | ~15 s |
| `check_D4_seq.py` | (1) Corrected Totals recomputed directly at D=4 with closed-form propagators and exact antiderivatives (third arithmetic layer); (2) prescription scan A4 = 4/y + λ ln y + κ′, y- and x=y/4-calculus, corrected and printed rows, against the printed finite 1/y parts. | ~17 s |
| `check_independent.py` | First draft. Second, independent evaluation of all Totals from the printed rows (propagators re-transcribed as plain sympy power sums, rows re-typed; `engine.py` not used), compared with `derived.assemble` for both signs of C_C. Expected: `ALL AGREE: True`. | ~50 s |
| `check_D4_direct.py` | First draft. The D=4 parts recomputed directly at D=4 (closed-form D=4 propagators, exact antiderivatives) and compared with the D→4 limit of the exact-D results. Expected: `ALL AGREE: True` for both signs of C_C. | ~30 s – 3 min |
| `check_numeric.py` | First draft. Numerical checks: the exact-D 1/y slot evaluated at D = 4 ± 1e-6 against the derived finite parts, and every iterated antiderivative differentiated back numerically. Expected: deviations ≤ ~1e-10, `ALL OK: True`. | ~35 s – 2 min |
| `check_totals.py` | First draft. Every derived coefficient (literal printed rows) against the printed Totals, for both signs of C_C and both readings of the Table XIX C row; the redundancy-invariant combinations; single-term diagnostics for each mismatch. Expected: the MATCH/DIFF table stored in `expected_output/`. | ~3 min (longest in this folder) |
| `check_subleading_fit.py` | First draft, diagnostic. Can other subleading propagator coefficients explain the printed (1/y)^{D−2} Totals? Expected: no (nonzero residuals for γ1, γ3). | <10 s |
| `check_finite_prescriptions.py` | First draft, diagnostic. Can any treatment A4 = 4/y + λ ln y + κ′ of the D=4 A propagator reproduce the printed finite 1/y parts? Expected: `common solution ...: none`. | ~5 s |

## Main outputs (sequential pass)

- `check_port.py`: `PORT OK: True`. `check_D4_seq.py`: `(1) ALL AGREE: True`.
- Corrected Totals (unit U = H^{2D−4}π^{−D}Γ(D/2−1)², finite part in H⁴/π⁴): see `expected_output/derived.txt` and the T17 notes. No (1/y)^D term in any f_X.
- Printed Totals confirmed (exact in D): α, δ, ζ (both coefficients); β2, ε1 (1/y)^{D−1}.
- ε2: printed Total = Total of the printed rows with y[BF′] (T16-9); it inherits the row errors (T16-10, T16-12).
- γ2, γ3 (1/y)^{D−1}: printed = printed-row Total; inherited (T16-10).
- New errors in the Totals: β2 (1/y)^{D−2} is −1 × its own rows' Total; γ1 (both), γ2, γ3, ε1 (1/y)^{D−2} and ε3 (both) match neither the printed nor the corrected rows.
- check_canon_D4.py: the Table XIX (1/y)^{D-1} term and the Table XX 1/y constant are pointwise (representation-independent) errors; the other differences cannot be tested pointwise from printed data.
- Finite D=4 1/y parts: none reproduced; the corrected Totals carry ln(y/4)/y terms (α, γ1, δ, ε2) that no printed Total shows; no prescription reproduces the printed numbers.

`expected_output/<script>.txt` holds the output of each script. `corrected_rows.py` and `engine.py` are helper modules (imported, no stored output). There is no `run_all.py` in this folder; running all scripts one after the other takes about 9 minutes. All scripts were re-run on 20 Oct 2026 (one at a time) and reproduce `expected_output/` exactly.
