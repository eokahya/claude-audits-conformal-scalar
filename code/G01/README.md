# G01 — global pointwise test of Paper A's operator decomposition (appendix)

Paper A = S. Boran, E. O. Kahya, S. Park, arXiv:1409.7753v2. Notes: `../../notes/chapters/G01.tex`.

The test compares, at spacelike points x ≠ x′:

- **LHS**: F(y) × the bracket of A (26). It is built from the tensor factors A (32), (44)–(46), contracted numerically over all indices, with true ∂/∂x and ∂/∂x′. It does not use (60), (66), (67) or (61).
- **RHS**: Σ_X X[f_X], with f_X = Σ C_slot f_X(slot) taken from the rows of Tables IX–XIX, and the eleven operators (80)–(90) built with the d'Alembertian of A (62).

Both sides share the factor −κ̃²(aa′)^{D/2−1}, which is dropped. So the normalization question of ledger T04-1 cannot be seen by this test.

F, A, B and C are generic powers (F = y^{−7/10}, A = y^{−11/7}, B = y^{−9/13}, C = y^{−13/9}). Every iterated integral is then a pure power, the canonical antiderivative has no integration constant, and every integration-by-parts identity holds exactly. The test runs at D = 4 and D = 5, with three random spacelike pairs per D (seed 20261019), H = 7/10, and 30 digits (mpmath). The y-derivatives are exact rationals.

Requirements: Python 3, sympy (1.14) and mpmath (1.3). Run the scripts one at a time:

```
cd code/G01
python3 check_engine.py     # ~3 s
python3 check_G01.py        # ~5 s
```

## Files

| File | Role |
|---|---|
| `g01lib.py` | Machinery. `PowFn` (exact sums of powers; d/dy, I, y^k). `Ctx` (the row notation P(a,b)=F^(a)X^(b), I^n, y^k). `Point` (explicit coordinates; exact y-derivatives; multivariate Faà di Bruno over set partitions). `OpNum` (the operators (80)–(90), with Box of (62) expanded by the product rule). `tensors` (A (32), (44)–(46)). `SymFn` (closed-form functions with ln y, used for side check S2). |
| `printed_tables.py` | Printed inputs, with page sources: (67); the bracket of (60) and its expansion into seven coefficients; Tables V–VIII row by row; the header slots of Tables IX–XIX; and `printed_row()`. A table in the docstring maps each printed row of IX–XIX to the identity table it copies; the deviations (X/XI β rows, XIII (1c) FB⁽⁴⁾, XV (1c) slot C1a) are encoded as switches. |
| `derived_rows.py` | Version (iii): `CORRECTED` (the ledger switches) and `table_VI_T06` (T06's derived Table VI, transcribed from `code/T06/derived.py::derived_explicit`). |
| `check_engine.py` | Self-tests: Faà di Bruno vs direct sympy differentiation (D = 4, 5); `OpNum` ∇², ∇⁴, Box, Box², ∇²Box vs sympy (D = 4); pair symmetry and the sum of T^A, T^B, T^C (D = 4, 5, 6); I is the inverse of d/dy. |
| `check_G01.py` | The test, with level 0 ((26) vs (60), vs (66)), level 1 (structure by structure, Tables V–VIII), level 2 (versions (i), (ii), the ladder, (iii-a), (iii-b), leave-one-out), side check S1 (operators vs the closed-form Box), and side check S2 (the bracket of (26) at D = 4 with the actual propagators). |
| `expected_output/*.txt` | Outputs of the two scripts. |

## Expected results (`check_G01.py`; max |RHS−LHS|/|LHS| over three points)

| Version | D = 4 | D = 5 |
|---|---|---|
| (i) printed rows, printed slots, printed (67) | 4.0e3 | 76 |
| (ii) printed rows, printed slots, (60) coefficients | 509 | 30 |
| (ii.1) + XV slot C1a→C1c | 691 | 21 |
| (ii.2) + XII prime | 217 | 6.5 |
| (ii.3) + XIII prime | 134 | 1.9 |
| (ii.4) + XIII (1c) FB⁽⁴⁾→FC⁽⁴⁾ | 23 | 2.7 |
| (ii.5) + XVI (3a),(3c) sign, = (iii-a) | **6.8e-29** | **2.1e-29** |
| (iii-b) T05/T06/T07 derived tables | **1.2e-28** | **2.2e-29** |

Leave-one-out from (iii-a): every single undone correction (C1c, C3c, both (67), XV slot, XII prime, XIII prime, XIII FB⁽⁴⁾, XVI sign, X/XI rows taken from the literal Table VI) gives residuals between 1.9e-3 and 4.7e2.

Diagnostics:

- Level 0. (26) agrees with (60) to ≤1.3e-29. (26) agrees with (66) using the (60) coefficients to ≤8.1e-29. With the printed (67) the residual is 0.6–19.
- Level 1, literal Tables V (row 3 labelled δ), VI and VII: residuals O(0.2–4e2). Table VIII passes as printed. The ledger-corrected tables and T06's derived Table VI pass (≤3.2e-28).
- The two placements of the middle term of (26) differ by exactly 0.
- S1: ≤1.5e-29.
- S2: |bracket(26)|/(largest term) ≤ 8e-31 at D = 4. With the 1% perturbed control (C → 1.01C) it is 4–8e-3.
