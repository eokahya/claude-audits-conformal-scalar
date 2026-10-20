# T06 -- Paper A (arXiv:1409.7753v2), Table VI: decomposition of F(y) d0^2 d0'^2 A(y)

Run each script with `cd` into this folder and `python3 <script>.py` (SymPy >= 1.12, mpmath).
Outputs of the reference run are in `expected_output/<script>.txt`.

| script | purpose | runtime |
|---|---|---|
| `iops.py` | helper: unevaluated n-fold integral `Iy(h,n)` of Paper A (68); evaluation on powers of y with zero integration constants (generic-power convention) | - |
| `printed_inputs.py` | printed inputs used (Paper A (33),(61),(62),(74),(79),(80)-(90); KW07 (I.84),(I.86),(I.88),(I.93)) as SymPy objects with sources | <1 s |
| `printed_targets.py` | the printed Table VI (TARGET), with switches for the corrections (primes, beta swap, eps1 reading) | - |
| `derived.py` | the derivation as code; `assemble(inputs, F, A)` recomputes the whole table from an inputs dictionary | ~1 s |
| `checklib.py` | independent pointwise test engine: brute-force differentiation in explicit conformal coordinates (Cartesian D=4,5, or radial for non-integer D), 30 digits | - |
| `check_steps.py` | checks each intermediate step: (74) temporal and one mixed case, (62)-split of d0^2, Box f(y), (I.84),(I.86),(I.88), the six groups, the R projection P,Q,S, (79), n=m(u-y+2), kernel relation | ~20 s |
| `check_derived_table.py` | pointwise test of the derived table (2 exponent pairs x 6 frames) + 2 negative controls | ~45 s |
| `check_printed_table.py` | pointwise test of the printed table as printed and with each candidate correction; alternative reading of eps1 | ~90 s |
| `check_exact.py` | exact symbolic test in generic p, q, D (derived table and printed variants) | ~2 min |
| `compare_tables.py` | entry-by-entry comparison derived vs printed; identifies the remaining difference as a kernel element K[f] | ~2-3 min |
| `verify_algebraic.py` | (verifier) independent EXACT re-test by a coordinate-free route: derivation rules from (33), (62) on polynomials in a, a', y; own transcriptions of the derived and printed tables; exact residuals of the one-correction variants; kernel element; engine cross-checked against brute force (D=4). Imports nothing from the scripts above | ~1.5 min |
| `verify_nonpower.py` | (verifier) 40-digit test with NON-POWER F = y^(17/10) e^(-y/3), A = y^(49/20) (1+y/5)^(-1/2), I^n = Cauchy formula from 0, at D = 3.3, 6.7, 4; derived and printed variants (uses the engine of `verify_algebraic.py`) | ~15 s |
| `seq_check.py` | (sequential pass) independent EXACT re-test written from scratch, importing nothing: explicit conformal coordinates (H=1), radial Laplacian, Box of (62); F = y^p, A = y^q for two rational pairs; X[y^sigma]/y^sigma with symbolic sigma, D, evaluated exactly at 3 points; new transcription of Table VI from the 600-dpi render; derived table, printed variants, eps1 alternative reading, kernel element and row-by-row printed(corrected) - derived + K[f] = 0 | ~5 s |
| `verify_quasipoly.py` | (verifier, round 2) EXACT test with QUASI-POLYNOMIAL F = P_F(y) e^(c1 y), A = P_A(y) e^(c2 y), where I = (d/dy)^(-1) on {P(y) e^(ky)} is unique (no constants exist there); own chain-rule engine in explicit conformal coordinates, radial Laplacian, symbolic D, exact rationals at 3 points (one timelike), 3 (F, A) pairs; own transcriptions of both tables; one-correction residuals, kernel element, eps1 reading. Imports nothing from the other scripts | ~5 s |

Result: the derived table satisfies the identity exactly. The printed Table VI fails; it
satisfies the identity exactly once (i) beta1 <-> beta2 are exchanged and (ii) the prime is
restored on F in "y I^2[F A^(3)]" (gamma1) and "I^2[F A^(3)]" (gamma2). After these two
corrections it differs from the derived table only by a kernel element (a different but
equivalent split of the multiplicative remainder of (74) between gamma1, gamma2, eps1).

Verification (verify_*.py): confirmed by an independent, coordinate-free exact test and by a
non-power numerical test. The residual with only the primes restored is exactly
(D-2)(3D-4)/2 (beta1 - beta2)[I^4[F A^(4)]]; with only the beta's exchanged it is exactly
gamma1[-20(D-1) I[y I^2[(F-F')A''']]] + gamma2[-32y I^2[(F-F')A''']]. The eps1 coefficient
"1/2 (D-2) 2D" (the 2 is on the baseline) is (D-2)D, which is correct.

Round 2 (verify_quasipoly.py): the derived table and the doubly corrected printed table also hold
exactly for quasi-polynomial F, A, i.e. for a different function class and a different (again
constant-free) realisation of I^n. The derivation uses I only as a two-sided inverse of d/dy on the
functions involved (argument), and the table holds in all three realisations tested: zero-constant
powers, the Cauchy integral from 0 for non-power F, A, and quasi-polynomials. All ten runnable
scripts reproduce expected_output/ exactly (re-run 2026-10-19).

Sequential pass (2026-10-19): no ledger entry changes a T06 input, so CORRECTED_INPUTS == INPUTS
(`printed_inputs.py`) and `derived.py` confirms assemble(CORRECTED_INPUTS) == assemble(INPUTS);
`derived.corrected_outputs()` returns the final rows. `seq_check.py` re-confirms exactly in D: derived
table 0; printed with both corrections 0; primes-only residual proportional to (D-2)(3D-4); beta-swap-only
nonzero; eps1 reading 1/2(D-2)^2 D leaves a residual proportional to D(D-2)(D-4); sum_X X[K_X] = 0.
Only printed_inputs.py, derived.py and seq_check.py were (re-)run in this pass, one at a time.

Resumed sequential pass (2026-10-19, after an interruption): the ledger now also lists T15, which
changes no T06 input. seq_check.py re-run (output identical to expected_output/seq_check.txt);
printed_inputs.py (ledger comment updated) and derived.py re-run, results unchanged. One at a time.

Re-run check (20 Oct 2026): every script with a stored output was run on its own, one at a time, and its output agrees with `expected_output/<script>.txt` (byte-identical).
