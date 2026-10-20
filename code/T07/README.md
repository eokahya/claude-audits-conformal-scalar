# T07 — Paper A, identity Tables VII and VIII

Paper A = Boran, Kahya, Park, arXiv:1409.7753v2.  Targets: every row of
Table VII (decomposition of F ∇²(∂0²+∂′0²)A) and of Table VIII
(F ∇²∂0∂′0 B; printed title ∇²(∂0∂′0²)B) into the external operators (A.80)–(A.90).
Derivation: notes/chapters/T07.tex.  Requirements: Python 3, sympy (1.14), mpmath.

| script | what it does | runtime |
|---|---|---|
| `common.py` | helpers: generic-power class `GP` (exact y^s Σ c_k y^k), `I` (pure-power integrals), `Ctx`, the (a,a′,y) calculus d0, d0′, ∇², □ and the operators (A.80)–(A.90) | – |
| `printed_inputs.py` | printed inputs (A.62), (A.74), (A.76), (A.79) as `PRINTED_INPUTS`; printed targets Tables VII, VIII as `PRINTED_TABLES` (comparison only) | – |
| `derived.py` | `assemble(inputs)` recomputes both tables from the inputs dictionary (steps of the notes); `python3 derived.py` prints the intermediate remainder coefficients | < 5 s |
| `check_symbolic.py` | exact test (symbolic D, p, q) of LHS = Σ X[f_X] for derived and printed rows, LHS by brute force (no (A.74)/(A.79)); minimal-change diagnosis; row-by-row comparison; independence of the γ2-keep convention | ~ 5 s |
| `check_coords.py` | independent numerical test in explicit conformal coordinates, D = 4, 5, H = 13/10, 3 random spacelike points, 40 digits | ~ 15 s |
| `check_inputs.py` | validates (A.74) for the index sets used, (A.79), and □f(y) from (A.62), in explicit coordinates | ~ 5 s |
| `propagation_leading.py` | leading (1/y)^{D−2} size c(D) of the Table VII ε1 correction per Table XVI component (3a), (3c) | < 2 s |
| `propagation_xvi.py` | sequential pass: (1/y)^{D−1} and (1/y)^{D−2} coefficients of the Table XVI Total from the printed component rows, corrected C's (ledger T04-2) and the propagator terms of (A.48)–(A.50), (A.63) that reach these powers; shows that the printed Total is reproduced exactly in D only with the misprinted Table VII ε1 row | ~ 2 s |
| `propagation_tableII.py` | sequential pass: Table II H²∇² column — calibrates the map Table XVI Total → Table II ε1 entry via (A.112), checks the printed column sum, and shows that with the corrected row the column Total is 3(D−4)(D⁴−5D³−6D²+4D+8)/((D−2)²(D²−1)), i.e. the d4 pole disappears | < 1 s |

Outputs are stored in `expected_output/<script>.txt`.

Result: Table VIII is correct in all rows (title typo: ∂′0 must not be squared).
Table VII is correct except the ε1 row: the term +4(D−1)(I³[F′A″]+I⁴[F′A‴]) must be
−4(D−1)(I³[F′A″]+I⁴[F′A‴]).  With the printed sign the identity fails
(residual = ε1[8(D−1)I²[K2]], K2 = I[F′A″]+I²[F′A‴]); with the sign flipped it holds exactly.

Sequential pass (2026-10-19): no ledger entry changes a T07 input (`printed_inputs.CORRECTED_INPUTS`
= `PRINTED_INPUTS`; `derived.corrected_outputs()` gives the final rows).  The printed tables were
re-read at 400 dpi.  `propagation_xvi.py` shows that the printed Table XVI Total
(D^4+12D^3−24D^2−20D+16)/(64(D^2−1)) U (1/y)^{D−2} is reproduced exactly only with the
misprinted ε1 row; the corrected row gives (D^4−12D^3+4D^2+24D−32)/(64(D^2−1)) U, so the error is
substantive downstream (T08 owns the Table XVI Total).

Sequential pass, resumed run: all scripts re-run one at a time with identical outputs; printed
tables re-read from new renderings (pp. 6, 15, 21, 25).  New: `propagation_tableII.py`.

Run (one script at a time): `cd code/T07 && for s in derived check_symbolic check_coords check_inputs propagation_leading propagation_xvi propagation_tableII; do python3 $s.py; done`

Re-run check (20 Oct 2026): every script with a stored output was run on its own, one at a time, and its output agrees with `expected_output/<script>.txt` (byte-identical).
