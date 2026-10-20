# T20 — Paper B: cross normal parts I — identity (121), worked example (122)–(129), sign of (130), rows (1A), (2A), (7A), (B)

Paper B = Boran, Kahya, Park, arXiv:1704.05880v3. Notes: `notes/chapters/T20.tex`.
Requirements: python3, sympy (tested 1.14), mpmath. Run each script with
`cd code/T20 && python3 <script>.py`; outputs are stored in `expected_output/<script>.txt`.
`python3 run_all.py` reruns everything and compares with `expected_output/` (~1 min); it ignores the `runtime ...` lines
printed by `derived.py` and `diag_B_root.py`, which differ from run to run. `pslib.py`, `brute.py` and `rowcalc.py` are
helper modules (imported, no stored output). All scripts were re-run on 20 Oct 2026, one at a time, and reproduce
`expected_output/` apart from those runtime lines.

| file | content / checks | method | runtime |
|---|---|---|---|
| `pslib.py` | helper: power-sum calculus in y (I with zero constant, I[g'] = g), table rows as `(coef,l,n,j,k,m,X)` = coef·y^l I^n[y^j F^(k) X^(m)], the eleven operators (B.90)–(B.100) applied at a numerical point | sympy/mpmath | — |
| `brute.py` | helper: brute-force normal parts of the (1A), (2A), (7A), (B) terms of (B.104) | explicit coordinates η, η′, Δx (D−1 comps.) | — |
| `rowcalc.py` | helper: symbolic row calculus (d/dy, ·y, I by parts), the (u,y) reduction of the operators (P0 + uP1 + u²P2, u = (a²+a′²)/(aa′)), normal form `canon` | sympy | — |
| `printed_inputs.py` | printed inputs ((B.31), (B.55), (B.56), (B.58), (B.59), (B.84)–(B.86), (B.89), (B.90)–(B.100), (B.104), (B.105), (B.124), (B.127)) and printed targets (rows of Tables XXIV–XXXI for (1A), (2A), (7A), (B), header coefficients, (B.121)–(B.129) strings, sign of (B.130)) | sympy objects with sources | <1 s |
| `derived.py` | `assemble(inputs)`: derived rows (1A), (7A), (2A); exact (u,y) expansion of the (2A) and (B) terms (chain rule, abstract F, A, B, general D); canonical {ζ, ε1, γ1} rows for (B); minimal corrections of the printed (2A) and (B) sets; `compare()` | sympy, exact | ~7 s |
| `check_identities.py` | (B.121) for all 27 index types (and failure of the unnormalized symmetrization), three-unprimed-derivative version, (B.124), (B.85) (9 index pairs), (B.86), (B.127) | explicit coordinates, D = 4, 5, 40 digits | ~2 s |
| `check_operators.py` | the eleven operators on functions of y: explicit coordinates vs pslib formulas vs (u,y) triples | explicit coordinates, D = 4, 5 | ~2 s |
| `check_worked_example.py` | (B.122), (B.125), (B.126), (B.128), (B.129) vs brute force; sign s of (B.130) implied by the printed (1A) rows | explicit coordinates, D = 4, 5, p generic and p = 1 − D/2 | ~3 s |
| `check_exact_P.py` | exact (u,y) expansion vs brute force (D = 4, 5, 6); exact normal-form residuals of every row set (general D, arbitrary F, A, B) | sympy + numerics | ~20 s |
| `check_rows_pointwise.py` | per-term pointwise test of printed, header-corrected, derived and corrected row sets | explicit coordinates, D = 4, 5, 6, 2 points, p generic and p = 1 − D/2, 40 digits | ~15 s |
| `check_2A_relations.py` | exact row-by-row relations printed vs derived (2A) and the equivalence lemma used in the notes | sympy normal form | ~3 s |
| `diag_B_root.py` | (sequential pass) tests whether the printed (B) rows are the B terms with the derivatives of (aa′)^(D/2−1) dropped (the T16-10/11/12 root), in all 16 subsets of the four structures | sympy, exact normal form | ~20 s |
| `run_all.py` | runs all, compares with expected_output | — | ~1 min |

Conventions: −iM̃² = s p Σ op f with s = +1 (what (B.129) and the printed rows imply; printed (B.130) has s = −1).
Sequential pass: p = κκ̃ = (D−2)κ²/(8(D−1)) (ledger T18-1; printed κ̃²). The rows are relative to p and do not change.
`derived.corrected_outputs()` returns the final rows for later tasks (T22, T25, T26).
Rows are given relative to the printed header coefficients (+C1 for (1A), (B); −C1 for (2A), (7A)).
F = y^p, A = y^q, B = y^s generic powers ("generic-power test"); I with zero integration constant.

Main outcomes:
- (B.121) confirmed (symmetrization normalized: 2y_(ρ′ y_σ′)α = y_ρ′ y_σ′α + y_σ′ y_ρ′α). (B.122)–(B.129) confirmed.
- (B.130): form confirmed; overall sign wrong relative to (B.129) and the tables (should be +κ̃²).
- Rows (1A), (7A) (Tables XXVIII, XXXI) confirmed literally.
- Rows (2A): printed set fails. Header of Table XXVIII reads −C2 (should be −C1); even with −C1 the set misses
  −C1·{ε1[−32 I³[F′A″]] + γ1[64(D−1) I²[F′A″]]} (equivalently a nonzero 128 H⁶(aa′)^{D/2+2}|Δx|² I[F′A″] structure).
  Printed γ2(2A) row is identically zero. Derived rows (analytic) pass.
- Rows (B): printed set fails in the u⁰ and u¹ sectors (u² sector exact). Minimal correction (keeping ζ, δ, ε2, ε3, γ3):
  ε1(B) += −2(D−2) I²[F′B′] + 4(D−14) I³[F′B″];  γ1(B) += −4(D²−1) y I[F′B″] − 8(D−1)(D−14) I²[F′B″].
- Sequential pass: the printed (B) rows are NOT explained by dropping the derivatives of the conformal factor
  (no subset of the four structures matches; diag_B_root.py). The (B) and (2A) row errors are new errors of this step.
