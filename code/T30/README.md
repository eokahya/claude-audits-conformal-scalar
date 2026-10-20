# T30 — Paper C: key integrals, Tables IV–VII and Appendix C

Paper C = Boran, Kahya, Park, arXiv:1708.01831v3 (Phys. Rev. D 96, 105003). Notes: `notes/chapters/T30.tex`.

All scripts need only `sympy` and `mpmath` (tested with Python 3.13, sympy 1.14, mpmath 1.3).
Units H = 1 unless H is written; the symbol `L_a` stands for ln a.

```sh
cd code/T30
python3 run_all.py          # runs everything and rewrites expected_output/ (~20 s)
```

| File | Role | Runtime |
|---|---|---|
| `printed_inputs.py` | Printed inputs ((12), (13), (15), (16), (20), (23), (27) rhs, (43), (54), Table I–III headers) and printed targets ((45)–(55), Tables IV–VII, (C1)–(C3)) as sympy objects with their source. Also the KW08 Tables 2–3 as retyped in the prior audit. | <1 s |
| `skint.py` | Helper. Exact 1/a expansion of S_K[f] for any K by the generating function S_K[x^λ] = g(λ) ∫da' a'^(K−2) Δη³ X0^λ, g(λ) = sin(πλ)B(λ)/(2π); f = ln x, ln²x, 1/x, ln x/x are d/dλ at 0, d²/dλ² at 0, the value at −1 and d/dλ at −1. Written for T30, independent of the KW08 engine. | import |
| `engine_kw08.py` | Unchanged copy of the prior audit's `code/09_schwinger_keldysh/engine.py` (KW08 Tables 2–4), used only as a cross-check (route C). | import |
| `derived.py` | `assemble(inputs)`: recomputes all targets (constants of (45)–(46), coefficients of (47), Tables IV–VII by two routes, the (55) prefactor, the steps of (C1) and (C2)) from an inputs dictionary. | ~1 s |
| `check_identities.py` | (45)–(48) by direct differentiation in explicit coordinates from (12)–(13); the general-D chain rule for □f(y); properties of 𝒟 = □/H²\|_(k=0). | ~2 s |
| `check_sk_diff.py` | (49)–(51) at finite δ; (52)–(53) angular integral and substitution; radial integrals of Δ(1/x) and Δ(ln x/x) at finite δ versus the generating-function values (tests the analytic continuation independently). | ~2 s |
| `tables.py` | Tables IV–VII: three routes (generating function, identities (45)–(46), KW08 engine) against each other and against the printed entries; remainder O(·) check; Tables VI–VII vs KW08 Tables 2–3; internal consistency of the printed rows. | ~2 s |
| `numcheck.py` | All 16 entries: exact expansion (through a⁻⁸) versus direct mpmath quadrature at a = 50 and 400. | ~6 s |
| `check_appC.py` | (C1) step by step, (C2), (C3); extra: the a'³ ln a' weight needed by Table II row 4. | ~2 s |
| `check_propagation.py` | `assemble` with modified inputs (a(η_i) = 2; friction coefficient of (12) = 3). | ~3 s |
| `corrected_inputs.py` | Sequential pass: which ledger entries touch the T30 inputs (nu factors of (55), SK rule, corrected Tables II', III' in canonical form). | import |
| `check_corrected_sources.py` | Sequential pass, hand-off: null relation eps1 = gamma1[P] + gamma2[Q] under (55)/(54); late-time sources of the corrected Tables VI' (T24, rep. R and canonical) and X' (T26, canonical and R3) through O(a^0); first k/H correction to (54); the (aa')^2(a-a')^2/x^2 weight. | ~2 s |
| `run_all.py` | Runs all scripts, writes `expected_output/`. | ~20 s |

## Expected results (`expected_output/`)

- `check_identities.txt`: all residuals 0.
- `check_sk_diff.txt`: Δln = 2πi, Δln² = 4πi ln|y/4| inside the cone, 0 outside and for η' > η; y₊₋ = −H²aa'(Δη²−Δx²) (printed (51) holds only for y₊₋/4); angular residual 0; finite-δ radial integrals converge linearly in δ to the formula (|diff| = 4e-5 and 1.3e-5 at δ = 1e-6).
- `tables.txt`: `printed - derived = 0` for all 16 entries; all route differences 0; printed remainder too small (one power of ln a missing) for Table IV ln²x, all four entries of Table V, and Table VII ln x/x; Tables VI–VII identical to KW08 Tables 2–3; printed rows internally consistent through (45)–(47).
- `numcheck.txt`: max |expansion − quadrature| = 3.1e-18 (a = 50), 2.3e-26 (a = 400).
- `check_appC.txt`: all `diff 0`; ∫₀¹ ln(1−s)/s ds + ζ(2) = 0.
- `check_corrected_sources.txt`: null-relation coefficient 0; late-time sources (units ũ0(0,k)H⁴/(4π)²): T24 canonical 5/2, T24 rep. R −265/6, T26 canonical 0, T26 R3 0 — no a ln a, a, ln²a or ln a term in any representation; k/H correction 0 through O(a⁰); W² pair −2(ln a − 1 + 1/a); pointwise canonical forms reproduce T24 (1) and T26 (1).
- `check_propagation.txt`: changing a(η_i) to 2 adds only ln 2 terms; with the friction coefficient of (12) changed to 3
  the identity route and the direct route disagree (`identity - direct: 1/(6*a)`, `-13/(36*a)`), as intended: the check shows
  that the inputs really propagate.
- `derived.txt`: every target of (45)–(55), Tables IV–VII and Appendix C recomputed; `derived.py` also provides
  `corrected_outputs()` (sequential pass).
- `corrected_inputs.py`, `skint.py`, `engine_kw08.py` are imported by the other scripts and print nothing.

Running a single script: `cd code/T30 && python3 tables.py` (any script of the table). `run_all.py` overwrites
`expected_output/`.
