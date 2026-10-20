# G10 — Paper C tables with an exact late-time engine (global test)

Code for `notes/chapters/G10.tex`. Paper C is arXiv:1708.01831v3, which equals Phys. Rev. D 96, 105003 (2017). The Erratum is Phys. Rev. D 98, 029903(E) (2018).

Requirements and conventions:
- Every script runs on its own: `cd code/G10 && python3 <script>.py`.
- Only `sympy` and `mpmath` are needed.
- Nothing is written outside this folder.
- Run the scripts **one at a time**.
- Units: H = 1, a(η_i) = 1, x = y/4. `La` stands for ln a.

| File | Role | Runtime |
|---|---|---|
| `g10_engine.py` | Helper, new for G10. **Route L** gives exact closed forms of S_K[f] = −(iH⁴/16π²)∫d⁴x′ a′^K{f(y₊₊/4) − f(y₊₋/4)} for f = ln x, ln²x, 1/x, ln x/x (and the 1/x² pair, and an extra ln a′ weight). It uses the light-cone jumps (2πiθ, 4πiθ ln\|x\|, −2πiδ, 2πi(θ ln\|x\|)′, 2πiδ′) and exact s-integrals, so the results hold to all orders in 1/a, with ln(1−1/a) and Li₂(1/a). **Route Q** is a numerical contour quadrature that uses neither the jump formulas nor any identity. Also provides 𝒟 = □/H² at k = 0. | import |
| `engine_kw08.py` | The prior KW08 engine, copied unchanged (provenance header added). It is the "route K" of part (a), generalized to K = 1, 2 by calling `W(q=K, …)`. | import |
| `printed_G10.py` | G10's own transcription, from 300-dpi renders, of C Tables I–III (rows without ∇²), IV–VII, VIII–X, (E1), (E2), (28)–(33), (56) and Erratum (6). | import |
| `corrected_G10.py` | The ledger baseline, transcribed from the owner tasks' outputs: Table I′ (T12 V5 and V5b), Table II′ (T24, R and canonical), Table III′ (T26, canonical, R3 and R2), rows without ∇²; the weights ν = (−1/36, 1, 1/12); the local d3 pairing (T31/T32). | import |
| `g10_tables.py` | Helper. Assembles entries by the rule of (55)/(E2), as a series through a⁻² and as exact closed forms. | import |
| `check_G10a_keyintegrals.py` | **Part (a).** Tables IV–VII by routes L, K and Q: L = K through a⁻³ for all 16 entries; Q agrees with exact L at a = 50 and a = 400. Retained printed terms are compared with the exact results, and the printed O(·) claims are tested. | ~5 s |
| `check_G10b_resulttables.py` | **Part (b).** Every row and Total of VIII–X from the printed Tables I–III, with explicit weights and without the printed Tables IV–VII. Also: diagnosis of the differing entries; (E1) and (E2); the corrected Tables VIII′–X′ with the complete late-time source through O(a⁻²) in all representations; the local pairing. | ~1 s |
| `check_G10c_totals_56.py` | **Part (c).** Exact particular solutions for both operators (θ² + 3θ printed, θ² + θ derived); comparison with (28)–(33); (56) and Erratum (6) from the printed Totals, from G10's derived Totals, and with the pre-Erratum weight 1/144; the corrected late-time result. A numerical check solves the ODE by Green's-function quadrature with the exact closed-form sources. | ~1 min |

## Expected results (`expected_output/`)

**`check_G10a_keyintegrals.txt`**
- L − K = 0 for all 16 entries.
- Every retained printed term is correct.
- The first omitted terms are listed. Six printed O(·) remainders are understated by one power of ln a: IV ln²x; V 1/x, ln x/x, ln x and ln²x; VII ln x/x. This confirms ledger T30-3.
- Quadrature and the exact closed form agree to ≤ 5.3e−16 relative at a = 50 and 400.
- Ends with `G10a: ALL CHECKS PASSED`.

**`check_G10b_resulttables.txt`**
- All printed entries are reproduced except six: VIII row 7 (ln a coefficient), IX row 7, X rows 7 and 8, and the IX and X Totals.
- Derived Totals: VIII a[−ln a/40 + 9/80] (×1/144), IX a[0·ln a + 11/2], X a[0·ln a + 192] raw.
- Diagnoses: X row 7 and IX row 7 are the N = 2 rule (IX also with β → −β); X row 8 uses α = −256; the X Total = rows 5, 6 + N = 2 row 7 + α = −256 row 8.
- (E1) uses 𝒟² instead of 𝒟³. (E2) is confirmed.
- Corrected inputs: every Total has zero a ln a, a, ln²a and ln a coefficients. The constants, with ν included, are:
  - II′: −265/6 (R), 5/2 (canonical);
  - III′: 0 (canonical, R3), 797/72 (R2);
  - I′: 161/60 (V5), −277/180 (V5b).
- Pairing: kinetic 0, cross −5/3, Paper A 1/3.
- Ends with `G10b: ALL CHECKS PASSED`.

**`check_G10c_totals_56.txt`**
- The printed rule (31) leaves the residual a/4 on the printed operator; the other rules are exact.
- The printed Totals with (28)+(31) reproduce (56) only with the outer sign reversed. Erratum (6) is identical to (56).
- With weight 1/144: [−1129/23040, 29869/46080].
- Derived Totals: [−1/2560, 1731/5120] with the printed rules, [−1/1280, 433/640] with the derived operator.
- Corrected: P = (ĉ3 + 2/3) ln a − 7/(2a²) with the derived operator, and (ĉ3/3 + 2/9) ln a + … with the printed operator. The constant is 2/3 for two different bookings.
- The numerical Green's-function check agrees to ≤ 2e−7.
- The exact (55) sources are singular like (a−1)^−k (k up to 4) at the initial time, so the quadrature starts at a = 2.
- Ends with `G10c: ALL CHECKS PASSED`.

Tested with Python 3.13, sympy 1.14 and mpmath 1.3. Note: sympy's `integrate` returns wrong signs/branches for ∫₀¹√(1−u) ln u du and ∫₀¹ ln u/√(1−u) du. `g10_engine.py` therefore fixes these two constants by hand (Beta-function derivatives) and checks them by mpmath quadrature at import.
