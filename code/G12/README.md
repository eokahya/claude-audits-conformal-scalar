# G12 — Propagation to Paper C's late-time mode function, and classification of the Erratum (global test)

Code for `notes/chapters/G12.tex`. Paper C is arXiv:1708.01831v3 (= Phys. Rev. D 96, 105003); the Erratum is
Phys. Rev. D 98, 029903(E) (2018).

Requirements and conventions:
- Every script runs on its own: `cd code/G12 && python3 <script>.py`. Only `sympy` and `mpmath` are needed.
- Run the scripts **one at a time**. Nothing is written outside this folder.
- Units: H = 1, η = −1/a, η_i = −1 (a(η_i) = 1). Sources (right-hand side of (C.27′)) in κ² u₀(0,k) H⁴/(4π)²;
  u~₁ in κ² u₀(0,k) H²/(4π)². `La` = ln a.

| File | Role | Runtime |
|---|---|---|
| `g12_flat.py` | Helper, new for G12. The corrected nonlocal kernel −iM̃²_nl = −(κ²H²/(4π)⁴)[c₃/s³ + c₄ₚ ηη′/s⁴ + c₄d Δη²/s⁴], with (c₃, c₄ₚ, c₄d) = (512, 512, 1920) (here c₃ is a kernel coefficient, not the counterterm c3; ledger: G02–G04, G11, T28 (8)), in the **flat representation**; the retarded spatial Fourier transform 4π²Λ(Δη,k) with Λ in closed form (Si, Ci); the **E-route**: J[η′ʲU] written as a convolution e^{−ikη}Σ binom·η^{j−m}(−1)^m E_m(T) with E_m(T) = ∫₀ᵀ u^mΛ(u)e^{iku}du, and P = ∂η² + k² applied with the rules E_m′ = T^mΛe^{ikT}, Λ″ = −k²Λ + 2cos(kT)/T. The E_m drop out (asserted), leaving R_nl = (η²/16)S(η,k) built from Λ(1+η), Λ′(1+η) only. Also: Bessel-function continuation of the Fourier transform, direct quadrature of J, numerical S and R_nl. | import |
| `g12_local.py` | Helper. Local kernels w(x,x′)O_xδ⁴ (T10 structures S1–S9, weight 1 or ln(aa′)) acting on the tree mode; their right-hand side of (C.27′) exactly in k and a; exact late-time particular solutions of (θ² + cθ)P = src for c = 1 (derived operator, T29-1) and c = 3 (printed C (27)). | import |
| `g10_engine_copy.py`, `g10_corrected_copy.py` | **Unchanged copies** of `code/G10/g10_engine.py` (route-L light-cone engine, exact all-a closed forms of the key integrals) and `code/G10/corrected_G10.py` (ledger Tables I′–III′, rows without ∇²), with a provenance header. Used only in part B5. | import |
| `check_G12a_chain_local.py` | **Part A.** A1 mode operator from C (26), printed operator on u₀, physical frame. A2 late-time response of S1–S9 (weights 1, ln(aa′)) — equals T29 (5). A3 corrected local source: counterterm family (Δc₂ drops out), 4-point term, Paper A's hidden terms (G09), R2's non-counterterm d₇, d₉ (G05/G09), printed artifacts. A4 exact massive mode (Hankel functions): a constant source gives coefficient 1 (derived), 1/3 (printed operator). A5 final assembly with the ledger pairings: S_tot = (4π)²c₃ + 2/3, booking independent; (C.56″), (C.58″); c₃ = 0 and no-induced-mass values. | ~2 s |
| `check_G12b_fullk_source.py` | **Part B.** B0 kernel conversion. B1 Λ closed form, PΛ = 2cos(kD)/D, and the Fourier transform by Bessel continuation. B2 E-route (E_m drop out; S regular at η = 0). B3 numerical differentiation of quadrature-defined J against the E-route (P J, P²J, P³J; agreement 1e−25). B4 c₂(k) = lim a²R_nl against T33's values at k = 0.3, 1, 3, 10, and the k → 0 limits −9, +2 against T31/G10. B5 k = 0 (= C (54)) closed forms for all a, and the **new all-a comparison**: each of the seven corrected tables (I′ V5/V5b, II′ R/canonical, III′ canonical/R3/R2; G10 engine) equals the flat source plus its (54) constant for all a > 1 (to 1e−33). | ~45 s |
| `check_G12c_endtoend.py` | **Part C.** C1 within (54): exact solution of (θ² + cθ)P = S_tot + r(a), r = −(21a² − 34a + 19)/(3(a−1)⁴) (exact for every representation, B5), for c = 1 and 3; the nonlocal part gives only a constant, which diverges like −(2/3)(a₀−1)⁻³ for data at a₀ → 1. C2 full k: retarded Green function sin(k(η−η′))/k, exact flat-representation source plus the paired local constant, k = 0.3, 1, 3, two initial times; exact five-point fits give growth coefficient 0 (nonlocal, ≤ 1e−8) and 1 (unit local constant, to 5e−8); k → 0 agrees with C1 linearly in k. | ~12 s |
| `check_G12d_printed_erratum.py` | **Part D.** D1 rules (28)–(33) against exact particular solutions (only (31) fails for its own operator). D2 (56) = (E6) from the printed Totals: bracket reproduced exactly with the opposite outer sign; variants (1/144 weight, exact c = 3 rule, derived operator, step Totals from the printed inputs, corrected inputs). D3 (58) = (E7) from (56)/a and (44)/a (local term lacks 1/π). D4 (44) from the printed local terms of (43): (16π²Δc₃ + 45/4) ln a − 6 ln²a (derived operator); C (44) = −1 × the chain without the ln(aa′)H⁴ term, with Δc₄ for 16π²Δc₃. D5 corrected result and comparison table. D6 claims: printed breakdown after 19.6/23.9 e-folds; corrected relative correction (2/(3π))GH² ln a at c₃ = 0. D7 Erratum items: d_i drop out of the renormalized (43); classification table. | ~1 s |

## Expected results (`expected_output/`)

- `check_G12a_chain_local.txt`: the local-response table (non-falling: S3 → 1, ln(aa′)S3 → 2 ln a, ln(aa′)S2 → −3,
  ln(aa′)S6 → 1; everything else falls); Δc₂ drops out; hidden terms h₃ = 161/60 (V5), −277/180 (V5b); Hankel slope
  −0.99955 (a = 10³→10⁶), −0.999995 (10⁵→10⁸); pairing sums kinetic 0, cross −5/3, Paper A 1/3, plus 4-point 2:
  S_tot = (4π)²c₃ + 2/3 = (4π)²Δc₃ − 2369/60. Ends with `G12a: ALL CHECKS PASSED`.
- `check_G12b_fullk_source.txt`: c₂(k) equal to T33 to all 15 printed digits; R_nl^(54) = −9/(a−1)² (kinetic),
  2(3a² − 10a + 4)/(3(a−1)⁴) (cross); table − flat = 161/60, −277/180, −265/6, 5/2, 0, 0, 797/72 for all a.
  Ends with `G12b: ALL CHECKS PASSED`.
- `check_G12c_endtoend.txt`: decade differences of the nonlocal part shrink ×10 per decade; growth coefficients
  ≤ 1e−8 (nonlocal) and 1 ± 5e−8 (local unit constant) at k = 0.3, 1, 3. Ends with `G12c: ALL CHECKS PASSED`.
- `check_G12d_printed_erratum.txt`: (56) bracket [−3603/(2⁹·15), 50033/(2¹⁰·15)] with outer sign + from its inputs;
  1/144: [−1129/23040, 29869/46080]; derived operator [−3603/(2⁸·15), 13409/(2⁷·15)]; step Totals [−1/2560, 1731/5120]
  and [−1/1280, 433/640]; corrected [0, 0]. Ends with `G12d: ALL CHECKS PASSED`.

Tested with Python 3.13.1, sympy 1.14.0, mpmath 1.3.0.
