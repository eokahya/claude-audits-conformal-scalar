# G08: the ln(aa′) sector of the complete one-loop self-mass (Papers A, B, C)

Notes: `../../notes/chapters/G08.tex`. Papers: A = arXiv:1409.7753v2, B = arXiv:1704.05880v3, C = arXiv:1708.01831v3 (with Erratum PRD 98, 029903).

## What the test does

The graviton propagator enters every one-loop diagram linearly. G08 replaces iΔ_A by its de Sitter-breaking part k ln(aa′) = k(ln a + ln a′) and sets the B and C parts to zero. It then computes the resulting **complete ln sector** directly, in all six diagrams, exactly in D:

- the conformal 4-point (A (59));
- the CC–CC 3-point (A (26)/(60));
- the kinetic 4-point (B (17)/(57));
- the kinetic 3-point (B (22)/(62), log part (68)–(72));
- the cross 3-point in both orderings (B (28)/(104), log part (109)–(112)).

The result is compared with every printed ln piece and with the ledger.

**Method (new for G08).** T^A is purely spatial and ln a depends only on time. In this sector the graviton is therefore effectively h_ij(η), and the correlator k T^A (u(η)+u(η′)) is reproduced exactly by h = A + B u(η) with ⟨A⊗B⟩ = ⟨B⊗A⟩ = kT^A and ⟨AA⟩ = ⟨BB⟩ = 0. The ln-sector self-mass is the A–B bilinear part of iV₂ + (iV₁)G(iV₁), where V₁ and V₂ come from the scalar operator of the metric diag(−1, δ + κh(η)). Since the graviton carries no spatial momentum, everything is done in the mixed representation (η, η′; p), where G̃ = e^{−ip|η−η′|}/(2p) in every D. D enters only through ξ and the T^A contractions.

The output is put in a unique canonical form: a normal part with at most one time derivative on G, plus left-convention δ terms.

**Factorization.** The vertex that carries the constant tensor A collapses on the propagator:

V₁[A]G = (iκ/2) trA δ^D − κ A_ij ∂_i∂_j G.

Each half of the 3-point kernel is therefore a time-dependent vertex at one end acting on a flat structure at the other end.

Requirements: Python 3, sympy (1.14), mpmath (1.3). Run the scripts **one at a time**:

```
cd code/G08
python3 check_G08_vertex.py        # ~8 s    (a) vertex data: B (14), (15) on h_ij(eta); exact curvature; T^A contractions
python3 check_G08_sector.py        # ~3.5 min (b) complete ln sector, exact in D, vs ledger; totals; D10 pattern
python3 check_G08_pointwise.py     # ~2 s    (c) brute force from (13) + euler_equations in position space, D = 4, 5
python3 check_G08_testfunction.py  # ~20 s   (d) numerical test-function check of the delta content
python3 check_G08_printed.py       # ~1 s    (e) printed local terms and printed nonlocal tables vs direct
```

Outputs are in `expected_output/<script>.txt`.

## Files

| file | content |
|---|---|
| `g08lib.py` | The engine, written for G08 and sharing no code with other tasks. It contains the A/B invariant algebra, the T^A contraction numbers, the vertex coefficients V₁, V₂ (trace form), a mixed-representation kernel calculus (∂_η, ∂_η′, the reduction ∂²G̃ = −p²G̃ − iδ, the Taylor rule to the left convention), the diagram builders (`four_point`, `three_point`), the ξ-split, and the de Sitter specialization u → ln a. |
| `check_G08_vertex.py` | (a1) √γ and √γγ^{ij} to O(κ²): exact matrix series, n = 2..5. (a2) √−g R to O(κ²): exact curvature for generic h_ij(t), D = 3, 4. (a3) the B (15) bracket reduced to h_ij(η), term by term. (a4) the T^A contractions, by explicit index sums at D = 4..9. |
| `check_G08_sector.py` | (b1) the six diagrams in canonical form, general u(η). (b2) factorization; x↔x′ symmetry; self-adjointness of the local part. (b3) comparisons with T13 (4), T03 (2), T14 (8) = T15 (1), T19 (1) = T18 (5), and T02-4, exact in D. (b4) totals in the symmetric ln(aa′) convention and the B (152) basis; nonlocal total; D = 4; comparison with the prior D10 pattern. |
| `check_G08_pointwise.py` | (c) The 3-point kernel at x ≠ x′ from the definition (13). The vertex comes from sympy `euler_equations` applied to the O(κ) part of B (14)+(15), with all components and all four vertex orderings, and with ⟨h_ij h′_kl⟩ = kT^A(ln a + ln a′). It is compared with the canonical nonlocal formula, exactly in rational arithmetic, at D = 4 (3 spacelike points and 1 timelike) and D = 5 (3 spacelike points). |
| `check_G08_testfunction.py` | (d) LHS: the definition applied to a Gaussian, using numerical quadrature and numerical differentiation, with no reduction rules. RHS: the canonical form. Run for KK + cross, for KK alone and for cross alone, at D = 4, 5. Controls: without the local part, and with B (108)'s zero cross local term. |
| `check_G08_printed.py` | (e1) Every printed local ln term at D = 4 (A (59), (64); B (57), (64), (69)–(72), (108), (152)/(165)/(174); C (11)/(43)), with the factor-2 check of (152). (e1b) B (64) vs (49)/(69). (e2) The printed nonlocal pieces ((72), Table I, (112), Table II, Table I + Table II/144) and the ledger tables, pointwise against the direct ln sector, together with the ln(aa′) coefficient kernels. |

## Results

**Direct ln sector, exact in D.** Units κ²k with k = H^{D−2}Γ(D−1)/((4π)^{D/2}Γ(D/2)); L = ln(aa′); symmetric convention, so L O δ acts on g as l·Og + O(l g) with l = ln a.

| diagram | local | nonlocal |
|---|---|---|
| conformal 4-point | i D(D−2)/4 H²a² δ (D=4: +4 iκ²H⁴a²/(4π)²) | – |
| CC–CC 3-point | 0 | 0 |
| kinetic 4-point | i{−D(D−1)/4 [L∂² + H²a²] + D L∇²} δ | – |
| kinetic 3-point | i{C_A[L∂² + H²a²] − 4/(D−3) L∇²} δ | −2(D−4)/(D−3) L∇⁴G + 2/(D−3) H(a−a′)∂₀∇²G |
| cross 3-point (both orderings) | −i(D−2)/(D−3) H²a² δ | (D−2)/((D−1)(D−3)) H²(a²+a′²)∇²G |

Each entry equals the corresponding ledger item exactly in D: T03 (2), T02-4, T13 (4), T15 (1) = T14 (8), and T19 (1) = T19-3 = T18 (5).

**Total.**
- Local: −(D−4)(D+1)/(4(D−3)) iκ²k{(D−1)L∂² + H²a² − 4L∇²}δ^D, which is 0 at D = 4. The ln sector is finite, so nothing multiplies this by a pole.
  - The kinetic part reproduces the KW07 (MMC) remainder factor (D−4)(D+1)/(4(D−3)) of prior D10.
  - The conformal 4-point ln share (+4) cancels the cross local log term (−4) with the same factor times (D−2).
- Nonlocal at D = 4: κ²k ∇²{2H(a−a′)∂₀ + (2/3)H²(a²+a′²)}G. It carries no ln(aa′); the L∇⁴G coefficient is −2(D−4)/(D−3).
- At D = 4 the complete ln sector therefore contains no ln(aa′) factor at all, local or nonlocal.

**Checks.**
- (c) Exact agreement at all 7 points. The CC–CC ordering is exactly 0. At D = 5 the L∇⁴G term is present and also agrees.
- (d) Relative difference 3e-16 to 3e-15 in every run.
- Controls fail with relative differences of 0.8 to 1: dropping the local part, or using B (108)'s zero cross local term.

**Printed.**
- Local ln line of B (152) = (165) = (174) = C (11) = (43): (11/4, 11/2, −6, −3/2) iκ²/(4π)². Its own inputs (57) + (72) give twice that: (11/2, 11, −12, −3). The factor 2 of T23-4 is confirmed. The direct (corrected) value is 0.
- Printed non-log ln-sector terms (S3, S4, S6 below are T10's local structures H⁴a², H²∇², H³a∂₀ acting on δ⁴, not finding numbers): −½ S6 from (57) and the implicit +2 S3 of A (59), the latter uncompensated because B (108) omits the cross log term. Direct value: 0.
- B (64) drops the 2k ln a of (49). This is consistent with B's split, because (69) carries the inner-δ log piece. However, (69)'s δ term has a spurious −6 L S3, and it lacks the +3 S3 and the kink term −3 L S4.
- Nonlocal, at three spacelike points P1, P2, P3: the ledger T15 (2), Table I′ and Table II′ equal the direct kernels exactly. The printed versions do not:

| printed object | ratio to direct (P1, P2, P3) | ln(aa′) coefficient kernel |
|---|---|---|
| (72) | 56.5, 2.21, −35.4 | nonzero |
| Table I | 53.4, −2.91, −28.7 | nonzero; copied verbatim into B Table VI rows 4, 9, 12, 14 and into C Table II |
| (112) with κ̃² | −0.039, −0.058, −0.038 | – |
| (112) with κκ̃ | −0.47, −0.70, −0.45 | – |
| Table II with κ̃² | −0.050, −0.48, −0.16 | – |
| Table I + Table II/144 | 50.2, −2.42, −22.0 | – |
