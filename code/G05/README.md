# G05: divergence and counterterm consistency of the complete one-loop result (Papers A, B, C)

Notes: `../../notes/chapters/G05.tex`. Papers: A = arXiv:1409.7753v2, B = arXiv:1704.05880v3, C = arXiv:1708.01831v3, E = Erratum PRD 98, 029903.

## What the test does

All local (δ-function) terms of the rescaled-frame one-loop self-mass are written in the basis of T10:

| | | | |
|---|---|---|---|
| S1 = a²□² | S2 = H²a²□ | S3 = H⁴a² | S4 = H²∇² |
| S5 = Ha∂₀□ | S6 = H³a∂₀ | S7 = ∇²□ | S8 = a⁻²∇⁴ |
| S9 = Ha⁻¹∇²∂₀ | | | |

The logarithmic structures are ln(aa′)·Sⱼ. Two versions are collected, printed and corrected (ledger). The test then checks:

1. whether the pole parts lie in the span of the counterterm vertices;
2. which divergence is left over;
3. whether d5 = 2(D−2)d1 holds (B (173), C (42));
4. whether the finite non-counterterm remainders (A's 9/40 H³a∂₀ term and B's local ln(aa′) line) are physical.

All arithmetic is exact (sympy). Requirements: Python 3, sympy (tested with 1.14), mpmath (1.3). Run the scripts **one at a time** from this folder:

```
cd code/G05
python3 check_G05_basis.py     # ~3 s   part (a): counterterm vertices, symmetric kernels, allowed span
python3 check_G05_kinetic.py   # ~5 s   part (b): kinetic 4-point, 3-point constant parts and logs, Ward identity
python3 check_G05_collect.py   # ~70 s  part (c): global collection, printed vs corrected
```

The outputs are in `expected_output/<script>.txt`.

## Files

| file | content |
|---|---|
| `g05lib.py` | Written for G05; shares no code with T10–T28. It provides: (1) an exact local-operator algebra in (η, x), with composition, the flat-measure adjoint and an exact decomposition into S1..S9 and ln a·Sⱼ; (2) the symmetric ln(aa′) convention; (3) a bilocal calculus for 3-point local parts, with outer and inner derivatives, the canonical reduction ∂₀²G = ∇²G − iδ, and the Taylor rule for c(η,η′)∂₀ᵐδ; (4) the annihilator functionals Φ5..Φ9; (5) Laurent data at D = 4 + ε. |
| `g05_sources.py` | Every local source as a coefficient vector. **Printed:** A (59), Tables I–III, (123)–(127); B (57), (64)–(67), (72), Tables III–V with (151), Tables VII–IX with (158), (152)–(170); C (34)–(39) = E (1)–(5). These were transcribed for G05 from 150 dpi renders and compared once (in scratch) with the transcriptions of T11, T23, T25, T27 and T28, which they match in all items. **Corrected:** the ledger outputs of T03, T11, T13, T15, T16-14, T18-6/T19-3, T23 and T25 (R3 and R2). |
| `check_G05_basis.py` | Part (a) has two routes. Route 1 builds each counterterm vertex as Pᵀ∘P, exact in D. Route 2 uses sympy `euler_equations` in explicit coordinates at D = 4, 5, 6. The vertices are A (93)/(102) and the three de Sitter invariants with φ̃ = a^{D/2−1}φ. The script also derives the symmetric subspace (dimension 6), the flat-limit condition, the allowed space (dimension 4, = span{V[I1],V[I2],V[I3],V[N3]} = span{V[P1],V[P2],S3,S4}) and its annihilator {Φ5..Φ9}, and checks the printed vertex sets A (94)–(96),(103) and B (132)–(134),(136). |
| `check_G05_kinetic.py` | Part (b). (b1): ⟨Q^{μν}⟩ from B (14) and (42)–(44), by explicit components at D = 4..13 and rational reconstruction, giving the 4-point kernel, which equals T13 (B.57′); the printed (57) differs. (b2): 3-point constant parts, both the inner δ (= T14 (3); compared with (67)) and the canonical split (= T14 (7)). (b3): the 3-point logarithms, which equal T15 (1); the printed (72) differs. (b4): a constant-graviton Ward identity, checked against (b1)+(b2) for T^A, T^B and T^C. (b5): the total local ln(aa′) is O(D−4). (b6): the π cot poles cancel. |
| `check_G05_collect.py` | Part (c). (c1): row tests, exact in D. (c2): each source's pole and finite parts. (c3): totals, Φ5..Φ9, the leftover divergence, the decomposition of the pole part on the invariant basis, and the kinetic shift-symmetry constraint. (c4): d5 = 2(D−2)d1. (c5): finite non-counterterm remainders (9/40, ln(aa′), R2 d7/d9) and what the printed vertex B (133) leaves. The script ends with a two-column summary. |

## Main results (units: residues of K/(D−4), K = H^{D−4}/(4π)^{D/2})

**Allowed span.** The allowed pole space is span{V[I1], V[I2], V[I3], V[N3]}, which equals span{V[P1], V[P2], S3, S4}. A pole vector lies in it iff Φ5 = Φ6 = Φ7 = Φ8 = Φ9 = 0, where
- Φ5 = d5 − 2(D−2)d1,
- Φ6 = d6 − (D−2)d2 + (D−2)²d1,
- Φ7..Φ9 = d7..d9.

The printed kernels A (94) = S1 and A (95) = B (133) = S2 are not symmetric.

**Corrected total.** Every source is symmetric exactly in D.
- The residues of (d1..d6) are (−1/3, 23/3, 0, −38/3, −4/3, 50/3).
- Φ5..Φ9 vanish identically in D (R3). In R2, Φ7 and Φ9 are finite (25/216, 25/54) and have no pole.
- The pole part is (K/(D−4))[−⅓V[I1] + (23/3)V[I2] − 14V[I3] − 10V[N3]].
- There is no leftover divergence.
- There is no local ln(aa′) at D = 4. In the kinetic sector it is O(D−4) exactly in D.
- d5 = 2(D−2)d1 holds identically in D.
- The values agree with T27 (1) and T28 (2).

**Printed results.**
- B (165)/(174) and C (34)/(43) contain no H³a∂₀ term. They therefore leave an H³a∂₀ divergence Φ6 = 245/18 (B first forms), −331/18 (B second forms) and 128/9 (C).
- B's own intermediate S6 poles, which it does not collect, are 8 (57), −24 (67), −8/3 (151) and −2/3 (158). Its printed vertex (133) cannot remove any S6 pole.
- With every printed S6 term restored and the tables completed by symmetry, (57) alone still leaves Φ6 = 16.
- The kinetic shift symmetry is violated: Res d3^K = −76/3 printed, against 0 corrected.
- d5 = 2(D−2)d1 holds in every printed version, so it tests nothing.

**A's 9/40.** The term 9/40 H³a∂₀ splits as 7/40 + 1/20:
- 7/40 = (D−2)×A's own d2. This is the S6 image of the c2 counterterm, so it is an artifact of the printed vertex A (95).
- 1/20 comes from the excess of the Table III γ2 entry, 12(D−4)(D+2)/((D−2)(D+1)).

The counterterm-independent Φ6 for A is 2/5 with the signs of (123)/C (34), 1/20 with consistent signs, −1/5 in the T04-1 normalization, and 0 corrected.

**B's ln(aa′) line.** The printed line is (11/4, 11/2, −6, −3/2), and its own inputs give twice that. The corrected value is 0. It is not a counterterm-basis artifact: it is the sum of the errors of (57) and (72). The cancellation follows from the constant-metric Ward identity Σ_A ∝ (D−4).
