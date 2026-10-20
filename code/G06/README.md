# G06: short-distance (flat-space) limit of the one-loop self-mass (Papers A, B, C)

Notes: `../../notes/chapters/G06.tex`. Papers: A = arXiv:1409.7753v2, B = arXiv:1704.05880v3, C = arXiv:1708.01831v3, E = Erratum PRD 98, 029903.

## What the test does

The one-loop self-mass of the conformally coupled scalar is computed independently in flat space. The ingredients are the de Donder gauge (the H → 0 form of B (33)–(48), i.e. B (179)), the rescaled-frame vertices (A (24)–(25) = B (19), and B (21) with coupling κ, T18-1) and dimensional regularization. The results are:

| part | flat result (rescaled frame) |
|---|---|
| CC–CC | −4κ̃² G·(−2(D−1)/(D−2))∂⁴G = 8κ̃²(D−1)/(D−2) G·i∂²δ → 0 in DR |
| KK | −κ²∂²[G∂²G] = −iκ²∂²[Gδ] → 0 in DR (numerator 4p²ℓ², scaleless) |
| cross | −4κκ̃∂²(∂G·∂G) = −2κκ̃∂⁴(G²) (κκ̃ p⁴ × bubble) = −6144κκ̃/((4π)⁴Δx⁸) for x ≠ x′ |

At short distance the de Sitter kernel is (aa′)^{1−D/2} times the flat one. This yields two comparisons with the papers:

* **(i) the a²□²δ divergence d1.** The flat bracket is b1 = 0, 0, −1/(D−1) (exact in D, with the papers' scale x = y/4). This is compared with A (124), B (153), (160), (166) and C (35) = E (1).
* **(ii) the H⁰ part of the nonlocal tables.** The tables compared are A Table IV, B Table VI (= C Table II) and B Table X (= C Table III up to row 1), each printed and corrected (ledger). The H⁰ part is extracted exactly, including the subleading contributions of rows with more □'s or ∇²'s. It is then compared with the flat kernel for every candidate cross weight: κ̃², κκ̃, (8(D−1)/(D−2))²κ̃² = κ² (B (165) literal) and (8(D−1)/(D−2))²κ² (common-unit reading).

All arithmetic is exact (sympy), except for the mpmath series check of B (46)–(48). Requirements: Python 3, sympy (tested with 1.14), mpmath (1.3). Run the scripts **one at a time** from this folder:

```
cd code/G06
python3 check_G06a_flat.py     # ~16 s  flat-space computation (propagator, brute-force contractions, DR, momentum numerators)
python3 check_G06b_tables.py   # ~11 s  H^0 parts of the tables, cross normalization, d1 comparison
python3 check_G06c_ycalc.py    # ~32 s  y-calculus identities and an explicit-coordinate H -> 0 limit
```

The outputs are in `expected_output/<script>.txt`. Each script ends with `ALL CHECKS PASSED`.

## Files

| file | content |
|---|---|
| `g06lib.py` | Written for G06; shares no code with the T tasks or G01–G05. It provides the D = 4 y-calculus (□f(y) = H²[(4y−y²)f″+4(2−y)f′], ∇²f(y) = aa′H²[P+uQ]f) and the reduction of a table row to (aa′)³H⁸Ψ(y,u). It extracts the flat limit as the part of Ψ homogeneous of degree −4 in (y, w = u−2), checking for more singular orders, ln H terms and Δη dependence (Lorentz violation). |
| `g06_tables.py` | The tables. **Printed:** A Table IV, B Table VI (row 11 in both readings), B Table X and C Table III, transcribed for G06 from 130-dpi renders. **Corrected:** T12 (3), T24 (2)/(4), T26 (2)/(3)/(4), and V0 (T26-1/T26-3). |
| `check_G06a_flat.py` | Part (a). (1) Σ_I T^I of B (42)–(44) equals the de Donder tensor of B (179) at D = 4..7. The printed A, B, C of (46)–(48) behave as F(y)[1+O(y)] at D = 4.3 and 5.4, and (aa′)^{D/2−1}F = G exactly in D. (2) A brute-force tensor contraction at D = 4, 5 with x and x′ as separate coordinates and generic functions g_s, g_h, for all four orderings. (3) The DR localization, exact in D: pole, d1 bracket, Laurent expansion and finite nonlocal part. (4) Momentum-space numerators with explicit vectors at D = 4..7. |
| `check_G06b_tables.py` | Part (b). (b1) The engine reproduces the ledger closed forms T12 (= 0), T24 (1) and T26 (1) exactly, to all orders in H. (b2) The H⁰ part of all 12 tables. (b3) The ratios for each cross normalization. (b4) d1 compared with A (124), B (153), (160), (166) and C (35). |
| `check_G06c_ycalc.py` | Part (c). The two y-calculus identities and [□,∇²] = 0, checked in explicit conformal coordinates with B (55). One row, (aa′)³□³/H²[ln x/x], is taken to H → 0 in explicit coordinates and matches the engine. The flat limits of the closed forms are checked in explicit coordinates. |

## Main numbers

* Flat cross kernel: −6144κκ̃/((4π)⁴aa′Δx⁸), i.e. Ψ_lead = −6144/y⁴ in units κκ̃H⁴/(4π)⁴.
* Flat finite nonlocal part: (κκ̃/(32π⁴))∂⁶[ln(μ²Δx²)/Δx²]. This equals a single row (aa′)³□³/H²[2 ln x/x] in units κκ̃H⁴/(4π)⁴.
* Flat d1, in units H^{D−4}/(4π)^{D/2}: −Γ(D/2)/((D−1)(D−3)(D−4)) = −1/(3(D−4)) + 5/18 + γ/6 + O(D−4).
* H⁰ coefficient A/(−3072) of each table, in its own unit:

  | table | A/(−3072) |
  |---|---|
  | A Table IV, printed and corrected | 0 |
  | B Table VI, corrected (R and canonical) | 0 |
  | B Table VI, printed, row 11 read /H² | 5/12, plus a Δη-dependent (Lorentz-violating) part |
  | B Table VI, printed, row 11 literal | 0 (but that row has mass dimension 8) |
  | B Table X, printed | 4 |
  | C Table III v3 | 2 |
  | V0 | 2 |
  | corrected canonical, R3, R2 | 2 |

  The naive "row 1 + 2 × row 5" sum of the G06 plan gives 49/12 for R2, although R2's H⁰ content is exact. The naive sum is not representation invariant; A is.
* Cross ratio to the flat truth at D = 4, for each weight:

  | table | κ̃² | κκ̃ | κ² (B (165)) | 144κ² |
  |---|---|---|---|---|
  | B Table X, printed | 1/6 | 2 | 24 | 3456 |
  | C Table III v3, V0, corrected | 1/12 | **1** | 12 | 1728 |

* d1: B (160) = B (166) = (κ̃/κ) × flat, exactly in D. C (35) = E (1) equals the flat value through O(1). A (124) = B (153) = 0 agree with the flat value.
