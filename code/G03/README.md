# G03 — global test of Paper B's kinetic–kinetic 3-point part (appendix Tables XI–XX and Table VI)

Paper B = S. Boran, E. O. Kahya, S. Park, arXiv:1704.05880v3. Notes: `../../notes/chapters/G03.tex`.

The engine (`g03lib.py`) was written for G03. It shares no code with T14–T17, T24, G01 or G02, and it does its own transcription of the printed rows (Tables XI–XX, pp. 32–36), Table I (p. 11) and Table VI (p. 23), all from 170–300 dpi renders. The arithmetic is exact (`fractions.Fraction`). Derivatives come from truncated Taylor jets in the conformal coordinates around rational points: bi-jets for d^α d′^α′ with |α|, |α′| ≤ 2, and uni-jets up to order 6 for the external operators.

Requirements: Python 3, sympy (1.14), mpmath (1.3). Run the scripts **one at a time**:

```
cd code/G03
python3 check_engine.py   # ~10 s   self-tests E1-E6
python3 check_G03a.py     # ~2 s    part (a): appendix test, D = 4, 5, generic powers
python3 check_G03b.py     # ~2 s    part (b): Table VI vs the direct D = 4 kernel
```

## Files

| File | Role |
|---|---|
| `g03lib.py` | The machinery. It provides: jets (`Jet`, `Point`), formal generic powers, the tensors B (42)–(44), the vertex from B (21) via sympy `euler_equations`, the kernel from the definition (13) by component contraction (`direct_kernel`), the nine terms of (62) by the Leibniz rule, power sums `PS`, the printed rows (`printed_rows`, with misprint/glyph switches), the ledger rows (`derived_rows`, T16 unit brackets), and the operators B (90)–(100) and the Table VI operators (`OpEngine`, `B_operator`). |
| `check_engine.py` | Self-tests. E1: jets vs sympy, D = 4, 5. E2: Box vs KW07 (I.93); Box², ∇⁴, ∇²Box, Box³ vs sympy. E3: tensor symmetries and the flat de Donder sum. E4: the vertex from (21) equals κ∂_μ[(−h^{μν} + ½η^{μν}h)∂_νφ]. E5: PS calculus. E6: off shell with generic powers, (13)+(21) equals the nine terms of (62) exactly for T^A, T^B, T^C separately (D = 4, 5). |
| `check_G03a.py` | Part (a). The brute-force normal part of the nine terms of (62) is compared with Σ_X X[f_X], group by group (term 2 ↔ C_A part; terms 1, 3, 4 ↔ C_A^{−1} part; terms 5–8 ↔ f(B); term 9 ↔ f(C)) and in total. Row versions: ledger; printed (with +C_C and −C_C); printed with misprint readings; glyph readings. It also checks the exact identifications of ledger entries T16-11 and T16-12. Setup: generic A, B, C = y^q, F = y^p with p generic or p = 1 − D/2; D = 4, 5; three spacelike points each; H = 13/10. |
| `check_G03b.py` | Part (b), D = 4, three spacelike points (H = 3/2). The direct kernel from (13)+(21), with the actual propagators including k ln(aa′), is compared with (62) and with T24's closed form. It also gives the split normal/log, Table I vs the direct log part, Table VI in versions b1 (12 ln x of Table I included), b2 (as printed, 12 ln x omitted), b3 (Table I recomputed with y-derivatives from the printed (72)) and b4 (ledger Table I), the ledger tables LR and LC, ablations, ratios, the components along ln(y/4) and ln(aa′), and an attribution of the printed failure. |
| `expected_output/*.txt` | The outputs of the three scripts. |

## Results

**Engine (E1–E6).** All residuals are exactly 0. (13)+(21) reproduces (62)–(63) off shell at D = 4, 5 (T14 confirmed by an independent route).

**Part (a)** (relative residual |RHS−LHS|/|LHS|; 2 dimensions × 2 F-powers × 3 points = 12 cases):

| rows | term 2 | terms 1,3,4 | terms 5–8 | term 9 | total |
|---|---|---|---|---|---|
| ledger (T16 derived), −C_C | **0 exactly** | **0** | **0** | **0** | **0**, ratio **+1** |
| ledger, +C_C | — | — | — | — | 2.0–2.3 (ratio −1.003 to −1.34) |
| printed, literal (+C_C) | 0.65–368 | 0.033–15.6 | 0.75–47 | 3.7–274 | 5.9–345 |
| printed + misprint readings, −C_C | 0.088–420 | 0.033–15.6 | 0.16–13.9 | 2.4–202 | 2.4–210 |
| + XVIII glyph as I² | | 1.7–1345 | | | 2.6–202 |

The total ratio RHS/LHS of the printed versions ranges from −344 to +300 and changes sign from point to point, so no constant normalization fits.

- T16-11: the printed C_A^{−1} part plus the ledger's missing n₀ terms reproduces the brute force exactly (12/12 cases), with the glyph read as I. Reading it as I² fails (0.93–1.3e3).
- T16-12: the printed f(B), with XIII 1/2 and XVIII y[BF′], minus the ledger's n₀ combination reproduces the brute force exactly (12/12). With the literal XIII 1/4 the residual is 2e-3 to 0.65; with the literal y[BF] it is 0.2 to 33.

**Part (b)** (units κ²H⁴/(4π)⁴; direct −iM̃² = −2476.81…, −27353.79…, −2.56514… at P1–P3):

- The definition route (13)+(21) equals (62) exactly, and equals T24's closed form −H⁴[384p³/y³ + 1920p²(a−a′)²/y⁴] exactly.
- The constant of iΔ_A gives 0, so the result does not depend on c.
- The three 1/y pieces cancel exactly. The kernel comes from −2 ln y alone (normal part) plus k ln(aa′).
- The ledger Table I (T15) equals the direct k ln(aa′) part exactly. The printed Table I and the y-calculus recomputation of the printed (72) both fail, and both leave a ln(aa′) dependence.
- Ratio direct/table at P1, P2, P3:

| version | P1 | P2 | P3 |
|---|---|---|---|
| b1 printed + 12 ln x | 0.2049 | 0.2810 | 0.0938 |
| b2 as printed | 0.1964 | 0.2800 | 0.0924 |
| b3 Table I in y-calculus | 0.2088 | 0.2982 | 2.915 |
| b4 ledger Table I | 0.5266 | 0.3185 | 4.390 |
| **LR (T24 corrected, rep. R)** | **1 exactly** | **1** | **1** |
| **LC (T24 canonical)** | **1 exactly** | **1** | **1** |
| LR without dropped logs (T24-6) | 0.593 | 0.895 | 0.253 |
| LR with printed Table I | 0.251 | 0.705 | 0.0875 |
| LR with y-calculus printed (72) | 0.257 | 0.823 | 0.897 |
| LR without the new row (T24-4) | 0.329 | 0.145 | 0.314 |

- Every printed version keeps a nonzero coefficient of ln(y/4) (1.6e3, 3.3e3, 3.2), which no change in the 1/x or Table I entries can remove. b1–b3 also keep a nonzero coefficient of ln(aa′).
