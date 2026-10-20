# G02: global pointwise test of Table IV of Paper A at D = 4

Paper A is S. Boran, E. O. Kahya, S. Park, arXiv:1409.7753v2. The notes are in `../../notes/chapters/G02.tex`.

## What is compared

All comparisons are at x ≠ x′, D = 4, three rational spacelike point pairs, with exact arithmetic (30-digit decimals are printed).

- **(a) The conformal–conformal 3-point self-mass, evaluated directly.**
  - (a1) From the definition A (13) with the vertex A (22), normalization included. sympy's Euler–Lagrange routine derives the operator of δS/δφ from the printed Lagrangian (22), then contracts it component by component with the tensor propagator A (42), (44)–(46).
  - (a2) From the printed A (26).
  - Both use the actual D = 4 functions, A(y) + k ln(aa′) = N(4/y − 2 ln y + c) + 2N ln(aa′), B = C = F = 4N/y, and naive derivatives in all eight coordinates.
- **(b) The 13 operators of Table IV acting on their coefficient functions.** The table is evaluated:
  - as printed;
  - in the T12 variants: (114) recomposed from (106) and (113) (ledger T09-2), corrected Totals (T07-1), and the T08-1 logarithms;
  - by a direct route: the Totals, without localization.

Units are κ̃²H⁴/(4π)⁴, with H = 3/2. The factor (aa′)^{D/2−1} → aa′ of A (91) is already part of the Table IV operators: for example, row 1 is (aa′)³□³/H² = aa′·α·□/H².

## Requirements and running

Python 3, sympy (1.14) and mpmath (1.3). Run the scripts **one at a time**:

```
cd code/G02
python3 check_engine.py         # ~35 s   engine self-tests E1-E7
python3 check_G02_direct.py     # ~3 s    part (a)
python3 check_G02_tableIV.py    # ~2 min  part (b), comparison, attribution, inverse problem, rank
```

## Files

| File | Role |
|---|---|
| `g02lib.py` | Machinery. Points (common x′, H = 3/2). `DirectKernel` (part (a)): vertex from (22) by Euler–Lagrange, tensors (44)–(46), exact 4-derivative values, the kernel from (13)+(22) and from (26) with both placements of the middle term. `FieldOps` (part (b)): exact x-derivatives in QQ(η, x1, x2, x3) on pairs P ln(y/4) + Q, and □ of (62) and ∇² applied literally. It also holds the transcriptions: printed Table IV (p. 16, 400 dpi), T12's corrected rows, and the printed Totals of Tables IX–XIX (pp. 22–27, 300 dpi). It also holds the corrected Totals (T07-1/T08, T08-1), the nonlocal parts of (112)–(114) and (A.114′), the row assembly and the direct route. |
| `check_engine.py` | Self-tests. E1: the vertex from (22) equals −2κ̃R1. E2: tensor symmetries and the flat de Donder sum. E3: D → 4 limits of (48)–(50). E4: □ and ∇² against the y-space forms. E5: comparison with plain sympy differentiation. E6: the localization lemma (1/y⁴ only from (A.114′)). E7: the double-divergence term of (26) vanishes at D = 4. |
| `check_G02_direct.py` | Part (a), with the controls k ln(aa′), constant, split 1/y versus ln y, off-shell deformations (ratio (a1)/(a2)), pair-asymmetric tensor (T04-3), and (66) with the printed (67) versus the (60) coefficients (T04-2). |
| `check_G02_tableIV.py` | Part (b). Variants V0 (printed), V1 (printed Totals + (A.114′)), V1u (form T1+T2+T3), V1p ((114) as printed), V2 (corrected Totals, no logs), V3 (corrected + logs = T12), V3T (T12 rows), leave-one-out, and the direct route. Then the comparison with (a), the attribution, the T12/T08 closed forms, the inverse problem and the rank analysis. |
| `expected_output/*.txt` | Outputs of the three scripts. |

## Expected results

- **(a)** The kernel is exactly 0 at P1, P2 and P3, for (13)+(22) and for (26) in both placements. It is also 0 at an extra timelike point.
  - The individual terms are large: at P1 the largest of 150 nonzero contributions is 1.9e4 × |iΔcf|.
  - The 1/y and the −2 ln y parts cancel exactly.
  - k ln(aa′) and the constant give exactly 0.
  - Off-shell (C → 1.01 C, or A → A + y), the ratio (13)+(22) : (26) is exactly **4** at every point (ledger T04-1).
  - With a pair-asymmetric tensor, only the (24)–(25) placement matches (T04-3).
  - (66) with the printed (67) is nonzero (−1.03e4, −3.22e5, −9.59); with the (60) coefficients it is 0 (T04-2).
- **(b)** The sum S = Σ_r O_r[g_r] at P1 / P2 / P3:
  - V0, printed Table IV: 23018.32…, 212947.88…, 26.4897…. This is 28–53 % of the largest single row, nonzero, and no constant normalization or sign can match (a) = 0.
  - V1 (T09-2 only): 24318.6…, 214709.6…, 31.149…. V1 equals the direct route on the printed Totals exactly.
  - V1u equals V0 row by row, so the printed table is the printed Totals assembled with T1+T2+T3.
  - V2 (T07-1, no logs): −3162.56…, −1636.57…, −4.447….
  - **V3 = V3T = direct corrected = 0 exactly.**
  - Leave-one-out from V3: every single correction is necessary.
  - Attribution at P1: S(V0) = −1300.3 (T09-2) + 27481.2 (T07-1) − 3162.6 (T08-1).
  - The T12/T08 closed forms agree to 4e-47.
- **Inverse problem.** Fix the other nine printed Totals and require S ≡ 0. The D = 4 coefficients of Table XVI (1/y², 1/y) and the ε1 and ζ logarithms then come out uniquely as (−2/5, −21/32, 9/32, −1/32) H⁴/π⁴, which are exactly the ledger values (T07-1 via T08, T08-1).
- **Rank.** The pointwise D = 4 test constrains 24 of the 55 D = 4 Total coefficients (40 points; confirmed symbolically in (y, u)). No single coefficient is invisible. The null space has dimension 31: 10 trivial directions (γ3, ε3) and 21 non-trivial ones.
