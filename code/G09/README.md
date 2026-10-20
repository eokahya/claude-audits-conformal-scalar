# G09: contact terms hidden in the external operators of the nonlocal tables (Papers A, B, C)

Notes: `../../notes/chapters/G09.tex`. Papers: A = arXiv:1409.7753v2, B = arXiv:1704.05880v3, C = arXiv:1708.01831v3 (with Erratum PRD 98, 029903).

## What the test does

The finite nonlocal tables (A Table IV, B Table VI, B Table X; copied into C Tables I–III) consist of rows
`A(a,a′) H^h Lap^j Box^k [g(x)]` with `g ∈ {ln x/x, 1/x, ln x}` and `x = y/4`. The localization identities A (105)–(114) are
exact only if these operators act as distributions on the locally integrable `g`. Read this way, a row contains
δ-function terms at x = x′. G09 computes these contact terms, checks whether the papers' local tables already contain them, and
classifies them (counterterm form or not).

**Method (new for G09): exponent scheme.** `Lap^j Box^k [x^−ν]` is expanded pointwise into monomials `C_M(ν) a^α a′^β x^−(ν+i)`.
Each monomial, continued in ν, has simple poles with local residues `R_M`. These are computed from
`Res (Δx²)^−s = iπ²(∂²)^n δ⁴ / (4^n n!(n+1)!)` (Feynman prescription, as in A (105)/(109)), a recursion for `Δη^j (Δx²)^−s`, and
the exact Taylor series of `a(η′)` about η.

- Since `x^−ν` is locally integrable for ν < 2, the poles cancel in every row: `Σ_M C_M(ν₀) R_M = 0`.
- A row's contact content is then `Σ_M C_M′(1) R_M` on 1/x and `−½ Σ_M C_M″(ν₀) R_M` on ln x/x (ν₀ = 1) or ln x (ν₀ = 0).
- **Canonical contents.** For a combination of rows that vanishes for x ≠ x′, the finite-part distributions cancel identically. Its
  contact content is then **canonical**, i.e. it does not depend on the finite-part prescription.
- **Single rows.** The content of a single row is canonical only for `Box^k` acting on `1/x`, which is (105)/(109) iterated. For ln x/x,
  ln x and for Lap rows the pointwise image is not locally integrable, so the content of a single row depends on the prescription.

Local kernels are decomposed on T10's basis S1…S9 (a²□², H²a²□, H⁴a², H²∇², Ha∂₀□, H³a∂₀, ∇²□, a⁻²∇⁴, Ha⁻¹∇²∂₀). The
counterterm span is `{V[P1] = S1 + 2S2 + 4S5, V[P2] = S2 + 2S6, S3, S4}`.

Requirements: Python 3, sympy (1.14), mpmath (1.3). Run the scripts **one at a time**:

```
cd code/G09
python3 check_G09_engine.py    # ~25 s  (a) validation of the engine
python3 check_G09_tables.py    # ~2 s   (b) pointwise check of the transcribed tables (null / closed forms)
python3 check_G09_content.py   # ~3 s   (c) canonical contents of the null combinations; all pairings; totals for C
python3 check_G09_rows.py      # ~8 s   (d) row-by-row contents, corrected and printed tables
```

Outputs are in `expected_output/<script>.txt`.

## Files

| File | Content |
|---|---|
| `g09lib.py` | Engine. Pointwise action of Box and Lap on x^−ν; residues of a^α a′^β x^−s; contact content of rows; local-kernel algebra (∂₀, ∇², □); S basis, transposition, symmetry and counterterm tests; unit conversion to `iκ² S_j/16π²`. |
| `g09_tables.py` | Data. Corrected tables (T12 V5 and V5b; T24 rep. R and canonical; T26 canonical, R3, R2) and printed tables (A IV, B VI with its ln(aa′) entries separately, B X), with weights W/κ² = −1/36, 1, 1/12 (corrected) and 1/144, 1, 1/144 (printed headers). |
| `check_G09_engine.py` | (E1) residues equal a de Sitter-invariant recursion; (E2) transposition; (E3) A (105)/(109) at D = 4; (E4) T10's V[I1], V[I2], S3 reproduced; (E5) pole cancellation for 42 row types; (E6) pointwise engine equal to explicit coordinate differentiation; (E7) the symmetric subspace of T10. |
| `check_G09_tables.py` | Every corrected table equals its ledger closed form pointwise (A: 0; B VI: −[384(aa′)³/y³ + 1920(aa′)²(a−a′)²/y⁴]; B X: −1536(aa′)³(y+4)/y⁴). The printed tables do not. |
| `check_G09_content.py` | Canonical contents of A IV (V5, V5b), VI R − canonical, X R3 − canonical, X R2 − R3. Compared with T31 (late-time constants), T11 (V5/V5b local parts), T25 (R2/R3 local parts) and T26 (2). Totals for Paper C. |
| `check_G09_rows.py` | Per-row contents: the canonical part (Box^k on 1/x) and the x-scheme content, for the corrected and printed tables; the ln(aa′) entries of printed B VI; the Lap Box² rows of B VI (T24-4). |

## Main results

All values are coefficients of `iκ² S_j/16π²` in −iM̃², rescaled frame, B/C sign.

- **A Table IV (corrected), canonical content.**
  - V5: `L_hid = (31/60) V[P2] + (161/60) S3 − (37/90) S4`.
  - V5b: `L_hid = −(47/180) V[P2] − (277/180) S3 + (23/90) S4`.
  - Both are of counterterm form. The S3 parts equal T31's late-time values exactly.
  - `L_T11 + L_hid` is booking independent: `K4 = (1/6) V[P2] + (1/3) S3 − (2/9) S4`, the complete CC–CC 3-point local kernel at D = 4. There is no H³a∂₀δ⁴ term independent of V[P2], and no ln(aa′).
- **B Table VI.**
  - `[R − canonical] = −(277/12) V[P2] − (140/3) S3 + (151/6) S4`, of counterterm form. The S3 part equals T31's −140/3.
  - The canonical table therefore pairs with the finite local parts d2 = 3/4, d3 = −5/2, d4 = 3/2, d6 = 21/2, with T23's poles.
  - The H⁰ contact content of the corrected tables is zero.
  - The T24-4 companion row cancels the ∇²□ and Ha⁻¹∇²∂₀ content of row 11.
- **B Table X.**
  - `[R3 − canonical] = 0`, confirming T26 (2).
  - `[R2 − R3] = L_R3 − L_R2` of T25 in all nine structures, including `−(25/216)(S7 + 4 S9)`. The R2 table therefore compensates T25's non-counterterm R2 terms d7 = 25/216 and d9 = 25/54 exactly.
- **No double counting.**
  - The papers' local tables contain only the explicit δ^D terms of the localization identities.
  - In every corrected pairing the hidden terms either are of counterterm form or exactly compensate the explicit local part.
  - Nothing has to be added to the local source of C (27)/(44). C's method pulls Box out of the integrals (55), so it already includes the hidden terms.
- **Printed tables.**
  - The canonical (Box^k on 1/x) parts are of counterterm form.
  - Printed B VI row 11 has no T24-4 companion. It leaves a non-counterterm contact term (S1, S5, S7, S9).
  - The printed ln(aa′) entries (T15-4) carry ln(aa′)-weighted contact terms. These vanish with their Lap rows at k → 0.
