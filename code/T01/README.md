# T01 — Rescaled-frame action, vertices, diagram definitions and the frame map of −iM²

Code checks for task T01 of the audit of the conformally coupled (CC) scalar papers:

- Paper A: S. Boran, E. O. Kahya, S. Park, arXiv:1409.7753v2
- Paper B: same authors, arXiv:1704.05880v3
- Paper C: same authors, arXiv:1708.01831v3 = Phys. Rev. D 96, 105003 (2017)

The derivation itself is done by hand in the notes
(`../../notes/chapters/T01.tex`). These scripts are independent checks. They do
not use any printed target as an input. Printed targets are read only from
`printed_inputs.py`, and only to compare.

## Requirements

Python 3.10 or later, sympy (tested with 1.14.0), mpmath (tested with 1.3.0).
No network access is needed. Every script is standalone:

```bash
cd code/T01
python3 <script>.py
```

`jetcurv.py` is a helper module imported by two of the scripts, from this folder only.

## Files

| File | Purpose | Runtime |
|---|---|---|
| `printed_inputs.py` | Printed inputs used by T01 (A (3)–(7), (31); KW07 (I.4)–(I.6) from the prior audit; the definition sign of KW07 (I.168)), and the printed T01 targets (comparison only). All are sympy objects, each with its source and version. Sequential pass: `LEDGER_IN` (empty), and `CONTEXT`, the printed items read only for the frame identification and for the pointers to other tasks. | < 1 s |
| `derived.py` | The derived T01 results; `assemble(inputs)`, which recomputes every T01 target from an inputs dictionary; the comparison with the printed values; and the verdict table, which in the sequential pass has an origin column (new / inherited / –). Also in the sequential pass: `NEW_LEDGER_ENTRIES`, the four errors found by T01, and `corrected_outputs()`, the results that later tasks must use. | < 2 s |
| `check_seq_T01.py` | Check (8), sequential pass. A compact re-check with code independent of every script below. The curvature part uses plain `fractions.Fraction` truncated κ-series, with no sympy. (P1) R̃ and √−g̃R̃ to O(κ²) from exact random jets at D = 3, 4, 5, with a rank-10 fit from 14 jets and a conformally flat validation. (P2) A (10), A (11). (P3) The Weyl obstructions and the total-derivative coefficient at symbolic D. (P4) Weyl-mode cubic and quartic tests at symbolic D, with a negative control. (P5) A finite-dimensional model: the Hessian formula equals A (13) + A (14), the opposite sign fails, and M̃² = LM²L. (P6) The tree identity at symbolic D, the residual of the printed curvature term, the kernel map, C (57) and the cosmic-time operators. (P7) A (1). | ~1 s |
| `jetcurv.py` | Helper. Computes the exact Ricci scalar of `g = eta + kappa h` at a point from the 2-jet of `h`, from the textbook definitions only. Gives Taylor coefficients in κ, either exactly (adjugate/determinant, series division) or by truncated power series. Also evaluates the ten O(κ²) basis structures S1–S10 and R1. | — |
| `check_curvature_bracket.py` | Check (1). Exact R and √−g R to O(κ²), compared coefficient by coefficient with the derived R⁽²⁾ (8 terms), the derived (√−gR)⁽²⁾ (10 terms) and the printed brackets of A (12)/(15) = B (12)/(15). Cases: D = 3 fully symbolic jet, D = 4, 5, 6 random rational jets. A unique 10-coefficient fit from the exact data alone. Validation of the curvature routine on de Sitter (R = D(D−1)H²) and against direct differentiation. | ~2 min |
| `check_weyl_identity.py` | Check (2). The Weyl identity A (8) = B (8) = C (6), with the total derivative written out: ∂_μ[(D−2)/4 φ̃²√−g̃ g̃^{μν}∂_ν ln Ω]. Cases: conformally flat metric (D = 3–6), diagonal g̃ (D = 3, 4), non-diagonal polynomial g̃ (D = 3), and the de Sitter case at symbolic D. Negative controls are included. | ~10 s |
| `check_vertices.py` | Checks (3)–(4). The kinetic bracket B (14) and the vertex A (28) = B (21) against the exact metric. The conformal cubic vertex A (22) = B (19), with κ̃ = (D−2)κ/(8(D−1)). Polarization tests: distinct scalar and graviton legs for the kinetic vertices; two plane-wave gravitons for the quartic conformal vertex. Weyl-mode tests (h = ση) of the cubic vertices (c = (D−2)κ/4) and the quartic vertices, at symbolic D and at D = 3–6 by the Euler–Lagrange operator, with negative controls. | ~3 min |
| `check_definitions.py` | Check (5). A finite-dimensional ("lattice") model with exact rational data. The diagram definitions A (13), (14) = B (13) equal the O(g²) + O(λ) part of δ²(iΓ₁)/δφδφ, computed from the Hessian formula iΓ₁ = −½ ln det(−i S″) with the definition sign Γ = S − ½∫∫φM²φ. The frame map M̃² = ΛM²Λ, with the same coordinate measure in both frames. | ~1 s |
| `check_frame_map.py` | Check (6). The tree-level identity δS/δφ = a^{D/2−1} δS̃/δφ̃ at symbolic D. The printed curvature term of A (2)/B (1) fails it (missing √−g). The nonlocal term with M² = (aa′)^{D/2−1}M̃², checked numerically to 30 digits. C (57) and the tree modes. The transformation of the free 2-point functions. A (1). The cosmic-time mode operators in both frames, a pointer for T29. | ~10 s |
| `verify_independent.py` | Check (7), added at verification. It is self-contained and imports nothing from the scripts above. It uses routes that differ from theirs. (V1) R and √−g R to O(κ²) from the fully covariant Riemann tensor (g⁻¹ needed only at the point), with exact arithmetic over ℚ(κ), at D = 3, 4, 5, 7, plus a rank-10 fit. (V2) The Weyl identity with its total derivative, exactly at a point, for a generic non-diagonal g̃ at D = 3–7 (√−g̃ removed by Jacobi's formula), with negative controls. (V3) A (10), A (11), B (14) from the exact metric at D = 4, 5, 7. (V4) The Weyl-mode bracket from exact curvature at D = 3–7. (V5)–(V6) The tree identity at symbolic D, the residual of the printed curvature term, and the cosmic-time operators. (V7) A 0-dimensional model: the Hessian formula equals the diagram definitions A (13), (14), the opposite sign fails, and the frame map is M̃ = LML. | ~2–3 min |

## Expected output

`expected_output/<script>.txt` holds the output of each script, produced with
Python 3.13 / sympy 1.14.0 / mpmath 1.3.0 on macOS (Apple silicon).

- **`check_curvature_bracket.txt`.** Every line is `True` except
  `printed (12) bracket = R^(2) [label R~]`, which is `False` in every case.
  The line `printed (12) - R^(2) == (1/2)(S10 - S9)` is `True`. The fits give
  R⁽²⁾ = (−2, 1, 1, 3/4, 1, −1, −1/2, −1/4, 0, 0) and
  (√−gR)⁽²⁾ = (−2, 1, 1, 3/4, 1, −1, −1/2, −1/4, −1/2, 1/2), unique (rank 10), with zero residual on fresh jets.
- **`check_weyl_identity.txt`.** Every residual is 0. The negative controls
  behave as stated: dropping the total derivative gives a nonzero residual, and
  so does the wrong coupling at D = 5. The coupling 1/12 gives zero residual at
  D = 4, as expected, since 1/12 is the conformal value there.
- **`check_vertices.txt`.** Every check is `True`/0. The Euler–Lagrange
  expressions vanish. The negative controls give nonzero expressions. At D = 4
  the quartic difference vanishes identically as a polynomial, because both sides
  are −κ²φ̃²(∂σ)²/8 there. sympy therefore returns a single trivial equation, `[0]`.
- **`check_definitions.txt`.** Hessian = diagrams `True`. The opposite sign
  convention gives `False`. The frame map gives `True`, and the wrong-measure
  variant gives `False`.
- **`check_frame_map.txt`.** The residuals are 0. The printed curvature term
  leaves the residual 2H²(a³ − 1/a)f. The nonlocal term agrees to about 1e-31.
- **`derived.txt`.** Every comparison is `agree`, except A (12) read as R̃ (basis structures S9, S10 of `jetcurv.py`)
  and the A (2)/B (1) curvature term.
- **`verify_independent.txt`.** Every check is `True` or has residual 0, with
  two exceptions. The negative controls are nonzero, as stated. The line
  `printed (12) bracket == R~^(2)` is `False` for every jet. The fits give the
  same eight and ten coefficients as above (rank 10, zero residual).
- **`check_seq_T01.txt`.** Every line is `True` or 0, except the lines meant
  to fail:
  - `printed (12) bracket == R~^(2)` is `False` for every jet;
  - the opposite sign convention in (P5) is `False`;
  - the kinetic-coupling-κ̃ control in (P4) leaves a nonzero term;
  - the printed curvature term in (P6) leaves `2*H**2*(a - 1)*(a + 1)*(a**2 + 1)*f(a)/a`, i.e. 2H²(a³ − 1/a)f.

  Both fits return rank 10, with the hand-derived coefficients.

## Sequential pass (2026-10-19)

T01 is layer L0 and has no upstream task. The corrections ledger it received
was empty, so every input is used as printed and no error is inherited. In
this pass:

- the printed equations were re-read from fresh page renders;
- the derivation was redone by hand;
- `check_seq_T01.py` was added;
- `printed_inputs.py` and `derived.py` were updated and re-run.

The first-pass scripts (`check_curvature_bracket.py`, `check_weyl_identity.py`,
`check_vertices.py`, `check_definitions.py`, `check_frame_map.py`,
`verify_independent.py`) were not re-run, to keep the load on the shared
machine low. Their inputs are unchanged, the verifier had reproduced their
outputs, and `check_seq_T01.py` repeats the facts they establish with
independent code. Their expected outputs are those of the first pass.

No verdict changed. The four new ledger entries, all with no numerical
downstream effect, are in `derived.NEW_LEDGER_ENTRIES`:

- T01-1, typo: the A (12) = B (12) label;
- T01-2a, typo: the missing √−g in A (2) and B (1);
- T01-2b, typo: the index in B (1);
- T01-2c, convention: the unstated frame of M² in A (2) and B (1).

## Findings encoded here (details in the notes)

1. A (12) = B (12) is labelled R̃, but its O(κ²) bracket is the expansion of
   √−g̃R̃. Read as R̃, it is off by +½hR⁽¹⁾. Verdict: typo. It is used correctly in
   A (15) = B (15), which are confirmed with all ten coefficients.
2. A (2), its restatement and B (1) lack √−g on the (1/6)Rφ term (typo). B (1) also
   has the index typo ∂_μ…∂_μ (typo). These equations are written for the
   physical field. Their kernel must be M² = (aa′)^{D/2−1}M̃² (= aa′M̃² at D = 4),
   where M̃² is the kernel actually computed for φ̃. This is never stated
   (convention).
3. A (13), (14) = B (13) are the O(κ²) 1PI two-point function with the
   definition sign −iM² = δ²(iΓ₁)/δφδφ of A (2)/C (9)/KW07 (I.168). Confirmed.
4. The Weyl identity holds up to the total derivative
   ∂_μ[(D−2)/4 φ̃²√−g̃ g̃^{μν}∂_ν ln Ω], which A (8)/B (8)/C (6) omit. This has no
   effect on the vertices.
5. A pointer outside T01 (owned by T29): in the rescaled frame the cosmic-time
   mode operator is ∂_t² + H∂_t + k²/a², with source −a^{−2}∫M̃²…. C (27) prints 3H∂_t.

Re-run check (20 Oct 2026): every script with a stored output was run on its own, one at a time, and its output agrees with `expected_output/<script>.txt` (byte-identical, except that `check_weyl_identity.py`, `check_curvature_bracket.py`, `check_vertices.py` and `verify_independent.py` print their elapsed times, which differ slightly from run to run). This includes the six first-pass scripts mentioned above.
