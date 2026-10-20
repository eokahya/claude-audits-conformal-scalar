# T10 — Counterterms for the rescaled field and the allowed local structures (Papers A, B, C)

Paper A = arXiv:1409.7753v2, Eqs. (92)–(103) (and the uses in (119), (123), (128)–(129), Tables I–III);
Paper B = arXiv:1704.05880v3, Eqs. (131)–(136), (151), (158), (171)–(174), Tables III–V, VII–IX;
Paper C = arXiv:1708.01831v3, Eqs. (10), (11), (34)–(43).
Notes: `notes/chapters/T10.tex`.

**In plain words.** The papers renormalize with four local counterterms. These scripts check which local terms are allowed for
the rescaled field φ̃ = a^{D/2−1}φ, what the printed counterterm Lagrangians and their vertices really are (by taking the second
variation literally), with which sign the counterterm vertices enter −iM̃², and what follows for the tables of Papers A, B and C.

Requirements: Python 3.10+, SymPy (tested 1.14.0), mpmath (tested 1.3.0). No network access.

```bash
cd code/T10
python3 check_03_vertices.py                                       # one script
python3 check_03_vertices.py | diff - expected_output/check_03_vertices.txt
```

Run the scripts one at a time. `python3 run_all.py` runs all of them one after the other (about 90 s) but **overwrites**
`expected_output/`. Each script prints a last line `runtime ... s`; the stored outputs omit it (`run_all.py` strips it), so a
`diff` shows only that line.

| script | what it does | expected result | runtime |
|---|---|---|---|
| `common.py` | shared machinery: coordinates, `a=-1/(Hη)`, Box from the printed coefficients, Euler–Lagrange (= second variation) operator, flat-measure adjoint, canonical form with symbolic D, decomposition on the structures S1..S9 (`decompose`, with a back-substituted linear solve `solve_checked`) | helper, imported by the others | — |
| `printed_inputs.py` | printed inputs (A (62)=B (55), A (4),(31),(3),(7),(16), A (13)-(14), A (2)/C (9), the printed counterterm Lagrangians A (93),(102)=B (131),(135)=C (10), KW07 basis B1..B5) as SymPy objects, dict `INPUTS`; sequential pass: `LEDGER_STATUS` (ledger entries touching each input) and `CORRECTED_INPUTS` (equal in value to `INPUTS`) | prints the inputs and the ledger status of each | < 1 s |
| `printed_targets.py` | printed targets (vertices A (94)–(96),(103), B (132)–(134),(136); bookkeeping of A, B, C; A (119), B (151), B (158); A Tables I–III rows and totals; B table entries/totals used; d_i of A, B, C) — comparison only | prints the printed targets | ~1 s |
| `derived.py` | `corrected_outputs()`: the sequential-pass results for later tasks (insertion rule, literal vertices, images, basis change, allowed conditions, renormalized family); `assemble(inputs)`: conformal identity, rescaled images a^{D/2+1}□^k(a^{1−D/2}δ), exact-D rescaled invariants (closed forms with explicit total derivatives), literal second variations of the printed Lagrangians, basis change, symmetric-kernel space, flat-limit space, insertion sign, bookkeeping | `assemble(CORRECTED_INPUTS) == assemble(INPUTS)`; prints the corrected outputs | ~7 s |
| `check_01_background_invariants.py` | A (92): background curvature (D=3,4,5), Riem², Ric², Weyl, □R; reduction of all four-derivative invariants (incl. φ²Riem², φ²□R and Λ terms) to three structures (D=4,5) | all `True` | ~3 s |
| `check_02_rescaled_invariants.py` | A (93) exactly in D: conformal identity, power rule, closed forms (symbolic D and D=4,5,6), printed P1..P4 vs the images, isometry test (D=4) showing P1 is not de Sitter invariant | all `True` except the intended `spatial: False` (printed P1, P4 and N3 are not invariant under the spatial isometry) | ~15 s |
| `check_03_vertices.py` | literal second variations vs A (94)–(96),(103), B (132)–(134),(136); images vs A (115)–(116); symmetric-kernel test of each printed vertex; KW07 (130); D=4,5,6 and a second route | `False` exactly for A (94), A (95) = B (133) (missing terms printed; these printed vertices are not symmetric kernels); all other `True` | ~8 s |
| `check_04_completeness_CC.py` | span test without shift symmetry (28 candidates, D=4,5,6): basis B1..B6; map to φ̃ | rank 6 basis; the printed and the invariant vertices span the same 4-dim space (`True`) | ~15 s |
| `check_05_allowed_structures.py` | symmetric kernels in span(S1..S9) exactly in D; flat-limit condition; intersections with the printed vertex spans | dimension 6 at D = 4, 5, 6 with d₅ = 2(D−2)d₁, d₆ = (D−2)(d₂−(D−2)d₁); `symmetric alone: False` for single non-symmetric structures, as intended | ~8 s |
| `check_06_sign_and_bookkeeping.py` | insertion sign from A (14) and A (2), Gaussian model; which sign A (128), B (171)–(172), C (40)–(41) need; A (123) signs vs A's tables; corrected finite H³a∂₀ term | all `True`; the H³a∂₀ coefficient 1/20 (table sign) vs 2/5 (sign printed in A (123)) | ~5 s |
| `check_07_consequences.py` | observations for other tasks: A (119), A Tables I–III (incl. a row-sum transcription test), B (151), B (158), B table entries/totals, d_i residues vs the T10 results | all `True`; residues of d₂ − (D−2)d₁ for B and C printed | ~6 s |
| `check_08_flat_limit.py` | H→0 at fixed comoving time: which structures/vertices are Poincaré invariant | `Poincare invariant: False` only for N1 and N2 | ~5 s |
| `check_09_input_variants.py` | targets for printed-input variants: rescaling exponent a^{D/2−1} (A (7),(16)) vs the D=4 form a (text before A (93)); c4 missing in A (102)/B (135); printed ΔL1 vs the invariant image | the `False` lines are the expected failures of the wrong rescaling exponent s = 1 | ~11 s |
| `check_10_sequential.py` | sequential pass, independent route (no shared code): plane waves in space, operators in conformal time with a' = H a^2 and the 1D adjoint; power rule, conformal identity, literal vertices and their symmetry, images vs T09 (116), basis change, non-invariance of P1, symmetric space; hand-off numbers from printed values (residues of d2-(D-2)d1 for B, C; A's X6-2X2) | all `True` except the intended `False`: the literal vertices differ from the printed A (94), A (95) = B (133), which are not symmetric | ~3 s |
| `run_all.py` | runs everything one script at a time, **rewrites** `expected_output/` | — | ~90 s |

Main results (exact in D):
* invariant images for φ̃=a^{D/2−1}φ: ½√−g(□φ)² = ½a²[(□+(D−2)Ha⁻¹∂₀+¼D(D−2)H²)φ̃]²; −½H²√−g g^{μν}∂φ∂φ ≃ −½H²∂φ̃·∂φ̃+⅛D(D−2)H⁴a²φ̃²; ½H⁴√−gφ²=½H⁴a²φ̃²; −½H²a^{D−2}(∇φ)²=−½H²(∇φ̃)².
* printed ΔL1=½c1κ²a²(□φ̃)² is **not** de Sitter invariant: ≃ ½c1κ²a⁻²(∂²φ̃)² − ½(D−1)(D−2)c1κ²H²(∂φ̃)² + ½D(D−2)c1κ²H²(∇φ̃)².
  The printed four Lagrangians nevertheless span the correct 4-dim counterterm space.
* literal vertices: c1 → a²□²+(D−2)H²a²□+2(D−2)Ha∂₀□ (= B (132); A (94) incomplete);
  c2 → H²a²□+(D−2)H³a∂₀ (A (95)=B (133) miss the H³a∂₀ term); c3, c4 as printed.
* allowed δ-structures: d₅=2(D−2)d₁ and d₆=(D−2)(d₂−(D−2)d₁) for the coefficients of Ha∂₀□δ and H³a∂₀δ.
* counterterm vertices are **added** to −iM² (A (14), A (2)); B, C use this; A (128) with the printed (123) needs subtraction (convention); the d-terms of (123) carry the opposite sign to A's table headers taken at face value, and which sign is true is T11's question.

Correction log (this folder): (i) `B_TABLE_ALPHA['S3']` (B Table III, α) was first transcribed as −D(D−2)³/(16(D−1)); the 400 dpi render reads −D³(D−2)/(16(D−1)), which agrees with the derived image. (ii) `decompose` originally trusted `sp.solve`, which silently drops equations free of the unknowns; it now back-substitutes into every equation (`solve_checked`). No earlier output changed.

To propagate a corrected input: `from derived import assemble; from printed_inputs import INPUTS; inp = dict(INPUTS); inp[...] = ...; assemble(inp)` (example: `check_09_input_variants.py`).

Sequential pass (this folder, after the ledger T01-1 ... T09-2): no ledger entry changes the value of a T10 input
(`printed_inputs.LEDGER_STATUS`); T01-2a/2c only fix the reading of the definition (vertices are second variations
with respect to phi~ and enter -iM~^2; the insertion sign is read from C (9) / T01 (4)). `assemble(CORRECTED_INPUTS)`
equals `assemble(INPUTS)`; the outputs of check_01..check_09 are unchanged. New: check_10_sequential.py,
`corrected_outputs()`. Ledger labels of the new errors: T10-1 (A (92)), T10-2 (A (93)=B (131)=C (10), convention),
T10-3 (A (94)), T10-4 (A (95)=B (133), substantive), T10-5 (allowed structures, substantive), T10-6 (A (128) sign,
convention), T10-7 (B remark on KW07 (130)), T10-8 (c4 missing in A (102)=B (135)), T10-9 (notational typos).

Re-run check (20 Oct 2026): every script was run on its own, one at a time; all outputs agree with `expected_output/`
(apart from the stripped `runtime` line).
