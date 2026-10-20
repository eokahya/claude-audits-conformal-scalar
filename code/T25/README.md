# T25 — Paper B: cross local terms, Tables VII–IX and the cross d1–d5 (sequential pass)

Paper B = Boran, Kahya, Park, arXiv:1704.05880v3. Chapter: `notes/chapters/T25.tex`.

All scripts are standalone (sympy, mpmath only): `cd code/T25 && python3 <script>.py`. Run them **one at a time**.
Outputs of the last run are in `expected_output/<script>.txt` (derived.py also writes `derived_targets.json` and
`corrected_outputs.json`).

## Inputs

| File | Content | Runtime |
|---|---|---|
| `printed_inputs.py` | printed inputs: Totals of Tables XXI–XXXI, local parts (145)–(146), (148)–(150), operators (90)–(100), κ̃ (19), (108), (112), vertex structures (131)–(136) | <1 s |
| `printed_targets.py` | printed targets: (158), Tables VII–IX, (159), (160)–(164) (comparison only) | <1 s |
| `corrected_inputs.py` | corrected inputs: R2 and R3 Totals of T22 (machine-transcribed), weight κκ̃/κ² (T18-1), sign + (T20-1), T19-3 local log share, T18 hidden δ (check only) | <1 s |

## Derivation

| File | Content | Runtime |
|---|---|---|
| `t25lib.py` | exact normal-ordered operator algebra for local kernels (kernel rule: a′ inside the x-derivatives), local parts (145)–(147) and the (1/y)^(D+1) rule, exact triangular decomposition on S1..S9, Q1..Q3, R1..R4; self-test | <1 s |
| `derived.py` | `assemble(inputs)`: rows, Totals, row test, vertex decomposition, (158), d_j exact in D and Laurent; variants `printed`, `printed_XXV_plus304`, `printed_kk`, `corrected` (R2, primary), `R3`, `R3_full`; `corrected_outputs()` | ~40 s |

## Checks

| File | Content | Runtime |
|---|---|---|
| `check_operator_on_delta.py` | every row (printed, R2, R3) by plain sympy differentiation on g(a)e^{ik·x} and a linear solve; compared with derived.py | ~35 s |
| `check_symmetry.py` | flat-measure self-adjointness (x↔x′ symmetry) of every row and Total; single structures and vertices | ~40 s |
| `check_flat_limit.py` | flat de Donder contraction (components D=4,5,6); flat cross kernel −4κκ̃∂²(∂G·∂G); flat limits of R2, R3; flat d1 bracket −1/(D−1) | ~25 s |
| `check_hidden_delta.py` | U(G1/g)/c_F = 8(D−1)k; δ content of the R2 slots = T18's hidden δ; R3 none; D=4 split 4 = 7/2 + 1/2 | <1 s |
| `check_identities.py` | (138)–(150) inputs; local part of (147); Bop y^−n identity and the (1/y)^(D+1) rule | ~2 s |
| `check_inputs.py` | two transcriptions of the printed Totals; corrected inputs vs T22's output; R2 = R3 at the most singular canonical order | <1 s |
| `check_tables_vs_printed.py` | step check vs printed targets, diagnoses of the slips, Totals, γ2 variants, (160)–(164) brackets, residue table | ~20 s |
| `check_laurent.py` | internal consistency of the printed forms of (160)–(164); corrected Laurent forms vs closed forms (mpmath) | ~20 s |

Lines reporting a runtime (e.g. `runtime 37 s`, `[assembled in 43 s]`) vary from run to run; every other line is reproducible.

## Main results (sequential pass)

* Residues of the cross d_j (units H^(D−4)/(4π)^(D/2)/(D−4), weight κκ̃): d1 −1/3, d2 −4/3, d3 0, d4 −8/3, d5 −4/3,
  d6 (H³a∂0) −4/3; identical in R2 and R3; d5 = 2(D−2)d1, d6 = (D−2)[d2 − (D−2)d1] exactly.
* Flat-space check: d1 bracket −1/(D−1) exactly (R3 exact; R2 at the pole; printed (160) × 8(D−1)/(D−2) exact).
* Finite parts depend on the representation; in R2 (bookkeeping (L)) the local part also has finite S7, S9
  (25/216, 25/54), compensated by the R2 Table X; R3 is pure counterterm form.
* New errors: T25-1 … T25-7 (typos and absorbable slips in (158), Tables VII–IX, (161)–(163)).
