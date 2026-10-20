# T11 — Paper A: local divergent terms, Tables I–III, d1–d4 and the finite ∂₀δ⁴ term

Paper A = Boran, Kahya, Park, arXiv:1409.7753v2. All scripts are standalone (Python 3, SymPy ≥ 1.12, mpmath).
Run one script with `cd code/T11 && python3 <script>.py`; `python3 run_all.py` runs all of them **one after the
other** (single process at a time, about 4 min in total) and stores the outputs in `expected_output/`.
Chapter: `notes/chapters/T11.tex`.

Status: **sequential pass (resumed)**. The ledger-corrected inputs (T04-1: factor −4κ̃² in (26)/(91); T07-1/T08:
corrected Table XVI Total; T08-1: no nonlocal CC–CC part at D = 4; T09-1: □²/H⁴ in (114); T10-3…T10-6: counterterm
vertices and insertion sign) are in `printed_inputs.py` (section LEDGER CORRECTIONS, clearly separated from the printed
inputs). T08-1 changes no number of `assemble()`; it enters `corrected_outputs()` and is confirmed exactly by
`check_bracket_D4.py`.

| Script | What it does | Runtime |
|---|---|---|
| `printed_inputs.py` | Every printed **input** with its source (Totals of Tables IX–XIX, local parts of (112)–(114), (115)–(116), operators (80)–(90), sign of (91), κ̃ from (19), (59), (93)–(96), (102)–(103)); `INPUTS`. Also the **ledger-corrected** inputs `CORRECTED_INPUTS` (V5 Totals, norm91 = 4), `V5B_INPUTS` (T08's equivalent booking) and `CORRECTED_VERTICES` (T10). | 1 s |
| `printed_targets.py` | The printed **targets** (Tables I–III, (119), (123)–(128)), for comparison only. | — |
| `derived.py` | The derivation in code form. `assemble(inputs)` recomputes all targets from an inputs dictionary. Sequential pass: `d_all()`, `counterterm_remainder()` (corrected vertices, vertices added), `booking_comparison()` (V5 vs V5b), `corrected_outputs()` (machine-readable results for later tasks). | 9 s |
| `seq_check.py` | **Independent** re-derivation for the sequential pass (does not import `derived.py` and does not use the printed (115)–(116)): blocks a^s□^k[a^nδ] computed directly from (62) and decomposed into S1…S9; symmetric (self-transpose) local kernels; rows from the printed (V4), corrected (V5) and V5b Totals; Table I by the constant mode; T10 row test; booking independence of the poles; d1–d6 (norm 4); Table IV sign. | 8 s |
| `check_bracket_D4.py` | **New (resumed pass).** (A) The bracket of (66) at D = 4, built from the (60) coefficients and the D = 4 propagators A = N(4/y − 2 ln y), B = C = F = 4N/y, vanishes identically for x ≠ x′ (exact SymPy simplification; controls with the printed (67) C1c, C3c and with single propagator types are nonzero): exact confirmation of the fact behind ledger T08-1. (B) H⁰ parts of S1…S9 at fixed a; a symmetric local kernel without H⁰ part lies in span{V[P2], V[P3], V[P4]}. | 10 s |
| `check_operator_identities.py` | Without (115)–(116): every localized block compared with its decomposition into the six table structures as an operator identity on a generic f(η)e^{ik·x} (symbolic D); (115), (116) for symbolic n; Table I by the constant mode. | 6 s |
| `check_symmetry.py` | x↔x′ symmetry: S δ^D is symmetric iff S is formally self-adjoint; constraints T5 = 2(D−2)T1, T6 = (D−2)T2 − (D−2)²T1 tested on printed and derived rows and Totals. | 30 s |
| `check_localization_inputs.py` | Consistency of the local parts of (112)–(114) with (105)–(111); □²/H² in (114) must be □²/H⁴. | 1 s |
| `check_numeric_distribution.py` | Numerical pairing with explicit test functions (mpmath, D = 4, 3.7, 5.3); negative controls (printed (119), printed γ2 row); black-box pointwise test with nested `mpmath.diff`. Numerical, at sample points. | 45 s |
| `check_flat_limit.py` | Flat de Donder contraction ⟨R¹R¹′⟩ = −2(D−1)/(D−2)(∂²)² i∆: the flat CC–CC diagram vanishes in dim reg (basis of d1 = 0). | 2 s |
| `check_table_IV_sign.py` | Table IV lists +(aa′)^{D/2−1}X f_X: rows (aa′)²H²∇² and (aa′)²∇²□ reproduced with sign +1 only. | 1 s |
| `check_error_mechanism.py` | Hypotheses reproducing the printed Table I α, γ1 and Table III γ2 entries exactly; search (2976 combinations) for Table I γ2 (none found). | 2 min |
| `variants.py` | Targets for (a) printed inputs, (b) norm91 = 4, (c) corrected inputs (V5, norm 4), (d) V5b (norm 4), (e) literal □²/H² in (114). | 12 s |
| `compare_tables.py` | Printed-vs-printed bookkeeping; derived-vs-printed for all entries, Totals, (119), (123)–(127); sequential pass with NEW/INHERITED classification; writes `expected_output/verdicts.json`. | 9 s |
| `run_all.py` | Runs all scripts sequentially and stores the outputs. | 4 min |

## Main results (sequential pass)
- New errors of this step (with the printed inputs already): Table I α, γ1, γ2 and Total; Table III γ2 (col. 2) and
  its Total; (119) term 5 (typo) and term 6; the signs of “+Table IV” and “+9iκ²/40 …∂₀δ⁴” in (123)/(129); the stated
  reason for d1 = 0. (The sign item is now classified as a typo: no consequence after T08-1 and the γ2 correction.)
- Inherited: Table II ε1 entry and col.-3 Total (T07-1); the factor 4 of every 3-point number (T04-1); (128) (T10-6);
  the c1, c2 vertex families of (129) (T10-3, T10-4); Table IV and the nonlocal part of (123)/(129), which are zero (T08-1).
- Corrected d_i (A convention −iκ²Σd_jS_j, units H^{D−4}/(4π)^{D/2}, norm 4): d1 = d5 = 0, d2 = 7/20, d3 = 47/20,
  d4 = −17/90, d6 = (D−2)d2 = 7/10. **No 1/(D−4) pole remains in any column**: the conformal–conformal 3-point local
  part of Paper A is finite after the corrections.
- The H² sector is exactly −iκ²d2H²∂²δ^D; with the corrected c2 vertex (T10-4) it is removed completely: no
  counterterm-independent H³a∂₀δ⁴ term survives.
- Table IV enters −iM² as −4κ̃²H⁴/(4π)⁴ × [Table IV] (printed: +Table IV); moot after T08-1 (the correct Table IV is
  zero pointwise).
- Resumed pass (T08-1): the D = 4 CC–CC 3-point kernel is purely local, and **every** local term it contains (the
  paper-procedure part above plus the local content hidden in the distributional definition of the corrected
  Table IV) lies in span{H²∂²δ, H⁴a²δ, H²∇²δ}: x↔x′ symmetry + no H⁰ (flat) local part + dilatation covariance.
  All of it is absorbed by finite shifts of c2, c3, c4; with the 4-point term (59) (c3 form), Paper A's whole result is
  equivalent to the arbitrary Δc family.
- Finite local parts depend on the decomposition of the bracket (V5 vs V5b: poles agree, finite parts differ by
  absorbable local terms).

## Propagation
`derived.assemble(inputs)` accepts modified `totals`, `local`, `box1`/`box2`, `kt2_over_k2`, `sign91`, `norm91`.
`derived.corrected_outputs()` returns the corrected rows, Totals, d_j (A and T10 conventions), counterterm remainders
and the corrected forms of (123) and (129).

Re-run check (20 Oct 2026): every script with a stored output was run on its own, one at a time, and its output agrees with `expected_output/<script>.txt` (byte-identical). To compare without touching the stored outputs, run a script and `diff` it: `python3 <script>.py | diff - expected_output/<script>.txt`. `run_all.py` overwrites `expected_output/`.
