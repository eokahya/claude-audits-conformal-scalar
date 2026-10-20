# T15 — Paper B: kinetic logarithm terms (B.68)–(B.75) and Table I

Paper B = Boran, Kahya, Park, arXiv:1704.05880v3. Notes: `notes/chapters/T15.tex`.
Requirements: python3, sympy (tested 1.14), mpmath (1.3). Run each script with
`cd code/T15 && python3 <script>.py`; outputs are stored in `expected_output/<script>.txt`.
`python3 run_all.py` reruns everything and compares with `expected_output/`.

| script | checks | method | runtime |
|---|---|---|---|
| `printed_inputs.py` | the printed inputs (B.45), (B.55), (B.56), (B.58), (B.60), (B.62)–(B.63), (B.73), (B.74), (B.84) and, separately, the printed targets (B.68)–(B.72), (B.75), Table I | sympy objects with sources | <1 s |
| `derived.py` | `assemble(inputs)`: general-D local and nonlocal logarithm terms, D = 4 term-by-term forms, Table I (y- and x-calculus); `compare()` against the printed targets and printed-vs-printed bookkeeping | sympy | ~2 s |
| `check_generic_identity.py` | exact decompositions of V1, W, V3, V4 for an arbitrary smooth G(Δη, Δx) with S = ∂²G; X + Y = 0; two negative controls | sympy, exact, D = 3, 4 | ~2 s |
| `check_local_testfunction.py` | local parts: ∂₀∂′₀[Lδ] = −L∂₀²δ + H²a²δ (kernel convention) and the CL form; the printed local part of (69) in both conventions | Gaussian nascent δ, test function, ε = 1e-2…1e-4, 30 digits | ~1 s |
| `check_73_74.py` | (B.73), (B.74) for generic f(y); X = (aa′)^{D/2−1}[−H²aa′∇²F + ½∇⁴I[F]], Y = −X; flatness of G; a negative control | sympy, explicit coordinates, D = 3, 4, 5, 6 | ~3 s |
| `check_pointwise.py` | nonlocal parts of terms 1–4 (brute force from (B.62)) vs derived (term by term), printed (68)–(71), (72), derived and printed Table I; general-D formula at D = 5 | explicit coordinates, 3 spacelike points, 30 digits | ~10 s |
| `check_diagnosis.py` | decomposition of the exact third term showing the two defects of the printed (B.70) | as above | ~5 s |
| `check_kinetic_log_total.py` | sequential pass: corrected local (B.72') + corrected finite ln(aa′), H²a² terms of the 4-point (T13, (B.57′)) in general D; printed (57)+(72) vs printed (152) (factor 2); printed (72) + T13 remainder | sympy, exact in D | <1 s |
| `run_all.py` | runs all scripts, compares with expected_output | — | ~20 s |

Conventions: L = ln(aa′); G = iΔ_cf (flat function of Δx); I[f] = ∫^y dy′ f (integration in y, (B.84));
local terms in the kernel convention ("L O δ" = kernel L(η,η′) O_x δ^D(x−x′)); the CL convention
(2 ln a to the left of O) is also given. Nonlocal terms in units κ²k, k → H²/(8π²).

Sequential pass (2026-10-19): no ledger entry T01–T14 changes a T15 input value, so `CORRECTED_INPUTS = INPUTS`;
`derived.corrected_outputs()` returns the final corrected results. New check: the corrected kinetic
ln(aa′) content (3-pt log (B.72′) + 4-pt (B.57′)) is −(D−4)(D+1)/(4(D−3)){(D−1)[L d² + H²a²] − 4L∇²} → 0 at D = 4.

Main outcomes:
- (68), (73), (74), (75) confirmed; setting D = 4 from the start is legitimate.
- Derived total (D = 4): −iM²_log = κ²(H²/8π²){2H²(aa′)²∇²F − (aa′)∇⁴I[F]}
  + iκ²(H²/8π²){ln(aa′)[3a²□ + 6Ha∂₀ − 4∇²] + 3H²a²}δ⁴ — no nonlocal ln(aa′) terms.
- (69), (70), (71), (72) disagree (nonlocal parts pointwise; local ln(aa′)∇² and ln(aa′)H²a² terms).
  Printed (72) is the correct sum of the printed (68)–(71).
- Table I (correct, unit κ²H⁴/(4π)⁴): (aa′)³H⁴: 0; (aa′)²H²∇²: 4/x; (aa′)(a²+a′²)H²∇²: 0; (aa′)∇⁴: −8 ln x.
  The printed Table I equals the printed (72) evaluated with d/dx and ∫dx (x = y/4) while explicit y are kept.
