# T04 — Paper A: 3-point setup (normalization, sign and graviton contraction)

**Sequential pass (current).** The task was re-checked with the corrected outputs of T01, T02, T09, T10, T03 and T13
(corrections ledger T01-1 … T10-9, T03-1 … T03-6, T13-1 … T13-7c). No ledger entry changes the value of a T04 input;
four fix how an input is read (T01-2c frame, T01 output 4 definition, T02-2 meaning of iΔ_cf in A (49)–(50), T02-4 the
k ln(aa′) term). The T13 entries concern Paper B's kinetic 4-point part and touch no T04 input.
New errors recorded by this task: **T04-1** overall factor of A (26) = B (20), repeated in A (60), (66), (91)
(printed −κ̃², correct −4κ̃²; substantive); **T04-2** C1c and C3c of A (67) (typo: the appendix used the correct values);
**T04-3** index placement in the middle bracket of A (26) = B (20) (convention, harmless).
In the second run of the sequential pass, `printed_inputs.py` (ledger status incl. T13, `DOWNSTREAM_PRINTED`),
`derived.py` (`corrected_outputs()`: rescaled T10-4 residual, Paper C propagation) and `check_seq_T04.py` (40 checks)
were extended; the six other scripts were re-run one at a time and their outputs are byte-identical.
`derived.corrected_outputs()` returns the results later tasks must use.

Code for task T04 of the audit of the conformally coupled scalar papers.
Paper A = S. Boran, E. O. Kahya, S. Park, arXiv:1409.7753v2; Paper B = arXiv:1704.05880v3.
Targets: A (23)–(27), (60), (61), (64)–(67), (134), and B (20), which quotes A (26).
Chapter: `notes/chapters/T04.tex`.

The scripts are **independent checks** of the analytic derivation in the chapter. They do not replace it.
Requirements: Python 3 with `sympy` and `mpmath` only. Every script is standalone: `cd code/T04 && python3 <script>.py`.
`python3 run_all.py` runs all of them (~2–3 min) and rewrites `expected_output/<script>.txt`.

## Files

| File | Role | What it does | Runtime |
|---|---|---|---|
| `printed_inputs.py` | data | The printed inputs used (A (13), (16), (19)/(22), (31)–(34), (41)–(50), (63)) as sympy objects with source and page. Also a literal component transcription `T_components(D)` of A (32), (44)–(46), and the printed targets (A (24)–(26), (60), (66), (67), (134), B (20)) for the comparison step only. `LEDGER_STATUS` (effect of each ledger entry, incl. T13) and `DOWNSTREAM_PRINTED` (A Table IV and C Table I, each re-typed from its own render; used only for the propagation statement). | <1 s |
| `derived.py` | derivation code | `assemble(inputs)` recomputes every target at general D from an inputs dictionary: the vertex variation, the overall factor of (26), the (60) bracket per propagator type (closed-form contraction on an invariant basis built from u and η̄), the seven coefficients of (66), the paper's grouping of (60), the flat relations implied by (134), and the coefficients `C_eff` to use with the printed prefactor −κ̃². It prints the comparison with the printed values and the verdict table. | ~1 s |
| `check_contraction_components.py` | check | Brute-force component contraction at D = 4, 5, 6 (adapted from the prior audit's `check_47_49.py`). (a) The four-term bracket equals Π(∂) X Π(∂′) for a generic two-point tensor X. The printed index placement of (26) differs for a generic X and agrees for a pair-symmetric one. (b) With the literal T^A, T^B, T^C: the result equals the printed (60) and the derived seven structures. It differs from the printed (67) exactly by the C1c and C3c terms. | ~17 s |
| `check_normalization_toy.py` | check | Toy model with the same combinatorics, all Wick pairings enumerated by brute force. Route 1 (full propagator) and route 2 (Gateaux second derivative of the 1PI effective action) both give Σ = −4κ̃² (G∘W) for the 3-point loop. The printed normalization −κ̃² (G∘W) is 1/4 of this. Two variants: a translation-invariant ring with no tadpole, and a generic case where the pairings are sorted by topology. | ~4 s |
| `check_flat.py` | check | (134) componentwise at D = 4..8, and at symbolic D. The flat ⟨R¹R¹⟩ = −2(D−1)/(D−2) ∂⁴iΔ in momentum space. Position-space numerics at D = 4, 5: a generic function G, and the massless propagator, whose bracket vanishes pointwise (local). The seven structures with A = B = C: the derived coefficients pass, the printed (67) fail. The flat relations R1–R3 at general D. | ~6 s |
| `check_klog_contact.py` | check | f(η)+g(η′), e.g. k ln(aa′), is annihilated by every term of (26) and by every structure of (66). The dimensional-regularization coincidence rule for the contact terms: exponents and numerical limits (an illustration, not a proof). | ~1 s |
| `check_pointwise_dS.py` | check | Pointwise test in explicit de Sitter conformal coordinates (D = 4, 5; 30 digits; 3 spacelike pairs each). The functions are fA = y^(−7/5) + k ln(aa′), fB = y^(−9/10), fC = y^(−13/10). The bracket of (26), computed with true partial derivatives in x and x′, is compared with the seven structures of (66) as printed. Derived coefficients: relative residual ~1e−31. Printed (67): O(1). Side checks: (62) and (63). | ~105 s |
| `check_verifier_independent.py` | check (verifier) | Added by the adversarial verifier; imports nothing from the other scripts. V1: (26) → (66) for an **arbitrary** function f(y) (multivariate Faà di Bruno, exact rationals) at D = 4, 5, 6, 7: the derived (67) passes, the printed (67) fails only through C1c and C3c, the printed index placement is equivalent, ln a + ln a′ is annihilated. V2: overall factor by the one-loop fluctuation determinant (exact): −4κ̃², ratio 4 to the printed value. V3: leading-power test of the printed totals of Tables IX, X, XI, XV, XIX at general D: consistent only with the corrected C1c, C3c (solving the totals returns them), so the appendix was computed with the corrected values; the Table XV header's "C1a f_δ(1c)" is a header typo. V4: the d_i of (125)–(127) and the 9iκ²/40 term of (123) are the Table I–III totals times κ̃²/κ² with no extra factor 4. | ~5 s |
| `check_seq_T04.py` | check (sequential pass) | Independent of `derived.py` and the other checks (imports `printed_inputs.py` only for (A)). (A) ledger status, corrected inputs = printed inputs in value. (B) normalization from T01's corrected vertex data, prior rule D6, and a Gaussian toy model by Isserlis' theorem with zero-diagonal scalar covariance (mimics iΔ_cf(x;x) = 0): −iM² = −4c₃²(G∘W). (C) explicit components at D = 4..8 for general P, P′ (closed forms before (61)), then the seven structures, the printed (60), and the printed (67) (fails only through C1c, C3c). (D) leading powers of the printed totals of Tables IX, X, XI, XV, XIX and the y^(3−D) power of Table XIX: only the corrected C1c, C3c reproduce them; solving returns them. (E) d2, d3, d4 and the 9iκ²/40 term vs the Table I–III totals (no factor 4); the α example reproduces the Table II α entry, so table entries are bracket coefficients; sign bookkeeping of (123) (hand-off to T11/T12); the T10-4 residual X6 − 2X2 with the corrected normalization: −1/5 with the printed entries, 0 with the T10-5 correction of the γ2 entry. (F) flat regulated illustration that a contact term times F vanishes (ε^(2−D)). (G) k ln(aa′) annihilation. (H) Paper C Table I equals Paper A Table IV row by row, with the same κ̃² header (statement of propagation). 40 checks. | ~2 s |
| `run_all.py` | driver | Runs everything, one script at a time, and writes `expected_output/`. | ~140 s |

## Main results (what the outputs show)

* **Overall factor of (26).** The derived factor is −4κ̃²: i·i·(2κ̃)², from the explicit factors 2 of (24)–(25). The printed factor is −κ̃², and the printed (60) and (66) repeat it. Evidence: `derived.txt`, plus both routes in `check_normalization_toy.txt` (ratio 4).
* **Sign.** The sign of (26) is the definition sign. Every derivative acts on the graviton, so the derivative-sign problem of KW07 (finding S1 of the prior KW07 audit) cannot occur here.
* **(60).** Every coefficient agrees with the derivation (`check_contraction_components.txt`, (b) first line).
* **(67).** C1a, C2a, C3a, C_b and C2c agree. C1c and C3c do not:
  * C1c: derived 2(D−1)²/((D−3)(D−2)); printed 2(D−2)²/((D−3)(D−2)). At D = 4: 9 vs 4.
  * C3c: derived −2(D−1)/((D−3)(D−2)); printed (D−1)/((D−3)(D−2)). At D = 4: −3 vs 3/2.

  The printed values contradict the paper's own (60). They also violate the flat relations R1 and R3 that follow from (134).
  The appendix tables were nevertheless computed with the corrected values (`check_verifier_independent.txt`, V3), so the
  printed C1c, C3c are classified as typos.
* **The factor 1/4 propagates.** (91), the Table I–III multiplier iκ̃², the d_i and the 9iκ²/40 H³a∂₀δ⁴ term of (123),
  and Table IV all carry κ̃² without the factor 4 (`check_verifier_independent.txt`, V4): the overall-factor discrepancy is
  substantive.
* **k ln(aa′)** is annihilated exactly. **Contact terms** multiplied by F(y) vanish in dimensional regularization.
* **(134)** holds.

## Sequential pass: corrected outputs (`derived.corrected_outputs()`)

* Prefactor of the CC–CC 3-point part: −4κ̃² = −ξ²κ² (definition sign), i.e. −iM̃²₃ₚₜ = −4κ̃² iΔ_cf ⟨R1(x)R1(x′)⟩₀
  with iΔ_cf = (aa′)^(D/2−1) F(y) (rescaled frame).
* Seven coefficients: C1a = −4(D−1)/(D−3), C2a = −2(D−2)/(D−3), C3a = 4(D−2)/(D−3), C_b = 4,
  C1c = 2(D−1)²/((D−3)(D−2)), C2c = 2/((D−3)(D−2)), C3c = −2(D−1)/((D−3)(D−2)); at D = 4: (−12, −4, 8, 4, 9, 1, −3).
  If the printed −κ̃² is kept, use 4C.
* k ln(aa′) is annihilated exactly; contact terms times F(y) vanish in dimensional regularization.
* Bookkeeping hand-off (T11/T12): the table entries are bracket coefficients; corrected multipliers
  −4iκ̃²H^(D−4)/(4π)^(D/2)·Γ(D/2)/((D−4)(D−3)) (Tables I–III) and −4κ̃²H⁴/(4π)⁴ (Table IV). If the entries are right:
  d_i ×4, the 9iκ²/40 term ×(−4), Table IV ×(−4).
* T10-4 hand-off rescaled: the counterterm-independent H³a∂₀δ⁴ residual of Paper A is X6 − 2X2 = −1/5 (units
  iκ²H³a∂₀δ⁴/16π²; definition sign) with the printed entries, and 0 with the γ2 entry corrected as in T10-5.
* Paper C: its Table I is Paper A's Table IV (same κ̃² header; Erratum E keeps it), added as "+Table I" in C (11), (34),
  (43). The corrected CC–CC nonlocal part is −4 × Table I (after T12's corrections of the entries); A's share of C's
  d_i scales by 4 (absorbed).
* In `check_verifier_independent.txt`, the two "XIX next" lines of V3 print the predicted parts themselves (not
  residuals); both are 0 for the corrected coefficients, so this labelling does not affect any conclusion.

## Notes

* sympy cancels the printed C1c = 2(D−2)²/((D−3)(D−2)) to 2(D−2)/(D−3) on input. That is the same rational function.
* `assemble()` keys:
  * `prefactor_26`, `C` (w.r.t. the derived prefactor), `C_eff_with_printed_prefactor` (= 4·C);
  * `bracket`, `bracket_hom`, `grouping_60`, `extra_structures` (empty);
  * `flat_relations`, `T_sum_minus_flat_134`.

  To propagate a corrected input, pass e.g. `assemble({'vertex_coeff': ..., 'T': {...}})`.

Re-run check (20 Oct 2026): every script with a stored output was run on its own, one at a time, and its output agrees with `expected_output/<script>.txt` (byte-identical). To compare without touching the stored outputs, run a script and `diff` it: `python3 <script>.py | diff - expected_output/<script>.txt`. `run_all.py` overwrites `expected_output/`.
