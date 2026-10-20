# T29 — Paper C: Schwinger–Keldysh mode equation, late-time particular solutions, local correction (44)

Code for task T29 of the blind audit of the conformally coupled scalar papers
(A = arXiv:1409.7753v2, B = arXiv:1704.05880v3, C = arXiv:1708.01831v3 = PRD 96, 105003; erratum PRD 98, 029903).
Notes: `notes/chapters/T29.tex`.

Sequential pass: the first-draft derivation from the printed inputs is kept as the reference for errors made in Paper C's
own step, and every target is recomputed from the corrected inputs of the ledger (`corrected_inputs.py`: T28's corrected
C (43′), with T03, T10, T11, T13, T15, T23, T25, T27 behind it).

Run everything: `cd code/T29 && python3 run_all.py` (about 1 min; the scripts run one after another; sympy and mpmath only).
Each script also runs on its own (`python3 <script>.py`). Outputs are stored in `expected_output/<script>.txt`.

| script | what it does | runtime |
|---|---|---|
| `printed_inputs.py` | The printed inputs (C (2), (8), (9), (12), (13), (43); B (32); KW08 SK rule from prior Ch. 9) as sympy objects, with sources. Also the reading assumptions (`log_reading`, `u0_exponent_sign`) and the variant switch `c_override`. | <1 s |
| `corrected_inputs.py` | Sequential pass: the corrected inputs in the same format (T28's C (43′): Δc family with the literal vertices, 4-point constant 2, no 9/40, no ln(aa′)), and variants: printed operator, R2 bookkeeping (d7, d9 of T25), Paper A's hidden local terms (symbolic, G09), 4-point absorbed, printed Δc structure. | <1 s |
| `printed_targets.py` | The printed targets (C (23), (26), (27), (28)–(33), (44), the +− rule text, A (130), (133), B (2), (177)–(178)). Read only by `compare.py`. | — |
| `derived.py` | Core library and `assemble(inputs)`: tree mode, physical-time operator, general-D frame relation, particular solutions, local source and late-time local correction, SK y-relations. Sequential pass: `late_effect_table()` (late-time effect of a unit coefficient of every local structure, with and without ln(aa′)), `step_reference()` (printed-input step and the variants that reproduce the printed (44)), `corrected_outputs()`. | ~7 s |
| `check_sk_rules.py` | (15)–(18) from the Wightman function (mode sum vs closed form, D = 4, 5, 6); causality/reality of f(y++) − f(y+−) for 1/x, ln x/x, ln x, ln²x; (19)→(20) variation on a discretized action. | ~2 s |
| `check_mode_equation.py` | (24)–(26); (27) by the chain rule on six test functions; tree mode and Wronskian; frame identities (general D); A (130)/B (177) with a local test kernel; A (133), B (2) phases and Wronskians. | ~1 s |
| `check_particular_symbolic.py` | Substitutes the printed and derived (28)–(33) into both operators (residuals). | <1 s |
| `check_ode_numeric.py` | Numerical solution of the late-time ODE for the six sources, both operators, k/H = 0 and 0.5; Green-function quadrature (30 digits) and RK4. | ~7 s |
| `check_local_source.py` | Mollified-delta test of the reading of ln(aa′)×operator×δ⁴ (L vs S vs R); exact solution of the full local equation (printed inputs) and fit of the ln²a, ln a coefficients; separate Δc3 and Δc4 pieces. | ~20 s |
| `check_massive_exact.py` | Exact (Hankel / power-law) solution for a constant H⁴ (Δc3-type) local term: operator coefficient 1 (not 1/3) and sign. | <1 s |
| `check_input_variants.py` | First draft: propagation of printed-input variants through `assemble` (printed operator, readings S/R, without −6 ln(aa′)H⁴, reversed sign, `extra_local` interface). | ~2 s |
| `check_08_sequential.py` | Sequential pass. (A) The counterterm part of the corrected local source from the Lagrangian C (10) by Euler–Lagrange variation (flat measure, vertices added, T10 (1)) plus the 4-point term, against `derived.local_source_Q`; the c2 vertex annihilates the tree mode. (B) Exact Green-function solutions (45 digits) with the corrected source and its variants, fit of the late-time ln a coefficient for c = 1 and c = 3. | ~5 s |
| `check_09_transcription.py` | Sequential pass: `corrected_inputs.py` equals the stored corrected outputs of T28, T10, T03, T25 and the mode-operator hand-off of T01 (read only). | ~1 s |
| `compare.py` | Printed versus derived (printed inputs and corrected inputs), with verdict classes and the new/inherited split. | ~2 s |
| `run_all.py` | Runs all scripts one after another and refreshes `expected_output/`. | ~1 min |

Main results (corrected inputs; literal distributional reading):
- operator of (27) acting on ũ1: ∂t² + H∂t + k²/a² (printed: 3H∂t; T29-1); source prefactor −1/a² (confirmed);
- particular solutions with the derived operator: a → a/(2H²), 1 → ln a/H², 1/a → −ln a/(H²a), a ln a → a ln a/(2H²) − 3a/(4H²),
  ln a → ln²a/(2H²) − ln a/H², ln a/a → −(ln²a/2 + ln a)/(H²a); growing sources A a ln a + B a → [A a ln a + (B − 3A/2) a]/(2H²);
  with the printed operator the printed (31) should end in −5a/(16H²) (T29-2);
- corrected local source per ũ0: Q = H⁴(Δc3 + 2/(4π)²) + (k²H²/a²)(8Δc1 − Δc4) (Δc2 drops out exactly);
- local correction: ũ_local ∼ (1/√2k){1 + κ²H²/(2⁴π²) (16π²Δc3 + 2) ln a}, a de Sitter-invariant mass renormalization with an arbitrary
  coefficient (printed (44): 1 − κ²H²/(2⁴π²)(Δc4 − 3/4) ln a; absorbable, T29-3). From the printed inputs (first draft) one would get
  6 ln²a − (16π²Δc3 + 45/4) ln a in the bracket; the ln²a term came from the printed −6 ln(aa′)H⁴, which does not exist (T13-7b, T15-3, T23-4).
- This folder computes the **local** part only. Adding the nonlocal (memory-integral) contributions of T31–T33 changes the
  constant 2 to 2/3: the complete late-time result is ũ → (1/√(2k)){1 + κ²H²/(2⁴π²)(16π²c3 + 2/3) ln a} (see `../T33`, `../G12`).

Lines `runtime ... s` in the outputs vary from run to run; every other line is reproducible.
