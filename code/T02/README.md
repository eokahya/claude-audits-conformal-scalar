# T02: propagators, the rescaled conformal propagator and the delta-function rules

These are the code checks for chapter `notes/chapters/T02.tex`. Every script is standalone and needs only `sympy` and `mpmath`.
Run each one with `cd code/T02 && python3 <script>.py`.
The output of each run is saved in `expected_output/<script>.txt`.

| script | checks | runtime |
|---|---|---|
| `printed_inputs.py` | The printed inputs (and the targets used only for comparison), stored as SymPy objects together with their sources. | < 1 s |
| `check_series.py` | The A, B, C series A (48)-(50) solve A (43) for general D. Both towers are checked: symbolic in n, explicitly for orders 0-6, and numerically through ODE residuals. The first coefficient of A (48) is fixed by the recursion. A negative control is included. | 3 s |
| `check_tensor.py` | P_I . T^J = delta_IJ, and the diagonal terms sum to the identity (A (37), (41), (44)-(46)), for D = 4-7. Also: sum of the T^I = the flat B (179) tensor. A negative control is included. | 13 s |
| `check_rescaled.py` | The Box A (62)/B (55)/C (12); the conformal identity; the Lagrangian up to a total derivative; Box F = xi Rhat F; A (63) = B (175) with i delta; y = 4 sin^2(H l/2); the literal flat reading of B (47) fails D_B. | 1 s |
| `check_delta.py` | The kink lemma. Nascent-delta numerics for the delta coefficient of d0 d0' acting on F, A, B, C (i a^(2-D)) and on (aa')^(D/2-1) F (i). The three routes. | 14 s |
| `derived.py` | `assemble(inputs)` recomputes all T02 targets from an inputs dictionary, compares them with the printed targets, and gives a propagation example. | 2 s |
| `check_seq.py` | Sequential pass, independent of the recursions: (a) the truncated printed series A (48)-(50) (iDelta_cf -> F) inserted into L - mu by explicit differentiation, symbolic D; (b) negative controls (KW07 first coefficient; B without F; wrong mass); (c) frame consistency with T01 output (5): the physical CC operator on a^(1-D/2) g equals a^(D/2-1) d^2 g; (d) A (63) = B (175) at timelike complex points with i delta, and the delta coefficients i a^(2-D) and i from the kink formula (symbolic D). | 2 s |
| `check_verifier.py` | Verification pass, by routes different from the scripts above: (a) the tensor algebra of A (37), (41), (44)-(46) and sum T^I = B (179) tensor for symbolic D (rotation blocks), with a negative control; (b) the B, C series (iDelta_cf -> F) equal the 2F1 Bunch-Davies propagators, and A(y) equals the massless limit of the massive propagator minus its pole up to a constant (fixes the first coefficient); (c) the delta coefficients i a^(2-D) and i from the mode Wronskian; (d) bookkeeping for the T14/T15 hand-off: inner-delta localized parts of the 2nd and 9th terms of B (62) and of the delta term of B (69), versus the printed B (64), (66), (69). | 3 s |

Expected result: every check prints True. Numerical residuals are 1e-28 or smaller. The nascent-delta ratios tend to 1, with deviations of order delta. In `check_verifier.py` (d) the printed lines are expected to differ from the inner-delta localization by the extra H^2 a^2 terms listed there (and B (69) lacks the -6 H a d0 term); these are T14/T15 targets.

Sequential pass: `printed_inputs.py` now also holds `CORRECTED_INPUTS` (the ledger of the earlier tasks, T01 only, changes no T02 input, so they equal the printed inputs), and `derived.py` re-runs `assemble()` with them and reports identical results. All earlier scripts were re-run one at a time and reproduced their expected outputs exactly.

Re-run check (20 Oct 2026): every script with a stored output was run on its own, one at a time, and its output agrees with `expected_output/<script>.txt` (byte-identical).
