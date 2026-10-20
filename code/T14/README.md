# T14 — Paper B: kinetic 3-point setup, contraction and local parts

Paper B = Boran, Kahya, Park, arXiv:1704.05880v3 (Eqs. (13), (21), (22), (58)–(67)); Paper A = arXiv:1409.7753v2 (Eq. (30)).
Notes: `notes/chapters/T14.tex`. Requirements: python3, sympy (tested 1.14.0), mpmath (1.3.0).
Run each script with `cd code/T14 && python3 <script>.py`, or all of them with `python3 run_all.py`;
outputs are stored in `expected_output/<script>.txt`. Total runtime about 50 s (run the scripts one at a time).

| script | checks | method | runtime |
|---|---|---|---|
| `printed_inputs.py` | the printed inputs (13), (21), (42)–(45), (49)–(51), (55), (58), (60) as sympy objects with sources (`INPUTS`, `SOURCES`); KW07 (I.46) (prior-verified) | — | <1 s |
| `printed_targets.py` | the printed targets (22), (61)–(67) in P/Q and basis form, used only for comparison | — | <1 s |
| `derived.py` | `assemble(inputs)`: recomputes (22′), (62′) (exact D, abstract time/space contraction), (63′), the inner-δ local parts (64′)–(66′), their sum (67′) (exact D and Laurent in ε = D−4), and the δ×k ln(aa′) piece of term 2 | symbolic | ~2 s |
| `check_01_vertex_22.py` | Euler–Lagrange variation of (21) (explicit components, D = 3); plane waves: outer = total momentum, inner = scalar momentum; (13)+(21) → printed (22) with a generic graviton tensor (36 symbols); identification of the four products of A (30); KW07 (I.46) with (aa′)^{D−2} → 1 equals (22) term by term; normalization of (13) in a 0-dimensional Gaussian model; outer-leg rule with test functions (exact integrals) | explicit components, exact integrals | ~30 s |
| `check_02_contraction_62.py` | contraction of (22) with T^A, T^B, T^C as explicit arrays for D = 4,…,9, by two routes; equals the derived nine terms + crossed pair; crossed pair vanishes by homogeneity; equals the printed (62), not its negative (KW07's printed sign pattern); C_A, C_C reconstructed in general D by interpolation; homogeneity of A(y)+k ln(aa′) and of iΔ_cf | explicit components | ~4 s |
| `check_03_local_delta.py` | normalization of (58); kink lemma + nascent δ (mpmath) → ∂₀∂′₀iΔ_cf ⊃ +iδ^D; same from (60) on F times (aa′)^{D/2−1}; outer derivatives on g(η)δ^D on test functions with symbolic D; the printed (64) bracket is not ∂₀∂′₀δ (difference listed); D = 4 constants | sympy, mpmath | ~1 s |
| `check_04_local_engine.py` | exact δ-bookkeeping engine (flat rescaled frame, general D): (64′)–(66′) and the log piece agree with `derived.py`; the paper's three groups of (64) (second line); δ content of each group; the printed (64)/(66) extra H⁴a² terms = outer δ content of groups 1, 2 at D = 4 (not in general D); total outer δ content has no H²a² term; hidden δ content of the normal parts (hand-off); the local term of the printed (69) reproduced by a specific reading (hand-off to T15) | exact distribution algebra | ~4 s |
| `check_05_sequential.py` | sequential pass, no code shared with the other scripts: (a) (62)–(63) by brute-force index sums with exact rationals, D = 4, 5, 6; (b) complete δ content of terms 2, 8, 9 (constant coincident values) by momentum-space polynomial division; (c) fresh δ engine: (64′)–(67′), outer-δ content of groups 1, 2 in general D, the printed (64)/(66) extra H⁴a² terms at D = 4; (d) δ×k ln(aa′) piece of term 2 in two conventions; (e) canonical split of the logarithm contributions (terms 1–4) and its sum with T13's corrected 4-point terms (∝ D−4); (f) T10 row test, d_j shares, sum with T13's 4-point shares | exact rationals, sympy | ~3 s |
| `check_06_delta_content_all_terms.py` | resumed sequential pass: δ content of **all nine** terms of (62) with constant coincident propagators (the first hand-off listed only terms 2, 8, 9): (a) constant-propagator kernel from the vertex by explicit index sums (D = 4, 5, 6) equals the nine terms; (b) canonical split of each term by polynomial division in p₀; (c) the same with a position-space δ engine; (d) totals with (49)–(51), Laurent parts, T10 classification (pure H²∇²δ); (e) canonical remainder of the constant parts, O(D−4)·∇⁴iΔ_cf, and the sum with T13's 4-point shares (no pole) | momentum space, exact | ~3 s |
| `compare_targets.py` | table derived vs printed for (22), (62), (63), (64)–(67); Laurent comparison in the basis {H²a²□, H³a∂₀, H⁴a², H²∇²} and ln a × these, with a^{D/2} read literally or as a² | series in ε | ~4 s |
| `run_all.py` | runs everything, one script at a time, and refreshes `expected_output/` | — | ~50 s |

Conventions: η = diag(−1,1,…,1); rescaled frame (tildes dropped, Paper B (16)); P, P′ = outer derivatives (act on everything
at their vertex), Q, Q′ = inner derivatives (act on iΔ_cf only); Pc ≡ π cot(πD/2) = 2/(D−4) + O(D−4);
k = H^{D−2}Γ(D−1)/((4π)^{D/2}Γ(D/2)) = H²k′; local results in units of −iκ²k′δ^D; "definition sign" = the sign fixed by (13).

Main outcomes (details in the chapter):
* A (30), B (22): confirmed; (22) equals KW07 (I.46) with (aa′)^{D−2} → 1 and iΔ_A → iΔ_cf, term by term.
* (62), (63): confirmed in the definition sign (all nine terms); KW07's sign slip (finding S1 of the prior KW07 audit) is not inherited. Term 1's notation
  ∂_i∂′_i[…∂_i∂′_i…] means ∇·∇′[…∇·∇′…] (as used in (101)).
* (64)–(67): the inner-δ local part is, exactly in D,
  −iM²_3ptK,loc = iκ²k{[C_A π cot(πD/2) + 2/(D−3)²]∂₀² + ∇²/(D−2)}δ^D
  = −iκ²k′{[π cot C_A + 2/(D−3)²](H²a²□ + (D−2)H³a∂₀) − [π cot C_A + 2/(D−3)² + 1/(D−2)]H²∇²}δ^D.
  The printed □, ∂₀, ∇² coefficients agree (finite parts 2, 4, 5/2; KW07's slip, finding B2 of the prior KW07 audit, is not inherited); the printed
  extra H⁴a² terms of (64), (66), (67) are not genuine (at D = 4 they are the outer δ content of the first two groups of
  (64)'s second line, an incomplete localization that the normal parts (77)/(82) already contain; c₃ form → absorbable);
  a^{D/2}, a^{D/2−1} should be a², a (typo; (152)–(157) collect with a²; literally they would add finite ln a terms);
  (66) prints H²a²□ for a²□ (typo).

Sequential pass (this version)
* `printed_inputs.py`: `LEDGER_STATUS` (which ledger entry touches each input) and `CORRECTED_INPUTS`
  (= `INPUTS` in value: no ledger entry changes a T14 input; T01-2c, T02-1, T02-2, T02-4 change readings only).
* `derived.py`: `corrected_outputs()` (machine-readable corrected outputs for later tasks); `__main__` checks
  `assemble(CORRECTED_INPUTS) == assemble(INPUTS)`.
* New ledger entries (details in the chapter): T14-1 the extra H⁴a² terms of (64), (66), (67) (absorbable);
  T14-2 the powers a^{D/2}, a^{D/2−1} in (64), (67) (typo); T14-3 the H² in the first term of (66) (typo);
  T14-4 the recipe "dividing by (aa′)^{D−2}" below (22) (typo, wording); T14-5 the index notation of term 1 of (62)
  (convention). No T14 discrepancy is inherited from an earlier ledger entry.
* Classification with T10: the corrected local part passes T10's row test exactly in D (d1 = d5 = 0,
  d6 = (D−2) d2); with the corrected c2 vertex H²∂² every divergence is removed; the printed extra H⁴a² terms have the
  counterterm form S3 = H⁴a²δ^D of T10 (absorbable, T14-1).
* Hand-off observations (check_05 (e), (f)): the canonical split of the logarithm contributions has a nonlocal
  remainder without ln(aa′) at D = 4, and its local part cancels T13's corrected finite 4-point ln(aa′) and H²a²
  terms exactly at D = 4 (T15, G08); the kinetic 4-point and 3-point local d2, d6 poles cancel (T23).
* All earlier scripts were rerun one at a time in this pass; their outputs are byte-identical to the draft's.

Resumed sequential pass (after the interruption)
* `check_06_delta_content_all_terms.py` (new): the hand-off "hidden δ content of the normal parts" now covers all
  nine terms. Per κ² and per unit constant: term 1: 0; term 2: −iC_A A_c ∇²δ; terms 3, 4: +iA_c ∇²δ each;
  terms 5, 6, 7: −iB_c ∇²δ each; term 8: 0 (its δ is the inner one, (65)); term 9: +iC_C C_c ∇²δ.
  Total with (49)–(51): iκ²k{(C_A − 2)π cot(πD/2) + 2/(D−3)² + 3/(D−2)}∇²δ → iκ²k(2/ε − 1/2)∇²δ.
  The constant (y⁰) parts of A, B, C give, exactly in D, iκ²k{X(∂₀² + ∇²) + [4/(D−2) − 2π cot]∇²}δ
  − κ²k[(C_A − 3)π cot + 4/(D−2) + 2/(D−3)²]∇⁴iΔ_cf, whose last coefficient is O(D−4); together with T13's
  4-point non-log part: d₂ = 11/2, d₆ = 11, d₄ = −4, d₃ = −3 (units k/H²), no pole.
* `derived.py`: `corrected_outputs()['hidden_delta_normal_parts']` is now a dictionary with the complete list;
  new keys `constant_parts_3pt` and `observation_constant_parts_with_T13`.
* New ledger entry T14-6 (Paper A, text introducing A (30): the kinetic contributions are attributed to KW07;
  statement-level, no effect; same root as T03-6).
