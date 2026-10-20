# T18 — Paper B: kinetic–conformal cross terms (normalization, contraction, local part)

Code for task T18 of the audit of the conformally coupled scalar papers (sequential pass).
Paper B = S. Boran, E. O. Kahya, S. Park, arXiv:1704.05880v3; Paper A = arXiv:1409.7753v2.
Targets: B (23)–(28), (104)–(108), (113)–(120) and A (29). Chapter: `notes/chapters/T18.tex`.

The scripts are **independent checks** of the analytic derivation in the chapter. They do not replace it.
Requirements: Python 3 with `sympy` and `mpmath` only (plus the standard library: `fractions`, `itertools`, `random`).
Every script is standalone: `cd code/T18 && python3 <script>.py`. `python3 run_all.py` runs all of them one at a
time (~38 s in total) and rewrites `expected_output/<script>.txt`.

## Files

| File | Role | What it does | Runtime |
|---|---|---|---|
| `printed_inputs.py` | data | The printed inputs used (B (13), (19), (21), (40)–(51), (58)–(60); context (31), (36)–(38)) as sympy objects with source and page; the tensor factors (42)–(44) in an E-basis and as a literal component transcription `T_components(D)`; the series coefficients of (46)–(48). **Sequential pass:** `LEDGER_EFFECTS` (ledger entries touching a T18 input), `CORRECTED_INPUTS` (equal in value to `INPUTS` for every derivation input; plus the Weyl-check-only CC prefactor −4κ̃² of T04-1 and KK κ²), `COINCIDENCE_T03` (T03 coincidence data). | <1 s |
| `printed_targets.py` | data | The printed targets, for the comparison step only: the vertex products of B (23) and A (29), the coefficients of (24)–(27), the prefactor and bracket of (28), the twelve-term table of (104), C1–C4 of (105), the term-by-term tables of (113)–(120) (transcribed separately; re-checked against 200 dpi renders in this pass), (106)–(108). | <1 s |
| `derived.py` | derivation code | `assemble(inputs)` recomputes every target for general D: the vertex variations, the products required by (13), the prefactor of (28), the per-term contractions (113)–(120) (general D via an E-basis interpolated exactly in D), the twelve-term form (104) and C1–C4, the local δ sums, the hidden δ content of the normal/log parts with its per-term split and d3 shares (key `hidden_delta`), and the Weyl-mode ratios. **Sequential pass:** `corrected_inputs()`, `corrected_outputs()`. Prints the comparison with the printed values and two propagation demos. | ~5 s |
| `check_vertices_EL.py` | check | Euler–Lagrange (sympy `euler_equations`) functional derivatives of the vertices of B (19) and (21) in D = 3, 4 with generic component functions; compared with the printed (24)–(27), couplings κ and κ̃ kept independent. | ~5 s |
| `check_contractions.py` | check | Brute-force component contraction (adapted from the prior audit's `check_47_49.py`) with the literal T^A, T^B, T^C at D = 4..9, both orderings computed separately: vertex-level route vs the printed (28) bracket (prefactor solved for), each of the eight terms vs the printed (113)–(120) (both '=' forms of (113), (114)), the sum vs (104)/(105), the general-D closed forms of `derived.py`, pair symmetry of T^I. | ~18 s |
| `check_gateaux_lattice.py` | check | Exact toy model on periodic lattices (D = 2, N = 5; D = 3, N = 3) with arbitrary symmetric covariances: second Gateaux derivative of the 1PI effective action (discretized action, exact Wick contraction) vs the propagator-level (28′). Tests the normalization 2κκ̃ per ordering, the mirror ordering, the printed prefactor and the index slots. | ~2 s |
| `check_weyl_mode.py` | check | Pure-trace (Weyl-mode) test of the relative normalization of the three 3-point parts: (a) exact formal test in components at D = 4, 5 with the printed formal structures A (26) = B (20), B (28), B (22), solving for the prefactors; **sequential pass:** with the CC prefactor fixed to −4κ̃² (T04-1) and KK = κ², the cross prefactor alone is solved for; (b) pointwise test with true derivatives at D = 4 (30 digits). | ~2 s |
| `check_local.py` | check | δ-function rules (kink sign; propagator equation (41) with the dS principal part; leading coefficients of (46)–(48)); inner δ sources of the twelve terms; parity/dim-reg of the coincident ∂iΔ_cf; the dim-reg coincidence rule reproduces (49)–(51); the hidden δ term S(D). | ~3 s |
| `check_seq_hidden_delta.py` | check (new, sequential pass) | (a) normalization of the kink rule with the Feynman iε regulator (numerical radial integrals at D = 3, 3.7, 4, 5; next power → 0 against the closed form); (b) A–C inner δ of terms 5, 6 with the T02-2 and the literal reading of (47)–(48); term 2; (c) hidden δ content per term from the T03 coincidence data, compared with `derived.py`; (d) kink convention vs ∂²iΔ_cf = iδ; (e) D = 4 values with κκ̃ and with the printed κ̃². | ~3 s |
| `check_seq2_delta_sources.py` | check (new, resumed sequential pass) | Complete enumeration of the δ sources of all twelve terms of (104′): time-only kink calculus (sympy) in which the scalar line S(\|t−t′\|) and the graviton line G(\|t−t′\|, t, t′) carry **separate** kink functions, so each δ is traced to its line. Class S (scalar kink × graviton line at coincidence; the hidden δ) only in terms 3–6; class G (graviton kink × scalar line at coincidence; 0 in dim reg) in terms 2, 5, 6 (inner) and 7, 8 (outer ∂₀ with the inner ∂′₀ on i∆_B); kink products and δ′ only in 5, 6; no δ in 1, 9–12. Dim reg itself is not modelled (classification only). | ~1 s |
| `run_all.py` | driver | Runs everything sequentially and writes `expected_output/`. | ~38 s |

## Main results (what the outputs show)

* **(24), (25)** agree as printed. **(26), (27)**: the printed coupling is κ̃; (21) gives κ
  (`check_vertices_EL.txt`: EL − printed vanishes only for κ̃ = κ). New ledger entry T18-1 (substantive).
* **(28)**: structure, the weights (2, −1, −2, 1) in each ordering, the outer-derivative rule and the overall sign are
  confirmed. The prefactor is **κκ̃ = κ²(D−2)/(8(D−1))**, not κ̃²: the printed value is smaller by (D−2)/(8(D−1))
  (1/12 at D = 4). Evidence: `check_contractions.txt` (c = kappa*kappa_t at D = 4..9, both orderings),
  `check_gateaux_lattice.txt` (route G = route F with 2κκ̃; printed prefactor gives ratio κ̃/κ),
  `check_weyl_mode.txt` (unique solution; with T04-1's −4κ̃² fixed, p_x = κκ̃).
  Corroboration (not an input): Erratum item 3 / Paper C v3 App. A weight C's cross table with (D−2)κ²/(8(D−1)) = κκ̃.
* **(113)–(120), (104), (105)**: every coefficient agrees for general D (per prefactor); the prefactor κ̃² is T18-1.
* **Both orderings** are needed: the 3K ordering alone (A (29)) fails the Gateaux test (T18-3); B (23) line 1 is right,
  its line-2 labels (3c, 3d, K3a, K3b) do not exist (T18-2).
* **(106)–(108)**: the inner δ terms of terms 5, 6 cancel between i∆_A and i∆_C (T02-2 reading; with the literal
  reading they do not cancel but still multiply a vanishing coincident factor); the δ of term 2 multiplies the coincident
  ∂_i i∆_cf, which vanishes in dim reg; no other inner δ.
* **Hidden δ content (hand-off)**, kink convention, both orderings, enters as −iκκ̃ X δ^D; d3 in T10 units (k/H²):
  terms 3+4 normal (D²−2D+2)/D; terms 5+6 normal 1; terms 5+6 log −(D−2)/(D−3); total (D³−5D²+7D−6)/(D(D−3)) = 3/2
  at D = 4, i.e. +3iκ²H⁴a²δ⁴/(16π²) (normal +7, log −4). Finite, c3 form, absorbable. Owners: T19 (log), T25 (normal).

## Sequential pass (resumed; ledger T01, T02, T09, T10, T03, T13, T04, T14, T15, T05, T06, T16, T07, T17)

* No ledger entry changes the value of a T18 derivation input (T01-2c, T02-1..T02-4 are readings; T02-2's reading
  F(y) of B (47)–(48) is the default 'lead'); `derived.py` prints `derivation outputs identical to the printed-input run: True`.
  The entries added later (T05–T07, T09, T10, T13, T15–T17) concern other equations and are listed in
  `printed_inputs.LEDGER_EFFECTS`; T14 (7) and T16-14 fix the canonical split used for the hidden-δ hand-off.
* Resumed pass: complete δ-source enumeration (`check_seq2_delta_sources.py`): every graviton-line δ multiplies
  i∆_cf or a derivative of it at coincidence and vanishes in dim reg, so (108) = 0 term by term (the A–C cancellation
  is true but not needed); only the scalar-line kinks of terms 3–6 survive (the hidden δ).
* `derived.erratum_corroboration()` (corroboration only, not an input): the pole terms of the Erratum's d1, d5 are
  exactly 8(D−1)/(D−2) times B (166), (170), and the γ terms 12 times.
* The Weyl-mode check uses the corrected CC prefactor −4κ̃² (T04-1) and KK κ² (T14) as inputs.
* `derived.corrected_outputs()` returns: `prefactor` κκ̃, `conversion_printed_to_true` 8(D−1)/(D−2) and its expansion
  12 − 2ε + ε² (ε = D − 4), `weight_relative_to_kappa2` (D−2)/(8(D−1)), C1–C4, the per-term tables, `local_inner_delta` 0,
  `hidden_delta`, `hidden_delta_D4_units_i_kappa2_over_16pi2` (5, 2, −4; total 3), `hidden_delta_total_d3_near_D4`
  (3/2 + 15ε/8), `delta_sources` (the classes above), and the Weyl prefactors.

## Notes

* `assemble()` keys: `variations`, `products_3K`, `products_K3`, `prefactor_28`, `bracket_28`, `terms` (per-term
  tables, per prefactor, weights included), `total_3K`, `C`, `twelve_term_pattern_holds`, `delta_unmixed`,
  `local_I4`, `local_I2_coeff`, `local_other`, `S_expanded`, `S_expanded_D4`, `local_expanded`, `hidden_delta`, `weyl`.
* To propagate a changed input, pass e.g. `assemble({'cK': ..., 'c3': ..., 'T': {...}, 'lead': {...}})`.
  `assemble({'cK': -kappa_t/2})` (the printed (26)–(27) coupling) reproduces the printed prefactor κ̃² of (28).
  `assemble({'lead': {'A': g, 'B': a**(D-2)*g, 'C': a**(D-2)*g}})` (with g = Γ(D/2−1)) is the literal reading of
  B (47)–(48) with the flat i∆_cf; then the A–C cancellation of (106)–(107) fails by a^(D−2), while the local part
  still vanishes in dim reg (`derived.txt`).
* Invariant labels: I1 = ∂′_i[∂′_i i∆_cf ∇² i∆_I], I2 = ∂′_i[∂′_i i∆_cf ∂_0² i∆_I], I3 = ∂′_0[∂′_0 i∆_cf ∇² i∆_I],
  I4 = ∂′_0[∂′_0 i∆_cf ∂_0² i∆_I], I5 = ∂′_i[∂′_0 i∆_cf ∂_0∂_i i∆_I], I6 = ∂′_0[∂′_i i∆_cf ∂_0∂_i i∆_I],
  I7 = ∂′_i[∂′_j i∆_cf ∂_i∂_j i∆_I] (3K ordering; the K3 ordering is the mirror).
