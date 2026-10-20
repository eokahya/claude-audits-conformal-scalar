# T32 — Paper C: late-time correction (56), physical mode function (58), MMC comparison (59), Erratum items 2 and 5

Paper C = Boran, Kahya, Park, arXiv:1708.01831v3 (= Phys. Rev. D 96, 105003); Erratum = Phys. Rev. D 98, 029903(E).
All printed values were read from 150–400 dpi renders of v3 pp. 1–8, 12–15 and of the Erratum pp. 1–2.
The derivation is in `notes/chapters/T32.tex` (sequential pass: printed-input step check plus the derivation with
our corrected inputs from the corrections ledger).

Run everything (about 40 s to 2 min, scripts one after another) and regenerate `expected_output/`:

```sh
cd code/T32 && python3 run_all.py
```

Each script can also be run on its own (`python3 <script>.py`); its stored output is `expected_output/<script>.txt`.
Only `sympy` and `mpmath` are needed.

| Script | What it does | Runtime |
|---|---|---|
| `printed_inputs.py` | Every printed input (Totals of Tables VIII–X, (27)–(33), (44), (57), κ² = 16πG, Appendix-A weights, B (174) factor, prior result E1) and every printed target ((56), (58), (59), Erratum (6), (7), items 2 and 5), as sympy objects with source. Also the printed rows of Tables VIII–X and Tables V/VII, used only for consistency checks. | < 1 s |
| `corrected_inputs.py` | Sequential pass: our corrected inputs from the ledger (T29 operator, rules and local source; T30 key integrals S_K; T24/T26 corrected Tables VI′/X′ = C Tables II′/III′; T31 corrected Totals, late-time constants and pairing; T28 d3; T03 4-point term). | < 1 s |
| `derived.py` | `assemble(inputs)`: (56) and (58) from printed-type inputs (Totals, weights, friction c, rule, sign, local coefficient). `assemble_corrected(inputs)` and `corrected_outputs()`: the corrected late-time result. `decomposition()`: printed (56) → step from printed inputs → T31 step Totals → T29 operator/rules → fully corrected. | ~1 s |
| `inputs_variants.py` | Helper: input Totals P (printed), R (printed row sums), D (rows recomputed from the printed tables = T31's step values). | < 1 s |
| `check_sign_chain.py` | Factors of i and signs from −iM² (Tables I–III) to the right-hand side of (27); caption of Tables VIII–X = RHS contribution (ratio +1); numerical check of (49) and of the reality of the SK kernel; worked example (E2). | ~1 s |
| `check_operator.py` | (26) → (27) in physical time: the operator is ∂t² + H∂t (any D), not ∂t² + 3H∂t (T29-1); frame map; tree-mode annihilation; mass-shift test. | < 1 s |
| `check_rules.py` | (28)–(33) substituted into the printed operator ((31) fails, residual a/4: T29-2); exact particular solutions for c = 3 and c = 1. | ~1 s |
| `check_totals_inputs.py` | Printed rows versus printed Totals of Tables VIII–X; weights contained in the entries; rows 5–8 recomputed (= T31's step values). | ~1 s |
| `check_56_58.py` | Printed-input assembly; comparison with (56), (58), Erratum (6), (7); scan of 108 convention combinations (exactly one matches, with the sign reversed). | ~2 s |
| `check_ode_numeric.py` | mpmath ODE integration of ũ1 for the printed-input combined source (c = 3 and c = 1) and direct integration of the conformal-time equation (26). | ~20 s (up to 1–2 min on a slow machine) |
| `check_mmc_59.py` | (59) versus the prior corrected KW08 result E1. | < 1 s |
| `check_claims.py` | Claims with the printed inputs: dominance of the nonlocal term, secular growth, e-fold number at which perturbation theory breaks down. | ~1 s |
| `check_corrected.py` | Sequential pass: (1) late-time source of the corrected Tables II′, III′ recomputed from T30's S_K (no a ln a, a, ln²a, ln a; constants −265/6, 5/2, 0, 0, 797/72 as T31); (2) pairing with the local d3 → regulated constant 2/3 (booking independent); (3) corrected (56′), (44′)+(56′), (58′) and the decomposition of the printed (56); (4) ODE check of the corrected source; (5) the claims with corrected inputs. | ~2 s |
| `run_all.py` | Runs all scripts sequentially and writes `expected_output/`. | ~2 min |

## Main results

**Step check with the printed inputs** (printed Totals of VIII–X, weights (1, 1, 1/12), printed (27), (28), (31)):

* RHS of (27) = (ũ0(0,k)H⁴/(4π)²)[A a ln a + B a], A = −1201/40, B = 42827/240.
* The bracket of (56) is reproduced exactly, −3603/(2⁹·15) and 50033/(2¹⁰·15), but the outer sign implied by (27),
  (54), (55), the captions and (E2) is **+**, not the printed − (new error **T32-1**; Erratum (6) repeats it).
* (58) = (56)/a with κ² = 16πG is a correct transcription of (56); its local term lacks 1/π (new typo **T32-2**).
* The operator (T29-1) and the rule (31) (T29-2) are inherited errors; with them the bracket would be
  [−3603/(2⁸·15) a ln a + 13409/(2⁷·15) a].

**With our corrected inputs** (T24, T26, T28–T31, within (54)):

* The corrected Totals of VIII′–X′ vanish in the paper's format: no nonlocal a ln a or a term. The complete late-time
  source of the corrected tables is a representation-dependent constant plus O(a⁻²); paired with the local d3 the
  regulated constant source is 2/3 (units ũ0H⁴/(4π)², c3 = 0), booking independent.
* ũ → ũ0(0,k){1 + κ²H²[c3 + 2/(3(4π)²)] ln a + O(κ²H²)} + falling terms, c3 = finite coefficient of ΔL3 in C (10)
  (d3 has no pole). This is a de Sitter-invariant mass shift δm² = −κ²H⁴[c3 + 2/(3(4π)²)] (2GH²/(3π) ln a for c3 = 0;
  zero under the condition of no induced mass).
* u_CC → (1/√2k){1/a + (GH²/π)(16π²c3 + 2/3) ln(a)/a + O(GH²/a)}: the one-loop correction redshifts with the tree mode;
  the secular growth of (58) does not exist (inherited from the Totals errors).
* (59): leading H/k confirmed; the remainder O(G²H⁴) omits the non-growing O(GH²) constant of E1 (typo **T32-4**).
* Erratum: (6), (7) identical to v3 (56), (58); the stated reason for item 2 (the d_i) is wrong, since the d_i cancel
  against c_i = −d_i + Δc_i (**T32-3**); item 5 present in v3.
* Discussion: the breakdown criterion "ln a overcomes GH²" contradicts the paper's own (58) (one-loop/tree ∝ GH² a ln a,
  N* ≈ 20–24 e-folds) (**T32-5**, statement level); after correction the ln a is a mass shift that resums exactly.
