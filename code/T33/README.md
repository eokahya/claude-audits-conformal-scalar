# T33 — Paper C: validity of the simplification (54) for the CC mode (full k dependence)

Scripts for task T33 of the audit of the conformally coupled (CC) scalar papers.
Paper C = Boran, Kahya, Park, arXiv:1708.01831v3 (= Phys. Rev. D 96, 105003); notes chapter
`notes/chapters/T33.tex`. **Sequential pass**: corrected inputs from the ledger (T12, T24, T26, T27, T29–T32).

The simplification (54) replaces the tree mode u0(η′,k) by u0(0,k) = 1/√(2k) and drops the phase
e^{ik·(x′−x)}, so that the ∇² rows of Tables I–III and the k²/(a²H²) part of (47) drop out too. Here
everything is kept: u0 = e^{−ikη′}/√(2k) (23), sin(kr)/(kr) (52), D_k = 𝒟 − k²/a² (47), and all rows.

Units: H = 1 and k stands for k/H. R (the right-hand side of the corrected mode equation (C.27′)) is in units of
u0(0,k)H⁴/(4π)², with κ² counted once; u1 is in units of u0(0,k)H²/(4π)². Further, L_a = ln a, η = −1/a, and
η_i = −1/H, so that a(η_i) = 1.

## Main result (sequential pass)

- **Kernel.** The corrected nonlocal kernel (T27 (5)) is a polynomial in (η, η′) times flat functions of Δx² = s:
  −iM̃²_nl = −(κ²H²/(4π)⁴)[512/s³ + 512 ηη′/s⁴ + 1920 Δη²/s⁴]. Kinetic part: (384, 0, 1920); cross part: (128, 512, 0), weight 1/12 included.
- **Exact-in-k source, flat representation.** R_nl = (η²/16) S(η,k), where S consists of initial-time boundary terms only and is smooth at η = 0.
  Hence R_nl = c2(k)/a² + O(a⁻³) for every k, with
  c2 = −7(e^{ik} cos k + ik) + (15/2)k² − 5k²e^{ik}(Λ′(1) − ikΛ(1)) and Λ(D) = ∫₀^D dr cos(kr) ln(μ²(D² − r²)).
  At k = 0, c2(0) = −7 (kinetic −9, cross +2), equal to T31's falling coefficients under (54).
- **Representation independence.** Any representation equals the flat one plus Σₙ (kη)ⁿ[Aₙ + Bₙ ln(μ²η²)] (contact terms).
  So the non-falling source is k-independent in every representation, and the total equals S_tot = (4π)²c3 + 2/3 for every k.
- **(54) is exact** for all non-falling terms and for the secular term of u1:
  - derived operator: u1 ⊃ S_tot ln a;
  - printed operator: u1 ⊃ (S_tot/3) ln a (inherited T29-1).

  The dropped pieces change only falling terms.
- **First draft (printed inputs).** The printed tables give a k-dependent growth A = −F/40, B = (1723/80)F + h/40.
  This is inherited: the printed kernel is not polynomial (`check_printed_polynomial.py`).

## Scripts

Requirements: Python ≥ 3.10, sympy (1.14 used), mpmath (1.3 used). `python3 run_all.py` regenerates `expected_output/`
(scripts run one at a time, about 6 minutes in total; `python3 run_all.py corrected` runs only the sequential-pass scripts).

### Sequential pass (corrected inputs)

| File | What it does | Runtime |
|---|---|---|
| `corrected_inputs.py` | Corrected inputs:<br>• Tables I′ (V5, V5b), II′ (R, canonical), III′ (canonical, R3, R2), all rows, in the engine row format;<br>• weights −1/36, 1, 1/12;<br>• the conformal-coordinate kernel;<br>• local d3 pairing constants;<br>• friction values.<br>Sources are given in the docstring. | < 1 s |
| `check_corrected_inputs.py` | Each complete corrected table reproduces its closed form exactly (canonical form, D = 4). Also checks the polynomial form of the kernel in explicit coordinates and the polynomial criterion. | 2 s |
| `check_printed_polynomial.py` | The printed Tables I–III violate the polynomial criterion (y⁻¹, y⁻², ln y/y, ln(aa′) terms). | 1 s |
| `flat_rep.py [N]` | Flat representation:<br>• FT_ret[ln(μ²s)/s] = 4π²Λ, PΛ = 2cos(kD)/D;<br>• boundary-term formula for the source;<br>• c2(k) in closed form;<br>• exact series through k^N, a⁻⁴ (no a⁰ or a⁻¹ terms; μ only on the diagonal);<br>• k = 0 closed form for all a;<br>• exact values. | 10 s |
| `check_rep_independence.py [N]` | All 7 corrected representations, all rows, full k dependence through k^N (engine `kexp_cc.py`), compared with the flat route. Tests (P1) off-diagonal coefficients equal, (P2) diagonal logs, (P3) non-falling part = the k-independent (54) constant. Also shows the single rows and the ∇² group, and compares engine order 3 with 4. | 45 s |
| `derived.py corrected [N]` | `assemble_corrected`, `contact_test`, pairing with the local d3 (total 2/3 at c3 = 0), the c2 closed forms, and u1 for the derived and printed operators. `corrected_outputs()` gives the summary. | 44 s |
| `mechanisms.py corrected` | Consistent pieces (time piece, spatial piece, full) and the formal single pieces, with corrected inputs. | 22 s |
| `check_flat_numeric.py` | Exact-k numerical checks:<br>• the FT with finite iε (Richardson agrees to 1e−12);<br>• PΛ;<br>• the boundary identity (1e−30);<br>• the full corrected source at a = 200, k/H = 0.3 and 1, flat route + contact terms against the k⁸ table series (differences at the truncation level);<br>• a²R → c2. | 48 s |

### First draft (printed inputs; step check, reference)

| File | What it does | Runtime |
|---|---|---|
| `engine_cc.py` | Helper module: exact light-cone integrals as expansions in 1/a. Copied from the verified KW08 engine and extended with a ln a′ weight. | import |
| `printed_inputs.py` | Printed inputs (Tables I–III, all rows; weights; (23), (26), (27), (47), (52)–(55)). | < 1 s |
| `kexp_cc.py [N]` | Core k-expansion (adapted from the prior `kexp.py`). The f-type `1/x2` (needed by the corrected R3, R2) was added in the sequential pass. | 15 s |
| `derived.py [N]` | Printed-input assembly: non-falling source per row and order, the structural formula A = −w P(2) F, B = w[P(2) h + (P′(2) − Q(2)) F], and u1. | 25 s |
| `mechanisms.py` | Printed-input diagnostic. | 11 s |
| `check_kw08_regression.py` | With the MMC tree mode the engine reproduces the prior verified KW08 result exactly. | 4 s |
| `check_blocks_quadrature.py` | Building blocks against exact-k quadrature at a = 200, k/H = 0.3 and 1; dilatation. | 11 s |
| `check_leading_closed_form.py` | F(k), h(k) and the printed-input A(k), B(k). | 46 s |
| `compare_k0_with_printed.py` | Comparison only: our k⁰ rows against printed Tables VIII–X (T31's targets). | < 1 s |
| `run_all.py` | Runs everything sequentially. | ~6 min |

## Expected results (`expected_output/`)

- `check_corrected_inputs.txt`: `ALL CORRECTED INPUTS VERIFIED`.
- `check_rep_independence.txt`: every representation has 0 violations and no growing terms. The non-falling parts are 161/60 (I′ V5), −277/180 (V5b), −265/6 (II′ R), 5/2 (II′ canonical), 0 (III′ canonical, R3) and 797/72 (III′ R2), all at k⁰ only. The output ends with `ALL PREDICTIONS (P1)-(P3) CONFIRMED`.
- `derived_corrected_N8.txt`: the pairing gives II′ 0, III′ −5/3, I′ 1/3 and 4-point 2, total 2/3. Then u1 = S_tot ln a (f = 1) and (S_tot/3) ln a (f = 3).
- `mechanisms_corrected.txt`: (54), the time piece, the spatial piece and the full calculation give identical constants. Only I′ shows k-dependent constants, and only in the formal single pieces.
- `flat_rep.txt`: c2(k); the series a⁻²: −7, −14i, 29/2 − 5ℓ, −16i/3, 8/3, …; no a⁰ or a⁻¹ terms.
- `check_flat_numeric.txt`: all checks at the stated precision.
- The first-draft outputs are unchanged by the sequential-pass edits (re-run; one 1e−16 round-off line in `check_leading_closed_form.txt`).
- Lines reporting a runtime (e.g. `runtime 37 s`, `[assembled in 43 s]`) vary from run to run; every other line is reproducible.
