# T31 — Paper C: result Tables VIII–X and Appendix E (Erratum item 4)

Code for the chapter `notes/chapters/T31.tex`. Paper C is arXiv:1708.01831v3 (10 Jul 2018) = Phys. Rev. D 96, 105003 (2017). The Erratum is Phys. Rev. D 98, 029903(E) (2018).

Every script runs on its own, needs only `sympy` and `mpmath`, and writes nothing outside this folder:

```sh
cd code/T31
python3 check_rows.py        # or any other script below
sh run_all.sh                # runs everything and rewrites expected_output/ (about 80 s)
```

Units: H = 1. `L_a` stands for ln a.

Entries are coefficients of ũ(0,k) H⁴/(4π)², stored as pairs (coefficient of a ln a, coefficient of a). Two normalizations are used. *κ² units* include the coupling ratio w (1/144 for Table I/VIII, 1 for II/IX, 1/12 for III/X). *Raw units* leave it out. The printed Table VIII is in κ² units and the printed Table X is in raw units.

## Files

| File | Role | Runtime |
|---|---|---|
| `printed_inputs.py` | Every printed input as a sympy object, with its source: the rows of Tables I–III without ∇² (coefficients α of ln x/x, β of 1/x, γ of ln(aa′)/x, power N of □/H², scale-factor structure); Tables IV–VII; the Appendix-A weights as functions of D; (47); (54); the prefactor of (55); captions and column unit; Erratum item 4. | < 1 s |
| `printed_targets.py` | The printed Tables VIII–X and (E1)–(E2). These are targets, used **only** for comparison. | < 1 s |
| `engine_T31.py` | Exact closed-form engine, written for T31, for S_K[f] = −(iH⁴/16π²)∫d⁴x′ a′^K{f(y₊₊/4) − f(y₊₋/4)}, f = ln x, ln²x, 1/x, ln x/x, and the extra weight ln a′. There are two routes for 1/x and ln x/x: the paper's identities (45)–(47), and analytic continuation in the power x^λ. It also provides the exact d/da, the operator 𝒟 = □/H² at k = 0, asymptotic series and mpmath evaluation. | import |
| `engine_kw08.py` | The prior KW08 engine, copied unchanged. It is used only as a cross-check in `check_engine.py`. | import |
| `derived.py` | **`assemble(inputs)`** recomputes all targets from an inputs dictionary (`default_inputs()` gives the printed values). The targets are: rows and Totals of VIII–X; (E1); (E2); the caption factor (4π)^(4−P); the closed formula w 2^N a[−α ln a + (3+N/2)α − β]; the sum of the Totals. `derived_targets('engine')` uses the engine instead of the printed Tables IV–VII. Sequential pass: `assemble_corrected()` and `corrected_outputs()` (`python3 derived.py corrected`). | ~1 s |
| `check_identities.py` | Symbolic checks: (45), (46) in explicit coordinates; (47) from (12); the rule 𝒟[aⁿP(ln a)] = −aⁿ[n(n+3)P + (2n+3)P′ + P″]; 𝒟^N[1/a] = 2^N/a; 𝒟^N[(3 − ln a)/a] = 2^N(3 + N/2 − ln a)/a; the closed row formula. | < 1 s |
| `check_engine.py` | Validates the engine: antiderivatives (differentiation); s-integrals (quadrature); box route = power route; an all-numerical master function F_K(λ) built directly from the light-cone integral (quad + diff) at a = 50 and 400; agreement with the prior KW08 engine. For information only, it also compares the engine with the printed Tables IV–VII and prints the first neglected order. | ~3 s |
| `check_rows.py` | **Main comparison.** Rows and Totals of VIII–X computed three ways: from the printed Tables IV–VII, from the exact engine, and from the closed formula. Compared with the print; also checks the printed tables' internal row sums. | ~1.5 s |
| `check_variants.py` | Diagnosis. Which variants reproduce the printed entries that differ: N′ = 2 for the row-7 entries; α = −256 for X row 8; the IX Total. Also: weights (printed/raw ratios), (E1) with 𝒟³ versus 𝒟², the pre-Erratum label of Table X row 1, and, as information for T32, the (56)-type coefficients implied by printed and derived Totals. | ~1 s |
| `check_numeric_rows.py` | Exact row functions (all orders) evaluated with 150 digits at a = 10³ … 10³⁰. A fit of (A, B) and the decay of the remainder show that nothing grows faster than a ln a and that the derived coefficients are right. The differing printed values are excluded numerically. | ~10 s |
| `check_captions.py` | Bookkeeping of i, signs, (4π) powers, H powers and coupling ratios from Tables I–III and IV–VII to the caption and column unit of VIII–X, and a mass-dimension count (Erratum item 4). | < 1 s |
| `corrected_inputs.py` | **Sequential pass.** The ledger entries that touch T31's inputs, the corrected weights ν (−1/36 for Table I′, moot; 1; 1/12), and the corrected tables transcribed from the owner tasks: Table I′ (T12, bookings V5 and V5b, a null combination), Table II′ (T24, representation R and canonical), Table III′ (T26, canonical, R3, R2), with all rows including the ∇² rows; the closed-form kernels; the local d3 values of the matching bookkeepings (T11, T23, T25). | < 1 s |
| `check_corrected_inputs.py` | Sequential pass. Pointwise canonical form (Φ_pp, Φ_ps, Φ_ss) of every complete corrected table, computed independently (□/H² and ∇² on functions of y checked in explicit coordinates), compared with the closed forms of T12/T24/T26. Also prints Φ of the rows without ∇². | ~1.5 s |
| `check_corrected.py` | **Sequential pass, main.** Corrected Tables VIII′–X′: every row without ∇² of every corrected representation through (55) with T31's exact engine, through O(a⁰) and through a⁻²; the 1/x² pairs by two routes (analytic continuation at λ = −2; light-cone δ′); tails T_λ, T_ω; representation differences. | ~3 s |
| `check_corrected_numeric.py` | Sequential pass. The corrected Totals rebuilt from the exact closed forms (all orders, 𝒟 applied exactly) and evaluated with mpmath at a = 10² … 10²⁰: they tend to their constants with remainders ~1/a². The differences between representations are constant for all a (exact functions at a = 2, 5, 10², 10⁶, 120-digit arithmetic). | ~50 s |
| `check_tails.py` | Pointwise meaning of the closed formula: T_λ = Σ2^N α_N and T_ω = Σ(2^N β_N − N2^(N−1)α_N) are the ln y/y and 1/y tails of the (aa′)²(a²+a′²) kernel; checked for the printed and all corrected tables; the printed Table VIII Total is the T09-2 artifact. | ~1 s |
| `check_pairing.py` | Sequential pass. Local d3 (T11, T23, T25) plus the table constant under (54) for each bookkeeping: kinetic = 0 (shift symmetry), cross R2 = R3 = −5/3, Paper A V5 = V5b = 1/3. | ~1.5 s |
| `run_all.sh` | Runs everything one script at a time and writes `expected_output/`, including `derived_corrected.txt` (= `python3 derived.py corrected`). | ~80 s |

## Expected results (see `expected_output/`)

- `check_identities.txt`: all residuals 0, ending with `ALL IDENTITIES VERIFIED`.
- `check_engine.txt`: `ALL CHECKS PASSED`. Quadrature differences are ≤ 9e−25 for the s-integrals (30-digit quadrature of integrands up to s⁻⁵) and ≤ 6e−31 for the master function. All 16 printed Table IV–VII entries agree.
- `check_rows.txt`: the three routes agree for all 24 rows. Differences with the print:
  - VIII row 7: ln a coefficient −101/24 printed, −1/2 derived.
  - IX row 7: a[−4/3 ln a + 26/3] printed, a[−2/3 ln a + 2/3] derived.
  - IX Total: a[−2/3 ln a + 51/2] printed, a[0·ln a + 11/2] derived.
  - X row 7: a[−712 ln a + 2952] printed, a[−356 ln a + 1298] derived.
  - X row 8: a[128 ln a − 702] printed, a[252 ln a − 690] derived.
  - X Total: a[−352 ln a + 1834] printed, a[0·ln a + 192] derived (raw; 16a in κ² units).

  All other entries agree, including VIII rows 5, 6, 8 and its Total a[−ln a/40 + 9/80].
- `check_variants.txt`:
  - X row 7 printed = the N′ = 2 (□²) evaluation.
  - IX row 7 printed = N′ = 2 with β → −β.
  - X Total printed = rows 5, 6 + row 7 (N′ = 2) + row 8 with α = −256.
  - The IX Total constant is 12 more than the sum of the printed rows.
  - VIII includes 1/144; X does not include 1/12.
  - (E1) printed = 𝒟² evaluation; the 𝒟³ value is −(4/3)ln²a + (28/3)ln a − 14 + 8π²/9.
  - The printed (56) bracket = −(natural reading of VIII + IX + X/12).
- `check_numeric_rows.txt`: largest |fit − derived| = 2.7e−45 → `OK`.
- `check_captions.txt`: caption with (4π)⁴ ↔ column unit ũH⁴/(4π)². With (4π)² the entries would carry an extra 16π². The dimensions match only if "(Ext. opr)" is the dimensionless a^p a′^K (□/H²)^N.
- `derived.txt`: rows in κ² and raw units. Sum of the κ²-normalized Totals: a[−ln a/40 + 1729/80] for κ̃̃²/κ² = 1/12, and a[−ln a/40 + 1667/240] for 1/144.

## Sequential pass (corrected inputs): expected results

- `check_corrected_inputs.txt`: every complete corrected table reproduces its closed form (T12: 0; T24: Φ_pp = 3840/y⁴ − 384/y³, Φ_ps = −1920/y⁴; T26: Φ_pp = −1536(y+4)/y⁴ per κκ̃) → `ALL CORRECTED INPUTS REPRODUCE THEIR CLOSED FORMS`.
- `check_corrected.txt`: corrected Tables VIII′–X′ (units ũ0(0,k)H⁴/(4π)², ν included):
  - VIII′ = 0 (Table I′ = 0); T12's rows without ∇² give only the constant 161/60 (V5) or −277/180 (V5b).
  - IX′, rep R: rows 5–8 a[4/3 ln a − 6], a[−17/3 ln a + 70/3], a[22/3 ln a − 131/6], a[−3 ln a + 9/2]; canonical: a[−5 ln a + 45/2], a[10 ln a − 85/2], a[−5 ln a + 20], 0. Total 0 (no a ln a, a); through O(a⁻²): −265/6 − 9/a² (rep R), 5/2 − 9/a² (canonical).
  - X′: canonical rows 5–8 absent, Total 2/a² (with ν = 1/12); R3 rows 7, 8 a[2 ln a − 7], a[−2 ln a + 7], Total 2/a²; R2 Total 797/72 + 2/a².
  - 1/x² pair = −2(ln a − 1 + 1/a) by both routes; all representation differences are constants → `ALL CORRECTED TOTALS ARE PURE CONSTANTS`.
- `check_corrected_numeric.txt`: |Total − constant| ≈ 9/a² (kinetic), 2/a² (cross), 0 (T12 rows); representation differences −140/3, 0, 797/72, 38/9 constant for all a (deviations < 1e−98) → `OK`.
- `check_tails.txt`: direct tails = closed-formula tails for all tables; printed (T_λ, T_ω) = (18/5, −27/5), (0, −11/2), (0, −192); all corrected tables (0, 0) → `ALL TAILS AGREE`.
- `check_pairing.txt`: kinetic 265/6 − 265/6 = 0; cross −917/72 + 797/72 = −5/3 + 0 = −5/3; Paper A −47/20 + 161/60 = 337/180 − 277/180 = 1/3 → `ALL PAIRING CHECKS PASSED`.
- `derived_corrected.txt`: `corrected_outputs()` in JSON.

## Provenance

`engine_kw08.py` = prior audit `claude-audits-quantum-gravity/code/09_schwinger_keldysh/engine.py` (unchanged, provenance header added). Everything else was written for T31 and tested with Python 3.13, sympy 1.14, mpmath 1.3.
