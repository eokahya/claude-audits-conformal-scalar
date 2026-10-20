# G11: sign and normalization ledger of the self-mass (Papers A, B, C)

Global test G11 of the audit of the conformally coupled scalar papers.

- Paper A: arXiv:1409.7753v2
- Paper B: arXiv:1704.05880v3
- Paper C: arXiv:1708.01831v3 (= Phys. Rev. D 96, 105003), with the Erratum Phys. Rev. D 98, 029903(E)

Notes: `notes/chapters/G11.tex`.

## What is tested

For every printed object that carries the self-mass, the test gives the factor (sign and normalization)
that relates it to the definition-sign kernel of the rescaled field,
−iM̃² = δ²(iΓ)/δφ̃δφ̃′ (A (13)–(14) = B (13)). The objects are:

- A (26), (59), (60), (66), (91), Tables I–IV, (123), (129);
- B (17), (22), (28), (57), (62), (67), (72), (103), (104), (130), Tables I–X, (152), (159), (165), (174);
- C (11), (34), (43), Tables I–III and VIII–X, (55), (56), (58).

The factors come from the ledger. They are confirmed here in three ways:

- (a) a new engine computes the definition directly;
- (b) the nonlocal tables are tested against the complete direct kernel, in the combinations the papers actually form;
- (c) the chains that connect the objects are checked (couplings, the d_i combination of C (34), B (165), the
  late-time weights and signs of C (44)/(56)/(58), and the relative sign of the 4-point and 3-point parts).

## Scripts

Run them one at a time with `cd code/G11 && python3 <script>`. They need sympy and mpmath. The outputs are in
`expected_output/`.

| script | part | content | runtime |
|---|---|---|---|
| `g11lib.py` | helper | Independent D = 4 engine. It uses sympy differentiation in (η, η′, x − x′) with exact log placeholders. The vertices come from the linearized rescaled Lagrangian; the propagator is B (40)–(48) at D = 4. It also holds literal versions of the printed A (26), B (22), B (28), and a table evaluator (□ and ∇² on f(y)). | library |
| `check_G11_direct.py` | (a) | **E0**: the de Donder sum. **E1** (off shell, A → A + y, C → 1.01 C): definition = 4 × A (26), 1 × B (22), 12 × B (28) exactly. **E2** (on shell, P1–P3 spacelike, P4 timelike): CC = 0, KK = T24 (1), cross = κκ̃ × T26 (1), 3K = K3, logs and the constant of iΔ_A cancel. **E3**: the total kernel. | ~1 s |
| `check_G11_assemblies.py` | (b) | Printed C Tables I–III (own 300 dpi reading), B Table X, and the corrected T12 / T24 / T26 tables, tested against the direct kernel. It evaluates the assemblies of A (129), B (152)+(159), B (165)/(174) (both readings), C (34)/(43) (v3, corrected weights, 2017 weights) and the corrected C (34′). It then does an exact weight fit, which uses the vanishing of the logarithm coefficients. | ~1 s |
| `check_G11_ledger.py` | (c) | The 59-row factor table, exact in D, written to `expected_output/g11_factor_table.json`, together with the chains (c1)–(c8). | ~2 s |

## Results (short)

**(a) Formal prefactors.** At three off-shell points the definition equals 4 × A (26), 1 × B (22) and
(κ/κ̃) × B (28) = 12 × B (28) exactly (T04-1, T14, T18-1). On shell the CC part vanishes exactly
(T08-1, G02). The KK and cross parts equal the T24 and T26 closed forms with the weights κ² and κκ̃, exactly at
four points. Each cross ordering gives exactly one half of the cross part (G04).

**(b) Tables entering C, against the direct kernel** (ratio direct/assembly at P1, P2, P3):

| assembly | ratio |
|---|---|
| corrected C (34′): −(1/36) Table I′ + Table II′ + (1/12) Table III′ (three representations) | **exact** |
| printed C (34)/(43), v3 weights (1/144, 1, 1/12) | 0.376, 0.655, 0.0824 |
| printed C tables with the corrected weights (−1/36, 1, 1/12) | 0.349, 0.620, 0.0804 |
| printed C, 2017 weights (1/144, 1, 1/144) | 0.311, 0.825, 0.109 |
| printed B (152)+(159), each table with its own header | 0.3075, 0.813, 0.108 |
| printed B (165)/(174), literal (8(D−1)/(D−2))² | 0.440, 0.0713, 0.0189 |
| printed B (165)/(174), common-unit reading | −0.0072, 5.4e-4, 1.6e-4 |
| printed A (129) "+Table IV" (direct CC = 0) | assembly 159.8, 1478.8, 0.184 |

The exact weight fit gives two results. First, the direct kernel fixes the weights of the corrected kinetic and
cross tables **uniquely** to (1, 1/12) in κ² units. The weight of Table I′ is free, because its content is zero.
Second, **no** weights exist for any set of printed tables.

**(c) Chains.**

- C (34) combines the printed d_i with (−1, 1, κ/κ̃). The required weights are (−4, 1, κ/κ̃). The relative
  signs are therefore right, and the A share is 1/4 of its true size (T04-1, absorbed).
- B (165)/(174) is too large by 8(D−1)/(D−2) → 12 in the literal reading and by its cube → 1728 in the
  common-unit reading.
- The implicit late-time weights are 1/144 (VIII), 1 (IX) and 1 (X, raw). (56) applies 1/12 to X.
- C (56) reproduces its bracket from the printed Totals, with the opposite outer sign (factor −1; T32-1).
- C (44) is also −1 times the chain from its own inputs (43), for the counterterm and the constant alike.
  So C's late-time step reverses the sign of the whole first-order solution, and (58) inherits this in both
  of its terms.
- In the ln(aa′) sector, the local terms of the 4-point and 3-point parts cancel to O(D−4) only with relative
  sign +1. With the 4-point sign reversed, 6 L∂² − 8 L∇² + 2 H²a² is left at D = 4.
