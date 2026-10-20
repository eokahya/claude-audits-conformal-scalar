# G07 — Weyl-mode and gauge Ward identities for the three 3-point parts (and the 4-point parts)

Global test G07 of the audit of the conformally coupled scalar papers.

- Paper A: arXiv:1409.7753v2
- Paper B: arXiv:1704.05880v3

Notes: `notes/chapters/G07.tex`.

## What is tested

The rescaled matter action is Weyl invariant and diffeomorphism invariant. Take a graviton
h_{mn} = sigma eta_{mn} + d_m xi_n + d_n xi_m. Then the cubic vertex equals int d^2 phi~ · delta phi~,
up to a total derivative, with delta phi~ = kappa (a sigma - xi.d) phi~ and a = (D-2)/4, so that
c = (D-2) kappa/4.

Insert an arbitrary two-point function of (sigma, xi) into the printed formal expressions:

- A (26) = B (20) (conformal–conformal);
- B (22) (kinetic–kinetic);
- B (28) (cross, both orderings).

Their sum must equal the self-mass of this simple vertex. For x != x' that self-mass takes the
equation-of-motion form

    -kappa^2 d^2 d'^2 [a^2 G S - a K^s d'_s S - a L^n d_n S + G^{ns} d_n d'_s S],   S = i Delta_cf.

There are five independent channels:

| Channel | Correlator | Type |
|---|---|---|
| WW | <sigma sigma'> | pure trace (the plan's first test) |
| K | <sigma xi'> | mixed trace–gauge |
| L | <xi sigma'> | mixed gauge–trace |
| M | <xi xi'> = m n f | pure gauge, general |
| E | <xi xi'> = eta f | pure gauge, the plan's d_(m d'_(r [eta_n)s) G] |

The 4-point parts A (21) and B (17) are tested in the Weyl mode at coincidence. The complete
3-point + 4-point Weyl identity, local terms included, is also tested.

## Scripts

Run them one at a time with `cd code/G07 && python3 <script>`. They need sympy only. Outputs are in
`expected_output/`.

| script | part | content | runtime |
|---|---|---|---|
| `g07_abstract.py` | helper | abstract tensor algebra in symbolic D with formal Leibniz derivative vectors; channel two-point functions; transcription of A (26), B (22), B (28) with both slot readings; the prediction | library |
| `check_G07_formal.py` | E1 | exact identities in symbolic D, off and on shell, for all channels; ledger and printed variants; multipliers of the printed prefactors; A (29) with one ordering; all 16 internal coefficients as unknowns | ~7 s |
| `check_G07_pointwise.py` | E2 | independent engine: explicit component sums, true functions a^p a'^p' abs(Dx^2)^q and a generic polynomial, exact Taylor tables (rational arithmetic), D = 4, 5, three spacelike points and one timelike point, S = flat propagator (on shell), a generic S (off shell) and S ~ F(y) (control); multipliers from the pointwise values | ~25 s |
| `check_G07_vertices.py` | E3 | derives c and the gauge vertex from the invariances (exact Weyl identity in symbolic D; closed-form curvature checked by a direct Christoffel computation); compares them with the printed cubic vertices (22), (28), the variations (24)–(27) and the quartic brackets (15), (14) at h = sigma eta | ~7 s |
| `check_G07_fourpoint.py` | E4, E5 | A (21) (printed and T03-2 placements) and B (17) (-i/4 and -i/2; coincident and literal arguments) in the Weyl mode; the complete local Weyl Ward identity, in symbolic D and with explicit polynomials at D = 4, 5 | ~1 s |

## Results (short)

**Ledger baseline: every identity holds exactly.** The baseline is T04-1 (-4 kappa~^2), T18-1
(kappa kappa~), B (22) as printed, and the slot placements of T04-3 and T18-4. This holds:

- in symbolic D, off and on shell, in all five channels;
- at D = 4, 5 pointwise, in all 36 (D, channel, S) combinations at 4 points each.

**Multipliers.** The Ward identities fix the multipliers of the printed prefactors uniquely:

- CC: 4;
- 3K = K3: 8(D-1)/(D-2), which is 12 at D = 4 and 32/3 at D = 5;
- KK: 1.

Channel by channel:

- M fixes KK alone. E does the same off shell; with the true translation-invariant S it is a null test.
- K fixes 3K.
- L fixes K3.
- WW then fixes CC.

The same values come out of the exact pointwise data.

**Printed versions fail.**

- WW, K and L fail because of the prefactors.
- K, L, M and E fail because of the printed index slots (A (20)/B (18) convention).
- A (29) with one ordering has no solution.

The five channels together fix all 16 internal coefficients of A (26), B (22) and B (28).

**4-point parts.**

- A (21) with the T03-2 placement and B (17) with -i/2 and coincident arguments reproduce the Weyl
  quartic couplings, and the complete local Weyl identity holds.
- The printed placement of A (21) fails for D != 4, by (D-2)(D-4)/8 (G11 - G2).
- The printed -i/4 fails for every D, including D = 4, by D/4.
- The literal (x;x') argument fails for D != 4.
