# 12. Complete list of findings

<sub>[Overview (README)](../README.md)</sub>

This page lists every result of the audit of three papers and an erratum on the one-loop quantum-gravity correction to a
conformally coupled (CC) scalar on de Sitter space:

- **Paper A**: S. Boran, E. O. Kahya, S. Park, Phys. Rev. D 90, 124054 (2014), arXiv:1409.7753 (v2 audited). The
  conformal–conformal part of the self-mass-squared.
- **Paper B**: S. Boran, E. O. Kahya, S. Park, Phys. Rev. D 96, 025001 (2017), arXiv:1704.05880 (v3 audited). The
  kinetic–kinetic and kinetic–conformal (cross) parts, and the final renormalized result.
- **Paper C**: S. Boran, E. O. Kahya, S. Park, Phys. Rev. D 96, 105003 (2017), arXiv:1708.01831 (v3 audited). The
  Schwinger–Keldysh mode equation and the late-time mode function.
- **Erratum E**: Phys. Rev. D 98, 029903(E) (2018), to Paper C. Paper C v3 already contains all five items of the Erratum, so
  E (6), (7) are identical to C v3 (56), (58).

The papers build on E. O. Kahya and R. P. Woodard, Phys. Rev. D 76, 124005 (2007) ("KW07") and Phys. Rev. D 77, 084012 (2008)
("KW08"), the minimally coupled case, which was audited earlier in the same way
([claude-audits-quantum-gravity](https://github.com/eokahya/claude-audits-quantum-gravity)).

The audit was blind and sequential: 33 tasks (T01–T33) in paper order, each re-deriving the printed equations from their
inputs, never from the printed target, followed by 12 global tests (G01–G12). Claude Opus 5.5 (Anthropic) was used as the
working tool. Each item below points to the task or test where it is derived. The derivations are in the
[notes](../notes/notes.pdf) and the checking scripts in [`code/`](../code/).

**Contents:**
[At a glance](#at-a-glance) ·
[Main result](#main-result-the-late-time-mode-function) ·
[Summary for non-experts](#summary-for-non-experts) ·
[What is right and what is wrong](#what-is-right-and-what-is-wrong) ·
[How to read the tables](#how-to-read-the-tables) ·
[Conventions](#conventions) ·
[Table S](#table-s-substantive-errors-43) ·
[Table B](#table-b-finite-errors-absorbed-into-counterterms-19) ·
[Table E](#table-e-erratum-items) ·
[Table C](#table-c-typographical-errors-73) ·
[Table K](#table-k-conventions-and-clarifications) ·
[Table D](#table-d-printed-results-confirmed) ·
[Late-time result in detail](#the-corrected-late-time-mode-function-in-detail) ·
[Limitations](#methodological-notes-and-limitations) ·
[Later independent computations](#comparison-with-later-independent-computations-made-after-the-audit)

---

## At a glance

| Category | Number | IDs | Physical effect |
|---|---|---|---|
| [Substantive errors](#table-s-substantive-errors-43) | 43 | S1–S43 | Paper A's physical result and Paper C's headline result do not survive; Paper B's physical part changes |
| [Finite errors absorbed into counterterms](#table-b-finite-errors-absorbed-into-counterterms-19) | 19 | B1–B19 | None after renormalization (finite parts are arbitrary) |
| [Typographical errors](#table-c-typographical-errors-73) | 73 | C1–C73 | None |
| [Conventions](#table-k-conventions-and-clarifications) | 14 | K1–K14 (plus clarifications K15–K19, not counted) | None, once stated |
| [Erratum classifications](#table-e-erratum-items) | 9 | items 1 (d1/d5, d2, d3, d4), 2, 3, 4, 5, preamble | Erratum partly right |
| **Total canonical findings** | **158** | | |
| [Printed results confirmed](#table-d-printed-results-confirmed) | 13 areas | — | Building blocks reliable |

In one paragraph: the building blocks of the three papers are right (Feynman rules, graviton propagator, coincidence limits,
the conformal 4-point term, Paper C's key integrals). Paper A's conformal–conformal 3-point kernel vanishes identically at
$`D=4`$, so its Table IV and its "physical" $`9/40`$ term are artifacts. Paper B's nonlocal tables, its cross coupling
($`\tilde\kappa^2`$ instead of $`\kappa\tilde\kappa`$, S26) and its final weights are wrong. Paper C uses a wrong mode operator
($`3H\partial_t`$ instead of $`H\partial_t`$, S39) and wrong late-time tables. Once everything is corrected there is no secular
growth.

## Main result: the late-time mode function

With the corrected self-mass, Paper C's claimed secular growth disappears. In the rescaled frame ($`\tilde\phi=a\phi`$ at
$`D=4`$) the mode function tends to

```math
\tilde u\;\longrightarrow\;\frac{1}{\sqrt{2k}}\Big\{1+\frac{\kappa^2H^2}{16\pi^2}\Big(16\pi^2c_3+\frac{2}{3}\Big)\ln a\Big\}+C(k)+\text{falling terms},
```

and in the physical frame ($`u_{CC}=\tilde u/a`$, with $`\kappa^2=16\pi G`$)

```math
u_{CC}\;\longrightarrow\;\frac{1}{\sqrt{2k}}\Big\{\frac{1}{a}+\frac{GH^2}{\pi}\Big(16\pi^2c_3+\frac{2}{3}\Big)\frac{\ln a}{a}+O\Big(\frac{GH^2}{a}\Big)\Big\}.
```

There is no $`a\ln a`$, $`a`$ or $`\ln^2 a`$ term at any $`k`$, and the mode keeps redshifting. The only secular term is a
relative $`\ln a`$. It resums into a power law and is a de Sitter mass shift. Its size is fixed by the free finite counterterm
$`c_3`$, and it vanishes if one demands that gravity induce no mass ($`c_3=-1/(24\pi^2)`$). Paper C (56)/(58) = E (6)/(7)
instead claims a non-redshifting growth, $`u_{CC}\to 1/a+GH^2[2.389\ln a-16.59]`$, that eventually breaks perturbation theory
(S43). Details: [late-time result in detail](#the-corrected-late-time-mode-function-in-detail).

The corrected nonlocal self-mass (rescaled frame, $`x\neq x'`$, all sectors) is short:

```math
-i\tilde M^2_{\rm nonlocal}=-\frac{2\kappa^2}{\pi^4}\Big[\frac{H^2}{\Delta x^6}+\frac{1}{aa'\Delta x^8}+\frac{15}{4}\,\frac{H^2\Delta\eta^2}{\Delta x^8}\Big].
```

It is a polynomial in $`(\eta,\eta')`$ times flat powers, with no $`\ln(aa')`$ and no $`\ln y`$. Its flat-space limit,
$`-2\kappa^2/(\pi^4\Delta x^8)`$, comes entirely from the cross sector.

## Summary for non-experts

| Topic | What the papers say | What the audit finds | Verdict |
|---|---|---|---|
| Late-time behaviour of the conformally coupled scalar's mode function (Paper C and Erratum) | Quantum gravity makes it grow like GH² ln a without redshifting, until perturbation theory breaks down | No such growth. The only late-time effect is a tiny ln(a)/a correction, equivalent to a small mass. Its size is set by a free counterterm, and it is zero if gravity is required to induce no mass | Headline conclusion does not survive |
| Paper A: conformal–conformal part | A finite nonlocal physical correction (Table IV) and a physical local term (9/40) | In four dimensions the nonlocal part is exactly zero and everything is absorbed by counterterms; the overall factor is also off by 4 | No physical one-loop content |
| Paper B: kinetic part | Tables of nonlocal terms | Most rows, totals and logarithms are wrong; the correct result is a short closed formula | The physical part changes |
| Paper B: kinetic–conformal cross part | Coupling κ̃² | The coupling is κκ̃ (12 times larger); the tables are wrong; the final combination is overweighted by 12 (or 1728) | The physical part changes |
| Divergences and counterterms | Some divergences are "not permitted"; local ln(aa′) and H³a∂0 terms survive | Once one vertex is written correctly, four standard counterterms remove all divergences; no local effect survives | Renormalization works; the claimed local effects are artifacts |
| Erratum | Fixes the cross weight and the d_i; the conclusion is unaffected | The cross weight, d1, d5 and a 4π factor are right. The new d2–d4 and the new (6), (7) are wrong. The conclusion fails for reasons the Erratum does not touch | Partly right |
| Minimally coupled scalar (Paper C (59)) | No significant one-loop correction | Confirmed | Unchanged |
| Building blocks (Feynman rules, propagators, 4-point term, key integrals) | — | Confirmed, apart from typos | Reliable |

## What is right and what is wrong

**What is right.** The foundations of the three papers hold up:
- the rescaled-frame Feynman rules, and the graviton propagator, coincidence limits and δ rules (all identical to KW07);
- the conformal 4-point result 2iκ²(H⁴a²/16π²)δ⁴;
- the kinetic 3-point expression B (22)/(62), exactly, sign included;
- the structure of the conformal–conformal and cross 3-point expressions;
- the derivative-extraction identities and most identity tables of Paper A, and the localization identities;
- Paper C's Schwinger–Keldysh key integrals (Tables IV–VII, at their printed order) and the counterterm choice C (40)–(42);
- Paper C's statement that the minimally coupled scalar gets no significant one-loop correction.

KW07's overall-sign error is not inherited.

**What is wrong.** The errors sit in three layers.
- **Normalizations.**
  - Paper A's CC–CC 3-point part is ¼ of its definition value (S1).
  - Paper B puts κ̃ instead of κ at the kinetic vertex, so every cross object is 1/12 of its value (S26).
  - B's final result weights Table X by (8(D−1)/(D−2))², which is 12 or 1728 times too much (S38).
  - Paper C's late-time step reverses the sign of its own result (T32-1).
- **Nonlocal coefficient functions.**
  - Paper A drops D = 4 logarithms, has a sign error in Table VII and uses a wrong (1/y)^D localization formula; its nonzero Table IV is therefore an artifact (S3–S5).
  - In Paper B, every row group of the kinetic decomposition (Tables XI–XX) is wrong, and so is every cross row group except (1A) and (7A) (Tables XXI–XXXI). Many Totals are the Totals of no row set, logarithms are dropped, and Tables I, II, VI and X contain further slips (S11–S37).
- **Local terms and late time.**
  - An asymmetric c2 vertex hides an uncollected H³a∂0 divergence (S2).
  - A "physical" 9/40 term does not exist (S6).
  - The local ln(aa′) terms are wrong (S9, S10, S20).
  - Paper C uses the wrong mode operator and late-time rules, and builds wrong late-time tables (S39–S42).

**Corrected physics.**
- At D = 4 and x ≠ x′ the CC–CC 3-point kernel vanishes identically. Paper A's one-loop result, for the rescaled-frame CC–CC part it defines, therefore reduces to the arbitrary finite counterterm family.
- Once the c2 vertex is written as H²∂², the four counterterms of A (93)/(102) remove all divergences. No local ln(aa′) or H³a∂0 remnant survives.
- The complete corrected nonlocal kernel (rescaled frame, x ≠ x′) is −(2κ²/π⁴)[H²/Δx⁶ + 1/(aa′Δx⁸) + (15/4)H²Δη²/Δx⁸]. It is a polynomial in (η, η′) times flat powers, with no ln(aa′) and no ln y, and it produces no secular growth.
- The late-time mode function is ũ → (1/√(2k)){1 + (κ²H²/(2⁴π²))(16π²c3 + 2/3) ln a}, i.e. u_CC → (1/√(2k)){1/a + (GH²/π)(16π²c3 + 2/3) ln(a)/a}. This is a de Sitter mass shift. Its size is fixed by the free finite counterterm c3, and it vanishes if one demands that gravity induce no mass.

**Paper C and the Erratum.**
- Three claims of Paper C do not survive (S43): the non-redshifting GH² ln a growth in C (56)/(58) = E (6)/(7); the statement that the counterterm ambiguity is negligible; the call for a nonperturbative resummation.
- The Erratum is right in what it fixes: the cross weight κκ̃, d1, d5 and the factor (4π)⁴.
- It is wrong in d2–d4, in (6)/(7), and in its stated reason for item 2.
- Its claim that the conclusion is unaffected holds only for its own changes.

## How to read the tables

- **Txx** is a sequential task and **Gxx** a global test. Each has a section of the same name in the
  [notes](../notes/notes.pdf) (source `notes/chapters/<id>.tex`) and a code folder `code/<id>/`. A script name in the Evidence
  column, such as `check_G02_direct.py`, refers to the code folder of the task or test cited just before it. The tasks are
  grouped into chapters:

  | Ch. | Tasks | Topic | Summary page |
  |---|---|---|---|
  | 1 | T01–T02 | Rescaled frame, Feynman rules, definition of the self-mass, propagators | [01](01-foundations.md) |
  | 2 | T03–T04 | Paper A: conformal 4-point term and 3-point setup | [02](02-paper-A-4pt-and-setup.md) |
  | 3 | T05–T08 | Paper A: derivative extraction, Tables V–XIX | [03](03-paper-A-derivative-extraction.md) |
  | 4 | T09–T10 | Localization identities and counterterms | [04](04-localization-and-counterterms.md) |
  | 5 | T11–T12 | Paper A: local divergences, Tables I–IV, renormalized CC–CC result | [05](05-paper-A-results.md) |
  | 6 | T13–T17 | Paper B: kinetic–kinetic part, Tables I, XI–XX | [06](06-paper-B-kinetic.md) |
  | 7 | T18–T22 | Paper B: cross part, Tables II, XXI–XXXI | [07](07-paper-B-cross.md) |
  | 8 | T23–T27 | Paper B: renormalization, Tables III–X, final result | [08](08-paper-B-renormalization.md) |
  | 9 | T28–T29 | Paper C: renormalized input and the mode equation | [09](09-paper-C-mode-equation.md) |
  | 10 | T30–T33 | Paper C: key integrals, result tables, late-time mode function | [10](10-paper-C-late-time.md) |
  | 11 | G01–G12 | Global tests | [11](11-global-tests.md) |

- **Ledger id** (for example T04-1) is the identifier of the item in the audit ledger, the running record of corrections that
  later tasks used as input. Ledger ids in brackets were merged into the row (see [counting rule](#methodological-notes-and-limitations)).
- Equations are cited as A (n), B (n), C (n) and E (n). A prime, as in (B.57′) or Table X′, marks a corrected version of a
  printed equation or table.
- "Printed" is what the paper prints; "Corrected" is the audit's result, in the convention stated in the row or below.
- Many tables here keep the plain-text notation of the notes (for example a²□², κκ̃, (1/y)^{D−2}) so that they remain readable
  in a table.

## Conventions

These conventions hold throughout, unless a row says otherwise.

- **Frame.** Rescaled field φ̃ = a^{D/2−1}φ on the metric g̃ = η + κh, with kernel M̃². The physical kernel is
  M² = (aa′)^{D/2−1}M̃² (aa′M̃² at D = 4). Modes: u = a^{1−D/2}ũ (u_CC = ũ/a at D = 4).
- **Sign (definition sign).** The self-mass is defined by

  ```math
  -i\tilde M^2(x;x')=\Big\langle \frac{i\,\delta S_3}{\delta\tilde\phi(x)}\,\frac{i\,\delta S_3}{\delta\tilde\phi(x')}\Big\rangle_0+\Big\langle\frac{i\,\delta^2 S_4}{\delta\tilde\phi(x)\,\delta\tilde\phi(x')}\Big\rangle_0 ,
  ```

  and the effective equation is ∂²φ̃ − ∫d^Dx′ M̃²φ̃′ = 0 (C (9)). Counterterm vertices are added: c1 = −d1 + Δc1,
  c2 = −d2 + (D−2)d1 + Δc2, c3,4 = −d3,4 + Δc3,4.
- **Couplings.** κ² = 16πG; κ̃ = (D−2)κ/(8(D−1)) → κ/12 at D = 4; κκ̃ → κ²/12; 4κ̃² → κ²/36.
- **Local structures** acting on δ^D (T10): S1 a²□², S2 H²a²□, S3 H⁴a², S4 H²∇², S5 Ha∂0□, S6 H³a∂0, S7 ∇²□, S8 a⁻²∇⁴,
  S9 Ha⁻¹∇²∂0. V[P2] = H²∂² = S2 + (D−2)S6. These S1–S9 are operator labels. Phrases such as "S3 form" or "an S6 pole"
  refer to the operators; S-numbers used alone, as in "see S26" or "Causes: S4, S5", refer to the findings S1–S43.
- **Units.** K = H^{D−4}/(4π)^{D/2} for the counterterm coefficients d_i; H⁴/(4π)⁴ for the nonlocal tables; x = y/4,
  λ = ln x/x, ω = 1/x, where y is the de Sitter length function; U = H^{2D−4}π^{−D}Γ(D/2−1)² for the Totals of the
  coefficient tables. Results are exact in D unless "at D = 4" is stated.
- **Representations.** The eleven operators of the coefficient tables are linearly dependent, so single rows are not unique.
  Paper A: booking V5 or V5b. Kinetic Table VI: representation R or canonical. Cross Table X: R2, R3 or canonical. Single rows
  and single Totals depend on the representation; kernels at x ≠ x′ do not (K18).

---

## Table S: substantive errors (43)

Each row is one error, counted once at its origin. Merged ledger ids are given in brackets. Errors copied into C's Tables I–III are not counted again under C.

### Paper A (and equations shared by A and B, first printed in A)

| # | Ledger id | Origin | Printed | Corrected (convention) | Consequence | Evidence |
|---|---|---|---|---|---|---|
| S1 | T04-1 | A (26) = B (20); repeated in A (60), (66), (91) and in the multipliers of A Tables I–IV | −iM̃²_3pt = −κ̃² iΔ_cf{…} | −4κ̃² = i·i·(2κ̃)² = −ξ²κ², ξ = (D−2)/(4(D−1)): −iM̃²_3pt = −ξ² iΔ_cf⟨R̃1(x)R̃1(x′)⟩₀ (a factor 2 from δφ̃²/δφ̃ at each vertex) | Every CC–CC 3-point number of A is ¼ of its value: d_i → 4d_i, "+Table IV" → −4 × Table IV, the 9/40 term → −9/10. Moot after S5/S6: the nonlocal part it multiplies is zero and the local part is absorbed. C Table I keeps +κ̃² (correct −4κ̃² → −κ²/36; moot) | T04 (check_normalization_toy.py, check_seq_T04.py); G02 (Euler–Lagrange vertex from (22): definition = +4 × (26) off shell at six pairs; check_G02_direct.py); G07 (Ward identities fix λ_CC = 4 exactly in D; check_G07_formal.py); G11 E1 (check_G11_direct.py). Invisible on shell (G01, G02) |
| S2 | T10-4 [+T10-5, same root] | A (95) = B (133) (c2 vertex); A p. 12 and the Table III discussion; A (123)/(129); B p. 19 after (134), (136) | i c2κ²H²a²□δ^D (kernel not x↔x′ symmetric). Ha∂0□ and H³a∂0 divergences called "non-permitted", their cancellation in Table III "amazing", the finite H³a∂0 term kept as physical; d5 = 2(D−2)d1 called "a nontrivial check" | i c2κ²H²∂²δ^D = i c2κ²[H²a²□ + (D−2)H³a∂0]δ^D. Allowed divergences: span{V[P1], V[P2], S3, S4}, i.e. d5 = 2(D−2)d1 and d6 = (D−2)[d2 − (D−2)d1], both symmetry identities | B and C never collect the divergent H³a∂0 term. With the printed vertex an S6 pole survives: Φ6 = 245/18 (B (165)–(167), first forms), −331/18 (second forms), 128/9 (C (34)–(36)), units K/(D−4). With corrected d_i, Res d6 = 50/3, which only the corrected vertex removes. B (174) and C (11) = (43) lack 2Δc2H³a∂0. This is the source of the 7/40 part of A's 9/40 (S6). d5 = 2(D−2)d1 holds in every printed version, so it tests nothing. The misconception goes back to KW07's remark after (I.145), which holds only for the shift-symmetric MMC scalar | T10 (check_03_vertices.py, check_05_allowed_structures.py, check_07_consequences.py); G05 (two independent routes, exact-D operator algebra and sympy euler_equations at D = 4, 5, 6 for 8 Lagrangians; check_G05_basis.py, check_G05_collect.py) |
| S3 | T07-1 | A Table VII, ε1 row, 2nd term (copied into Table XVI (3a), (3c)) | +4(D−1)(I³[F′A″] + I⁴[F′A‴]) | −4(D−1)(I³[F′A″] + I⁴[F′A‴]) | Table XVI Total: the (1/y)^{D−2} coefficient goes from 3/5 to −2/5 (D = 4), the 1/y part from 27/32 to −21/32 (H⁴/π⁴). Table II ε1 entry goes from 96/5 to −64/5, so A's d4 pole disappears (absorbable). Table IV R9, R10 change by 32λ + 80ω and −16λ (finite nonlocal, but Table IV is zero after S5) | T07 (check_symbolic.py: exact, generic powers, symbolic D; check_coords.py: D = 4, 5); T08 (seq_check.py); G01 (individually necessary: undoing it leaves 2e−3 to 5e2; check_G01.py); G02 (−2/5 and −21/32 follow uniquely from the D = 4 kernel identity, given the other nine printed Totals; check_G02_tableIV.py) |
| S4 | T09-2 | A (114) = B (147), nonlocal part of (1/y)^D | −4^{−D}{(1/12)B³L + B²[L/3 − Z/12] − L/3 + Z/6}, B = □/H², L = (4/y)ln(y/4), Z = 4/y | −4^{−D}{(1/12)B³L − B²[L/3 − Z/12] + B[L/3 − Z/6]} + O(D−4) = (1/24)B × the nonlocal part of (113) | At D = 4 the print leaves [y²(15 − 10 ln(y/4)) + 56y + 128]/(384y³) instead of y⁻⁴; no local shift repairs it. A Table IV used the form without the last B; the two sign slips are print-only. As a result R3, R4, R7, R8 are off by ±12h/5, ±9h/5, h = (1 − 2 ln x)/x. C Table VIII's Total a[−ln a/40 + 9/80] is entirely this artifact. No B Total has (1/y)^D, but the corrected cross Totals need the corrected (147) | T09 (check_04_pointwise_D4.py, check_07_independent.py, check_08_sphere.py); T12 (check_06_attribution.py); G02 (only (A.114′) reproduces y⁻⁴; its omission accounts for −1300.30, −1761.76, −4.660 of the printed failure at P1–P3) |
| S5 | T08-1 (decisive test: T12) | Totals of A Tables IX–XIX; Table IV; A (123), (129) | The Totals keep only (1/y)^D, (1/y)^{D−1}, (1/y)^{D−2} and the D = 4 1/y part. Table IV is presented as the finite nonlocal physical part of the CC–CC kernel | At D = 4, f_ε1 ⊃ +(9/32) ln y and f_ζ ⊃ −(1/32) ln y (H⁴/π⁴), so Table IV needs +72 ln x (R9) and −8 ln x (R13). Moreover ⟨R1(x)R1(x′)⟩ = 0 identically at D = 4 for x ≠ x′: the CC–CC 3-point kernel has no nonlocal part. The corrected Table IV (T12 V5) is a null combination; its contact content is local and of counterterm form, L_hid(V5) = (31/60)V[P2] + (161/60)S3 − (37/90)S4 (units iκ²/16π²; G09) | Paper A's claimed physical result does not exist. With S6, A's whole one-loop result is the arbitrary Δc family (A.129′). A's total local part, 4-point term included, is (1/6)V[P2] + (7/3)S3 − (2/9)S4 (G09). C Table I (= A Table IV) has zero correct content | T08 (check_D4_direct.py, check_D4_endtoend.py, check_RR_D4.py); T11 (check_bracket_D4.py, exact); T12 (check_02_tableIV_exact_yu.py, check_07_direct_D4_bracket.py, check_08_independent_jets.py, check_09_independent_bracket_cartesian.py); G01 side check S2 (third code path, ≤ 8e−31; 1 % control 4–8e−3); G02 (definition (13) with the Euler–Lagrange vertex, exact rationals, 3 spacelike + 1 timelike point: kernel 0, corrected Table IV 0, printed Table IV 28–53 % of its largest row); G09 (check_G09_content.py) |
| S6 | T11-4 | A Table III column 2 (H³a∂0): γ2 entry and Total. The finite +(9iκ²/40)(H³a/16π²)∂0δ⁴ is kept as physical in A (123)/(129) and copied into C (11), (34), (43) | γ2 = (D⁴+12D³−5D²−64D−232)/((D−2)(D+1)) | γ2 = (D⁴+12D³−17D²−40D−136)/((D−2)(D+1)); the print exceeds this by 12(D−4)(D+2)/((D−2)(D+1)). The H² sector is exactly d2V[P2]. By x↔x′ symmetry and the absence of H⁰ local terms, no counterterm-independent H³a∂0δ⁴ term exists in any representation | The 9/40 term does not exist and must be dropped from C's local source. G05: 9/40 = 7/40 + 1/20, where 7/40 = (D−2) × A's d2 is the S6 image of the c2 counterterm that A (95) omits (S2), and 1/20 comes from this entry. Counterterm-independent Φ6: 2/5 with the signs of A (123)/C (34), 1/20 with consistent signs, −1/5 in the T04-1 normalization, 0 corrected | T10-5 row test; T11 (check_symmetry.py, check_error_mechanism.py); G05 (check_G05_collect.py); G09 (s6 = 2s2 in every contact content: no hidden term produces or cancels it) |

### Paper B, kinetic–kinetic sector

| # | Ledger id | Origin | Printed | Corrected (convention) | Consequence | Evidence |
|---|---|---|---|---|---|---|
| S7 | T13-4b [+T13-3a] | B (52) line 3 (iΔ_A part printed without η̄); B (53), finite ln a part | (52): −4/(D−3) iΔ_A + …; (53): −iκ²(H²/4π^{D/2})[D(D−1)/4 − D]∂^μ[ln a ∂_μ]δ^D | (52): −4/(D−3) η̄^{ρσ}Λ + 4c/((D−2)(D−3))[(D−3)δ^ρ_0δ^σ_0 + η̄^{ρσ}], Λ = iΔ_A(x;x); (53): −2iκ²k{D(D−1)/4 ∂^μ[ln a ∂_μ] − D ln a ∇²}δ^D | Printed − derived = −iκ²(H²/4π²)D[½ln(aa′)∂0² − ½H²a²]δ⁴, not of counterterm form. It reaches later results only through (57), which (B.57′) supersedes. The pole part of the same slip is B3 | T13 (check_03_contractions.py, check_06_chain_57.py) |
| S8 | T13-7a | B (57), divergent part (πcot coefficients; powers a^{D/2}, a^{D/2−1}) | units iκ²k/H²: πcot{D(D−5)/4 H²a^{D/2}□ + (D−2)H³a^{D/2−1}∂0 − D(D−5)/4 H²∇²}δ^D | πcot{D(D−1)/4 H²∂² − DH²∇²}δ^D (3, 6, −4 at D = 4; printed −1, 2, 1). The D(D−5)/4 is S7's η-for-η̄ coefficient | As printed, no local counterterm can cancel it: it is not x↔x′ symmetric for any D. Even with B's S6 poles restored, (57) alone leaves Res Φ6 = 16 in units K (8 in units k/H²; G05). With (B.57′), c2 (corrected vertex) and c4 remove all kinetic 4-point poles; B's d2 and d4 must be rebuilt | T13 (check_04_kernel_components.py, check_07_symmetry.py); G05 (check_G05_kinetic.py: ⟨Q^{μν}⟩ by explicit components reproduces (B.57′)) |
| S9 | T13-7b [+T13-6] | B (54) second line; B (57) finite part | (54): ∂^μ[ln a ∂_μ]δ = −[Ha∂0 + ½ln(aa′)a²□ + (D−2)/2 ln(aa′)Ha∂0 − ln(aa′)∇²]δ (not symmetric). (57): −¼ln(aa′)H²a^{D/2}□ + [−½ − ½ln(aa′)]H³a^{D/2−1}∂0 − ½ln(aa′)H²∇² (units iκ²k/H²) | (54): ½ln(aa′)∂²δ + ½H²a²δ. (57): iκ²k{−D(D−1)/4 ln(aa′)∂² + D ln(aa′)∇²}δ^D, i.e. (−3, −6, +4) at D = 4; no finite H³a∂0 constant | In B (152)'s units iκ²/(4π)², (−6, −12, 0, +8) for (ln H²a²□, ln H³a∂0, ln H⁴a², ln H²∇²) replaces (−¼, −½, 0, −½). With S10 the kinetic ln(aa′) sector is O(D−4). The spurious −½H³a∂0, which sits inside B's d3 constant −9/2, must be dropped | T13 (check_05_identity_54.py, check_06_chain_57.py, check_09_reconstruction.py); G05 (constant-metric Ward identity); G08 (complete ln(aa′) sector by brute force and with test functions; check_G08_sector.py, check_G08_testfunction.py) |
| S10 | T15-3 [+T15-1, T15-2] | B (69), (70)–(71) → (72): ln part of kinetic 3-point terms 1–4 (iΔ_A → k ln(aa′)) | (72) = κ²(H²/8π²){−15[8/5 + L]H⁴(aa′)³F + (9/2)[4/3 + L]H²(aa′)²∇²I[F] − … − L(aa′)∇⁴F + L[3a²□ + 6Ha∂0 − 6H²a² − ∇²]iδ⁴}, L = ln(aa′) | D = 4: κ²k{2H²(aa′)²∇²F − (aa′)∇⁴I[F]} + iκ²k{L[3a²□ + 6Ha∂0 − 4∇²] + 3H²a²}δ⁴, k = H²/8π² (exact-D form: T15 (1)). No nonlocal ln(aa′), no (aa′)³H⁴ structure, no (aa′)(a²+a′²)H²∇² structure | Origins: (69) drops the regular part of ∂0∂0′G and a δ term; (70)–(71) drop the non-δ part of ∂0′²F and reverse a sign (plus a missing ∇²). The local L∇² coefficient is −4 (printed −1); the printed −6LH²a² is spurious. Together with S9 the sector is −(D−4)(D+1)/(4(D−3)) iκ²k{(D−1)[L∂² + H²a²] − 4L∇²}δ^D → 0. This is the KW07 pattern, explained by a constant-metric Ward identity (G05). The kinetic ln(aa′) lines of B (152), (165), (174) and of C must be 0. The nonlocal part feeds S11 | T15 (check_pointwise.py, check_diagnosis.py, check_local_testfunction.py, check_kinetic_log_total.py); G03 (check_G03b.py); G05 (check_G05_kinetic.py); G08 (printed (72)/direct = 56.5, 2.21, −35.4; check_G08_printed.py) |
| S11 | T15-4 | B Table I (unit κ²H⁴/(4π)⁴) | (aa′)³H⁴: −48/x − 30L/x; (aa′)²H²∇²: 12 ln x − 10/x + L[9 ln x + 20/x]; (aa′)(a²+a′²)H²∇²: −6/x + 12L/x; (aa′)∇⁴: −ln x + L[2 ln x − 2/x] | 0; 4/x; 0; −8 ln x; no ln(aa′) entries (y-calculus of B (84): yF′ = −F, I[F] = (H²/4π²) ln y) | Two causes. It inherits S10, and it evaluates (72) with d/dx and ∫dx while keeping the explicit y, contradicting B (84); even the corrected (72′) would give −2 ln x that way. Its nonzero ln(aa′) kernel (−3.1e5 κ²H⁸/(4π)⁴ at P1) is copied into B Table VI rows 4, 9, 12, 14 and into C Table II | T15 (check_pointwise.py, check_diagnosis.py); T24 (check_direct_D4.py); G03 (ledger Table I = direct k ln(aa′) part exactly; the printed Table I and the y-calculus version of the printed (72) both fail; check_G03b.py); G08 (Table I/direct = 53.4, −2.91, −28.7) |
| S12 | T16-10 | B Tables XI–XX: term-2 rows (C_A part of f(A)) and f(C) rows | rows as printed (f(C) = term-2 f(A) with A → C) | Derived rows (T16 Step 10; code/T16/derived.py), e.g. f_α = G and f_β2 = −(n0D/4)[AF] + (n0(D−1)/2)I[A′F] + g/2 + (n0D/4)G. Printed = U₂ − R − Q_m + one slip per row, where R are the commutation terms of (aa′)^{D/2−1} and Q_m the conformal-mass terms | Fails pointwise (D = 4, 5) and exactly in D. Feeds every Total of Tables XI–XX (on top of the new Total errors S15–S19), Tables III–V and B's d_i (absorbable parts), and Table VI and C Table II (finite nonlocal) | T16 (bruteforce.py, check_canonical.py, check_pointwise.py, diag_term2.py); G03 (term-2 and C groups fail under every reading, residuals 0.09–4e2; check_G03a.py) |
| S13 | T16-11 | B Tables XVI–XX, C_A⁻¹ part of f(A) (terms 1, 3, 4) | δ: G; ε1: −2(D−1)K − (D−1)W; ε2: −(D/2)W; ε3: −yW′; ζ: −3G + ½I³[A′F′] | ε1 += n0(D−1)G_A; ε3 += n0yG_A′; ζ += −(n0/2)I[G_A], with W_X = n0I[XF′] + I²[X′F′]. The missing terms come from −n0H(a∂0 + a′∂0′)G, which vanishes only for KW07's (aa′)^{D−2} | as S12 | T16 (check_canonical.py); G03 (exact in 12/12 cases, only with the Table XVIII glyph read as I) |
| S14 | T16-12 | B Tables XVII–XX, f(B) rows ε1, ε2, ε3, ζ (terms 6 + 7) | rows as printed | printed − derived = n0{ε1[I²[B′F′] + (D−1)G_B] + ε2[I²[B′F′]] + ε3[yG_B′ − I²[B′F′]] − ½ζ[I[G_B]]} (exact; not a null combination) | as S12 | T16 (check_canonical.py); G03 (exact in 12/12 cases only with ½ in XIII (T16-13) and y[BF′] in XVIII (T16-9)) |
| S15 | T17-1 | B Table XII (β2) Total, (1/y)^{D−2} coefficient (unit U) | −(D−2)(D(D−4)−4)/512 (+1/64 at D = 4) | (D−2)(D³−6D²−4D+12)/(512(D−1)) (−3/64). The print is −1 × the Total of its own printed rows | Table III β2 and B's d_i (absorbable); Table VI and C (finite nonlocal, in the per-operator localization). Not testable pointwise from printed data alone | T17 (check_totals.py, compare_seq.py, diagnose_groups.py) |
| S16 | T17-2 | Table XIII (γ1) Total | (1/y)^{D−1}: (D−4)/(8(D−1)); (1/y)^{D−2}: (D−2)(D⁵−9D⁴+16D³+84D²−136D+32)/(1024(D−1)) | D(D−2)³(3D−2)/(128(D−1)) [5/6]; (D−2)²(3D⁴−43D³+48D²+20D−24)/(1024(D−1)) [−145/96]. The print is the Total of no version of the rows | as S15; it also makes the ¼ vs ½ of T16-13 undecidable | T17 (diagnose_groups.py) |
| S17 | T17-3 | Tables XIV (γ2), XV (γ3), XVII (ε1) Totals, (1/y)^{D−2} | γ2: −(D/2−1)²(D²−17D+12)/64; γ3: −(D/2−1)²(2D³−8D²+9D+14)/64; ε1: −(D−2)(D³−16D+16)/(256(D−1)) | −(D−2)²(D³−6D²−4D+12)/(512(D−1)) [3/32]; 0; −(D−2)(D³−D²−14D+16)/(256(D−1)) [−1/48]. The redundancy-invariant combinations also differ | as S15 | T17 (compare_seq.py) |
| S18 | T17-4 | Table XIX (ε3) Total | −(D−2)²/64 · U(1/y)^{D−1} − 5H⁴/(384π⁴y); no (1/y)^{D−2} | (1/y)^{D−1}: 0; (1/y)^{D−2}: (D−2)²(2D−1)/(128(D−1)) [7/96]; finite part 5/192 H⁴/(π⁴y) | Pointwise and representation independent: the (1/y)^{D−1} term alone puts a y⁻⁵ term (12, 0, −3) into (Φpp, Φps, Φss) that the true kernel lacks. It also enters Table V (C55), Table VI and C | T17 (check_canon_D4.py) |
| S19 | T17-5 | finite D = 4 1/y parts of Totals XI–XX (unit H⁴/π⁴) | 0, 0, −3/128, 3/256, 3/256, 1/96, −1/192, −1/96, −5/384, −1/48; no ln(y/4)/y | [c + l ln(y/4)]/y with (c; l): α (−3/16; −3/32), β2 (−3/64; 0), γ1 (9/32; 3/8), γ2 (3/64; 0), γ3 (3/64; 0), δ (25/192; 1/16), ε1 (11/192; 0), ε2 (−61/192; −1/8), ε3 (5/192; 0), ζ (−1/96; 0) | No finite-part prescription reproduces the print; the ζ constant is proven wrong pointwise. Finite nonlocal: Table VI and C | T17 (check_finite_prescriptions.py, check_D4_seq.py, check_canon_D4.py); T24 |
| S20 | T23-4 | B (152) = (165) = (174) = C (11) = (43): finite ln(aa′) line | +iκ²(4π)⁻²a²(11/4 ln(aa′)H²□ + 11/2 ln(aa′)H³∂0/a − 6 ln(aa′)H⁴ − 3/2 ln(aa′)H²∇²/a²)δ⁴ | The coefficients are sums of the printed (57) and (72) brackets, which carry iκ²/(8π²) = 2iκ²/(4π)². The print is therefore half of its own inputs, which give (11/2, 11, −12, −3). With corrected inputs (S9, S10) the line is exactly 0 | Superseded (corrected line 0); matters only when printed lines are rebuilt. It feeds the −3/4 of C (44) (B19). It is not a counterterm-basis artifact but the sum of the errors of (57) and (72) (G05) | T23 (compare_seq.py); T15 (check_kinetic_log_total.py); G05; G08 (check_G08_printed.py); G11 |
| S21 | T24-1 | B Table VI row 2, (aa′)³□² (unit κ²H⁴/(4π)⁴) | −3λ/2 (γ3 only) | From the paper's own inputs: −13λ/6 + ω/3; α's −(1/3)(aa′)³□²[2λ − ω], displayed in (151), is omitted. Corrected (representation R): −28λ/3 − 35ω/3 | Finite nonlocal: (152), (165), (174); C Table II row 2 (C sets the (aa′)³ rows to 0 at late times) | T24 (check_pointwise_tableVI.py, check_diagnosis.py) |
| S22 | T24-2 | Table VI row 8, (aa′)²(a²+a′²)H⁴ | −4λ − 7ω/2 | From the paper's own inputs: −4λ + 7ω/2 (no Total gives −7/2; a sign slip is the minimal explanation). Corrected (R): 3λ + 9ω/2 | (152), (174); C Table II/IX row 8 → C (56), (58) | T24 (check_diagnosis.py) |
| S23 | T24-3 | Table VI ∇² rows 9, 10, 12, 13, 14 | R9: 4λ − 14ω + ln(aa′)[9 ln x + 20ω]; R10: 8λ/3 + ω/3; R12: 22λ/3 − 67ω/6 + 12 ln(aa′)ω; R13: −11λ/3 + 4ω/6; R14: −ln x + 16ω/3 + ln(aa′)[2 ln x − 2ω] | No choice of the 30 Total coefficients reproduces this block in the paper's scheme. Corrected (R): R9 16λ/3 + 25ω/3; R10 −10λ/3 + ω/3; R12 −26λ/3 − 55ω/3; R13 14λ/3 + 49ω/6 + 6 ln x; R14 −16 ln x − 2ω/3 | (152), (174). C drops the ∇² rows; that truncation is representation dependent (in R these rows carry Φps = 96/y³ − 2432/y⁴, Φss = 0) | T24 (check_localization.py, check_diagnosis.py, canon.py) |
| S24 | T24-4 | Table VI: missing row (aa′)(a²+a′²)∇²□²/H² | absent | −λ/6 (from δ; the paper's own inputs give the same) | Without this row the H⁰ kernel of Table VI is Lorentz violating, Ψ_lead = −1280/y⁴ − 2048w/y⁵ with w = aa′H²Δη² (G06). Locally it cancels the non-counterterm −(37/36)(S7 + 4S9) that row 11 leaves (G09). Enters (152), (174) | T24; G03 (individually necessary); G06 (flat-space Lorentz invariance alone requires a companion row at −½ of row 11; check_G06b_tables.py); G09 (check_G09_rows.py) |
| S25 | T24-6 | Table VI and the Totals format of XI–XX: dropped y⁰ logarithms | terms of f_X beyond 1/y not carried | f_δ ⊃ (3/128) ln y and f_ζ ⊃ −(1/32) ln y (H⁴/π⁴), i.e. +6 ln x in row 13 and −8 ln x in row 14 | Without them the kernel gets a spurious Φss ≠ 0, the leading structure at late times (→ C). Same type as S5 | T24 (check_direct_D4.py, check_dropped_logs_exactD.py, rows_D4.py); G03 (individually necessary: ratios 0.15–0.9 without it) |

### Paper B, kinetic–conformal (cross) sector and final result

| # | Ledger id | Origin | Printed | Corrected (convention) | Consequence | Evidence |
|---|---|---|---|---|---|---|
| S26 | T18-1 | B (26)–(27) (coupling of the kinetic vertex); carried into (28), (104), (109)–(130), (158)–(170), (174) and Tables II, VII–X, XXI–XXXI | κ̃ at the kinetic vertex, hence the prefactor κ̃² = ((D−2)/(8(D−1)))²κ² on every cross object | Coupling κ (the O(κ) term of B (14)). The cross part is ∝ κκ̃ = (D−2)κ²/(8(D−1)) → κ²/12. True/printed = 8(D−1)/(D−2) = 12 − 2(D−4) + …, to be applied before the 1/(D−4) poles are expanded (a pole p/(D−4) gains −2p) | Every printed cross object of B is 1/12 of its value at D = 4, so the finite nonlocal cross part is 12 times larger relative to the kinetic part. This is the root cause of the 2017 errors of C that Erratum items 1 (d1, d5) and 3 (Table III weight) fix. B v3 (24 Sep 2018) still prints κ̃² | T18 (check_vertices_EL.py, check_contractions.py, check_gateaux_lattice.py, check_weyl_mode.py); G04 (definition = κκ̃ × (104) for each T^I part; check_G04a.py); G06 (only κκ̃ gives the flat cross kernel; B (160)/(166) = (κ̃/κ) × flat d1 exactly in D; check_G06a_flat.py); G07 (λ_3K = λ_K3 = 8(D−1)/(D−2) exactly in D; κ̃ excluded for every D > 2); G11 (unique weight fit to the direct kernel; check_G11_assemblies.py) |
| S27 | T19-2 [+T19-1] | B (110)–(111) last line → (112): ln part of the cross terms | (110): κ̃²(3H²/2π²)[2H⁴(aa′)³ + 2(aa′)²H³a∂0 + (aa′)H²a²]F; (112): κ̃²(H²/8π²){24H⁴(aa′)³[5F + 2yF′] + 24H⁴(aa′)²(a²+a′²)yF′ − 12H²(aa′)²∇²I[F] − 4H²(aa′)(a²+a′²)∇²F} | (110′): a′ instead of a in the 2nd term, a′²∂0² instead of a² in the 3rd. The nonlocal part is exactly κκ̃kH²(8/(D−3))(aa′)^{D/2−1}(a²+a′²)∇²F, i.e. (κ²/12)(H²/8π²)8H²(aa′)(a²+a′²)∇²F at D = 4. No (aa′)³H⁴, ∂0, ∇²I[F] or ln(aa′) structure | Finite nonlocal (printed/derived −0.46 to −2.31 pointwise). Table X must receive only 16/x (unit κκ̃H⁴/(4π)⁴), in the (aa′)(a²+a′²)H²∇² row. The term needs no localization and must not be treated with (145) | T19 (check_pointwise.py, check_diagnosis.py, check_generic_identity.py); G04 (ledger Table II = log part exactly; printed 12K_log/T = −0.80, −2.89, −0.77; check_G04b.py); G08 ((112)/direct = −0.039, −0.058, −0.038) |
| S28 | T19-4 | B Table II (entries; derivative convention) | unit κ̃²H⁴/(4π)⁴: (aa′)³H⁴ −144/x; (aa′)²(a²+a′²)H⁴ −192/x; (aa′)²H²∇² −24 ln x; (aa′)(a²+a′²)H²∇² −8/x | unit κκ̃H⁴/(4π)⁴: 0, 0, 0, 16/x (= 4/(3x) in κ² units) | Inherits S27. Separately, the rows are the printed (112) evaluated with d/dx and ∫dx at fixed explicit y, the mixed calculus of S11 (found independently). Moot after correction, since the corrected entry has no derivative | T19 (check_diagnosis.py); G04; G08 (Table II/direct with κ̃² weight −0.050, −0.48, −0.16) |
| S29 | T20-3 | B rows (2A) of Tables XXIV, XXV, XXVII–XXXI (header −C1) | f_ε1(2A) ⊃ −4(D−5)I³[F′A″]; f_γ1(2A) = −16(D−1)yI[F′A″] − 48(D−1)I²[F′A″] + 16(D−1)I[yF′A″]; f_γ2(2A) = 0 | Derived rows (T20 (4)). Minimal fix: −4(D−5) → −4(D+3) in f_ε1(2A) and −48(D−1) → +16(D−1) in f_γ1(2A). Printed − correct = −512H⁶(aa′)^{D/2+2}‖Δx‖²I[F′A″] | Totals XXIV and XXVIII change, and with them the cross local tables and d_i (absorbable), Table X (finite nonlocal) and C | T20 (check_rows_pointwise.py, check_exact_P.py); G04 (the minimal fixes make (2A) exact; printed (2A) residual 0.13–140; check_G04a.py) |
| S30 | T20-4 | B rows (B) of Tables XXIV, XXVI–XXXI (header +C1) | rows as printed | Exact in the u² sector only. f_ε1(B) += −2(D−2)I²[F′B′] + 4(D−14)I³[F′B″]; f_γ1(B) += −4(D²−1)yI[F′B″] − 8(D−1)(D−14)I²[F′B″]; other rows kept | as S29 | T20 (check_exact_P.py, diag_B_root.py); G04 ((B) residual 0.98–35; the minimal fix is exact) |
| S31 | T21-1 | B rows (3A)/(3C) of Tables XXIII–XXXI | rows as printed (only f_β2 and f_δ agree) | Derived rows of T34[X] = ∂0[∂0G∇′²X] + ∂0′[∂0′G∇²X] (T21 (R34)). No change of the 35 printed coefficients repairs the set (rank 27 vs 28) | Totals XXIII–XXXI change (e.g. XXIV gains +(1/4)(D−2)²(D²+3D−24)U(1/y)^D), and with them the cross local tables, d_i, Table X and C. The δ content is unaffected | T21 (check_printed.py, check_freefit.py, diag_root.py, check_derived.py); G04 (labels 3 and 4 fail by 1 to 2.1e4) |
| S32 | T21-2 | B rows (4A)/(4C) of Tables XXI–XXXI | rows as printed | Derived rows of T56[X] = ∂0[∂0G∂0′²X] + ∂0′[∂0′G∂0²X] (T21 (R56)). A residual from offset −3 survives the obvious typo fixes; any repair changes at least 4 of the 102 atoms | as S31; enters through the subleading terms of A − C | T21 (check_printed.py, check_freefit.py); G04 |
| S33 | T22-1 | divergent coefficients of Totals XXV (γ2), XXVI (γ3), XXIX (ε2), XXX (ε3) | e.g. XXV: (D−2)²(D²+6D−2)/32 at (1/y)^{D−1} and (D−2)(D⁴−3D³+4D²−212D−304)/256 at (1/y)^{D−2} (all four Totals in T22-1) | These are the Totals of no tested row set (256 combinations; 512 for XXX). Corrected values: the R2 Totals of T22 (2) | Cross local tables and d_i (absorbable); Table X and C (finite nonlocal). An error relative to the Totals of every tested row set; it cannot be proven pointwise from printed data, because single Totals are representation dependent | T22 (check_totals.py, compare_seq.py, check_hand.py, check_independent.py) |
| S34 | T22-2 | finite D = 4 1/y parts of Totals XXII, XXIV, XXVIII, XXIX, XXX (unit H⁴/π⁴) | −3/2, 3/32, 0, 3/4, 9/8; no ln y/y | Reproduced by no tested row set. R2: 3/2, −3, 5/8, −1/6, −1/12, with no logarithm. XXII's −3/2 drops the integer-family term +3/4 | Finite nonlocal: Table X and C. Representation dependent, as S33 | T22 (compare_seq.py) |
| S35 | T22-3 | the printed Totals XXI–XXXI together; Table XXXI (ζ) 1/y term | ζ: −(1/16)H⁴/(π⁴y). Every divergent coefficient that reaches y⁻⁵ is printed as 0 | The canonical form built from the printed Totals has a y⁻⁵ term (−96, 96, −24)H⁴/π⁴ in (Φpp, Φps, Φss); the true kernel has none. The R2 value −1/16 needs compensating terms that are absent from every printed Total | Proven from printed data, independently of the representation: the printed cross Totals add a finite nonlocal y⁻⁵ term (Table X ζ row, C) | T22 (check_canon.py) |
| S36 | T26-1 | B Table X: assembly from the printed Totals XXI–XXXI and Table II (unit κ̃²H⁴/(4π)⁴; L = λ, W = ω) | R2 −27L; R3 −378L − 59W; R4 608L − 436W; R6 −28L + W; R7 178L − 26W; R8 −252L − 66W; R9 −24 ln x − 142L/3 + 508W/3; R11 −24L + 58W; R12 12L + 4W; R13 4W | From the paper's own inputs (V0): R2 42L; R3 −410L − 54W; R4 652L − 464W; R6 −13L + W; R7 194L − 11W; R8 −344L − 20W; R9 −24 ln x − 152L/3 + 508W/3; R11 −24L + 124W; R12 12L − 4W; R13 −4W. Corrected (canonical, unit κκ̃H⁴/(4π)⁴): (aa′)³□³/H² 2L; (aa′)³□² 4L + 2W; (aa′)³H²□ −40L + 8W; (aa′)³H⁴ 48L − 24W; all other rows 0 (R3 and R2 in T26 (3), (4)) | The printed (aa′)³ and (aa′)²∇² families violate the ln x/x-content identity (−240, 10/3), so no Totals can produce them; the printed table is not even a rational kernel (it has ln y terms). The correct cross kernel is −1536κκ̃H⁸(aa′)³(y+4)/((4π)⁴y⁴), purely of p² type. C Table III = B Table X with row 1 = 0, so it inherits every row error | T26 (check_05_diagnosis.py, check_06_direct_kernel.py, check_08_corrected_tableX.py, check_09_rows_explicit.py); G04 (every printed version fails pointwise with a nonzero ln(y/4) component; ablations show each correction is necessary); G06 (V0 carries exactly the flat H⁰ content, in row 5) |
| S37 | T26-2 | Totals format XXI–XXXI as used for Table X: dropped y⁰ logarithm of f_ζ | row 13 ((aa′)∇⁴) has no ln x | In R2, f_ζ ⊃ −(1/24)(H⁴/π⁴) ln y, i.e. −(32/3) ln x in row 13 (unit κκ̃H⁴/(4π)⁴). R3 and the canonical form have none. In the paper's own R1, y⁰ logs occur in ζ (3/16) and ε1 (−1/8 + (3/2) ln 2) | Finite nonlocal: Table X row 13, (165), (174), C Table III. Same type as S5 and S25 | T26 (check_07_dropped_log_exactD.py, rows_D4.py); G04 (dropping it leaves 2.8e−3, 7.6e−4, 0.41) |
| S38 | T27-1 | B (165) and (174): factor in front of Table X | +(8(D−1)/(D−2))² Table X | Table VI and Table X each carry their own header unit. With corrected inputs, Table X′ (unit κκ̃H⁴/(4π)⁴) enters with (D−2)/(8(D−1)) → 1/12 in κ² units | Too large by 12 (literal reading) or 1728 (common-unit reading); 24 and 3456 with B's printed row 1 (G06). B's final physical cross part is overweighted. Corrected (174′) = Table VI′ + (1/12)Table X′, which at x ≠ x′ is −(2κ²/π⁴)[H²/Δx⁶ + 1/(aa′Δx⁸) + (15/4)H²Δη²/Δx⁸]. C does not inherit this error | T27 (check_06_tableX_weight.py, check_10_nonlocal_total.py); G06 (check_G06b_tables.py); G11 (weight fit) |

### Paper C

| # | Ledger id | Origin | Printed | Corrected (convention) | Consequence | Evidence |
|---|---|---|---|---|---|---|
| S39 | T29-1 | C (27), physical-time equation for ũ1 | [∂t² + 3H∂t + k²/a²]ũ1 = −a⁻²∫dη′ũ0∫d³x′M²₁e^{ik·(x′−x)} (KW08's operator for the minimally coupled field in the physical frame) | [∂t² + H∂t + k²/a²]ũ1 = −a⁻²∫dη′ũ0∫d³x′M̃²₁e^{ik·(x′−x)} (exact, from ∂η = a∂t; the prefactor is confirmed). In the physical frame, u = ũ/a: [∂t² + 3H∂t + 2H² + k²/a²]u1 = −a⁻⁴∫…M²₁…, with M² = aa′M̃² | The printed operator does not annihilate the tree mode. Correct late-time rules (c = 1): a → a/(2H²); 1 → ln a/H²; 1/a → −ln a/(H²a); a ln a → a ln a/(2H²) − 3a/(4H²); ln a → ln²a/(2H²) − ln a/H²; ln a/a → −ln²a/(2H²a) − ln a/(H²a). A constant source has coefficient 1, not 1/3. C (44) follows the correct operator; (56) and (58) do not | T29 (check_mode_equation.py, check_particular_symbolic.py, check_ode_numeric.py, check_massive_exact.py); T32 (check_operator.py); G10 (exact particular solutions; numerical Green's-function solution ≤ 2e−7; check_G10c_totals_56.py); G12 (exact Hankel mode: −0.99955 and −0.999995 per unit ln a; check_G12a_chain_local.py) |
| S40 | T29-2 | C (31), subleading term | a ln a → const + a ln a/(4H²) − a/(4H²) | For the printed operator: a ln a/(4H²) − 5a/(16H²) (the print solves a ln a + a/4). For the derived operator: a ln a/(2H²) − 3a/(4H²) | Enters the a coefficient (the 50033 term) of (56); superseded by S39 | T29 (check_particular_symbolic.py); T32 (check_rules.py); G10; G12 (only (31) fails for its own operator: −5/16, not −1/4; check_G12d_printed_erratum.py) |
| S41 | T31-3 [+T31-2] | C Table IX row 7 and Total (unit ũ0(0,k)H⁴/(4π)²) | row 7: a[−(4/3) ln a + 26/3]; Total: a[−(2/3) ln a + 51/2] | From the paper's own inputs: row 7 a[−(2/3) ln a + 2/3]; Total 11a/2 (the printed Total is also 12 above its own row sum). Corrected: 0 in the paper's format. Exactly, C_T − 9/(a−1)² for all a (→ C_T − 9/a²), with C_T = −265/6 (representation R) or 5/2 (canonical) (G12) | New in this step: −(2/3)a ln a + 20a (row 7 by the □² rule with β → −β, and the +12). Inherited: 11a/2, the spurious 1/y tail of the printed kinetic kernel (S11–S25). Enters (56), (58) | T31 (check_rows.py, check_variants.py, check_tails.py); G10 (independent engine and transcription; check_G10b_resulttables.py) |
| S42 | T31-6 [+T31-4, T31-5] | C Table X rows 7, 8 and Total (raw, per κκ̃) | row 7: a[−712 ln a + 2952]; row 8: a[128 ln a − 702]; Total: a[−352 ln a + 1834] | From the paper's own inputs: row 7 a[−356 ln a + 1298] (the print applies row 6's □² rule); row 8 a[252 ln a − 690] (the printed constant uses α = −256, and the Total uses 256 ln a while the row prints 128); Total 192a raw (16a with ν = 1/12). Corrected: 0 in the paper's format. Exactly, C_T + 2(3a²−10a+4)/(3(a−1)⁴) for all a (→ C_T + 2/a²), with C_T = 0 (canonical, R3) or 797/72 (R2), ν included (G12) | New in this step: −352a ln a + 1642a raw. Inherited: 192a raw, the 1/y tail of the printed cross kernel (S27–S37). Enters (56), (58) through X/12 | T31 (check_rows.py, check_variants.py); G10 (the printed X Total's ln a coefficient differs from its row sum by 128) |
| S43 | G12-1 (conclusion level; cause entirely inherited) | C abstract; text after (56); Discussion after (58); Erratum preamble | "secular growth effect, proportional to a logarithm of the scale factor"; ũ1 grows like a ln a and dominates the local ln a, so the counterterm arbitrariness is negligible; u_CC gains a non-decaying GH²[3603/(2⁵·15π) ln a − …]; perturbation theory breaks down and a stochastic resummation is needed. Erratum: the corrections do not affect the conclusion | ũ → (1/√(2k)){1 + (κ²H²/(2⁴π²))(16π²c3 + 2/3) ln a} and u_CC → (1/√(2k)){1/a + (GH²/π)(16π²c3 + 2/3) ln(a)/a}. There is no a ln a, a or ln²a term at any k. The only secular term is an exactly resummable de Sitter mass shift, fixed by the free finite counterterm c3 | Paper C's headline result does not survive. The counterterm arbitrariness is the whole late-time effect, and no breakdown follows (see [the late-time section](#the-corrected-late-time-mode-function-in-detail)). The Erratum's statement holds only for its own changes. Causes: S4, S5, S11–S25, S27–S37, S39–S42 and the sign T32-1 | G12 (check_G12b_fullk_source.py, check_G12c_endtoend.py, check_G12d_printed_erratum.py); T30–T33; G10 |

---

## Table B: finite errors absorbed into counterterms (19)

All rows are local terms of counterterm form. After renormalization (c_i = −d_i + Δc_i, with the corrected vertices) nothing physical depends on them.

| # | Ledger id | Origin | Printed | Corrected | Absorbed by / consequence | Evidence |
|---|---|---|---|---|---|---|
| B1 | T10-3 | A (94), c1 vertex | i c1κ²a²□²δ^D (not symmetric) | i c1κ²[a²□² + (D−2)H²a²□ + 2(D−2)Ha∂0□]δ^D = B (132), the literal flat-measure variation of ½c1κ²a²(□φ̃)² | No effect on divergences (d1 = 0). A's Δc1 family (129) lacks 2Δc1H²a²□ + 4Δc1Ha∂0□ at D = 4. B (132) corrects it, and C uses B (132) | T10 (check_03_vertices.py); G05 |
| B2 | T13-3b | B (52) line 3, finite part | [2δ^ρ_0δ^σ_0 + η̄^{ρσ}]H²/16π² | [2δ^ρ_0δ^σ_0 + 2η̄^{ρσ}]H²/16π² (trace identity) | If used, a finite (i/2)κ²(H²/16π²)∇²δ⁴ (c4 form); the printed (53) does not show whether it was used | T13 (check_03_contractions.py) |
| B3 | T13-4a | B (53), pole part (η instead of η̄; the same slip as S7) | iκ²kπcot[D(D−1)/4 − D]∂²δ^D | iκ²kπcot{D(D−1)/4 ∂² − D∇²}δ^D; the difference is iκ²(k/H²)πcot(V[P4] − V[P2])δ^D | Absorbed by c2 (corrected vertex) and c4; with the printed B (133) an H³a∂0 pole would remain. Superseded by (B.57′) | T13 (check_06_chain_57.py) |
| B4 | T13-5 | B (53), finite ¼∂0² term | −iκ²(H²/16π²)∂0²δ⁴ | Absent: the B- and C-type parts give iκ²k(D−4)/(2(D−2)(D−3)){D∂0² + (D−2)∇²}δ^D = O(D−4). Two diagnoses remain open: a factor-2 slip in one δ⁰δ⁰ finite part of (52), or ¼ of KW07's (I.40) finite part | Counterterm form (16π²χ∂0² = V[P4] − V[P2]); superseded by (B.57′) | T13 (check_06_chain_57.py) |
| B5 | T13-7c | B (57), missing finite H⁴a² | absent | −D(D−1)/4 H⁴a² (units iκ²k/H²; −6 in units iκ²/(4π)² at D = 4), from the ½H²a² of (B.54′) | V[P3] form, absorbed by c3; affects only the d3 bookkeeping | T13; G05 |
| B6 | T14-1 | B (64), (66), (67): extra H⁴a² terms | (64): −(D−2)(3D−8)/4 H⁴a^{D/2} in the πcot bracket; (66): +8H²a²; (67): −[πcot C_A(D−2)(3D−8)/4 + 4]H⁴a^{D/2} | 0. The inner-δ local part has no H⁴a² term. The printed terms are δ content of outer derivatives that the normal parts (77), (82) contain again (double counting) | S3 form, absorbed by c3. It enters B's d3 (155) as ¼(D−2)(3D−8)C_Aπcot; the correct share is 0 | T14 (check_03_local_delta.py, check_04_local_engine.py); G05 (the S3 pole 24 of (67) is spurious) |
| B7 | T16-14 | B's combination of (64)–(67) with the localized Totals | adds the inner-δ local part to κ²Σ_X X[f_X] | In reading R the rows already contain the inner δ. The correct addition is iκ²k{2mXH²a² + ∇²/(D−2)}δ^D, with X = C_Aπcot(πD/2) + 2/(D−3)², m = D(D−2)/4 (2mX = 24/ε + 10) | All of counterterm form (S2, S3, S4, S6 with d6 = (D−2)d2); the bookkeeping depends on the representation of the rows | T16 (check_delta_content.py); T23; G05 (the corrected kinetic shares reproduce T23 (5), finite parts included) |
| B8 | T19-3 | B (112) and text ("only nonlocal"; (106)–(108): zero local cross part): omitted local term of the cross ln part | 0 | −iκ²kH²(D−2)/(D−3)a²δ^D = −4(iκ²/16π²)H⁴a²δ⁴ at D = 4, from the scalar-line kink of terms 5, 6 (∂0²G = ∇²G − iδ^D) | S3 form, absorbed by c3. The cross d3 share is −2 in units k/H²; together with T18's normal-part δ the total cross hidden-δ d3 is 3/2. Within the ln sector it cancels the conformal 4-point ln share at D = 4 (G08) | T19 (check_local_testfunction.py, seq_check.py); T18 (check_seq2_delta_sources.py); G08 |
| B9 | T11-3 [+T11-2] | A (119) term 6; A Table I α, γ1, γ2 entries and Total; A (126) d3 | (119) term 6: −(D−2)²D²H⁴a²; α: D²(D+2)(D+4)/(32(D−2)(D+1)); Total 54/5 at D = 4; d3 = 3/(40(D−4)) + 1021/3600 − 3γ/80 | (119) term 6: +D²(D−2)³H⁴a². α = −D²(D+2)(D+4)/(32(D+1)); γ1 = G1/(64(D−2)(D+1)); γ2 = −G2/(8(D−2)²(D+1)) (G1, G2 in T11 (2)). Total (D−4)Z7/(64(D−2)²(D+1)) → 0. d3 is finite, 47/80 in the printed normalization (47/20 with T04-1), with no pole | Absorbed by c3. A contributes no pole to C's d3; the printed d3 pole is spurious | T11 (check_operator_identities.py, compare_tables.py, check_numeric_distribution.py); G05 |
| B10 | T23-1 | B (151), local part (α on the Table XI Total) | {−D/(D²−3D+2)H²a²□² + D(D−4)/(2(D−1))H²a²□ − 2D/(D−1)Ha∂0□ + D/(D−1)H²∇² − D(D−2)/(D−1)H³a∂0 + H⁴a²}δ^D | {−D/((D−1)(D−2))a²□² + D(D−4)/(2(D−1))H²a²□ − 2D/(D−1)Ha∂0□ − D²/(D−1)H²∇² + D(D−2)²/(2(D−1))H³a∂0 − D³(D−2)/(16(D−1))H⁴a²}δ^D (= P_α × (149) at n = 1 − D/2) | The H²∇² slip is copied into Table V (α) and (156); absorbed by c4. The H³a∂0 term obeys the row relation and is removed by c1 and c2 with V[P2] = H²∂² | T23 (check_independent.py, check_identities.py) |
| B11 | T23-2 | B Tables III–V, counterterm columns | D = 4: III β2 7/3, γ1 38, γ2 −11, Total −148/3 (not the row sum); IV β2 13/3, γ1 3, Total 19/3; V ε1 8/3, ε2 −4/3, Total 34/3 (not the row sum) | From the printed Totals: III β2 1, γ1 −38, γ2 −9, Total −146/3; IV β2 −13/3, γ1 3, Total −7/3; V ε1 −4/3, ε2 −8/3 (exact forms in T23-2) | Affects only the brackets of d2–d4 in (154)–(156); absorbed by c2–c4 | T23 (compare_seq.py); G05 (the printed kinetic row sums differ from the S3, S4 Totals) |
| B12 | T23-5 | B (154) bracket; B (155) constant | (154): (D⁵+3D⁴−…)/(4(D−2)(D−1)³) = 83/9; (155): −9/2 | (154) is miscopied: the printed Table IV Total is (D⁵−3D⁴−…)/(4(D−2)(D−1)²) = 19/3, and the printed Totals give −7/3. (155): −9/2 = −1/2 − 4 conflates the H³a∂0 constants of (57) and (67); the H⁴a² constant of (67) is +4 | Affects the d2 pole and finite part and the d3 finite part | T23 (compare_seq.py, check_laurent.py) |
| B13 | T23-6 | B (154)–(156), second forms and γ coefficients | second forms with γ coefficients 205/18, 98/3, −65/3 | The first forms give d2 = −61/(9ε) − 989/54 + 61γ/18, d3 = −76/(3ε) − 919/18 + 38γ/3, d4 = 82/(3ε) + 67/18 − 41γ/3 (ε = D − 4). The second forms of d2 and d4 are off by ∓8(1 − γ); the second-form d3 has residue −248/3, which no input gives. Corrected γ coefficients: −9/2, 0, 5 | Absorbed by c2–c4 | T23 (check_laurent.py, 50 digits) |
| B14 | T25-4 | B Table VIII, H²a²□ column, and (161) | β1 −32/(D−2); β2 −(2D³−6D²−36D+96)/(D−2); γ2 2(D²+4D+2)/(D−2); Total (2D³−8D²−48D+168)/(D−2) | β1 −32(D−1)/(D−2) (as in (158)); β2 −2(D³−5D²+10D−32)/(D−2); γ2 2(D²+6D−2)/(D−2); Total −2(D³−6D²+18D−24)/(D−2) = −16 (the printed Total is minus the sum of the printed entries). (161) residue: −1/9 in the printed weight | Affects only the c2 structure; the corrected d2 residue is −4/3 (κκ̃ weight, R2 = R3) | T25 (check_tables_vs_printed.py); G05 ((158)'s β1 S2 is the symmetric partner of its S6) |
| B15 | T25-5 | B Table IX, H²∇² Total | −(D−2)(9D⁴−71D³+256D²−400D+184)/(2(D−3)(D−1)) | −2(9D⁴−71D³+256D²−400D+184)/((D−3)(D−2)(D−1)), the sum of the four confirmed entries (the print is this × (D−2)²/4) | Affects only the d4 finite part | T25 (check_tables_vs_printed.py) |
| B16 | T25-6 | B (163) | the rational parts lack the factor 1/((D−3)(D−1)); residue −55/18 | residue −55/54 in the printed weight; the γ coefficient 55/108 belongs to the form with the factor | Affects only the c4 pole; (169) may inherit it; the corrected d4 residue is −8/3 | T25 (check_laurent.py) |
| B17 | T27-2 | B (168), first-form bracket of the total d3 | (100D⁷ − 853D⁶ + …)/(2⁶(D−2)(D−1)²) | r3K + r3X; the print is r3K + (D−2)r3X. Correct step: d3 = K{−439/18[1/(D−4) − γ/2] − 10765/216} (printed −211/9, −5149/108) | c3 form; the corrected total d3 has no pole. C did not copy this bracket | T27 (check_01_sums_and_brackets.py, check_02_laurent_both_forms.py) |
| B18 | T27-3 | B (167)–(169), expanded forms | residues 329/36, −427/9, 149/18 (the πcot parts are dropped) | Correct expansions of the printed first forms: d2 = K{−247/36[1/(D−4) − γ/2] − 989/54}; d3 = K{−211/9[…] − 5149/108}; d4 = K{437/18[…] − 29/27} | Absorbed by c2–c4; C did not copy them | T27 (check_02_laurent_both_forms.py, check_03_numeric_mpmath.py) |
| B19 | T29-3 | C (44), late-time local correction; the sentence after (56); local term of (58) | ũ_local ~ (1/√(2k)){1 − κ²H²/(2⁴π²)(Δc4 − 3/4) ln a} | From C's own (43) with the derived operator: (16π²Δc3 − 3/4) ln a, without the −6 ln(aa′)H⁴ that C drops (with it: (16π²Δc3 + 45/4) ln a − 6 ln²a). C uses Δc4 for 16π²Δc3 (the Δc4 term falls like k²/a²), and the whole response carries the −1 of T32-1 (G11; counted there). The −3/4 is inherited from S9, S10, S20. Corrected local part (T28 bookkeeping): (16π²Δc3 + 2) ln a; Δc2 drops out | The printed and the corrected (44) belong to the same family {1 + Cκ²H² ln a} with C arbitrary, so nothing physical changes until a renormalization condition is imposed. Then the sign matters: c3 = 0 gives growth, C's sign gives decay | T29 (check_local_source.py, check_massive_exact.py); G11 (check_G11_ledger.py, chain (c7)); G12 (check_G12a_chain_local.py) |

Not counted separately:
- the pole part of S7, listed as B3 only because the ledger classifies it apart from the finite part;
- the finite d_i of all papers, which are absorbed by construction.

---

## Table E: Erratum items

Erratum E = Phys. Rev. D 98, 029903(E) (2018). All its items are already in Paper C v3.

| Item | Content | Status | Evidence and remarks |
|---|---|---|---|
| 1, d1 and d5 | E (1), (5) = C v3 (35), (39) | confirmed: fixed-by-erratum (T28-1) | Equal to 8(D−1)/(D−2) × B (166), (170) exactly in D, and equal to the corrected d1, d5 (A and the kinetic part give 0): residues −1/3, −4/3; finite parts 5/18, 4/9 (R3; 65/432, −7/108 in R2); γ coefficients 1/6, 2/3. C (35) equals the flat-space d1 through O(1) (G06). Root cause of the 2017 error: S26 |
| 1, d2 | E (2) | erratum-wrong (T28-2) | Printed [residue; finite; γ] = [−70/9; −57749/2160; −98/9]. Corrected [23/3; 4487/180; −23/6] (R3 + A V5; 229/9 with A's hidden term, G09). New in C's step: the cross rational part is weighted 4(D−1) instead of 8(D−1)/(D−2), and the kinetic γ sign is reversed; the print violates γ = −residue/2. No consequence, since c2 = −d2 + (D−2)d1 + Δc2 uses the actual d2 |
| 1, d3 | E (3) | erratum-wrong (T28-3) | Printed [−563/80; −64621/3600; 2163/80]. Corrected [0; 803/20; 0] (257/6 with A's hidden term). C silently corrects two B misprints, then halves its whole rational part. No consequence |
| 1, d4 | E (4) | erratum-wrong (T28-4) | Printed [4120/9; −42091/540; −2327/9]. Corrected [−38/3; −257/10; 19/3] (−235/9 with A's hidden term). The cross part has the sign of 256D² flipped and a wrong prefactor (cross pole 1292/3 instead of −110/3); the γ coefficient follows no rule. No consequence |
| 2 | (56), (58) → E (6), (7) | erratum-wrong (T32-1, T32-3) | The stated reason (item 1) cannot be right: the d_i cancel against c_i = −d_i + Δc_i, and (56) = E (6) is reproduced only with item 3's weight 1/12; the 2017 weight 1/144 gives [−1129/23040, 29869/46080] (T32-3). The outer sign is opposite to what its own inputs give (T32-1), and the same −1 multiplies (44) (G11). The coefficients also carry S39–S42 and the inherited input errors; the corrected bracket is [0, 0] (G12). E (7) has Δc4 for c3 and the constant −3/4 (B19), and lacks 1/π (C71) |
| 3 | Appendix-A sentence and Table III header κ̃̃² = κκ̃; Table III row 1 → 0 | confirmed (fixed-by-erratum: T28-5; row 1: T26-3) but incomplete | The weight (D−2)/(8(D−1)) → 1/12 is right (S26; G06; unique weight fit in G11). Row 1 = 0 is consistent with the printed inputs and restores the flat H⁰ part (G06). Not repaired: Table III's inherited content (S27–S37); with row 1 = 0, K/T = −0.644, 1.68, 0.053 at three points (G04). The Table I half keeps +κ̃² (correct −4κ̃², moot), and C Table X row 1 still lists 2 ln x/x (C69) |
| 4 | captions of Tables VIII, X: (4π)⁴ | confirmed: fixed-by-erratum (T31-11) | Required by the column unit; with (4π)² the entries would be 16π² too large |
| 5 | acknowledgment (ITU-BAP 39955) | confirmed (non-technical; not an error class) | present in v3 |
| Preamble | "the corrections do not affect the conclusion" | true only for the Erratum's own changes | With item 3 the a ln a term keeps its printed sign; after complete correction it vanishes (S43) |

Errors still present after the Erratum (C v3 = PRD 96, 105003 + Erratum):
- Inherited from A, via C Table I and C (11)/(34)/(43):
  - S1 (the header +κ̃²);
  - S3, S4, S5 (Table I has zero content);
  - S2 (no d6 in (34); the Δc family lacks 2Δc2H³a∂0);
  - S6 (the 9/40 term).
- Inherited from B:
  - C Table II = B Table VI (S10–S25, C56);
  - C Table III = B Table X (S27–S37; item 3 repairs only S26's weight);
  - the local ln(aa′) line (S9, S10, S20).
- C's own:
  - S39–S43;
  - T32-1, the common sign of (44), (56), (58);
  - B19;
  - the item-1 slips T28-2–T28-4 (no consequence);
  - typos C61–C73;
  - conventions K11–K14.
- Not inherited by C: B's Table X factor (S38) and B's slips in the total d_i (B17, B18).

---

## Table C: typographical errors (73)

Following the ledger convention, "typo" includes statement-level items without numerical consequence. The one exception is G12-1 (S43).

### Paper A (29)

| # | Ledger id | Location | Printed → corrected | Effect | Evidence |
|---|---|---|---|---|---|
| C1 | T01-1 | A (12) = B (12) | The bracket labelled R̃ is the expansion of √−g̃R̃. The true R̃^(2) has no S9, S10 terms; the difference is ½hR1 | none: A (15) = B (15) use it correctly | T01 (check_curvature_bracket.py, check_seq_T01.py) |
| C2 | T01-2a [+T29-6] | A (2), its restatement after A (3), B (1); A (130) = B (177); C (9), (20) | −(1/6)Rφ without √−g → −ξ√−ĝR̂φ = −¼D(D−2)H²a^Dφ (a⁴(□ − R/6)φ at D = 4). Cosmetic in C (9), (20), where √−g̃₀ = 1 and R̃₀ = 0 | none: A and B never solve these equations, and C solves the rescaled (20) | T01 (check_frame_map.py); T29 (check_mode_equation.py) |
| C3 | T09-1 | A (114), local part | □²/H² → □²/H⁴ (B (147) is right) | none (T11 used □²/H⁴) | T09 (check_03_powers.py); T11 (check_localization_inputs.py) |
| C4 | T10-1 | A (92) | The list of four-derivative invariants is incomplete without shift symmetry (φ²Riem², φ²□R, explicit Λ terms). On de Sitter all reduce to three structures, so "three invariant counterterms" holds | none | T10 (check_01_background_invariants.py) |
| C5 | T10-8 | A (102) = B (135) | ΔL4 = −½κ²H²∇φ·∇φ → −½c4κ²H²∇φ̃·∇φ̃ | none ((103) = (136) carry c4) | T10 (check_09_input_variants.py) |
| C6 | T10-9 | A (94)–(96), (103), B (132)–(134), (136); A (99); text before A (93) | iδΔS_k/δφδφ′ → iδ²ΔS_k/δφ̃(x)δφ̃(x′); x′^i = kx^j → x′^i = kx^i with k > 0; "φ̃ = φ = aϕ" → φ̃ = a^{D/2−1}ϕ exactly in D | none | T10 |
| C7 | T03-1 | A (18) | ∂^λ∂_μh_{μν} → ∂^λ∂_μh_{λν} | none ((19) is right) | T03 (check_terms_21_vs_15.py) |
| C8 | T03-2 | A (21) | Derivative placements: terms 1, 2, 3, 9, 10 have both derivatives on one leg; term 6 = ∂_μ∂′^λ i[^{μν}Δ_{λν}]. Read literally, the result would be 6 instead of 2 in iκ²(H⁴a²/16π²)δ⁴ | none on printed results ((19), (51), (58), (59) use the right placement) | T03 (seq_check.py); G07 (the printed placement is off by (D−2)(D−4)/8 κ²(G11 − G2); the Weyl mode is blind at D = 4) |
| C9 | T03-3 | A (51) | δ^D(x−x′) restored on the right side | none | T03 |
| C10 | T03-4 | A (58) | the propagator's factor i restored; the value P(D⁴−6D³+9D²+4D−16)/(D−2)² is confirmed | none | T03 (check_coincidence_explicit.py) |
| C11 | T03-5 | A (59) | prefactor iκ̃²/3 → iκ²/3 = 48iκ̃² | none: the final 2iκ²(H⁴a²/16π²)δ⁴ is right | T03 (check_components.py) |
| C12 | T03-6 [+T14-6, same root] | A Sec. V p. 18 ("adding these two results will suffice"); A p. 5 introducing (30); abstract; conclusion | KW07's results (minimally coupled scalar, physical-frame vertices) are not the kinetic part of the CC scalar, because the kinetic/conformal split is frame dependent: (aa′)^{1−D/2}KW07 + (59) = full − Δ, with Δ ⊃ 24iκ²(H⁴a²/16π²) ln a δ⁴ at D = 4 | none (statement level): B computes its kinetic parts with the rescaled vertices (14), (21) and iΔ_cf | T03 (derived.py); T14 |
| C13 | T04-2 | A (67) | C1c = 2(D−2)²/((D−3)(D−2)) → 2(D−1)²/((D−3)(D−2)) (4 → 9); C3c = (D−1)/((D−3)(D−2)) → −2(D−1)/((D−3)(D−2)) (3/2 → −3) | none: the appendix used the values of (60) | T04 (check_contraction_components.py); T05 (check_totals_leading.py); T08; G01; G02 (with the printed (67) the D = 4 kernel identity fails) |
| C14 | T05-1 | A (77), last line | 8(D²−1)[H²aa′]²{…} → 4(D²−1)[H²aa′]²{…} | none ((78) and Table V use 4(D²−1)) | T05 (check_75_78_symbolicD.py, check_reused_identities.py) |
| C15 | T05-2 | A Table V, 3rd row | δ : I⁴[FA⁽⁴⁾] → ζ (= ∇⁴) : I⁴[FA⁽⁴⁾] | none | T05 (check_totals_leading.py); G01 |
| C16 | T05-3 | A Table XV caption | δ = (a²+a′²)H²∇²□ → (a²+a′²)∇²□ | none | T05 |
| C17 | T05-4 | A Table XIV caption | γ3 = aa′(a+a)²H⁴ → aa′(a+a′)²H⁴ | none | T05 (derived.py) |
| C18 | T06-1 | A Table VI | The β1 and β2 rows are exchanged (β1: −(D−2)(D−1)I⁴[FA⁽⁴⁾]; β2: ½(D−2)²I⁴[FA⁽⁴⁾]) | none (Tables X, XI use the right assignment) | T06 (check_exact.py, seq_check.py); G01 |
| C19 | T06-2 | A Table VI γ1, γ2 (copied into Tables XII, XIII rows (1a), (1c)) | yI²[FA⁽³⁾] → yI²[F′A⁽³⁾]; I²[FA⁽³⁾] → I²[F′A⁽³⁾] | none: the Totals of XII, XIII used F′ (T08) | T06; T08 (seq_check.py); G01 |
| C20 | T06-3 | A Table VI γ2, ζ | stray "]" and ")" | none | T06 |
| C21 | T07-2 | A Table VIII title | F∇²(∂0∂0′²)B → F∇²∂0∂0′B | none | T07 (check_symbolic.py) |
| C22 | T07-3 | A appendix headings | Tables VI–VIII are identity tables and belong to Appendix A; "Indentities" → "Identities" | none | T07 |
| C23 | T08-2 | A Table XV header; Table XIII (1c) row | C1a f_δ(1c) → C1c f_δ(1c); ½(D−2)²yI³[FB⁽⁴⁾] → FC⁽⁴⁾ | none: the Totals used C1c and C. G01: with generic B ≠ C the XIII row is a genuine identity error (residual 1.9e−3 to 1.6e2), but no Total is affected | T08 (check_totals.py); G01 |
| C24 | T11-1 | A (119), term 5 | 16(D−2)DH²∇² → 16D(D−2)²H²∇² | none (Table II uses the right value) | T11 (check_operator_identities.py) |
| C25 | T11-5 | A (123)/(129); captions of Tables I–III | The captions' "+iκ̃²…", "+Table IV" and "+(9iκ²/40)…" are wrong: the entries are +bracket coefficients that enter −iM̃² with −4κ̃² × unit. The d_i and 4-point terms carry the definition sign; "+Table IV" and "+9/40" carry the opposite sign | none after correction (Table IV is zero and the 9/40 term absent) | T11 (check_table_IV_sign.py); T12 (check_05_eq129_assembly.py); G02; G11 |
| C26 | T11-6 | A p. 14, reason given for d1 = 0 | The Poincaré argument is invalid, since V[P1] → (∂²)² is Poincaré invariant. The real reason: the flat CC–CC part is the contact term 8κ̃²(D−1)/(D−2)G i∂²δ, which is zero in dimensional regularization | none (d1 = 0 holds exactly in D) | T11 (check_flat_limit.py); G06 |
| C27 | T12-1 | A p. 18, "the last check is getting zero for ∇⁴ in Table IV" | Not a check: the corrected Table IV is a null combination with ∇⁴ row −8 ln x; ζ[f] = γ1[P²f] + γ2[QPf] + ε2[Qf] holds pointwise; and the quoted argument constrains divergences only | none (statement level) | T12 (check_06_attribution.py); G02 (21 non-trivial null directions) |
| C28 | T18-3 | A (29) | only the conformal-at-x ordering → both orderings (3K + K3) | none in A (A never evaluates it; B (23) restores both orderings). G04: on shell at D = 4, 3K = K3, so the omission is a factor 2 in the physical kernel. G07: without K3 no prefactor satisfies the mixed Ward identity | T18 (check_gateaux_lattice.py); G04 (check_G04b.py); G07 |
| C29 | T29-7 | A (133) | exp[−ick∫_t^{t_i}dt′/a] (negative-frequency mode) → u0 = exp[−ik∫_{t_i}^t dt′/a]/(a√(2k)) (= B (2)) | none (A (133) is not used) | T29 (check_mode_equation.py) |

### Paper B (31)

| # | Ledger id | Location | Printed → corrected | Effect | Evidence |
|---|---|---|---|---|---|
| C30 | T01-2b | B (1) | ∂_μ(√−g g^{μν}∂_μφ) → ∂_νφ | none | T01 |
| C31 | T02-1 | B (29) | ĝ = η, R̂ = 0 → ĝ = a²η, R̂ = D(D−1)H² | none (B uses the de Sitter operators throughout) | T02 (check_rescaled.py) |
| C32 | T10-7 | B text after (134) | The claim that KW07 (130) lacks the extra terms is wrong: KW07 (I.130) is exact for ½α1κ²a^D(□ϕ)² | none | T10 (check_03_vertices.py) |
| C33 | T13-1 | B (17), third coefficient | −(i/4)κ² → −(i/2)κ² | none ((53) used −i/2). G07: required by Weyl invariance for every D (−i/4 gives (D²−4D+8)/8 instead of (D−2)(D−4)/8) | T13 (check_01_vertex_17.py); G07 (check_G07_fourpoint.py) |
| C34 | T13-2 | B (17) indices and arguments; (52) line 4 | Coincident propagators (x;x), with the indices ∂^μ…∂_μ, ∂_ρ…∂_σ and ∂^α[i[_{αρ}Δ^{ρσ}]…∂_σ]; (52) line 4: i[_{αρ}Δ^{ρσ}] | none ((52) uses coincidence limits). G07 confirms only for D ≠ 4 | T13; G07 |
| C35 | T14-2 | B (64), (67) | powers a^{D/2}, a^{D/2−1} → a², a | none (B (152)–(156) collect with a²) | T14 (compare_targets.py) |
| C36 | T14-3 | B (66), first term | −4H²a²□ → −4a²□ | none ((67) uses the right form) | T14 (check_04_local_engine.py) |
| C37 | T14-4 | B text below (22) | "Dividing by (aa′)^{D−2}" → W = (aa′)^{D−2} → 1 inside the outer derivatives, with iΔ_A → iΔ_cf; "minimally conformally coupled" → minimally coupled | none ((22) is right) | T14 (check_01_vertex_22.py) |
| C38 | T16-1 | B (80), third term | …∂′_iF → …∂_iF | none | T16 (check_identities.py) |
| C39 | T16-2 | B (82), left side | +κ²C_C → −κ²C_C | none | T16 |
| C40 | T16-3 | B (83), first term | ½(a+a′)²[…] → ½(a+a′)²H²[…] | none ((102) uses γ3 with H²) | T16 (check_identities.py) |
| C41 | T16-4 | B (87) | I[F′A′] → I[f′A′] | none | T16 |
| C42 | T16-5 | B (102), γ2 entry | y[B′F′]′ → y[B′F′] | none (Table XIV is right) | T16 |
| C43 | T16-6 | B (103), overall sign | −κ²{…} → +κ²Σ_X X[f_X] (the tables and Sec. V use +κ²) | none | T16; T23; T24; G03 (exact in 12/12 cases only with +κ²); G11 |
| C44 | T16-7 | headers of Tables XI–XX | C_A f(A) + f(B) + C_C f(C) → C_A f_X(A) + [C_A⁻¹ unit-coefficient A terms] + f_X(B) − C_C f_X(C) | none (the Totals use −C_C) | T16; T17; G03 (+C_C leaves a residual of 2.0–2.3) |
| C45 | T16-8 | Table XI | f_α(A) = 2I²[AF″] and f_α(C) = 2I²[CF″] → coefficient 1 | none (the Total uses 1) | T16; T17 |
| C46 | T16-9 | Tables XII, XIV, XIX, XVIII | "f_β2(A)" for the B term → f_β2(B); (aa′)^{D2} → (aa′)^{D/2}; the XIX f(C) row written with A → C; f_ε2(B) −½y[BF] → −½y[BF′] | none. G03: the literal y[BF] fails (0.2–33) | T16; T17; G03 |
| C47 | T16-13 | Table XIII, f_γ1(B) | −(D−1)¼(D−2)²I[B′F′] → −½(D−1)(D−2)²I[B′F′] (as in (102)) | Undecidable from the printed Total (S16); typo by default. G03: the literal ¼ fails (2e−3 to 0.65) | T16; T17; G03 |
| C48 | T18-2 | B (23), second line | In the labels 3c, 3d, K3a, K3b the letters a, b ↔ c, d are interchanged | none | T18 |
| C49 | T18-5 | B (114), (118) | stray ")" | none | T18 |
| C50 | T18-6 | B (106)–(108) | (108) = 0 is right, but the argument is incomplete. The unmixed δ rule has the opposite sign; term 2's inner δ and the outer–inner pairs of terms 7, 8 are not discussed; every graviton-line δ multiplies iΔ_cf at coincidence, which is 0 in dim reg. The scalar-line kinks of terms 3–6 belong to the normal and log parts: hidden −iM̃² ⊃ +3iκ²H⁴a²δ⁴/(16π²) at D = 4 (c3 form) | none on (108). G08: the log share of this δ cancels the conformal 4-point ln share at D = 4 | T18 (check_seq2_delta_sources.py); T19; T21 (check_delta.py); G08 |
| C51 | T20-1 | B (130), overall sign | −κ̃²{…} → +κκ̃Σ_O O[f_O]. The sign follows from (129) and every (1A), (7A) row; the magnitude is S26 | none (Sec. V uses +) | T20 (check_worked_example.py); T25; T26; G04; G06; G11 |
| C52 | T20-2 | Table XXVIII header | −C2 f_ε1(2A) → −C1 f_ε1(2A) | none (the Total uses −C1, T22) | T20; T22 (compare_seq.py) |
| C53 | T20-5 | Table XXVII caption | δ with an extra H² → δ = (aa′)^{D/2−1}(a²+a′²)∇²□ | none | T20 |
| C54 | T21-3 | Tables XXVIII, XXX, XXXI | XXVIII +C2 f_ε1(3A) → −C2 (the Total uses −C2); XXX +C4 f_ε3(4A) restored; XXXI +C4 f_δ(4A) → f_ζ(4A) (the Total confirms); XXXI rows (4A), (4C) I³[FX⁽²⁾] → I³[FX⁽³⁾]; XXVIII (4C) A″ → C″. The last three are undecidable from the Totals | none on their own (the row sets are wrong anyway, S31, S32). G04: the readings change residuals only marginally | T21; T22; G04 |
| C55 | T23-3 | B Table V, ∇²□ column; missing ε3 row | The δ and ε1 signs are reversed (the Total 0 is unaffected). Dropping the ε3 row is consistent only with S18; the corrected ε3 row is 2(D−2)(2D−1)/(D−1)H²∇² | none (with corrected Totals the non-counterterm columns vanish) | T23 (check_symmetry.py); G05 |
| C56 | T24-5 | B Table VI row 11 (copied into C Table II) | (aa′)²H²∇²□² (dimension 8) → (aa′)²∇²□²/H²; the coefficient λ/3 is right | none numerically. G06: in either reading the printed Table VI fails the flat limit without the S24 row | T24; G06 |
| C57 | T25-1 | B (158) | H⁴a → H⁴a²; the 1/y term of the second line carries the H² of β1 | none | T25 (check_tables_vs_printed.py) |
| C58 | T25-2 | B Table VII β2, γ3 | β2 exceeds −D(D+2)(D³−6D²+8D+4)/(2(D−2)) by D²(D−1); γ3: −253D³ → −256D³ | none (the Total and (162) contain the right values) | T25 (check_tables_vs_printed.py) |
| C59 | T25-3 | Table VII γ2, Total, (162) bracket vs the Table XXV Total | The Table VII entries equal the localization of XXV with +304, while XXV prints −304 (re-read at 500 dpi). Which of the two places is wrong cannot be decided | none after correction (XXV is wrong anyway, S33; the corrected d3 residue is 0). If the slip is in Table VII, the printed d3 pole changes (absorbable) | T25 (check_tables_vs_printed.py) |
| C60 | T25-7 | B (162), γ_E coefficient | −17γ/9 → −17γ/36 ((168) uses −17/36) | none | T25 (check_laurent.py) |

### Paper C (13)

| # | Ledger id | Location | Printed → corrected | Effect | Evidence |
|---|---|---|---|---|---|
| C61 | T28-6 | C p. 2, after (10) | "A divergent part −d_i" holds for c1, c3, c4; the divergent part of c2 is −d2 + (D−2)d1, as C (41) itself states | none | T28 (check_04_renormalization.py) |
| C62 | T29-4 | C below (20); also A before (131) and B after (177) | The ± rule is stated without its sign and without deleting local terms. Correct: −iM̃²₊₋ = −[nonlocal part of −iM̃²₊₊]_{y→y₊₋} (K17). Read literally, M²₊₊ + M²₊₋ = 2M²₊₊ ≠ 0 for η′ > η | none (C (49), (50), (55) use the complete rule) | T29 (check_sk_rules.py) |
| C63 | T29-5 | C (15)–(18) | y_{±±}(x;x) → y_{±±}(x;x′) | none | T29 (check_sk_rules.py) |
| C64 | T30-1 | C (51) | The printed −¼H²aa′(Δη² − Δx²) is the value of x₊₋ = y₊₋/4; y₊₋ → −H²aa′(Δη² − Δx²) ∓ i0 | none ((50), (52), (53) use the right ¼) | T30 (check_sk_diff.py) |
| C65 | T30-2 | C (52) | sin(kΔx)/(kΔx) → sin(kr)/(kr) | none | T30 (check_sk_diff.py) |
| C66 | T30-3 | C Tables IV, V, VII, O(·) remainders | Each remainder is understated by one power of ln a: IV ln²x (ln a − 2)/a²; V 1/x (ln a + 1)/a², ln x/x (ln²a/2 − 1 − π²/3)/a², ln x (ln a/2 + ¼)/a², ln²x (ln²a/2 − ln a + ¼ − π²/3)/a²; VII ln x/x (ln a − 1)/a. Every retained term is right | none (still subleading) | T30 (tables.py, numcheck.py); G10 (three routes; check_G10a_keyintegrals.py) |
| C67 | T30-4 | C Appendix C, (C1), (C2) | f(4/y₊₊) → f(y₊₊/4); ∫d⁴η′ → ∫dη′; f(ln x₊₊/x₊₊) → f(x₊₊) with f = ln x/x | none | T30 (check_appC.py) |
| C68 | T31-1 | C Table VIII row 7 | a ln a coefficient −101/24 → −1/2. The Total uses −½, and differs from the row sum by 89/24 = 101/24 − ½ | none (Table VIII′ = 0 anyway) | T31 (check_rows.py); G10 |
| C69 | T31-7 | C Table X row 1, first column (v3) | 2 ln x/x → 0 (the v3 Table III row 1 after Erratum item 3) | none (the row result is O(ln²a) either way) | T31 (check_variants.py) |
| C70 | T31-9 | C (E1) | 𝒟² is used where □³/H² = H⁴𝒟³: H⁴[−(2/3)ln²a + 4 ln a − 17/3 + 4π²/9] → H⁴[−(4/3)ln²a + (28/3)ln a − 14 + 8π²/9] | none (O(ln²a), set to 0 either way) | T31 (check_variants.py); G10 |
| C71 | T32-2 | C (58) = E (7), local term | −GH²(Δc4 − 3/4)ln(a)/a → −(GH²/π)(…)ln(a)/a: the 1/π is missing. The content of the term is B19 | none (superseded) | T32 (check_56_58.py); G12 |
| C72 | T32-4 | C (59), remainder | {H/k + O(G²H⁴)} → (H/k){1 + (GH²/π)C̃ + O(GH² ln a/a²)} | none (the leading term and the conclusion are confirmed) | T32 (check_mmc_59.py) |
| C73 | T32-5 | C Discussion p. 8, breakdown criterion | "GH² ln a ~ 1" is wrong: by C's own (58) the printed result breaks down at GH²a ln a ~ 1 (N* = 19.6 e-folds for GH² = 1e−10, 23.9 for 1e−12). After correction the ln a resums into a power law and nothing breaks down | none (statement level; see S43) | T32 (check_claims.py); G12 |

---

## Table K: conventions and clarifications

Counted conventions (14 ledger entries):

| # | Ledger id | Topic / location | Convention | Evidence |
|---|---|---|---|---|
| K1 | T01-2c | frame of the kernel: A (2), its restatement, B (1), A (130) = B (177) | A and B compute the rescaled-frame M̃² of φ̃ = a^{D/2−1}φ on g̃ = η + κh, with free propagator (aa′)^{D/2−1}F(y). The physical kernel is M² = (aa′)^{D/2−1}M̃² (aa′M̃² at D = 4), with measure d^Dx′ in both frames and the same map for each SK polarity; u = a^{1−D/2}ũ. C works consistently in the rescaled frame | T01 (check_frame_map.py); T29; G07 (the equation-of-motion form of the Ward identity requires the flat rescaled propagator) |
| K2 | T02-2 | iΔ_cf in A (49)–(50), B (47)–(48) | Inside the B- and C-type series iΔ_cf = F(y) (A (34)); in A (27), (63), B (32), (58) it is the rescaled (aa′)^{D/2−1}F. No numerical consequence | T02 (check_rescaled.py); G07 |
| K3 | T02-3 | B (18) = A (20) | With ν repeated, it is the ν-trace of ⟨h^{μν}(x)h_{ρσ}(x′)⟩₀ | T02 |
| K4 | T02-4 | A (64) = B (59): iΔ_A ≡ A(y) | iΔ_A = A(y) + k ln(aa′). Dropping the log is exact in A's 3-point part but must be undone in B (61); dropping 2k ln a in B (64) is consistent with B's local/log/normal split (G08) | T02; G08 |
| K5 | T10-2 | A (93) = B (131) = C (10) | The printed P1 = ½a²(□φ̃)² is not de Sitter invariant (P1 + D(D−2)P4 is). {P1..P4} still spans the allowed space. The dS-breaking coefficient is c4 − D(D−2)c1, not c4 | T10 (check_02_rescaled_invariants.py); G05 |
| K6 | T10-6 | A (128) with (123), (129) | A subtracts the counterterm vertices, while the definition (and B (171)–(172), C (40)–(41), KW07) adds them: Δc → −Δc | T10 (check_06_sign_and_bookkeeping.py); G11 |
| K7 | T04-3 | A (26) = B (20), middle bracket | −∂_μ∂_ν∂′² i[^{μν}Δ^β_β] − ∂′_μ∂′_ν∂² i[^α_αΔ^{μν}]. This coincides with the print for the pair-symmetric T^A, T^B, T^C. For a general two-point function only the contraction reading is consistent with diffeomorphism invariance | T04; G01; G02; G07 |
| K8 | T18-4 | B (28), slots in the 3K half | By B (18) the first pair belongs to x. The printed placement gives the same function for the actual propagator; only the contraction reading satisfies the Ward identities for a pair-asymmetric two-point function | T18; G07 |
| K9 | T14-5 | B (62), first term | −Σ_iΣ_j ∂_i∂′_i[iΔ_A ∂_j∂′_j iΔ_cf] = −∇·∇′[iΔ_A ∇·∇′ iΔ_cf] (the reading used in (68), (101)) | T14 |
| K10 | T27-4 | B (174), copied into C (43) | With the c1 vertex (132) the H²a²□ coefficient is Δc2 + (D−2)Δc1 → Δc2 + 2Δc1. The print drops 2Δc1, which amounts to a relabelling of the arbitrary Δc2 | T10; T27 |
| K11 | T30-5 | C (55) | (55) must be multiplied by νc, with c the table coefficient and ν = 1 (Table II) or 1/12 (Table III). N is the power of □/H², and scale factors stand to the left of □. In table units (55) = νc u0(0,k)H⁴/(4π)² a^{4−K}𝒟^N S_K[f]; the SK sign reversal is implicit. Table I's printed header implies ν = +1/144; the correct value is −1/36 (moot) | T30; G11 |
| K12 | T30-6 | C (47) under (54) | □/H² → −[a²∂a² + 4a∂a + k²/(a²H²)] is right, but under (54) the ∇² and k² terms drop. The consistent external operator is 𝒟 = −(a²∂a² + 4a∂a) | T30 (check_identities.py) |
| K13 | T31-8 | weights implicit in Tables VIII–X | VIII includes κ̃²/κ² = 1/144; X is raw (per κκ̃); (56) applies X/12 correctly. The correct weights are (−1/36, 1, 1/12) | T31 (check_captions.py); G10; G11 (c5) |
| K14 | T31-10 | captions of Tables VIII–X | (Ext. opr) must be read as the dimensionless c a^p a′^K(□/H²)^N. With the listed operators the caption has dimension 15/2 instead of 7/2 | T31 (check_captions.py) |

Clarifications (not counted as findings):

| # | Topic | Statement | Evidence |
|---|---|---|---|
| K15 | definition and signs | −iM̃² is as defined in the header, with both vertex orderings for mixed products. KW07's overall sign error is not inherited: B (17), (22) and A (26) carry the definition sign. Every printed total adds the 4-point and 3-point parts with relative sign +1, which the ln(aa′) Ward identity forces. A Tables I–IV list +bracket coefficients (factor −4κ̃² × unit). B Tables I, III–VI enter with +κ², B Tables II, VII–X with +κκ̃ | T01, T11-5, T16-6, T20-1; G07, G08, G11 |
| K16 | κ versus κ̃ | κ² = 16πG. The conformal cubic vertex is −κ̃φ̃²R1 with κ̃ = (D−2)κ/(8(D−1)); the kinetic cubic vertex has coupling κ (A (28) = B (21)). The exchange prefactors are CC–CC −4κ̃², cross κκ̃, KK κ² (Weyl-mode relation −4κ̃² : κκ̃ : κ²); C's κ̃̃² ≡ κκ̃. At D = 4: κ̃² = κ²/144, κκ̃ = κ²/12, 4κ̃² = κ²/36. The weights of C Tables I–III in κ² units are (−1/36, 1, 1/12) | T01, T18; G07, G11 |
| K17 | Schwinger–Keldysh rule (stated incompletely, C62) | −iM̃²₊₋(x;x′) = −[nonlocal part of −iM̃²₊₊]_{y→y₊₋}, with no δ terms. M̃²_ret = M̃²₊₊ + M̃²₊₋ = i[T(y₊₊) − T(y₊₋)] is real and retarded. All local terms (the Δc family, the 4-point constant, the hidden δ's) sit in M̃²₊₊ | T29 (check_sk_rules.py); T32; G11 |
| K18 | representations | The eleven operators are linearly dependent (γ3 = 2γ1 + γ2, ε3 = 2ε1 + ε2, ε1[g] = γ1[Pg] + γ2[Qg]). Only kernels at x ≠ x′, and a table together with its paired local part, are meaningful.<br>Kinetic: R pairs with T23's local part; the canonical form pairs with finite (d2, d3, d4, d6) = (3/4, −5/2, 3/2, 21/2) (G09).<br>Cross: R2 pairs with T25's R2 local part, including the finite non-counterterm d7 = 25/216 and d9 = 25/54, which the R2 table compensates (G09); R3 equals the canonical form as distributions and has a pure counterterm local part.<br>Bookkeeping (L): the D = 4 1/y slots stay nonlocal.<br>Truncating single rows, as C does, is not well defined | T22, T24, T25, T26; G09 |
| K19 | dimensional regularization | δ^D(0) = 0 and F∂^{≤2}δ^D = 0 at coincidence (analytic continuation from Re D < 0; an assumption, checked at sample points). The nonlocal tables are exact only as distributions. The local tables contain only the explicit δ^D terms, so nothing is double counted at the D = 4 localization step; the only D-dimensional double counting is B7 | T03, T04, T09; G09 |

---

## Table D: printed results confirmed

| Area | Confirmed (as printed, or up to the typos of Table C) | Evidence |
|---|---|---|
| Feynman rules | A (7)–(11), (13)–(16) and B (7)–(11), (13)–(16): expansions, diagram definitions in the definition sign, and the Weyl identity up to a total derivative. A (12) = B (12) up to C1. A (15) = B (15) (prefactor and all ten O(κ²) coefficients); A (22) = B (19) (κ̃); A (28) = B (21) (κ); B (14); C (6)–(9) | T01 (check_curvature_bracket.py, check_vertices.py, check_definitions.py, verify_independent.py); G07 (check_G07_vertices.py); G08 (check_G08_vertex.py) |
| graviton sector | A (31)–(50) = B (30)–(48) = KW07 (I.9)–(I.28) term by term (the operator A (37) is used as given); A (48) first coefficient Γ(D/2−1); the tensor algebra; T^A + T^B + T^C = flat de Donder tensor (A (134), B (179)); A (62) = B (55); A (63) = B (32) = B (58), B (175)–(176); δ rule B (60) | T02 (check_series.py, check_tensor.py, check_delta.py); G06 (check_G06a_flat.py) |
| coincidence limits | A (52)–(58), exact in D; B (49)–(51) (= KW07 (I.34)–(I.36)); B (52) lines 1, 2, 4 | T03 (check_coincidence_explicit.py); T13 (check_02_coincidence.py, check_03_contractions.py) |
| conformal 4-point part | A (59): 2iκ²(H⁴a²/16π²)δ⁴, finite, no ln a. Exact in D: −D(D²−9D+16)/16·Γ(D−1)/Γ(D/2)·iκ²H^Da²/(4π)^{D/2}δ^D. It has S3 form (in the physical frame a de Sitter-invariant mass term m² = −κ²H⁴/(8π²)) and is removable by Δc3. Its ln(aa′) share is D(D−2)/4 iκ²kH²a²δ^D (+4 at D = 4) | T03 (check_components.py, seq_check.py); G07 (check_G07_fourpoint.py); G08 |
| formal 3-point parts | A (26): structure and every sign (the factor is S1); A (60) bracket; A (61), (64)–(66); A (67) C1a, C2a, C3a, Cb, C2c; B (22) exactly (normalization 1, sign); B (62)–(63), nine terms; B (28): structure, weights (2, −1, −2, 1), both orderings, sign; B (104)–(105), (113)–(120) per prefactor | T04, T14, T18; G02, G03, G04, G07, G11 |
| Paper A appendix | A (68)–(79) (A (74) exactly, all index choices; (77) up to C14); Table V; Table VI after C18, C19; Table VII, six rows; Table VIII, all rows; Totals of Tables IX–XV and XVII–XIX (42 of 44 numbers; XVI inherits S3) | T05, T06, T07, T08 (seq_check.py); G01 |
| localization | A (105)–(113) = B (138)–(146); B (147) local part; A (115), (116) = B (148), (149); B (150); A (120)–(122) α example | T09 (check_01_box_on_y.py, check_06_move_a.py, check_08_sphere.py); T12 (check_04_alpha_example.py) |
| A local tables | Table II columns 1–2 and column 3 α, γ1, γ2, ε2, ε3; Table III column 1 and column 2 α, β1, β2, γ1; A (124) d1 = 0 exactly in D; A (125) d2 = 7/80 in the printed normalization; A (126), (127) are correct expansions of their printed closed forms | T11 |
| B kinetic part | B (17) sign pattern; B (61); B (64) □, ∂0, ∇² coefficients; (65); (66) −8Ha∂0, +4∇²; (67) □, ∂0, ∇² coefficients (KW07's B2 slip is not inherited); (68); local parts of (70), (71); (73)–(76); (76)–(102) up to C38–C42; f(B) rows β2, γ2, γ3, δ; C_A⁻¹ entries δ, ε2; term-2 rows α, δ, ε3; Totals XI α, XII β2 and XVII ε1 at (1/y)^{D−1}, XVI δ, XX ζ (divergent parts); (151) method and finite part; 11 of 21 entries of Tables III–V; (153) d1 = 0 and (157) d5 = 0; Table VI rows 1, 5 and the row-11 coefficient | T13–T17, T23, T24; G03 |
| B cross part | (108): local cross part 0 (argument completed, C50); (109); (110) second line; (121)–(129); rows (1A), (7A); (2A) f_δ, f_ε3; (3A)/(3C) f_β2, f_δ; Totals XXI, XXIII, XXVII and the divergent parts of XXII, XXXI; (158) as a step; Table VII β1, γ1; Table VIII a²□² entry and Total −8/(D−2); Table IX entries; (160), (164) given the printed weight (× 8(D−1)/(D−2) they equal the flat d1 exactly); the sign of (159); (171)–(173); Table X rows 5, 10 (= V0) | T18–T22, T25–T27; G04, G06 |
| Paper C equations | C (9), (12)–(26): (14) at tree level, the iδ assignments of (15)–(18), reality and causality of (19)–(20) with the complete rule, the tree mode (23). C (27) prefactor −1/a²; (28)–(30), (32), (33) for the printed operator; (35), (39); (40)–(42); the constant 2 (4-point) in (11)/(34)/(43); Tables I–III as faithful copies of A IV, B VI, B X; (45)–(50), (53); (55) with its implicit factors; Tables IV–VII (all 16 retained entries; VI, VII = KW08 Tables 2, 3); (C1)–(C3); (E2); (57); (58) = (56)/a | T28–T32 (check_sk_rules.py, numcheck.py, tables.py); G10 (check_G10a_keyintegrals.py) |
| conclusions confirmed | C (59): the leading H/k and "no significant one-loop correction" for the minimally coupled scalar. A p. 18: the H⁴a²δ⁴ term is removable by Δc3. B Discussion: "four possible BPHZ counterterms", and "the 4-point simply adds" in the rescaled-frame split | T29, T32 (check_mmc_59.py); T27 |
| Erratum | items 1 (d1, d5), 3, 4, 5 (Table E) | T28, T31, T32; G06, G11, G12 |

---

## The corrected late-time mode function in detail

This section compares the corrected late-time CC mode function with C (56)/(58) = E (6)/(7).

Conventions: D = 4; rescaled field φ̃ = aφ in the definition sign; derived operator ∂t² + H∂t + k²/a² (S39); SK rule K17; table weights (−1/36, 1, 1/12) (K16); κ² = 16πG; physical frame u_CC = ũ/a.

### Corrected self-mass that enters

- **Nonlocal part, x ≠ x′** (T24, T26, T27, T28 (8); G02–G04, G11):
  - CC–CC: 0.
  - Kinetic: −(κ²H²/(4π)⁴)[384/Δx⁶ + 1920Δη²/Δx⁸].
  - Cross: −(κ²/(2π⁴))[H²/Δx⁶ + 4/(aa′Δx⁸)].
  - Total: −(2κ²/π⁴)[H²/Δx⁶ + 1/(aa′Δx⁸) + (15/4)H²Δη²/Δx⁸].
  - Canonical form, in units κ²H⁸/(4π)⁴ × aa′: Φpp = 3328/y⁴ − 512/y³, Φps = −1920/y⁴, Φss = 0. No ln(aa′), no ln y.
  - In the physical frame, covariantly normalized ((aa′)⁻³M̃²): cross 128(y+4)/y⁴ (de Sitter invariant); kinetic 384/y³ + 1920(u−2)/y⁴ with u = a/a′ + a′/a.
- **Local part, vertices added** (T28 (6), G05, G09): iκ²[Δc1(a²□² + 2H²a²□ + 4Ha∂0□) + Δc2(H²a²□ + 2H³a∂0) + Δc3H⁴a² + Δc4H²∇²]δ⁴, plus the 4-point term 2iκ²(H⁴a²/16π²)δ⁴. There is no 9/40 term, no ln(aa′) term and no H³a∂0 remnant.
- **Divergences** (T27, T28, G05): the residues of d1..d6 are (−1/3, 23/3, 0, −38/3, −4/3, 50/3) in units K/(D−4). The pole part is therefore (K/(D−4))[−(1/3)V[I1] + (23/3)V[I2] − 14V[I3] − 10V[N3]]; d3 has no pole.

### Result in both frames

The same result holds within the simplification (54) and with the full $`k`$ dependence.

- **Rescaled frame:**

  ```math
  \tilde u\;\longrightarrow\;\frac{1}{\sqrt{2k}}\Big\{1+\frac{\kappa^2H^2}{16\pi^2}\Big(16\pi^2c_3+\frac{2}{3}\Big)\ln a\Big\}+C(k)+\text{falling terms}.
  ```

- **Physical frame** ($`u_{CC}=\tilde u/a`$, $`\kappa^2=16\pi G`$):

  ```math
  u_{CC}\;\longrightarrow\;\frac{1}{\sqrt{2k}}\Big\{\frac{1}{a}+\frac{GH^2}{\pi}\Big(16\pi^2c_3+\frac{2}{3}\Big)\frac{\ln a}{a}+O\Big(\frac{GH^2}{a}\Big)\Big\}.
  ```

- **Resummed:** $`\tilde u\propto a^{\nu-1/2}`$ and $`u_{CC}\propto a^{\nu-3/2}`$, with

  ```math
  \nu=\sqrt{\frac{1}{4}+\kappa^2H^2\Big[c_3+\frac{2}{3(4\pi)^2}\Big]}\,,\qquad \delta m^2=-\kappa^2H^4\Big[c_3+\frac{2}{3(4\pi)^2}\Big].
  ```

  This is a de Sitter-invariant mass shift $`\delta m^2`$, added to $`\xi R=2H^2`$ in the physical-frame equation.

### Comparison with the printed result

G12 reproduced each printed value from the printed inputs.

| Late-time quantity | C (56), (44), (58) = E (6), (7), as printed | From C's own inputs, with correct steps | Corrected |
|---|---|---|---|
| ũ1: coefficient of a ln a [κ²H²/π²] | +3603/(2⁹·15) ≈ +0.469 | −0.469 with C's Totals and rules (sign, T32-1); −3603/(2⁸·15) with the derived operator; −1/1280 with the step Totals of the printed inputs | 0 |
| ũ1: coefficient of a [κ²H²/π²] | −50033/(2¹⁰·15) ≈ −3.257 | +3.257 with C's Totals and rules; 13409/(2⁷·15) with the derived operator; 433/640 with the step Totals | 0 |
| ũ1: coefficient of ln a [κ²H²/16π²] | −(Δc4 − 3/4) (C (44)) | 16π²Δc3 + 45/4 from all printed local terms of (43); 16π²Δc3 − 3/4 without the −6 ln(aa′)H⁴ that C drops | 16π²c3 + 2/3 (total; every representation, every k) |
| ũ1: coefficient of ln²a [κ²H²/16π²] | 0 | −6 | 0 |
| u_CC, leading late-time term | 1/a + GH²[2.389 ln a − 16.59], non-redshifting | 1/a − GH²[2.389 ln a − 16.59] | 1/a + (GH²/π)(16π²c3 + 2/3) ln(a)/a |
| behaviour | secular growth until perturbation theory breaks down (claimed) | decay of the non-redshifting term | redshifting mode with a resummable mass shift |

### What is physical

- **Counterterm independent** (within the papers' gauge and dimensional regularization):
  - The non-falling source is constant and independent of k. There is no a ln a, a, ln²a, k-dependent or growing term. Hence ũ1 has no a ln a, a or ln²a term, and u_CC keeps redshifting.
  - In the flat representation the nonlocal source only falls (T33, G12). Under (54), for all a, it is −9/(a−1)² (kinetic) and 2(3a²−10a+4)/(3(a−1)⁴) (cross). At finite k it is c2(k)/a², with c2(0) = −7.
- **Counterterm dependent:** the only secular term, the relative ln a, is not a prediction.
  - c3 is the finite coefficient of ΔL3 = ½c3κ²H⁴φ̃²a². Since d3 has no pole, c3 is a free renormalized parameter, and a renormalization condition must fix it.
  - c3 = 0 (no c3 counterterm) gives +(2GH²/(3π)) ln a, i.e. δm² = −2GH⁴/(3π), an enhancement relative to the tree mode.
  - The no-induced-mass condition, c3 = −1/(24π²), gives no ln a at all.
- **The value 2/3 at c3 = 0** is the sum 4-point 2 + kinetic 0 + cross −5/3 + CC–CC 1/3.
  - It is booking independent (V5 = V5b, R2 = R3).
  - The kinetic 0 is protected by the shift symmetry of the rescaled kinetic vertex.
  - The cross and CC–CC pairings rest on T25, T11 and G09; they were not re-derived by an independent dimensional-regularization computation (G12 limit).
- **Bookkeeping:**
  - In T28's split the local part is (16π²Δc3 + 2) ln a and the nonlocal part −(2489/60) ln a.
  - Here c3 = −803/20 + Δc3 (A's hidden S3 term excluded; with it d3 = 257/6, G09), so S_tot = (4π)²Δc3 − 2369/60.
  - Only the total, (4π)²c3 + 2/3, is independent of the representation.
- **Not fixed by the late-time analysis:** the homogeneous constant C(k).
  - It is not defined for data at η_i: under (54) it diverges like −(2/3)(a0 − 1)⁻³.
  - At finite k it depends on a0; for example it changes by −20.0 − 46.2i between a0 = 1.25 and 1.67 at k = 1.
  - Fixing it needs initial-state corrections, which C itself mentions before (27).
  - The secular coefficient does not depend on a0.
- **Minimally coupled scalar:** C (59) is confirmed. The CC result differs from it only by the allowed mass counterterm, which shift symmetry forbids for the MMC scalar.

### Status of the simplification (54)

(54) replaces ũ0(η′,k) by ũ0(0,k) and drops the phase e^{ik·(x′−x)} in the source integral. Consistently, ∇² → 0 and □/H² → −(a²∂a² + 4a∂a) (K12).

- **With corrected inputs, (54) is exact for every non-falling term at every k.**
  - T33: flat representation and polynomial kernel, checked order by order through k⁸ and a⁻³ in all seven representations.
  - G12: the exact-in-k E-route checked to 1e−29 and 2e−25; the all-a identity between the flat and table sources (≤ 5e−33 at nine values of a); an end-to-end solution of C (26) at k = 0.3, 1, 3, with growth coefficient 1 ± 5e−8 per unit local constant and ≤ 1e−8 for the nonlocal part.
  - The dropped pieces change only falling terms and C(k).
- **With the printed inputs it is not harmless.** The printed kernels are not polynomial in (η, η′): they carry y⁻¹, y⁻², ln y/y and ln(aa′) tails, and these tails generate the printed a ln a and a terms (T33 (7)).
- **Row truncations.** Dropping the ∇² rows is exact under (54) for complete tables. Truncating single rows is representation dependent; C drops the ∇² rows and sets the (aa′)³ rows to 0.
- **First k/H correction.** For the CC mode it is O(k/H) (ik/(Ha′)), and it gives 0 through O(a⁰) (T30).

---

## Methodological notes and limitations

- **Procedure.**
  - Blind audit: nobody indicated where the errors were. Inconsistencies noticed while mapping the papers (one printed equation against another) were recorded as "reader flags"; they served only as orientation and none was counted without a derivation.
  - Sequential pass T01–T33, in paper order. Each task re-derived its printed equations from their inputs, never from the target, by hand (LaTeX notes) and with independent code (sympy/mpmath, with stored expected outputs). Corrected outputs were passed forward through the ledger (169 entries).
  - Twelve global tests G01–G12 followed, with engines written for the test; G05, G06, G08 and G11 share no code with the T tasks. All twelve passed, none overturned a ledger entry, and G12 added G12-1.
  - The scripts were run one at a time on a shared machine.
- **Counting rule.** One row per error.
  - Merged as sub-steps or the same root, following the ledger's own "counted once" notes: T10-5 → T10-4; T13-3a → T13-4b; T13-6 → T13-7b; T15-1, T15-2 → T15-3; T19-1 → T19-2; T11-2 → T11-3; T31-2 → T31-3; T31-4, T31-5 → T31-6.
  - Merged as duplicates of the same omission or root: T29-6 → T01-2a; T14-6 → T03-6.
  - G11's sign of C (44) is counted in T32-1.
  - Errors copied into C's tables and local source are counted at their origin in A or B.
  - Result: 169 + 1 − 12 = 158 canonical items. The global tests changed no classification.
- **Fully re-derived** (analytically and in code; symbolic in D wherever the paper keeps D):
  - Feynman rules and definitions, coincidence limits, 4-point parts;
  - the formal 3-point expressions and their contractions;
  - every identity table (generic powers, symbolic D) and every Total (exact-D series engines);
  - the localization identities, the local tables and the d_i (Laurent data at 50–120 digits);
  - the allowed counterterm space;
  - the corrected kernels (at least two independent implementations each);
  - the late-time key integrals (three routes) and the late-time tables;
  - the mode operator, the late-time rules and the corrected late-time solution (symbolic solutions, numerical ODE, exact Hankel mode).
- **Established only by the global tests, or only numerically:**
  - the vanishing of ⟨R1R1′⟩ at D = 4 (exact rational and symbolic evaluations at sample points by three independent code paths; no analytic explanation for this gauge; the O(D−4) behaviour away from D = 4 was checked at one point only);
  - the absolute normalizations (G02 and G11 pointwise; G07 symbolic in D);
  - the flat-space normalization of the cross part (G06);
  - A's hidden local terms (G09: canonical only for null combinations and for □^k acting on 1/x; the absolute V[P2] and S4 parts are checked only through V5 − V5b and the validated engine);
  - the R2 compensation of d7, d9 (G09);
  - G12's all-a identity (numerical at nine values of a, not simplified symbolically).
- **Pointwise versus distributional.** The kernel tests (G01–G04, G08, G11) are pointwise at x ≠ x′, typically at three spacelike points and one timelike point, in exact rationals at D = 4, 5. Contact terms and finite local parts rest on G05, G09 and the T tasks.
- **Representation dependence.** Rows and per-operator Totals are not unique.
  - S15–S17, S33 and S34 are errors relative to the Totals of the rows; they cannot be proven pointwise from printed data alone.
  - S18, S19 (the ζ constant) and S35 are proven independently of the representation.
  - All corrected tables reproduce the direct kernels pointwise.
- **Inherited assumptions,** re-derived neither here nor in the prior KW07/KW08 audit:
  - the graviton kinetic operator A (37) = KW07 (I.16) and the constant −πcot(πD/2) term of A (48);
  - the dimensional-regularization coincidence rule (K19; numerical evidence at sample points with Re D < 0);
  - C (14) beyond tree level (taken from KW08).
- **Open points:**
  - The gauge dependence of the late-time mass shift (in this non-de Sitter-invariant gauge) is not addressed.
  - C(k) needs initial-state corrections.
  - The cross (−5/3) and CC–CC (1/3) local d3 pairings were not re-derived independently; they fix only the c3 = 0 value 2/3.
  - No slip mechanism was found for A Table I γ2, the nonlocal coefficients of B (69), the rows (2A), (B), (3A), (4A), T28-4's γ coefficient −2327/9, the +12 of C Table IX's Total, the ±304 of C59, or T13-5 (two diagnoses remain).
  - Some glyph readings are undecided: Table XIX f(A), the XXX header, XXXI I³[FX⁽²⁾], XXVIII (4C).
  - The 2017 PRD print of C was not available. What Erratum items 1 and 2 changed is inferred from the 2017 header quoted in item 3.
  - G07 tested no second-order gauge identity, and its 4-point Weyl test is blind at D = 4 to C8 and C34.
- **Scope.** All physics statements are internal to the papers' gauge and regularization scheme. All statements about Paper C refer to v3, which equals PRD 96, 105003 plus the Erratum.

---

## Comparison with later independent computations (made after the audit)

**Provenance.** Two later papers bear on the flat-space limit tested in G06: M. B. Fröb, Class. Quantum Grav. 35, 035005 (2018),
arXiv:1706.01891, Eqs. (58)–(61); and D. Glavan, S. P. Miao, T. Prokopec, R. P. Woodard, Phys. Rev. D 101, 106016 (2020),
arXiv:2003.02549, Eq. (101). **Neither paper was used in the audit.** The tasks T01–T33, the global tests G01–G12, this list of
findings and the draft of the accompanying paper (in preparation) were produced from Papers A–C, the Erratum and the KW07/KW08
audit only. No agent was given either paper or any result from them, and no agent had web access during the audit. The order of
events on 20 October 2026 (local time, UTC+3) was: G06 completed at 07:31; findings list finalized at 10:17; paper draft completed at
15:23; at 16:20 the author supplied the two papers and asked for the comparison. We cannot exclude that the underlying language model
met these public papers during its training, but the numbers on our side come from the explicit computations of G06 and T25, and
nothing in the audit was changed as a result of the comparison.

The full comparison is on [page 13](13-post-audit-comparison-with-Frob-and-Glavan.md); a short version follows.

**Glavan, Miao, Prokopec and Woodard, Eq. (101).** Our corrected flat-space limit agrees exactly. In both calculations the
conformal–conformal and kinetic–kinetic flat parts vanish in dimensional regularization, and the whole limit is the cross term.
At $`x\neq x'`$ their nonlocal term is $`-2\kappa^2/(\pi^4\Delta x^8)`$, which is ours. Their pole term equals ours exactly in
$`D`$, as printed (with $`16\pi^{D/2}`$), once $`\tilde\kappa=(D-2)\kappa/(8(D-1))`$ is inserted. They also note that Paper C's
result grows, whereas with their own result the free finite constant $`\delta_{\rm fin}`$ can be chosen to absorb any such
enhancement. That holds for their result ([page 14](14-post-audit-comparison-mode-evolution-Glavan.md)), in line with our late-time
result; the growth printed in Paper C itself cannot be absorbed by any finite counterterm.

**Fröb, Eqs. (58)–(61).** Fröb found that the flat-space limit of Papers A and B, converted to his normalization, disagrees with his
own result, and wrote that the cause was not known. The audit accounts for two of the three discrepancies:

| Discrepancy in Fröb's (60)–(61) | Explanation from the audit |
|---|---|
| Counterterm smaller by a factor 12 | The cross coupling error S26: Paper B uses κ̃² where κκ̃ belongs, and κ̃/κ = 1/12 at D = 4 (G06) |
| Nonlocal term with 1/6 in place of 1/12 | A factor 2 in the cross table: the printed row-1 entry 2 ln x/x of Paper B's Table X doubles its H⁰ kernel (T26-3; Erratum item 3 removes it from Paper C) |
| Extra "+18" | Not verified (we did not repeat Fröb's conversion). A plausible origin is the spurious, Lorentz-violating H⁰ kernel of Paper B's printed Table VI (S24, C56) |

**Glavan, Miao, Prokopec and Woodard, Eq. (115).** A later comparison, with the same provenance, used their full renormalized
self-mass on de Sitter. Its nonlocal part equals our corrected kernel exactly at every x ≠ x′, diagram by diagram, and its
conformal–conformal part is local (S5). Its poles map onto our corrected residues (−1/3, 23/3, 0, −38/3, −4/3, 50/3). Its finite
H⁴a² terms give the late-time constant 2 + 0 − 5/3 + 1/3 = 2/3. Its three local ln(aa′) terms belong to its flat-space
representation and disappear in the de Sitter variable y. Inserted into the corrected mode equation, it gives the same one-loop mode
function as our corrected result for corresponding constants; the choice δ_fin = 0 of its finite constant is our no-induced-mass condition c3 = −1/(24π²).
The comparison changes no finding; it found two minor slips in the audit's records (a line of G10's stored output, and the
illustrative C(k) number of the late-time section above), listed on page 14. Details: [page 13](13-post-audit-comparison-with-Frob-and-Glavan.md),
[page 14](14-post-audit-comparison-mode-evolution-Glavan.md) and [`code/post_audit_glavan/`](../code/post_audit_glavan/).
