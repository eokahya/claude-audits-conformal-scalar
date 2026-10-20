# 8. Paper B: renormalization, Tables III–X and the corrected nonlocal kernel

<sub>[Overview (README)](../README.md)</sub>

*Tasks T23–T27 of the audit of Paper B: S. Boran, E. O. Kahya, S. Park, Phys. Rev. D 96, 025001 (2017), arXiv:1704.05880 (kinetic–kinetic and kinetic–conformal parts). Equation and table numbers such as (B.165) or Table X refer to Paper B (arXiv v3).*

## What this stage computes

Up to this point Paper B has produced coefficient functions $`f_X(y)`$ for eleven external operators, once for the kinetic–kinetic sector (Tables XI–XX) and once for the kinetic–conformal "cross" sector (Tables XXI–XXXI). Each function contains powers such as $`(1/y)^{D-1}`$ and $`(1/y)^{D-2}`$, which are too singular to integrate in four dimensions. This stage pulls d'Alembertians out of those powers. That splits every contribution into two pieces: a **local** piece proportional to $`\delta^D(x-x')`$, which holds all the $`1/(D-4)`$ poles and is absorbed by the four counterterms; and a **finite nonlocal** piece, a function of $`x=y/4`$ that is the physical part of the self-mass. The local pieces are collected in Tables III–V (kinetic) and VII–IX (cross) and give the counterterm coefficients $`d_1,\dots,d_5`$. The nonlocal pieces are Table VI (kinetic) and Table X (cross). Equations (B.165)–(B.174) add the two sectors and renormalize. We redid every step twice, once from the printed inputs (to find the errors made *here*) and once from our corrected inputs (to get the right answer). Then we added a test that does not use any table at all: at $`x\neq x'`$ the nonlocal kernel was computed directly from the 3-point expressions (B.62) and (B.104), and every table had to add up to it, point by point.

```mermaid
%%{init: {"flowchart": {"htmlLabels": false, "padding": 18}}}%%
flowchart LR
    A["Kinetic Totals<br/>XI–XX"] --> B["T23: local part<br/>Tables III–V"]
    A --> C["T24: nonlocal<br/>Table VI"]
    D["Cross Totals<br/>XXI–XXXI"] --> E["T25: local part<br/>Tables VII–IX"]
    D --> F["T26: nonlocal<br/>Table X"]
    B --> G["T27: total d_i,<br/>counterterms"]
    E --> G
    C --> H["T27: Table VI<br/>+ (1/12) Table X"]
    F --> H
    G --> I["Renormalized<br/>self-mass (B.174′)"]
    H --> I
```

Conventions (as in the [overview](../README.md)): rescaled field $`\tilde\phi=a\phi`$ at $`D=4`$, definition sign, $`\kappa^2=16\pi G`$, $`\kappa\tilde\kappa\to\kappa^2/12`$, $`y=aa'H^2\Delta x^2`$, $`x=y/4`$, $`\lambda=\ln x/x`$, $`\omega=1/x`$. The physical kernel is $`aa'\tilde M^2`$.

## Key steps

**1. The decisive test: the kernel computed directly.** At $`x\neq x'`$ every $`\delta`$ term vanishes and the 4-point parts are purely local. So the rows of a correct Table VI must add up to the kinetic 3-point kernel, computed from the nine terms of (B.62) with $`D=4`$ propagators and no table, Total or localization identity (two independent implementations: a chain-rule calculus in $`(a,a',y)`$, and plain differentiation in explicit coordinates $`(\eta,\eta',r)`$). The result is

```math
-i\tilde M^2_{\rm kin}\Big|_{x\neq x'}=-\frac{\kappa^2H^2}{(4\pi)^4}\Big[\frac{384}{\Delta x^6}+\frac{1920\,\Delta\eta^2}{\Delta x^8}\Big],
```

with no $`\ln(aa')`$, no $`\ln y`$, and no flat-space part. The same test for the cross sector, from the 24 terms of (B.104), gives

```math
-i\tilde M^2_{\rm cross}\Big|_{x\neq x'}=-1536\,\kappa\tilde\kappa\,\frac{H^8}{(4\pi)^4}\,(aa')^3\,\frac{y+4}{y^4}=-\frac{6\kappa\tilde\kappa}{\pi^4}\Big[\frac{H^2}{\Delta x^6}+\frac{4}{aa'\,\Delta x^8}\Big].
```

This kernel is de Sitter invariant in the physical frame. Its flat-space limit is the flat cross kernel $`-4\kappa\tilde\kappa\,\partial^2(\partial G\cdot\partial G)`$.

**2. A gap in the Totals format.** Paper B's Totals keep only the $`(1/y)^{D-1}`$, $`(1/y)^{D-2}`$ and $`1/y`$ terms. With corrected inputs, the assembled tables reproduce the direct kernels only after adding the $`D=4`$ terms that this format drops: $`f_\delta\supset\tfrac{3}{128}\tfrac{H^4}{\pi^4}\ln y`$ and $`f_\zeta\supset-\tfrac{1}{32}\tfrac{H^4}{\pi^4}\ln y`$ in the kinetic sector, and $`f_\zeta\supset-\tfrac1{24}\tfrac{H^4}{\pi^4}\ln y`$ in the cross sector (representation R2). All three were confirmed as the $`D\to4`$ limit of the exact-$`D`$ coefficient functions. This is the Paper B version of the dropped logarithms that make Paper A's Table IV an artifact (S5).

**3. The local part and the counterterms.** With the corrected inputs and the symmetric $`c_2`$ vertex $`H^2\partial^2`$ (S2), the total residues, in units $`H^{D-4}(4\pi)^{-D/2}/(D-4)`$, are

```math
\mathrm{Res}\,(d_1,\dots,d_6)=\Big(-\tfrac13,\ \tfrac{23}{3},\ 0,\ -\tfrac{38}{3},\ -\tfrac43,\ \tfrac{50}{3}\Big),\qquad d_5=2(D-2)\,d_1,\quad d_6=(D-2)\big[d_2-(D-2)d_1\big].
```

The two relations hold exactly in $`D`$. $`d_3`$ (a mass-type term, $`H^4a^2`$) has no pole: the kinetic share has none, as the shift symmetry of the kinetic vertex requires, and the cross share has none either. The kinetic share is $`d_1=d_5=0`$, $`d_3=265/6`$ (finite). The corrected $`d_1`$ and $`d_5`$ coincide exactly with Eqs. (1) and (5) of the Erratum. The counterterms $`c_1=-d_1+\Delta c_1`$, $`c_2=-d_2+(D-2)d_1+\Delta c_2`$, $`c_{3,4}=-d_{3,4}+\Delta c_{3,4}`$ remove every divergence, including the $`H^3a\partial_0`$ one, and leave no local $`\ln(aa')`$ term.

**4. Adding the two sectors.** Table VI is in units $`\kappa^2H^4/(4\pi)^4`$. The corrected Table X is in units $`\kappa\tilde\kappa H^4/(4\pi)^4`$, so it enters with $`\kappa\tilde\kappa/\kappa^2=(D-2)/(8(D-1))\to1/12`$:

```math
-i\tilde M^2_{\rm ren}=i\kappa^2\Big[\Delta c_1\big(a^2\square^2+2H^2a^2\square+4Ha\partial_0\square\big)+\Delta c_2\big(H^2a^2\square+2H^3a\partial_0\big)+\Delta c_3H^4a^2+\Delta c_4H^2\nabla^2\Big]\delta^4(x-x')+\text{Table VI}'+\tfrac1{12}\,\text{Table X}'.
```

The $`\Delta c_i`$ are arbitrary finite constants. Paper A's corrected conformal–conformal part adds only shifts of the $`\Delta c_i`$ (its nonlocal kernel vanishes at $`D=4`$), so this is the complete one-loop rescaled-frame result.

## Result

> **Corrected finite nonlocal kernel (kinetic + cross, rescaled frame, $`x\neq x'`$, $`D=4`$):**
>
> ```math
> -i\tilde M^2_{\rm K+X}\Big|_{x\neq x'}=-\frac{2\kappa^2}{\pi^4}\Big[\frac{H^2}{\Delta x^6}+\frac{1}{aa'\,\Delta x^8}+\frac{15}{4}\,\frac{H^2\,\Delta\eta^2}{\Delta x^8}\Big].
> ```
>
> It is a polynomial in $`(\eta,\eta')`$ times flat powers of $`\Delta x`$. It contains no $`\ln(aa')`$ and no $`\ln y`$, and it produces no secular growth at late times. Its flat-space limit is $`-2\kappa^2/(\pi^4\Delta x^8)`$, which comes entirely from the cross sector. The printed (B.174), by contrast, contains $`\ln a`$, $`\ln a'`$ and $`\ln y`$ terms, and with any of the weights 1/144, 1 or 144 on Table X it differs from this kernel in all three canonical functions.

The corrected tables are given row by row in the notes. Single rows depend on how the eleven linearly dependent operators are used (the representation); only the sum of a table, or a table together with its paired local part, has a meaning. Our corrected Table X is given in three equivalent forms (R2 with 17 rows, R3 with 6 rows, and a canonical form with four $`(aa')^3`$ rows), and all three reproduce the direct cross kernel exactly.

## The errors found here

IDs refer to the canonical findings list (S = substantive, B = absorbed into counterterms, C = typographical, K = convention). The ledger ID in brackets names the task where the error was found.

**Substantive errors (finite, nonlocal, or not of counterterm form)**

| ID | Where | Printed | Corrected | Effect | Code |
|---|---|---|---|---|---|
| S20 (T23-4) | finite $`\ln(aa')`$ line of (B.152) = (B.165) = (B.174), copied into C (11), (43) | coefficients $`(\tfrac{11}{4},\tfrac{11}{2},-6,-\tfrac32)`$ of $`(\ln(aa')H^2\square,\ \ln(aa')H^3\partial_0/a,\ \ln(aa')H^4,\ \ln(aa')H^2\nabla^2/a^2)`$, units $`i\kappa^2a^2/(4\pi)^2`$ | the printed inputs (B.57), (B.72) give twice this, $`(\tfrac{11}2,11,-12,-3)`$; with corrected inputs the line is exactly 0 | superseded (the corrected line vanishes); it feeds the $`-3/4`$ of C (44) | [T23](../code/T23/) |
| S21 (T24-1) | Table VI row 2, $`(aa')^3\square^2`$ | $`-\tfrac32\lambda`$ | from the paper's own inputs $`-\tfrac{13}{6}\lambda+\tfrac13\omega`$ (the $`\alpha`$ term shown in (B.151) is omitted); corrected $`-\tfrac{28}3\lambda-\tfrac{35}3\omega`$ | finite nonlocal; copied into C Table II | [T24](../code/T24/) |
| S22 (T24-2) | Table VI row 8, $`(aa')^2(a^2+a'^2)H^4`$ | $`-4\lambda-\tfrac72\omega`$ | own inputs $`-4\lambda+\tfrac72\omega`$ (sign slip); corrected $`3\lambda+\tfrac92\omega`$ | finite nonlocal; reaches C (56), (58) | [T24](../code/T24/) |
| S23 (T24-3) | Table VI $`\nabla^2`$ rows 9, 10, 12, 13, 14 | e.g. row 9: $`4\lambda-14\omega+\ln(aa')[9\ln x+20\omega]`$ | no choice of Totals reproduces this block; corrected rows 9, 10, 12, 13, 14: $`\tfrac{16}3\lambda+\tfrac{25}3\omega`$, $`-\tfrac{10}3\lambda+\tfrac13\omega`$, $`-\tfrac{26}3\lambda-\tfrac{55}3\omega`$, $`\tfrac{14}3\lambda+\tfrac{49}6\omega+6\ln x`$, $`-16\ln x-\tfrac23\omega`$ | finite nonlocal; C drops these rows, a representation-dependent truncation | [T24](../code/T24/) |
| S24 (T24-4) | Table VI: missing row $`(aa')(a^2+a'^2)\nabla^2\square^2/H^2`$ | absent | $`-\tfrac16\lambda`$ | without it the $`H^0`$ (flat-space) part of Table VI is a spurious, Lorentz-violating kernel | [T24](../code/T24/) |
| S25 (T24-6) | Totals format used for Table VI | $`y^0`$ logarithms not carried | $`f_\delta\supset\tfrac3{128}\ln y`$, $`f_\zeta\supset-\tfrac1{32}\ln y`$ ($`H^4/\pi^4`$): $`+6\ln x`$ in row 13, $`-8\ln x`$ in row 14 | without them the kernel gets a spurious $`\Phi_{ss}`$, the leading structure at late times | [T24](../code/T24/) |
| S36 (T26-1) | Table X as a whole (assembly from Totals XXI–XXXI and Table II) | rows 2–4, 6–9, 11–13 differ from what the printed inputs give; the printed kernel contains $`\ln y`$ | canonical form, units $`\kappa\tilde\kappa H^4/(4\pi)^4`$: $`(aa')^3\{\tfrac{\square^3}{H^2}[2\lambda]+\square^2[4\lambda+2\omega]+H^2\square[-40\lambda+8\omega]+H^4[48\lambda-24\omega]\}`$, all other rows 0 | finite nonlocal; C Table III = B Table X with row 1 set to 0, so it inherits every other row error | [T26](../code/T26/) |
| S37 (T26-2) | Totals format used for Table X | row 13, $`(aa')\nabla^4`$, has no $`\ln x`$ | in R2, $`f_\zeta\supset-\tfrac1{24}\tfrac{H^4}{\pi^4}\ln y`$, i.e. $`-\tfrac{32}3\ln x`$ in row 13 | finite nonlocal; Table X, (B.165), (B.174), C Table III | [T26](../code/T26/) |
| T26-3 (Erratum item 3) | Table X row 1, $`(aa')^3\square^3/H^2`$ | $`2\lambda`$ | 0 in the paper's row structure (the printed inputs give 0); the Erratum sets C's entry to 0 | this entry alone carries one full flat-space kernel, so the printed Table X has twice the correct $`H^0`$ part | [T26](../code/T26/) |
| S38 (T27-1) | (B.165), (B.174): factor in front of Table X | $`+\big(\tfrac{8(D-1)}{D-2}\big)^2`$ Table X | $`\tfrac{D-2}{8(D-1)}\to\tfrac1{12}`$ on the corrected Table X (units $`\kappa\tilde\kappa`$) | the physical cross part is too large by 12 (literal reading) or 1728 (common-unit reading); C does not inherit it | [T27](../code/T27/) |

**Absorbable errors, typos and conventions (no physical consequence after renormalization)**

| ID | Where | Printed | Corrected | Effect | Code |
|---|---|---|---|---|---|
| B10 (T23-1) | (B.151), local part | $`H^2\nabla^2`$: $`\tfrac{D}{D-1}`$; $`H^3a\partial_0`$: $`-\tfrac{D(D-2)}{D-1}`$; $`H^4a^2`$: $`1`$ | $`-\tfrac{D^2}{D-1}`$; $`\tfrac{D(D-2)^2}{2(D-1)}`$; $`-\tfrac{D^3(D-2)}{16(D-1)}`$ | absorbed by $`c_1`$–$`c_4`$; the $`H^2\nabla^2`$ slip is copied into Table V | [T23](../code/T23/) |
| B11 (T23-2) | Tables III–V, counterterm columns | e.g. III Total $`-\tfrac{148}3`$, not the row sum | from the printed Totals: III Total $`-\tfrac{146}3`$, etc. | only the brackets of $`d_2`$–$`d_4`$ | [T23](../code/T23/) |
| B12 (T23-5) | (B.154) bracket; (B.155) constant | $`\tfrac{83}9`$; $`-\tfrac92`$ | the printed Table IV Total is $`\tfrac{19}3`$; $`-\tfrac92`$ mixes the $`H^3a\partial_0`$ constants of (B.57) and (B.67) | finite and pole parts of $`d_2`$, $`d_3`$ | [T23](../code/T23/) |
| B13 (T23-6) | (B.154)–(B.156), second forms | $`\gamma_E`$ coefficients $`\tfrac{205}{18},\tfrac{98}3,-\tfrac{65}3`$ | $`-\tfrac92,\ 0,\ 5`$ (first forms expanded correctly) | absorbed by $`c_2`$–$`c_4`$ | [T23](../code/T23/) |
| B14 (T25-4) | Table VIII, $`H^2a^2\square`$ column; (B.161) | Total $`\tfrac{2D^3-8D^2-48D+168}{D-2}`$ (minus the sum of its entries) | $`-\tfrac{2(D^3-6D^2+18D-24)}{D-2}=-16`$ at $`D=4`$ | only the $`c_2`$ structure | [T25](../code/T25/) |
| B15 (T25-5) | Table IX, $`H^2\nabla^2`$ Total | the sum of the entries times $`(D-2)^2/4`$ | the sum of the four (confirmed) entries | only the finite part of $`d_4`$ | [T25](../code/T25/) |
| B16 (T25-6) | (B.163) | factor $`1/((D-3)(D-1))`$ missing; residue $`-\tfrac{55}{18}`$ | residue $`-\tfrac{55}{54}`$ in the printed weight | only the $`c_4`$ pole | [T25](../code/T25/) |
| B17 (T27-2) | (B.168), total $`d_3`$ bracket | kinetic + $`(D-2)\times`$cross | kinetic + cross | $`c_3`$ form; the corrected total $`d_3`$ has no pole | [T27](../code/T27/) |
| B18 (T27-3) | (B.167)–(B.169), expanded forms | residues $`\tfrac{329}{36},-\tfrac{427}9,\tfrac{149}{18}`$ ($`\pi\cot`$ poles dropped) | correct expansions of the printed first forms: $`-\tfrac{247}{36},-\tfrac{211}9,\tfrac{437}{18}`$ | absorbed by $`c_2`$–$`c_4`$ | [T27](../code/T27/) |
| C55 (T23-3) | Table V, $`\nabla^2\square`$ column | $`\delta`$, $`\epsilon_1`$ signs reversed; $`\epsilon_3`$ row missing | signs restored; $`\epsilon_3`$ row $`\tfrac{2(D-2)(2D-1)}{D-1}H^2\nabla^2`$ | none | [T23](../code/T23/) |
| C56 (T24-5) | Table VI row 11 | operator $`(aa')^2H^2\nabla^2\square^2`$ (dimension 8) | $`(aa')^2\nabla^2\square^2/H^2`$; coefficient $`\lambda/3`$ right | none numerically | [T24](../code/T24/) |
| C57–C60 (T25-1, -2, -3, -7) | (B.158); Table VII $`\beta_2`$, $`\gamma_3`$, $`\gamma_2`$; $`\gamma_E`$ coefficient of (B.162) | e.g. $`H^4a`$; $`-253D^3`$; $`+304`$ vs Table XXV's $`-304`$; $`-17\gamma/9`$ | $`H^4a^2`$; $`-256D^3`$; undecidable which place is wrong; $`-17\gamma/36`$ | none | [T25](../code/T25/) |
| K10 (T27-4) | (B.174), copied into C (43) | $`\Delta c_2\,H^2a^2\square`$ | $`(\Delta c_2+2\Delta c_1)\,H^2a^2\square`$ | a relabelling of the arbitrary $`\Delta c_2`$ | [T27](../code/T27/) |

Most of the remaining differences between the printed and the corrected tables are **inherited** from earlier stages and are not counted again here: the kinetic Totals (S12–S19), Table I (S11), (B.57) and (B.72) (S7–S10), the cross coupling $`\tilde\kappa^2\to\kappa\tilde\kappa`$ (S26), Table II (S27, S28), the cross Totals (S29–S35), the localization formula (S4) and the $`c_2`$ vertex (S2). The [overview](../README.md) links the pages for those stages.

## What was confirmed

- The **method**: localizing each Total and then using (B.148)–(B.150) is right; an independent test-function evaluation confirms every row.
- (B.153) $`d_1=0`$ and (B.157) $`d_5=0`$ for the kinetic sector; 11 of the 21 printed entries of Tables III–V; the finite part of (B.151).
- Table VI rows 1 and 5 and the coefficient of row 11. Rows 3, 4, 6, 7 differ from the corrected ones only through inherited input errors.
- Cross local part: (B.158) as a step; Table VII $`\beta_1`$, $`\gamma_1`$; the Table VIII $`a^2\square^2`$ entry and its Total $`-8/(D-2)`$; the Table IX entries; the sign of (B.159). (B.160) and (B.164) are right given the printed weight: times $`8(D-1)/(D-2)`$ they equal the flat-space $`d_1`$ exactly in $`D`$.
- Table X rows 5 and 10, which carry exactly the flat $`H^0`$ content.
- (B.171)–(B.173): the counterterm choice and the relation $`d_5=2(D-2)d_1`$ (true, but a symmetry identity, so it tests nothing).
- The Discussion, (B.175)–(B.179), and the statements "four possible BPHZ counterterms" and "the 4-point part simply adds" (in the rescaled-frame split).
- Erratum Eqs. (1) and (5): equal to our corrected $`d_1`$, $`d_5`$ in all three Laurent coefficients.

## Comparison with later independent computations (made after the audit)

At the author's request, and only **after** the audit was complete, we compared the flat-space limit of our corrected result with two later papers: M. B. Fröb, Class. Quantum Grav. 35, 035005 (2018), arXiv:1706.01891, Eqs. (58)–(61); and D. Glavan, S. P. Miao, T. Prokopec, R. P. Woodard, Phys. Rev. D 101, 106016 (2020), arXiv:2003.02549, Eq. (101). Neither paper was used in the audit: no agent had them, and no agent had web access. The global test G06 finished at 07:31, the findings list at 10:17 and the draft paper at 15:23; the author supplied the two papers at 16:20 (local time, 20 October 2026). Nothing in the audit was changed as a result.

- Our flat-space limit, $`-2\kappa^2/(\pi^4\Delta x^8)`$ at $`x\neq x'`$ with the pole of the cross $`d_1`$, agrees exactly with Glavan et al., Eq. (101).
- It also explains two of the discrepancies Fröb found between his result and Papers A–B (his Eqs. (60)–(61)): the factor 12 in the counterterm is the coupling error S26, and the factor 2 in the nonlocal term is Table X row 1 (T26-3). His extra "+18" we have not verified; a plausible origin is the spurious $`H^0`$ kernel of the printed Table VI (S24, C56).
- A later comparison with Glavan et al.'s full de Sitter result, their Eq. (115), has the same provenance. Its nonlocal part equals the corrected kernel of this page exactly at every $`x\neq x'`$, kinetic and cross parts separately, and its poles map onto the corrected residues above, not onto the printed ones.

The full comparison and its provenance are on [page 13](13-post-audit-comparison-with-Frob-and-Glavan.md) and [page 14](14-post-audit-comparison-mode-evolution-Glavan.md) (which also compares the late-time mode function), with code in [`code/post_audit_glavan/`](../code/post_audit_glavan/). Both parts are also in the paper in preparation.

## Code

Each folder has its own README with a file-by-file table and the stored outputs in `expected_output/`. Requirements: Python 3.10+, SymPy and mpmath ([`../code/requirements.txt`](../code/requirements.txt)). Run the scripts one at a time.

| Folder | What it checks | Runtime |
|---|---|---|
| [`../code/T23/`](../code/T23/) | Kinetic local part: Tables III–V, (B.151), the $`\ln(aa')`$ line of (B.152), the kinetic $`d_1`$–$`d_6`$ from printed and corrected inputs; independent test-function route; shift symmetry ($`d_3`$ has no pole); 50-digit Laurent checks | ~3 min in total (`check_independent.py` ~2 min) |
| [`../code/T24/`](../code/T24/) | Kinetic Table VI: direct kernel of (B.62) (`check_direct_D4.py`, the decisive test), the dropped $`y^0`$ logarithms in exact $`D`$, the corrected Table VI, the canonical representation, explicit-coordinate pointwise checks, diagnosis of the printed rows | ~2.5 min |
| [`../code/T25/`](../code/T25/) | Cross local part: Tables VII–IX, (B.158)–(B.164), corrected cross $`d_j`$ in R2 and R3, flat-space check of $`d_1`$, $`x\leftrightarrow x'`$ symmetry, the hidden $`\delta`$ of T18 | ~3 min in total |
| [`../code/T26/`](../code/T26/) | Cross Table X: direct kernel of (B.104) (`check_06_direct_kernel.py`), the dropped $`f_\zeta`$ logarithm, the corrected Table X in three representations, the split of the printed table into new, inherited and dropped-log parts, the flat-space limit | ~3.5 min |
| [`../code/T27/`](../code/T27/) | Total: the Table X weight (`check_06_tableX_weight.py`), the total $`d_i`$ and their Laurent data (90 digits), counterterms, the combined nonlocal kernel = direct kinetic + cross kernel (`check_10_nonlocal_total.py`), the Discussion equations | ~40 s |

```bash
cd code/T23 && python3 derived.py && python3 compare_seq.py && python3 check_laurent.py && python3 check_shift.py
cd ../T24 && python3 run_all.py            # add --compare to compare with expected_output/
cd ../T25 && python3 derived.py && python3 check_tables_vs_printed.py && python3 check_flat_limit.py
cd ../T26 && python3 run_all.py
cd ../T27 && python3 run_all.py
```

The full list of scripts for T23 and T25 (which have no `run_all.py`) is in their READMEs.

## Limitations

- The finite parts of the local coefficients depend on the representation; they are absorbed by the $`\Delta c_i`$ and must be paired with the matching nonlocal table. Only the residues and the kernel at $`x\neq x'`$ are representation independent.
- The direct kernels and the pointwise table checks are exact symbolic identities in the canonical $`(a,a',y)`$ calculus; the explicit-coordinate cross-checks are numerical, at sample points (30–45 digits).
- The cross pairing of local and nonlocal parts rests on T25; it was not re-derived by an independent dimensional-regularization computation.
- Gauge dependence was not studied: everything is in the papers' graviton gauge.

## Full derivation

The full step-by-step derivation is in the notes: [`../notes/notes.pdf`](../notes/notes.pdf), chapter "Paper B: renormalization, Tables III-X and the corrected nonlocal kernel" (tasks T23–T27). It contains every corrected table row by row, the closed forms of all $`d_j`$ in $`D`$ dimensions, the verdict tables, the inherited-versus-new classification and the calculation records.
