# 7. Paper B: the kinetic-conformal (cross) part and its coupling

<sub>[Overview (README)](../README.md) · [Code overview](../code/README.md) · [Derivation notes (PDF)](../notes/notes.pdf)</sub>

*Paper B*: S. Boran, E. O. Kahya, S. Park, Phys. Rev. D 96, 025001 (2017), arXiv:1704.05880 (v3 audited). This page covers tasks T18 to T22 of the sequential audit: Eqs. (B.23)–(B.28), (B.104)–(B.130), Table II and the cross coefficient tables XXI–XXXI.

## What this stage computes

The scalar couples to gravity through two cubic vertices. One is the conformal vertex $`-\tilde\kappa\,\tilde\phi^2 R_1`$, the other the ordinary kinetic vertex, which has coupling $`\kappa`$. The one-loop 3-point self-mass therefore has three pieces: conformal-conformal (Paper A), kinetic-kinetic, and the mixed **cross** piece, with one vertex of each kind. This stage builds the cross piece from the vertices, contracts it with the graviton propagator, and splits it the way Paper B does: a local part, a logarithm part from the $`k\ln(aa')`$ piece of the scalar propagator $`i\Delta_A`$, and the "normal" part. The normal part is written as eleven external operators acting on coefficient functions $`f_{\mathcal O}(y)`$, and each $`f_{\mathcal O}`$ is listed row by row in Tables XXI–XXXI with a "Total". Later stages ([code/T25](../code/T25/)–[code/T27](../code/T27/)) localize these Totals into Tables VII–X and combine them with the kinetic part.

In short: the structure Paper B uses is right, and so are the twelve-term form (B.104) and the contractions (B.113)–(B.120). The coupling is wrong. Equations (B.26)–(B.27) put $`\tilde\kappa`$ at the kinetic vertex, so every cross object carries $`\tilde\kappa^2`$ instead of $`\kappa\tilde\kappa`$ and is $`1/12`$ of its value at $`D=4`$ (S26). Most of what comes after is wrong too: the logarithm part (B.110)–(B.112) and Table II, most row groups of Tables XXI–XXXI, and several of their Totals.

Conventions: rescaled frame $`\tilde\phi = a^{D/2-1}\phi`$, kernel $`\tilde M^2`$, definition sign; $`\kappa^2=16\pi G`$, $`\tilde\kappa = \frac{(D-2)\kappa}{8(D-1)}\to\frac{\kappa}{12}`$; $`k = \frac{H^{D-2}}{(4\pi)^{D/2}}\frac{\Gamma(D-1)}{\Gamma(D/2)}\to\frac{H^2}{8\pi^2}`$; $`F`$ is the flat conformal propagator as a function of $`y`$, and $`x=y/4`$.

## Key steps

**1. Vertices and both orderings (T18).** The kinetic vertex is the $`O(\kappa)`$ term of $`-\frac12\partial\phi\,\partial\phi\,\tilde g^{\mu\nu}\sqrt{-\tilde g}`$. It contains no conformal coupling. Its variation is

```math
\frac{\delta S_{K3}}{\delta\tilde\phi(x')} = -\kappa\,\partial'_\mu\Big[\partial'_\nu\tilde\phi(x')\big(h^{\mu\nu}-\tfrac12\eta^{\mu\nu}h\big)(x')\Big],
\qquad
\frac{\delta S_{3}}{\delta\tilde\phi(x)} = -2\tilde\kappa\,\tilde\phi(x)R_1(x),
```

and the cross part is the sum of both orderings, conformal vertex at $`x`$ (3K) plus conformal vertex at $`x'`$ (K3). Paper B prints $`\tilde\kappa`$ instead of $`\kappa`$ in the first formula. The prefactor of (B.28) is therefore

```math
\kappa\tilde\kappa = \frac{D-2}{8(D-1)}\,\kappa^2 \;\to\; \frac{\kappa^2}{12},
\qquad
\frac{\text{true}}{\text{printed}} = \frac{\kappa}{\tilde\kappa} = \frac{8(D-1)}{D-2} = 12 - 2(D-4) + (D-4)^2 + \dots
```

The factor has to be applied in $`D`$ dimensions, before the $`1/(D-4)`$ poles are expanded: a pole $`p/(D-4)`$ also gains a finite $`-2p`$. Four independent checks fix the coupling: Euler–Lagrange variations, component contractions at $`D=4`$ to $`9`$, an exact lattice toy model of the 1PI effective action, and the Weyl-mode identity, which forces the ratio $`-4\tilde\kappa^2 : \kappa\tilde\kappa : \kappa^2`$ for the conformal-conformal, cross and kinetic-kinetic parts.

**2. The logarithm part (T19).** Only terms 2, 5 and 6 of (B.104) contain $`k\ln(aa')`$. The flat propagator equation does the rest:

```math
\partial_0^2\, i\Delta_{\rm cf} = \nabla^2 i\Delta_{\rm cf} - i\delta^D(x-x').
```

With it the time derivatives drop out, and the result is exact in $`D`$:

```math
-i\tilde M^2_{\rm 3pt\,cross,log} = \kappa\tilde\kappa\,kH^2\Big\{\frac{8}{D-3}(aa')^{\frac D2-1}(a^2+a'^2)\nabla^2F \;-\; 8i\,\frac{D-1}{D-3}\,a^2\delta^D(x-x')\Big\}.
```

The nonlocal part is a single structure under a spatial $`\nabla^2`$. It needs no localization, and it gives the corrected Table II one entry, $`16/x`$ (unit $`\kappa\tilde\kappa H^4/(4\pi)^4`$). The local term has $`c_3`$ form. It equals the logarithm share of the "hidden" $`\delta`$ that T18 predicted from coincidence limits, which is a check by an independent route.

**3. Normal parts: what can be tested (T20, T21).** Acting on a function of $`y`$, each of the eleven operators gives

```math
\mathcal O[f] = (aa')^m H^4\Big\{(aa')^2P(y) + aa'(a^2+a'^2)\,Q(y) + (a^2+a'^2)^2R(y)\Big\}.
```

Eleven coefficient functions thus map onto three structure functions, so the split into rows is not unique. A single row can differ from ours without being wrong. What can be tested is the sum over operators for each label (1A), (2A), …, (B), and every verdict below rests on that test: pointwise against brute-force differentiation of (B.104), and as an exact normal form in general $`D`$ for arbitrary $`F, A, B`$. With the correct overall sign the normal part is $`-i\tilde M^2 = +\kappa\tilde\kappa\sum_{\mathcal O}\mathcal O[f_{\mathcal O}]`$; (B.130) prints $`-`$. For the (2A) group, for example, the printed rows (with the header typo fixed) differ from the true terms by the nonzero function

```math
\text{printed} - \text{correct} = -512\,H^6(aa')^{D/2+2}\,\lVert\Delta\vec x\rVert^2\, I[F'A''] .
```

**4. Totals: a test that does not depend on the representation (T22).** A single Total also depends on the representation, so the Totals were recomputed from three correct row sets (R1, R2, R3). All three give the same canonical kernel, exactly in $`D`$. One test needs no choice of representation at all. At $`D=4`$ the $`y^{-5}`$ coefficient of the kernel depends only on printed numbers. The printed Totals, taken together, give

```math
\big(\Phi_{pp},\,\Phi_{ps},\,\Phi_{ss}\big)\Big|_{y^{-5}} = (-96,\; 96,\; -24)\,\frac{H^4}{\pi^4}\quad\text{(printed)},\qquad (0,\,0,\,0)\quad\text{(true kernel)} .
```

So the printed Totals are not the Totals of any correct row set: they add a spurious finite nonlocal term.

## The errors found here

IDs are those of the [complete list of findings](12-complete-list-of-findings.md) (in the notes, the "Summary of findings" chapter). "Printed" quotes Paper B v3. Cross units are relative to the prefactor of (B.104).

**Substantive**

| ID | Printed | Corrected | Effect | Code |
|---|---|---|---|---|
| S26 | (B.26)–(B.27): coupling $`\tilde\kappa`$ at the kinetic vertex, so every cross object has prefactor $`\tilde\kappa^2`$ | coupling $`\kappa`$; prefactor $`\kappa\tilde\kappa=\frac{(D-2)\kappa^2}{8(D-1)}\to\frac{\kappa^2}{12}`$ | every printed cross object of B is $`1/12`$ of its value at $`D=4`$; the root of the cross errors that Erratum items 1 and 3 repair in Paper C; B v3 still prints $`\tilde\kappa^2`$ | [T18](../code/T18/) |
| S27 | (B.110)–(B.112): $`a`$ for $`a'`$, a missing $`\partial_0^2`$, then (B.112) with $`(aa')^3H^4`$, $`\partial_0`$ and $`\nabla^2 I[F]`$ structures | nonlocal part is only $`\frac{8}{D-3}\kappa\tilde\kappa kH^2(aa')^{D/2-1}(a^2+a'^2)\nabla^2F`$ | finite nonlocal; printed/derived is $`-0.46`$ to $`-2.31`$ pointwise; Table X must receive only $`16/x`$ | [T19](../code/T19/) |
| S28 | Table II: $`-144/x,\ -192/x,\ -24\ln x,\ -8/x`$ (unit $`\tilde\kappa^2H^4/(4\pi)^4`$) | $`0,\ 0,\ 0,\ 16/x`$ (unit $`\kappa\tilde\kappa H^4/(4\pi)^4`$) | inherits S27; separately, it evaluates (B.112) with $`d/dx`$ and $`\int dx`$ while keeping explicit $`y`$ (the mixed calculus of Table I) | [T19](../code/T19/) |
| S29 | rows (2A), e.g. $`f_{\epsilon_1(2A)}\supset -4(D-5)I^3[F'A'']`$, $`f_{\gamma_1(2A)}\supset -48(D-1)I^2[F'A'']`$ | minimal fix $`-4(D+3)`$ and $`+16(D-1)`$; derived rows in the notes | set fails pointwise; changes Totals XXIV, XXVIII, then Table X and Paper C | [T20](../code/T20/) |
| S30 | rows (B) of Tables XXIV, XXVI–XXXI | right only in the $`u^2`$ sector; $`f_{\epsilon_1(B)}`$ and $`f_{\gamma_1(B)}`$ need added terms | as S29 | [T20](../code/T20/) |
| S31 | rows (3A)/(3C) of Tables XXIII–XXXI | derived rows of $`\partial_0[\partial_0G\,\nabla'^2X]+\partial'_0[\partial'_0G\,\nabla^2X]`$; no change of the printed coefficients can repair the set (rank 27 vs 28) | Totals XXIII–XXXI change, then the cross local tables, Table X and Paper C | [T21](../code/T21/) |
| S32 | rows (4A)/(4C) of Tables XXI–XXXI | derived rows of $`\partial_0[\partial_0G\,\partial_0'^2X]+\partial'_0[\partial'_0G\,\partial_0^2X]`$; any repair changes at least 4 atoms | as S31 | [T21](../code/T21/) |
| S33 | divergent coefficients of Totals XXV, XXVI, XXIX, XXX | Totals of no tested row set (256 combinations; 512 for XXX); corrected values are the R2 Totals | cross local tables (absorbable), Table X and Paper C (finite nonlocal); depends on the representation | [T22](../code/T22/) |
| S34 | finite $`D=4`$ $`1/y`$ terms of XXII, XXIV, XXVIII, XXIX, XXX: $`-3/2,\ 3/32,\ 0,\ 3/4,\ 9/8`$ ($`H^4/\pi^4`$) | R2: $`3/2,\ -3,\ 5/8,\ -1/6,\ -1/12`$, no $`\ln y/y`$ | finite nonlocal: Table X and Paper C; depends on the representation | [T22](../code/T22/) |
| S35 | the printed Totals XXI–XXXI as a set; XXXI $`1/y`$ term $`-1/16`$ | the printed set gives a $`y^{-5}`$ term $`(-96,96,-24)H^4/\pi^4`$, which the true kernel lacks; with the printed divergent parts kept, the XXXI $`1/y`$ term must be 0 | proven from printed data alone, in any representation | [T22](../code/T22/) |

**Absorbed by a counterterm**

| ID | Printed | Corrected | Effect | Code |
|---|---|---|---|---|
| B8 | (B.112) and text: no local cross term | $`-i\kappa^2kH^2\frac{D-2}{D-3}a^2\delta^D = -4\frac{i\kappa^2}{16\pi^2}H^4a^2\delta^4`$ | $`c_3`$ form; inside the logarithm sector it cancels the conformal 4-point $`\ln`$ share at $`D=4`$ | [T19](../code/T19/), [T18](../code/T18/) |

**Typos and conventions (no numerical effect on their own)**

| ID | Where | What |
|---|---|---|
| C28 | A (29) | only the 3K ordering; the four mirror (K3) products are missing (B (23) restores them) |
| C48 | B (23), 2nd line | letters $`a,b \leftrightarrow c,d`$ interchanged in the labels |
| C49 | B (114), (118) | stray parenthesis |
| C50 | B (106)–(108) | (108) = 0 is right, but the argument is incomplete; every graviton-line $`\delta`$ multiplies $`i\Delta_{\rm cf}`$ at coincidence, which vanishes in dimensional regularization |
| C51 | B (130) | overall sign $`-\to+`$ (the magnitude is S26) |
| C52 | Table XXVIII header | $`-C_2 f_{\epsilon_1(2A)}\to -C_1`$ |
| C53 | Table XXVII caption | extra $`H^2`$ in the definition of $`\delta`$ |
| C54 | Tables XXVIII, XXX, XXXI | header sign, a missing $`+C_4 f_{\epsilon_3(4A)}`$, label $`f_{\delta(4A)}\to f_{\zeta(4A)}`$, $`I^3[FX^{(2)}]\to I^3[FX^{(3)}]`$, $`A''\to C''`$ |
| K8 | B (28), 3K half | index-slot placement; only the contraction reading satisfies the Ward identities |

## What was confirmed

- (B.24), (B.25); and in (B.28) the structure, the weights $`(2,-1,-2,1)`$ in each ordering, the outer-derivative rule and the overall sign.
- Every coefficient of the contractions (B.113)–(B.120), the twelve-term form (B.104), and $`C_1`$–$`C_4`$ of (B.105), for general $`D`$ (given the prefactor).
- (B.106)–(B.108): the local cross part is zero, term by term. The only surviving $`\delta`$ terms are the scalar-line "hidden" $`\delta`$ of terms 3–6, finite and of $`c_3`$ form, $`+3i\kappa^2H^4a^2\delta^4/(16\pi^2)`$ in total at $`D=4`$.
- That only terms 2, 5, 6 have a logarithm part; (B.109); the intermediate lines of (B.110); that $`D=4`$ may be set from the start in the logarithm part.
- (B.121) (normalized symmetrization), the worked example (B.122)–(B.129), (B.124), (B.127).
- Rows (1A) and (7A) with headers $`+C_1`$ and $`-C_1`$; in (2A) the entries $`f_\delta`$ and $`f_{\epsilon_3}`$; in (3A)/(3C) the entries $`f_{\beta_2}`$ and $`f_\delta`$.
- Totals XXI ($`\alpha`$: 0), XXIII ($`\beta_2`$, with $`f_{\beta_2}=8(D-1)I[F'A']`$) and XXVII ($`\delta`$); the divergent parts of XXII and XXXI.
- Corroboration, not an input: the Erratum (item 3) and Paper C v3 (App. A) weight the cross table with a single power $`\frac{D-2}{8(D-1)}\kappa^2=\kappa\tilde\kappa`$, as derived here.

**Note on a later comparison.** After the audit was finished, and at the author's request, our corrected results were compared with two later independent computations: M. B. Fröb, Class. Quantum Grav. 35, 035005 (2018), arXiv:1706.01891, and D. Glavan, S. P. Miao, T. Prokopec, R. P. Woodard, Phys. Rev. D 101, 106016 (2020), arXiv:2003.02549. Neither paper was used during the audit: no agent had them or had web access, and the author supplied them only after the findings and the draft of the paper were written (at 16:20 local time on 20 October 2026; G06 was completed at 07:31, the findings list at 10:17, the draft at 15:23). Nothing in the audit was changed afterwards. The coupling correction S26 accounts for the factor 12 between Fröb's own counterterm, his Eq. (59), and his conversion of Papers A and B, his Eq. (61). Glavan et al.'s cross ("mixed") part agrees with our corrected cross kernel, weight $`\kappa\tilde\kappa`$ included, both in the flat limit (their Eq. (101)) and at all orders in $`H`$ (their Eq. (81), part of their Eq. (115)). The comparison and its provenance are on [page 13](13-post-audit-comparison-with-Frob-and-Glavan.md) and [page 14](14-post-audit-comparison-mode-evolution-Glavan.md), with code in [`code/post_audit_glavan/`](../code/post_audit_glavan/) and in part (f) of [`check_flat_limit.py`](../code/key_checks/check_flat_limit.py); both parts are also in the paper in preparation.

## Code

Each folder has a README that lists every script with its runtime and expected output. Run **one script at a time**; the stored outputs are in `expected_output/`.

| Folder | What it checks | Run |
|---|---|---|
| [`code/T18/`](../code/T18/) | Vertex variations by Euler–Lagrange; component contractions at $`D=4`$–$`9`$, both orderings; exact lattice toy model of the 1PI action; Weyl-mode test of the three prefactors; complete list of $`\delta`$ sources and the hidden $`\delta`$ term (~38 s in total) | `cd code/T18 && python3 run_all.py` |
| [`code/T19/`](../code/T19/) | Logarithm part for an arbitrary smooth $`G`$ (exact); pointwise brute force against printed and derived (B.109)–(B.112) and Table II; local term with test functions; reconstruction of how the printed (B.112) and Table II arose (~15 s) | `cd code/T19 && python3 run_all.py` |
| [`code/T20/`](../code/T20/) | (B.121) for all 27 index types; worked example and sign of (B.130); exact $`(u,y)`$ expansion and pointwise tests of rows (1A), (2A), (7A), (B); minimal corrections; root test of the (B) error (~1 min) | `cd code/T20 && python3 run_all.py` |
| [`code/T21/`](../code/T21/) | Derived rows (3A), (3C), (4A), (4C) against brute force (symbolic $`D`$); pointwise tests of the printed sets with typo variants; rank test showing that no coefficient-only repair exists; $`\delta`$ content against T18 | `cd code/T21 && python3 run_all.py` |
| [`code/T22/`](../code/T22/) | Totals from printed and corrected rows (R1, R2, R3); canonical form R1 = R2 = R3 exactly in $`D`$; the representation-independent $`y^{-5}`$ test of the printed Totals; which row sets reproduce each printed Total | `cd code/T22 && python3 check_canon.py` (~30 s); `python3 compare_seq.py` (~4.5 min) |

The T22 folder has no `run_all.py`; run its scripts one by one (runtimes are in its [README](../code/T22/README.md)). `check_pairs.py` (single and double change search on the printed rows) takes about 12 minutes; its stored output is in `expected_output/`.

## Full derivation

See the chapter "Paper B: the kinetic-conformal (cross) part and its coupling" (sections T18–T22) in the [derivation notes (PDF)](../notes/notes.pdf). Sources: [`notes/chapters/T18.tex`](../notes/chapters/T18.tex), [`T19.tex`](../notes/chapters/T19.tex), [`T20.tex`](../notes/chapters/T20.tex), [`T21.tex`](../notes/chapters/T21.tex), [`T22.tex`](../notes/chapters/T22.tex). The chapter contains every step, the general-$`D`$ intermediate results, the comparison and verdict tables, and the calculation records.
