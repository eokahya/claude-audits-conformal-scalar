# 4. Localization identities (the (A.114) = (B.147) error) and counterterms (the $`c_2`$ vertex)

<sub>[Overview (README)](../README.md)</sub>

*Tasks T09 and T10 of the sequential audit of Papers A (arXiv:1409.7753), B (arXiv:1704.05880) and C (arXiv:1708.01831).*

## What this stage computes

The one-loop self-mass contains powers of the de Sitter length function $`y`$ that are too singular to integrate at $`D=4`$, such as
$`(1/y)^{D-2}`$, $`(1/y)^{D-1}`$ and $`(1/y)^{D}`$. Before anything can be renormalized, each such power has to be split into a
**local divergent part** (derivatives of $`\delta^D(x-x')`$ with a $`1/(D-4)`$ pole) and a **finite nonlocal part** that can be evaluated
at $`D=4`$. This is done by writing the singular power as a d'Alembertian acting on a milder power (T09, Paper A Eqs. (105)–(116) =
Paper B Eqs. (138)–(150)). The local parts must then be cancelled by counterterms. T10 builds the complete set of counterterms for the
rescaled field $`\tilde\phi=a^{D/2-1}\varphi`$ exactly in $`D`$, derives their vertices as literal second variations, finds which local
$`\delta`$-structures a divergence is allowed to have, and fixes the sign with which counterterm vertices enter $`-i\tilde M^2`$
(Paper A Eqs. (92)–(103), Paper B Eqs. (131)–(136), Paper C Eq. (10)).

Almost everything here holds up. Two things do not. The last identity of the chain, for $`(1/y)^D`$, is printed with a wrong finite
nonlocal part in both A and B. And the vertex of the $`c_2`$ counterterm is missing a term, which makes a perfectly legitimate
divergence look "non-permitted" and leaves a divergence uncollected in Papers B and C.

## Key steps

**1. The localization chain (T09).** On $`f(y)`$ the de Sitter d'Alembertian is $`\square f=H^2[(4y-y^2)f''+D(2-y)f']`$ plus a
$`\delta^D`$ term fixed by the propagator normalization. Solving this for the higher power gives exact extraction identities; the
one for the top power has no remainder:

```math
\Big(\frac1y\Big)^{D}=\frac{1}{2D(D-1)}\,\frac{\square}{H^2}\Big(\frac1y\Big)^{D-1}\qquad\text{(exact in }D\text{)}.
```

So $`(1/y)^D`$ is a total derivative, and **every** finite term of its localized form must carry at least one factor
$`B\equiv\square/H^2`$. Applying $`\tfrac{1}{24}B`$ to the confirmed (A.113) = (B.146) gives the corrected identity
(with $`L=(4/y)\ln(y/4)`$, $`Z=4/y`$):

```math
\Big(\frac1y\Big)^{D}=\mathcal K\Big\{\frac{4}{(D-2)(D-1)D}\frac{\square^2}{H^4}-\frac{4}{(D-1)D}\frac{\square}{H^2}\Big\}\frac{\delta^D(x-x')}{a^D}
-\frac{1}{4^D}\Big\{\frac{1}{12}B^3L-B^2\Big[\frac{L}{3}-\frac{Z}{12}\Big]+B\Big[\frac{L}{3}-\frac{Z}{6}\Big]\Big\}+O(D-4),
```

where $`\mathcal K=iH^{-D}\pi^{D/2}/[(D-4)(D-3)\Gamma(D/2)4^{D/2}]`$. Papers A and B print the nonlocal part as
$`-4^{-D}\{\tfrac1{12}B^3L+B^2[\tfrac L3-\tfrac Z{12}]-\tfrac L3+\tfrac Z6\}`$: the $`B^2`$ group has the wrong sign, and the last group
has the wrong sign **and** no $`B`$. At $`D=4`$ and $`x\neq x'`$ the printed form does not give back $`y^{-4}`$; it leaves

```math
\text{printed nonlocal part}-\frac{1}{y^4}=\frac{y^2\,(15-10\ln\frac y4)+56y+128}{384\,y^3}\neq0 .
```

The difference is finite and nonlocal, so no counterterm can absorb it, and moving terms between the local and nonlocal parts cannot
repair it (the $`L`$ coefficients are uniquely fixed).

**2. Counterterms for the rescaled field (T10).** On de Sitter all four-derivative invariants collapse onto three structures,
$`\sqrt{-g}(\square\varphi)^2`$, $`H^2\sqrt{-g}\,g^{\mu\nu}\partial_\mu\varphi\partial_\nu\varphi`$ and $`H^4\sqrt{-g}\varphi^2`$. Together with the one
noninvariant term $`H^2(\nabla\tilde\phi)^2`$ allowed by the gauge, they give a four-dimensional counterterm space. Paper A's printed
$`\tfrac12c_1\kappa^2a^2(\square\tilde\phi)^2`$ is not the image of the first invariant (that image is
$`\tfrac12c_1\kappa^2a^2[(\square+(D-2)Ha^{-1}\partial_0+\tfrac{D(D-2)}4H^2)\tilde\phi]^2`$), but the four printed Lagrangians still span the
same space, so this is only a labelling issue.

**3. The literal $`c_2`$ vertex.** For $`\Delta\mathcal L_2=-\tfrac12c_2\kappa^2H^2\,\eta^{\mu\nu}\partial_\mu\tilde\phi\,\partial_\nu\tilde\phi`$ with the flat
measure, the second variation is $`H^2\partial^2`$ with $`\partial^2=\eta^{\mu\nu}\partial_\mu\partial_\nu=a^2\square+(D-2)Ha\partial_0`$:

```math
\frac{i\,\delta^2\Delta S_2}{\delta\tilde\phi(x)\,\delta\tilde\phi(x')}=ic_2\kappa^2\big[H^2a^2\square+(D-2)H^3a\partial_0\big]\delta^D(x-x') .
```

Papers A (95) and B (133) print only $`ic_2\kappa^2H^2a^2\square\delta^D`$. That kernel is not symmetric under $`x\leftrightarrow x'`$, so it is
not the second variation of any local action.

**4. Allowed local divergences.** A local kernel is a counterterm vertex exactly when it is symmetric under $`x\leftrightarrow x'`$. Writing
the regulated divergences as $`i\kappa^2[d_1a^2\square^2+d_2H^2a^2\square+d_3H^4a^2+d_4H^2\nabla^2+d_5Ha\partial_0\square+d_6H^3a\partial_0]\delta^D`$,
symmetry plus the flat-space limit give

```math
d_5=2(D-2)\,d_1,\qquad d_6=(D-2)\big[d_2-(D-2)\,d_1\big].
```

So $`Ha\partial_0\square\delta^D`$ and $`H^3a\partial_0\delta^D`$ **are** counterterm structures, but only in these combinations. The first relation
follows from symmetry alone, so it is not "a nontrivial check" of anything. The second is new: whenever $`d_2-(D-2)d_1`$ has a pole, the
kernel must contain a divergent $`H^3a\partial_0\delta^D`$ term, and only the corrected $`c_2`$ vertex can cancel it.

**5. Insertion sign and renormalized family.** Counterterm vertices are *added* to $`-i\tilde M^2`$ (definition A (14), Fig. 1 of A,
C (9)). With the literal vertices and $`c_1=-d_1+\Delta c_1`$, $`c_2=-d_2+(D-2)d_1+\Delta c_2`$, $`c_{3,4}=-d_{3,4}+\Delta c_{3,4}`$, the arbitrary
finite part at $`D=4`$ is

```math
i\kappa^2\big[\Delta c_1(a^2\square^2+2H^2a^2\square+4Ha\partial_0\square)+\Delta c_2(H^2a^2\square+2H^3a\partial_0)+\Delta c_3H^4a^2+\Delta c_4H^2\nabla^2\big]\delta^4(x-x') .
```

B (174) and C (11) = (43) lack $`2\Delta c_2H^3a\partial_0`$ (from the corrected vertex) and $`2\Delta c_1H^2a^2\square`$ (a harmless
relabelling of $`\Delta c_2`$, finding K10).

```mermaid
%%{init: {"flowchart": {"htmlLabels": false, "padding": 18}}}%%
flowchart LR
  A["c2 vertex printed<br/>without H³a∂0"] --> B["H³a∂0 divergence<br/>called non-permitted"]
  B --> C["B and C never<br/>collect it (S2)"]
  B --> D["7/40 of A's<br/>9/40 term (S6)"]
```

```mermaid
%%{init: {"flowchart": {"htmlLabels": false, "padding": 18}}}%%
flowchart LR
  E["(A.114)=(B.147)<br/>wrong nonlocal part"] --> F["A Table IV rows<br/>R3 R4 R7 R8 off"]
  F --> G["C Table VIII Total<br/>is an artifact (S4)"]
```

## Errors found here

The IDs refer to the canonical list of findings in the notes (chapter "Summary of findings"). S = substantive, B = absorbable into
counterterms, C = typographical, K = convention.

| ID | Where | Printed | Corrected | Effect | Code |
|---|---|---|---|---|---|
| **S4** (T09-2) | A (114) = B (147), nonlocal part | $`-4^{-D}\{\tfrac1{12}B^3L+B^2[\tfrac L3-\tfrac Z{12}]-\tfrac L3+\tfrac Z6\}`$ | $`-4^{-D}\{\tfrac1{12}B^3L-B^2[\tfrac L3-\tfrac Z{12}]+B[\tfrac L3-\tfrac Z6]\}`$ $`=\tfrac1{24}B\times`$ nonlocal part of (113) | Fails the pointwise test at $`D=4`$; no local shift repairs it. A Table IV used it, so rows R3, R4, R7, R8 are off by $`\pm12h/5`$, $`\pm9h/5`$ ($`h=(1-2\ln x)/x`$). C Table VIII's Total $`a[-\ln a/40+9/80]`$ is entirely this artifact. The corrected cross Totals of B need the corrected (147) | [`../code/T09/`](../code/T09/) |
| **S2** (T10-4, with T10-5) | A (95) = B (133), $`c_2`$ vertex; A p. 12, Table III discussion, A (123)/(129); B p. 19 | $`ic_2\kappa^2H^2a^2\square\delta^D`$ (not symmetric); $`Ha\partial_0\square`$ and $`H^3a\partial_0`$ divergences "non-permitted"; $`d_5=2(D-2)d_1`$ "a nontrivial check" | $`ic_2\kappa^2H^2\partial^2\delta^D=ic_2\kappa^2[H^2a^2\square+(D-2)H^3a\partial_0]\delta^D`$; allowed space spanned by the four literal vertices; $`d_5`$, $`d_6`$ relations above are symmetry identities | B and C never collect the divergent $`H^3a\partial_0`$ term: with the printed vertex a pole survives, $`\Phi_6=245/18`$ (B (165)–(167), first forms), $`-331/18`$ (second forms), $`128/9`$ (C (34)–(36)), in units $`K/(D-4)`$. With corrected $`d_i`$, $`\mathrm{Res}\,d_6=50/3`$, which only the corrected vertex removes. B (174) and C (11) = (43) lack $`2\Delta c_2H^3a\partial_0`$. Source of the 7/40 part of A's 9/40 (S6). Goes back to KW07's remark after (I.145), valid only for the shift-symmetric minimally coupled scalar | [`../code/T10/`](../code/T10/) |
| B1 (T10-3) | A (94), $`c_1`$ vertex | $`ic_1\kappa^2a^2\square^2\delta^D`$ (not symmetric) | $`ic_1\kappa^2[a^2\square^2+(D-2)H^2a^2\square+2(D-2)Ha\partial_0\square]\delta^D`$ = B (132) | No effect on divergences ($`d_1=0`$ in A). A's $`\Delta c_1`$ family (129) is incomplete; B (132) corrects it and C uses B (132) | [`../code/T10/`](../code/T10/) |
| C3 (T09-1) | A (114), local part | $`\square^2/H^2`$ | $`\square^2/H^4`$ (B (147) is right) | none (wrong dimension; later tasks used $`\square^2/H^4`$) | [`../code/T09/`](../code/T09/) |
| C4 (T10-1) | A (92) | list of four-derivative invariants omits $`\varphi^2R_{\mu\nu\rho\sigma}R^{\mu\nu\rho\sigma}`$, $`\varphi^2\square R`$ and explicit $`\Lambda`$ terms (no shift symmetry for the CC scalar) | on de Sitter all reduce to three structures, so "three invariant counterterms" holds | none | [`../code/T10/`](../code/T10/) |
| C5 (T10-8) | A (102) = B (135) | $`-\tfrac12\kappa^2H^2\nabla\tilde\phi\cdot\nabla\tilde\phi`$ | $`-\tfrac12c_4\kappa^2H^2\nabla\tilde\phi\cdot\nabla\tilde\phi`$ | none ((103) = (136) carry $`c_4`$) | [`../code/T10/`](../code/T10/) |
| C6 (T10-9) | A (94)–(96), (103), B (132)–(134), (136); A (99); text before A (93) | $`i\delta\Delta S_k/\delta\phi\delta\phi'`$; $`x'^i=kx^j`$; $`\tilde\phi=a\varphi`$ | $`i\delta^2\Delta S_k/\delta\tilde\phi(x)\delta\tilde\phi(x')`$; $`x'^i=kx^i`$, $`k>0`$; $`\tilde\phi=a^{D/2-1}\varphi`$ exactly in $`D`$ | none | [`../code/T10/`](../code/T10/) |
| C32 (T10-7) | B, text after (134) | claim that KW07 (130) lacks the same extra terms | KW07 (I.130) is exact for $`\tfrac12\alpha_1\kappa^2a^D(\square\varphi)^2`$ | none | [`../code/T10/`](../code/T10/) |
| K5 (T10-2) | A (93) = B (131) = C (10) | $`\tfrac12a^2(\square\tilde\phi)^2`$ presented as de Sitter invariant | not invariant; $`P_1+D(D-2)P_4`$ is. The printed set still spans the allowed space; the de Sitter-breaking coefficient is $`c_4-D(D-2)c_1`$, not $`c_4`$ | none (mislabelled basis) | [`../code/T10/`](../code/T10/) |
| K6 (T10-6) | A (128) with (123), (129) | counterterm vertices subtracted | added, as in the definition, B (171)–(172), C (40)–(41) and KW07 | $`\Delta c\to-\Delta c`$ in A's family | [`../code/T10/`](../code/T10/) |

## What was confirmed

- **Localization (T09).** A (105)–(113), (115), (116) = B (138)–(146), (148), (149), and B (150), all as printed: the action of
  $`\square`$ on $`f(y)`$ with its $`\delta^D`$ coefficient, the extraction identities, the add-zero step and its $`D\to4`$ limit, the
  $`(1/y)^{D-2}`$ and $`(1/y)^{D-1}`$ forms, and the rules for moving $`a^n`$ through $`\square`$, $`\square^2`$ and $`\square\partial_0`$
  (general $`n`$ and $`D`$). The local part of B (147) is right. No KW07 error is inherited: these identities reproduce the already
  verified KW07 (I.147)–(I.153).
- **Counterterms (T10).** "Three invariant counterterms" holds on de Sitter (via the background reduction, not via the printed list);
  the KW07 completeness argument extends to the CC scalar once $`H^4a^D\varphi^2`$ is added; the flat-space limit selects exactly the
  printed noninvariant $`c_4`$ term. B (132) is the literal $`c_1`$ vertex and does correct A (94); the $`c_3`$ and $`c_4`$ vertices
  (A (96), (103) = B (134), (136)) are right; B (171)–(172) and C (40)–(41) add the vertices with the right sign.
- The two side remarks handed on to later tasks were also confirmed here: the last two terms of A (119) and three local coefficients of
  B (151) disagree with (A.116), and the fault lies in (119) and (151), not in (116) (see the chapter on Paper A's local terms).

**Limitations.** The $`D`$-dependent statements are exact symbolic computations; statements for numerical $`D`$ are made at
$`D=3,4,5,6`$ only. The distributional test on the Euclidean sphere uses six zonal test functions and the standard Wick map. That the
pole part of the regulated kernel is $`x\leftrightarrow x'`$ symmetric is an assumption (it follows because the finite nonlocal
remainder has a $`D\to4`$ limit). That $`d_1=0`$ in Paper A is supported here only by a flat-space sketch done by hand.

## Code

All scripts use Python 3, SymPy and mpmath. Run them **one at a time** from their folder; each stored output is in
`expected_output/<script>.txt`.

**[`../code/T09/`](../code/T09/)** — localization identities (about 1 min in total; `check_08_sphere.py` takes about 40 s).

| Script | What it checks |
|---|---|
| [`check_01_box_on_y.py`](../code/T09/check_01_box_on_y.py) | $`\square`$ on $`f(y)`$ from A (62) by the chain rule; the $`\delta^D`$ coefficient from the propagator |
| [`check_02_extraction.py`](../code/T09/check_02_extraction.py) | extraction identities A (106)–(109), symbolic $`D`$ |
| [`check_03_powers.py`](../code/T09/check_03_powers.py) | add-zero step, $`D\to4`$ limits and the compositions (110)–(114); compares with the print and KW07 (I.153) |
| [`check_04_pointwise_D4.py`](../code/T09/check_04_pointwise_D4.py) | nonlocal parts of (112)–(114) must give back $`y^{-2}`$, $`y^{-3}`$, $`y^{-4}`$ at $`x\neq x'`$; the printed (114) fails |
| [`check_05_flat_analogue.py`](../code/T09/check_05_flat_analogue.py) | flat Euclidean analogue, exact in $`D`$, Gaussian test function |
| [`check_06_move_a.py`](../code/T09/check_06_move_a.py) | A (115), (116), B (150) for symbolic $`n`$ and $`D`$ on a generic function |
| [`check_07_independent.py`](../code/T09/check_07_independent.py) | independent routes: Cartesian check, conformal identity, pole residues of all local terms, and the proof that the printed (114) cannot be repaired by moving local terms |
| [`check_08_sphere.py`](../code/T09/check_08_sphere.py) | distributional test of every identity on the Euclidean sphere, poles and finite parts |
| [`check_09_seq_recheck.py`](../code/T09/check_09_seq_recheck.py) | self-contained recheck of (114) from (106) + (113), pointwise test, and the $`a^n`$ rules |

**[`../code/T10/`](../code/T10/)** — counterterms and allowed structures (about 90 s in total).

| Script | What it checks |
|---|---|
| [`check_01_background_invariants.py`](../code/T10/check_01_background_invariants.py) | de Sitter curvature; reduction of all four-derivative invariants to three structures |
| [`check_02_rescaled_invariants.py`](../code/T10/check_02_rescaled_invariants.py) | exact-$`D`$ images of the invariants for $`\tilde\phi`$; isometry test showing the printed $`P_1`$ is not de Sitter invariant |
| [`check_03_vertices.py`](../code/T10/check_03_vertices.py) | literal second variations against A (94)–(96), (103), B (132)–(136); symmetry of each printed vertex; KW07 (130) |
| [`check_04_completeness_CC.py`](../code/T10/check_04_completeness_CC.py) | completeness of the counterterm basis without shift symmetry (28 candidates) |
| [`check_05_allowed_structures.py`](../code/T10/check_05_allowed_structures.py) | the space of symmetric local kernels and the relations for $`d_5`$, $`d_6`$, exactly in $`D`$ |
| [`check_06_sign_and_bookkeeping.py`](../code/T10/check_06_sign_and_bookkeeping.py) | insertion sign (Gaussian model); which sign A, B, C need; A's finite $`H^3a\partial_0`$ term |
| [`check_07_consequences.py`](../code/T10/check_07_consequences.py) | consequences for A (119), A Tables I–III, B (151), B (158) and the printed $`d_i`$ |
| [`check_08_flat_limit.py`](../code/T10/check_08_flat_limit.py) | flat-space limits of all structures and vertices |
| [`check_09_input_variants.py`](../code/T10/check_09_input_variants.py) | printed-input variants ($`a\varphi`$ versus $`a^{D/2-1}\varphi`$, missing $`c_4`$) |
| [`check_10_sequential.py`](../code/T10/check_10_sequential.py) | independent route with no shared code (plane waves in space, operators in conformal time) |

```bash
cd code/T09 && python3 run_all.py      # runs the T09 scripts one after another, writes expected_output/
cd ../T10 && python3 run_all.py        # same for T10
# or a single script, compared with its stored output:
python3 check_03_vertices.py | diff - expected_output/check_03_vertices.txt
```

## Full derivation

Every step (the hand derivations, the discussion boxes for (A.114) and the $`c_2`$ vertex, the comparison tables, the verdicts and
the calculation records) is in the notes: [`../notes/notes.pdf`](../notes/notes.pdf), chapter "Localization identities (the
(A.114)=(B.147) error) and counterterms (the c2 vertex)". Sources: [`../notes/chapters/T09.tex`](../notes/chapters/T09.tex) and
[`../notes/chapters/T10.tex`](../notes/chapters/T10.tex).
