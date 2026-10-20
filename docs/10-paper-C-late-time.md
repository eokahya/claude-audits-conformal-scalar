# 10. Paper C: key integrals, result tables, the late-time mode function and the validity of (54)

<sub>[Overview (README)](../README.md)</sub>

*Tasks T30, T31, T32 and T33 of the sequential audit of Paper C (S. Boran, E. O. Kahya, S. Park, Phys. Rev. D 96, 105003 (2017),
arXiv:1708.01831v3) and of its Erratum (Phys. Rev. D 98, 029903(E) (2018)).*

## What this stage computes

This is the last step of Paper C: the step that turns the renormalized self-mass-squared into a statement about the mode
function at late times. Each nonlocal row of Paper C's Tables I–III is a function of the de Sitter length $`y`$ with a few
scale factors and d'Alembertians in front. Under the Schwinger–Keldysh (SK) formalism, only the part inside the past light cone
survives. The paper then makes the simplification (54): it replaces the tree mode at the internal point by its value at
$`\eta'=0`$ and drops the spatial phase. Each row then reduces to one of 16 *key integrals* (Tables IV–VII), whose late-time
expansions give the result Tables VIII–X. Summing those tables gives the source of the one-loop mode equation (27), and solving that
equation gives the late-time mode functions (56) and (58). These are Paper C's headline result: a correction that grows like
$`a\ln a`$ relative to the tree mode.

We find that the integration machinery is right. The key integrals, the SK differences, the identities (45)–(48) and Appendix C
are all confirmed. The bookkeeping that follows is not. Rows of Tables IX and X were evaluated with the wrong rule, the final sum
reverses the sign of the paper's own result, and the inputs (Tables I–III) carry the errors of Papers A and B. With the corrected
inputs every growing term cancels exactly. What remains is a constant source, which is a de Sitter mass shift fixed by the free
finite counterterm $`c_3`$. T33 then shows that the simplification (54) is *exact* for every non-falling term at every $`k`$ once
the inputs are correct.

```mermaid
%%{init: {"flowchart": {"htmlLabels": false, "padding": 18}}}%%
flowchart LR
  A["Tables I–III<br/>nonlocal rows"] --> B["(54), (55)<br/>key integrals<br/>Tables IV–VII"]
  B --> C["Tables VIII–X<br/>late-time rows"]
  C --> D["mode equation (27)<br/>rules (28)–(33)"]
  D --> E["(56), (58)<br/>late-time mode"]
```

## Key steps

**1. The key integrals (T30).** With $`x=y/4`$ and $`f\in\{1/x,\ \ln x/x,\ \ln x,\ \ln^2x\}`$, Tables IV–VII tabulate

```math
S_K[f]=-\frac{iH^4}{16\pi^2}\int_{\eta_i}^{0}d\eta'\,a'^K\int d^3x'\,\Big\{f\Big(\frac{y_{++}}{4}\Big)-f\Big(\frac{y_{+-}}{4}\Big)\Big\},\qquad K=1,\dots,4 .
```

The difference vanishes outside the past light cone. Inside it, $`\ln(y_{++}/4)-\ln(y_{+-}/4)=2\pi i`$ (C (49)–(50)). We derived all 16
integrals in closed form as exact expansions in $`1/a`$, by three independent routes: a generating function in the power $`x^\lambda`$,
the paper's identities (45)–(47), and the verified engine from the prior KW08 audit. All agree with each other, with every
printed entry at the order the paper keeps, and with direct quadrature at $`a=50`$ and $`a=400`$ (to $`3\times10^{-18}`$ and
$`2\times10^{-26}`$).

**2. The entry rule (55) (T30, T31).** A row $`c\,H^4a^pa'^K(\square/H^2)^Nf(x)`$ of Tables I–III, with weight $`\nu`$ in
$`\kappa^2`$ units, contributes to the right-hand side of (27)

```math
\nu\,c\;\tilde u_0(0,k)\,\frac{H^4}{(4\pi)^2}\;a^{p-2}\,\mathcal D^N S_K[f],\qquad \mathcal D=-\big(a^2\partial_a^2+4a\partial_a\big).
```

This is the printed (55), once the implicit factor $`\nu c`$, the ordering (scale factors to the left of $`\square`$) and the SK sign are made
explicit. Under (54) the $`\vec x`$ dependence disappears, so the $`\nabla^2`$ rows and the $`k^2/(a^2H^2)`$ part of (47) drop out exactly.
That is why the external operator is $`\mathcal D`$.

**3. A closed formula for the result tables (T31).** For the $`(aa')^2(a^2+a'^2)`$ rows with $`c=\alpha\,\ln x/x+\beta/x`$ the leading terms
are $`\nu\,2^N a\,[-\alpha\ln a+(3+N/2)\alpha-\beta]`$. Summed over a table,

```math
\text{Total}=-\nu\,T_\lambda\;a\ln a+\nu\,(3T_\lambda-T_\omega)\,a ,
```

where $`T_\lambda`$ and $`T_\omega`$ are the $`\ln y/y`$ and $`1/y`$ tails of the kernel at large $`\vert y\vert`$. *The growing terms of Paper C
are therefore nothing but the large-distance tails of the input kernels.* The printed tables have nonzero tails, e.g.
$`(T_\lambda,T_\omega)=(18/5,-27/5)`$ for Table I. Every corrected table has $`T_\lambda=T_\omega=0`$.

**4. The last step, (56) (T32).** Summing the printed Totals of Tables VIII–X with the weights $`(1,1,1/12)`$ gives the right-hand side
$`\tilde u_0H^4/(4\pi)^2\,[A\,a\ln a+B\,a]`$ with $`A=-1201/40`$ and $`B=42827/240`$. The printed rules (28) and (31) then give exactly
the bracket of (56), but with the opposite outer sign:

```math
\text{printed (56):}\quad \tilde u\sim\frac{1}{\sqrt{2k}}\Big\{1\;-\;\frac{\kappa^2H^2}{\pi^2}\Big[-\frac{3603}{2^9\cdot 15}\,a\ln a+\frac{50033}{2^{10}\cdot15}\,a\Big]\Big\},
\qquad\text{its own inputs give } +\ \text{in front of the bracket.}
```

Of 108 combinations of conventions (input Totals, weights, operator and rule, sign), exactly one reproduces (56), and it needs the
reversed sign.

**5. The corrected kernel and the validity of (54) (T33).** With the corrected inputs, the complete nonlocal kernel at $`x\neq x'`$ is a
polynomial in $`(\eta,\eta')`$ times flat powers of $`\Delta x^2`$:

```math
-i\tilde M^2_{\rm nl}=-\frac{2\kappa^2}{\pi^4}\Big[\frac{H^2}{\Delta x^6}+\frac{1}{aa'\,\Delta x^8}+\frac{15}{4}\,\frac{H^2\Delta\eta^2}{\Delta x^8}\Big].
```

In a flat representation of this kernel the source of the mode equation, kept exact in $`k`$, reduces to initial-time boundary terms. It
falls like $`c_2(k)/a^2`$ for every $`k`$, with $`c_2(0)=-7`$. Any other representation (the table rows, with their local parts) differs from
this one only by contact terms, whose non-falling part is independent of $`k`$. So (54) gives the exact non-falling source for every $`k`$.

**6. The corrected result (T32, T33).** Paired with the local terms, the regulated constant source is $`(4\pi)^2c_3+\tfrac23`$ (units
$`\tilde u_0H^4/(4\pi)^2`$), whatever the bookkeeping. With the correct mode operator (S39) this gives

```math
\tilde u\to\frac{1}{\sqrt{2k}}\Big\{1+\kappa^2H^2\Big[c_3+\frac{2}{3(4\pi)^2}\Big]\ln a\Big\},\qquad
u_{\rm CC}\to\frac{1}{\sqrt{2k}}\Big\{\frac1a+\frac{GH^2}{\pi}\Big(16\pi^2c_3+\frac23\Big)\frac{\ln a}{a}\Big\}.
```

This is a de Sitter mass shift $`\delta m^2=-\kappa^2H^4[c_3+2/(3(4\pi)^2)]`$, which resums to a power law. Its size is set by the free finite
counterterm $`c_3`$. It vanishes if one requires that gravity induce no mass. There is no $`a\ln a`$, $`a`$ or $`\ln^2a`$ term at any $`k`$,
and $`u_{\rm CC}`$ keeps redshifting with the tree mode.

## The errors found here

"From own inputs" means the value that follows from the paper's own printed inputs with correct steps. "Corrected" means the value
with the corrected inputs of the whole audit. Units of Tables VIII–X: coefficient of $`\tilde u_0(0,k)H^4/(4\pi)^2`$. The IDs refer to
the complete list of findings linked from the [overview](../README.md).

| ID | Where | Printed | Corrected | Effect | Code |
|---|---|---|---|---|---|
| **S41** (T31-3, T31-2) | Table IX row 7 and Total | row 7 $`a[-\tfrac43\ln a+\tfrac{26}{3}]`$; Total $`a[-\tfrac23\ln a+\tfrac{51}{2}]`$ | from own inputs: row 7 $`a[-\tfrac23\ln a+\tfrac23]`$, Total $`\tfrac{11}{2}a`$ (the printed Total is also 12 above its own rows); corrected: 0 | substantive; feeds (56), (58) | [T31](../code/T31/) |
| **S42** (T31-6, T31-4, T31-5) | Table X rows 7, 8 and Total (per $`\kappa\tilde\kappa`$) | row 7 $`a[-712\ln a+2952]`$; row 8 $`a[128\ln a-702]`$; Total $`a[-352\ln a+1834]`$ | from own inputs: row 7 $`a[-356\ln a+1298]`$ (row 6's $`\square^2`$ rule was used), row 8 $`a[252\ln a-690]`$, Total $`192a`$; corrected: 0 | substantive; feeds (56), (58) via X/12 | [T31](../code/T31/) |
| Erratum item 2 (T32-1) | outer sign of (56), (58) = E (6), (7) | $`1-\frac{\kappa^2H^2}{\pi^2}[\dots]`$ | $`1+\frac{\kappa^2H^2}{\pi^2}[\dots]`$ from own inputs; the corrected bracket is $`[0,0]`$ | erratum-wrong; reverses the sign of the result (the same $`-1`$ multiplies (44)) | [T32](../code/T32/) |
| Erratum item 2 (T32-3) | reason given for the change of (56), (58) | "the new $`d_i`$" | the $`d_i`$ cancel against $`c_i=-d_i+\Delta c_i`$; the change follows from item 3's weight $`1/12`$ | erratum-wrong; no effect on values | [T32](../code/T32/) |
| **S43** (G12-1) | abstract, text after (56), Discussion | secular $`a\ln a`$ growth, breakdown of perturbation theory | $`u_{\rm CC}\to(2k)^{-1/2}[1/a+(GH^2/\pi)(16\pi^2c_3+\tfrac23)\ln a/a]`$ | conclusion does not survive; causes all inherited (S39–S42 and the input errors) plus T32-1 | [T32](../code/T32/), [T33](../code/T33/) |
| C68 (T31-1) | Table VIII row 7 | $`-\tfrac{101}{24}\ln a`$ | $`-\tfrac12\ln a`$ (the Total already uses it) | typo | [T31](../code/T31/) |
| C69 (T31-7) | Table X row 1 label (v3) | $`2\ln x/x`$ | 0 (Erratum item 3) | typo | [T31](../code/T31/) |
| C70 (T31-9) | (E1) | $`\mathcal D^2`$ evaluation | $`\mathcal D^3`$: $`H^4[-\tfrac43\ln^2a+\tfrac{28}{3}\ln a-14+\tfrac89\pi^2]`$ | typo; set to 0 either way | [T31](../code/T31/) |
| C71 (T32-2) | local term of (58) = E (7) | $`-GH^2(\Delta c_4-\tfrac34)\ln a/a`$ | factor $`1/\pi`$ missing | typo; superseded | [T32](../code/T32/) |
| C72 (T32-4) | remainder of (59) | $`O(G^2H^4)`$ | $`(H/k)\{1+(GH^2/\pi)\tilde C+\dots\}`$ | typo; the leading $`H/k`$ is confirmed | [T32](../code/T32/) |
| C73 (T32-5) | Discussion, breakdown criterion | $`GH^2\ln a\sim1`$ | by C's own (58): $`GH^2a\ln a\sim1`$ (about 20–24 e-folds); after correction nothing breaks down | statement level | [T32](../code/T32/) |
| C64 (T30-1) | (51) | $`y_{+\pm}\to-\tfrac14H^2aa'(\Delta\eta^2-\Delta x^2)`$ | this is $`y_{+\pm}/4`$; the $`\pm i0`$ is dropped | typo; no consequence | [T30](../code/T30/) |
| C65 (T30-2) | (52) | $`\sin(k\Delta x)/(k\Delta x)`$ | $`\sin(kr)/(kr)`$ | typo | [T30](../code/T30/) |
| C66 (T30-3) | $`O(\cdot)`$ remainders of Tables IV, V, VII | one power of $`\ln a`$ too small in six entries | e.g. Table V $`1/x`$: $`(\ln a+1)/a^2`$ | typo; every retained term is right | [T30](../code/T30/) |
| C67 (T30-4) | Appendix C, (C1), (C2) | $`f(4/y_{++})`$, $`d^4\eta'`$, $`f(\ln x/x)`$ | $`f(y_{++}/4)`$, $`d\eta'`$, $`f(x)`$ | typo | [T30](../code/T30/) |
| K11 (T30-5) | (55) | no factor $`\nu c`$; $`N`$ undefined | multiply by $`\nu c`$; $`N`$ = power of $`\square/H^2`$; SK sign implicit | convention | [T30](../code/T30/) |
| K12 (T30-6) | (47) under (54) | $`\square/H^2\to-[a^2\partial_a^2+4a\partial_a+k^2/(a^2H^2)]`$ | under (54) the $`k^2`$ term drops: $`\mathcal D`$ | convention | [T30](../code/T30/) |
| K13 (T31-8) | weights inside Tables VIII–X | VIII includes $`1/144`$, X is raw, under one caption | correct weights $`(-\tfrac1{36},1,\tfrac1{12})`$; (56) applies X/12 correctly | convention | [T31](../code/T31/) |
| K14 (T31-10) | captions of Tables VIII–X | (Ext. opr) as listed: dimension 15/2 | dimensionless $`c\,a^pa'^K(\square/H^2)^N`$: dimension 7/2 | convention | [T31](../code/T31/) |

T33 found **no new error**: (54) and the sentences after it are correct for the corrected chain. Paper C does not justify (54), but
using it is valid. Inherited in this stage and counted elsewhere: the mode operator of (27) (S39) and the rule (31) (S40), the local term
of (44) (B19), and the input-table errors of Papers A and B (S1–S37). Of the printed Totals, Table VIII's $`a[-\tfrac1{40}\ln a+\tfrac9{80}]`$ is
*entirely* inherited (it is the tail of Paper A's spurious Table I), as are $`\tfrac{11}{2}a`$ of Table IX and $`192a`$ of Table X.

## What was confirmed

- The 16 key integrals of Tables IV–VII, exactly at the printed order, by three routes and quadrature. Tables VI and VII coincide with
  KW08 Tables 2 and 3, which were verified in the prior audit.
- The identities (45)–(48), checked by direct differentiation in explicit coordinates. The SK differences (49)–(50), and (53).
- Appendix C, (C1)–(C3), step by step, including the origin of the $`\pi^2`$.
- (55), given its implicit conventions (K11). Rows 1–4 of all three result tables, rows 5, 6, 8 of Tables VIII and IX, rows 5, 6 of
  Table X, the Total of Table VIII, (E2) and the column unit.
- Erratum item 4: the $`(4\pi)^4`$ in the captions of Tables VIII and X is right (v3 already has it).
- (58) is a correct transcription of (56) with $`u=\tilde u/a`$ and $`\kappa^2=16\pi G`$, apart from C71.
- (59): the leading $`H/k`$, and the statement that the minimally coupled scalar gets no significant one-loop correction.
- Internal consistency checks with the corrected inputs: the local $`d_3`$ plus the table constant is independent of the bookkeeping
  (kinetic: $`\tfrac{265}{6}-\tfrac{265}{6}=0`$, as shift symmetry requires; cross: $`-\tfrac53`$ in both representations; Paper A: $`\tfrac13`$
  in both bookings).
- The first $`k/H`$ correction to (54) gives 0 through $`O(a^0)`$ (T30). The full-$`k`$ analysis (T33) was checked order by order through
  $`(k/H)^8`$ and $`a^{-3}`$ in all seven corrected representations of the tables, and numerically at $`a=200`$, $`k/H=0.3`$ and 1.

**Limits of what was checked.** In T30–T32, (54) is taken as given; T33 examines it. Gauge dependence was not studied. Part of the
constant $`\tfrac23`$ was not re-derived independently.
The large-$`a`$ statements are exact expansions; the numerical checks are at sample points.

**Note on a later comparison (made after the audit).** At the author's request, and only after the audit was finished, the
late-time mode function was also computed from the full renormalized self-mass of D. Glavan, S. P. Miao, T. Prokopec and
R. P. Woodard, Phys. Rev. D 101, 106016 (2020), Eq. (115). That paper was not used during the audit. For corresponding counterterm
constants it gives the same one-loop mode function as the corrected result of this page, exactly in $`k`$: a de Sitter mass shift,
absent for the choice $`\delta_{\rm fin}=0`$ of its finite constant, which is $`c_3=-1/(24\pi^2)`$ here. With no bare counterterm its finite terms give the
constant $`\tfrac23`$, with the same four contributions. Nothing on this page was changed because of the comparison. Details, the
figure and the provenance are on [page 14](14-post-audit-comparison-mode-evolution-Glavan.md).

## Code

All scripts need only Python 3, `sympy` and `mpmath`. Each folder stores its outputs in `expected_output/`.

| Folder | What it checks | Runtime |
|---|---|---|
| [`../code/T30/`](../code/T30/) | Key integrals (Tables IV–VII) by three routes plus quadrature; identities (45)–(48); SK differences (49)–(53); Appendix C; late-time sources of the corrected tables | about 20 s |
| [`../code/T31/`](../code/T31/) | Rows and Totals of Tables VIII–X from the printed inputs (three routes), diagnosis of the printed variants, tails $`T_\lambda,T_\omega`$, captions; corrected Tables VIII′–X′ and pairing checks | about 80 s |
| [`../code/T32/`](../code/T32/) | Sign chain from $`-iM^2`$ to (27); assembly of (56), (58) and the scan of 108 conventions; (59) against the prior KW08 result; corrected late-time result and ODE checks | about 2 min |
| [`../code/T33/`](../code/T33/) | Polynomial structure of the corrected kernel; exact-in-$`k`$ flat representation; representation independence through $`(k/H)^8`$; printed tables violate the polynomial criterion | about 6 min |

The main scripts are `T30/tables.py`, `T31/check_rows.py` and `T31/check_corrected.py`, `T32/check_56_58.py` and `T32/check_corrected.py`,
and `T33/check_rep_independence.py`. To run everything:

```bash
cd code/T30 && python3 run_all.py
cd ../T31 && sh run_all.sh
cd ../T32 && python3 run_all.py
cd ../T33 && python3 run_all.py
```

The scripts run one at a time. Each folder's README lists every script with its expected output.

## Full derivation

Every step (the generating-function derivation of the key integrals, the SK sign bookkeeping, the row-by-row evaluation of Tables
VIII–X, the scan of conventions behind T32-1, the flat representation and the contact-term argument of T33, and the calculation
records) is in the notes: [`../notes/notes.pdf`](../notes/notes.pdf), chapter "Paper C: key integrals, result tables, the late-time
mode function and the validity of (54)".
