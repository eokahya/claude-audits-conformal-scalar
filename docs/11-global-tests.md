# 11. The twelve global tests (G01–G12)

<sub>[Overview (README)](../README.md)</sub>

*Global tests G01–G12 of the audit of Papers A (arXiv:1409.7753), B (arXiv:1704.05880), C (arXiv:1708.01831) and the Erratum
(Phys. Rev. D 98, 029903(E)).*

## What this stage computes

The 33 sequential tasks checked the papers equation by equation and passed every correction forward through a ledger. A chain of
local checks can still hide a global mistake: a factor that cancels in every single step, a sign that two tasks share, a table that
is internally consistent but is the decomposition of the wrong kernel. The twelve global tests therefore ask questions that only the
**complete** result can answer, and they answer them with **engines written for the test** (G05, G06, G08 and G11 share no code
with any sequential task). Is the whole appendix chain of each paper one pointwise identity (G01, G03, G04)? Does the self-mass,
computed directly from the definition and the printed Lagrangians, equal the tables the papers assemble (G02, G03, G04, G11)? Do
all divergences fall into the counterterm space (G05)? Does the kernel have the right flat-space limit (G06)? Does it obey the Weyl
and gauge Ward identities that the rescaled action must satisfy (G07)? Does the $`\ln(aa')`$ part of the graviton propagator
cancel as it should (G08)? Do the nonlocal tables hide contact terms (G09)? And what do the corrected inputs give for Paper C's
late-time mode function, all the way to the end (G10, G12)? Each test was run twice: on the **ledger baseline** (our corrected
results) and on the **printed** results. All twelve pass on the ledger baseline; the printed results fail wherever the ledger
says they should. No ledger entry was overturned, no classification changed, and exactly one new entry appeared (S43, the
late-time conclusion of Paper C).

## Key steps

**1. Pointwise appendix identities (G01, G03, G04).** For each 3-point part, the formal expression is contracted numerically with
the graviton tensor factors and compared, at points $`x\neq x'`$, with the sum of the eleven (A) or twelve (B) external operators
acting on the coefficient functions of the appendix tables. With generic non-integer powers for the propagator functions every
iterated integral is a pure power, so the identity is exact:

```math
F(y)\times\big\{\text{bracket of A (26)}\big\}=\sum_X X\big[f_X\big],\qquad f_X=\sum_{\rm slots}C_{\rm slot}\,f_{X({\rm slot})}.
```

The ledger rows give a relative residual $`\le 1.2\times10^{-28}`$ (A, 30 digits) or exactly $`0`$ (B, rational arithmetic) at
$`D=4`$ and $`D=5`$; the printed rows fail by factors from $`10^{-2}`$ to $`10^{4}`$, and undoing any single correction breaks the
identity.

**2. The kernel from the definition (G02, G03, G04, G11).** The self-mass is computed directly from the definition, with the vertex
obtained from the printed Lagrangian by an Euler–Lagrange routine and the actual $`D=4`$ propagators, in exact rational arithmetic
at three spacelike points and one timelike point. Off shell this fixes the normalizations: definition $`=4\times`$ A (26),
$`1\times`$ B (22), $`12\times`$ B (28). On shell it gives, at $`x\neq x'`$,

```math
-i\tilde M^2_{\rm CC\text{-}CC}=0,\qquad
-i\tilde M^2=-\frac{2\kappa^2}{\pi^4}\Big[\frac{H^2}{\Delta x^6}+\frac{1}{aa'\,\Delta x^8}+\frac{15}{4}\,\frac{H^2\Delta\eta^2}{\Delta x^8}\Big]\quad\text{(total, rescaled frame)}.
```

The corrected tables reproduce this exactly in every representation, and the exact weight fit fixes the kinetic and cross weights
**uniquely** to $`(1,\tfrac{1}{12})`$ in $`\kappa^2`$ units. No choice of weights makes any set of printed tables equal to the kernel.

**3. Divergences and counterterms (G05).** All local terms are written in the basis $`S_1,\dots,S_9`$ of the counterterm chapter.
A pole vector is removable by counterterms if and only if

```math
\Phi_5=d_5-2(D-2)d_1,\quad \Phi_6=d_6-(D-2)d_2+(D-2)^2d_1,\quad \Phi_{7,8,9}=d_{7,8,9}\quad\text{all vanish.}
```

Corrected: $`\Phi_5=\dots=\Phi_9\equiv0`$ exactly in $`D`$, with pole part
$`\frac{\mathcal K}{D-4}\big[-\tfrac13V[I_1]+\tfrac{23}{3}V[I_2]-14V[I_3]-10V[N_3]\big]`$. Printed: an $`H^3a\partial_0`$ divergence is
left over, and the relation $`d_5=2(D-2)d_1`$ holds in every printed version, so it tests nothing.

**4. Flat-space limit (G06).** Computed independently in flat space with dimensional regularization, the CC–CC and kinetic parts
are pure contact terms that vanish, and the whole short-distance kernel is the cross term:

```math
-i\tilde M^2_{\rm flat}=-4\kappa\tilde\kappa\,\partial^2(\partial G\cdot\partial G)
=-\frac{6144\,\kappa\tilde\kappa}{(4\pi)^4\,\Delta x^8}=-\frac{2\kappa^2}{\pi^4\,\Delta x^8}\qquad(x\neq x').
```

On de Sitter, the $`H^0`$ part of the corrected kernel is this divided by $`aa'`$, i.e. $`-2\kappa^2/(\pi^4aa'\Delta x^8)`$ in the
rescaled frame. Only the weight $`\kappa\tilde\kappa`$ gives this; the printed B Table X has $`\tfrac16`$ of it, and $`24`$ times it as used in B (165)/(174).

**5. Ward identities (G07).** For a graviton $`h_{\mu\nu}=\sigma\eta_{\mu\nu}+\partial_\mu\xi_\nu+\partial_\nu\xi_\mu`$ the cubic vertex
is a field redefinition, so the three 3-point expressions must add up to a known kernel. Five independent channels fix the
multipliers of the printed prefactors uniquely, exactly in $`D`$:

```math
\lambda_{\rm CC}=4,\qquad \lambda_{3K}=\lambda_{K3}=\frac{8(D-1)}{D-2}\;(=12\text{ at }D=4),\qquad \lambda_{\rm KK}=1 .
```

**6. The $`\ln(aa')`$ sector (G08).** Replacing $`i\Delta_A`$ by its de Sitter-breaking part $`k\ln(aa')`$ in all six diagrams, a
new mixed-representation method gives the complete sector exactly in $`D`$. Its local part is

```math
-\frac{(D-4)(D+1)}{4(D-3)}\,i\kappa^2k\,\big\{(D-1)\ln(aa')\,\partial^2+H^2a^2-4\ln(aa')\nabla^2\big\}\delta^D\;\to\;0\quad(D=4),
```

and its nonlocal part carries no $`\ln(aa')`$. The printed local $`\ln(aa')`$ line of B and C should be absent.

**7. Late time (G10, G12).** An exact light-cone engine (three routes) gives every corrected late-time Total equal to zero in
Paper C's format; the complete corrected source is a constant. An independent exact-in-$`k`$ derivation and an end-to-end solution
with the retarded Green function at three values of $`k`$ confirm it. With the correct operator ($`H\partial_t`$, S39):

```math
\tilde u_1\;\to\;\big[(4\pi)^2c_3+\tfrac23\big]\ln a,\qquad
u_{\rm CC}\to\frac{1}{\sqrt{2k}}\Big\{\frac1a+\frac{GH^2}{\pi}\Big(16\pi^2c_3+\frac23\Big)\frac{\ln a}{a}\Big\}.
```

There is no $`a\ln a`$, $`a`$ or $`\ln^2a`$ term at any $`k`$: the only late-time effect is a de Sitter mass shift fixed by the free
finite counterterm $`c_3`$.

```mermaid
%%{init: {"flowchart": {"htmlLabels": false, "padding": 18}}}%%
flowchart LR
  A["definition +<br/>printed Lagrangians"] --> B["direct kernel<br/>(G02 G03 G04 G11)"]
  B --> C["CC-CC = 0<br/>KK, cross closed forms"]
  C --> D["corrected tables<br/>match exactly"]
  C --> E["printed tables<br/>fail at every point"]
```

```mermaid
%%{init: {"flowchart": {"htmlLabels": false, "padding": 18}}}%%
flowchart LR
  F["corrected kernel"] --> G["late-time source<br/>(G10 G12)"]
  G --> H["constant:<br/>(4π)²c3 + 2/3"]
  H --> I["mass shift only,<br/>no secular growth (S43)"]
```

> **Provenance of the post-audit comparison (G06).** G06 was completed at 07:31 local time on 20 October 2026. The findings list was
> finalized at 10:17 and the draft of the paper at 15:23. Only at 16:20 did the author supply M. B. Fröb, Class. Quantum Grav. 35,
> 035005 (2018), arXiv:1706.01891, and D. Glavan, S. P. Miao, T. Prokopec, R. P. Woodard, Phys. Rev. D 101, 106016 (2020),
> arXiv:2003.02549, and ask for a comparison. Neither paper was used during the audit: no agent had them, and no agent had web
> access. The comparison was made afterwards, and nothing in the audit was changed as a result. Our corrected flat-space limit
> (the nonlocal kernel $`-2\kappa^2/(\pi^4\Delta x^8)`$ and its pole) agrees exactly with Glavan et al., Eq. (101). It also
> accounts for two of the discrepancies Fröb reports in his Eqs. (60)–(61): the factor 12 is the coupling error S26, and the
> factor 2 is the printed row 1 of B Table X (T26-3). We have not verified his "+18"; a plausible origin is the spurious H⁰ kernel
> of the printed B Table VI (S24, C56). A later comparison with Glavan et al.'s full de Sitter result, their Eq. (115), has the
> same provenance and also agrees, down to the late-time mode function. Details: [page 13](13-post-audit-comparison-with-Frob-and-Glavan.md),
> [page 14](14-post-audit-comparison-mode-evolution-Glavan.md) and [`code/post_audit_glavan/`](../code/post_audit_glavan/); both
> parts are also in the paper (in preparation).

## Errors found here

Only S43 originates in a global test. Every other row below was found in a sequential task and is **confirmed independently** by
the global tests listed (often by several, with no shared code). The IDs refer to the canonical list of findings (notes, chapter
"Summary of findings"): S = substantive, B = absorbable into counterterms, C = typographical. "Own inputs" means the paper's own
earlier equations, recomputed.

| ID | Tests | Printed | Corrected | Effect | Code |
|---|---|---|---|---|---|
| **S43** (G12-1, origin) | G12, G10 | C (56)/(58) = E (6)/(7): a non-redshifting $`GH^2\ln a`$ "secular growth", counterterm ambiguity negligible, resummation needed | $`u_{\rm CC}\to(2k)^{-1/2}\{1/a+(GH^2/\pi)(16\pi^2c_3+\tfrac23)\ln a/a\}`$, no $`a\ln a`$, $`a`$, $`\ln^2a`$ at any $`k`$ | Paper C's headline result does not survive; the late-time effect is a mass shift fixed by $`c_3`$ (zero if gravity may induce no mass). The Erratum's "conclusion unaffected" holds only for its own changes | [`../code/G12/`](../code/G12/) |
| **S5** (T08-1) | G01, G02, G09 | A Table IV, the finite nonlocal "physical" CC–CC part | the CC–CC 3-point kernel is exactly 0 at $`D=4`$, $`x\neq x'`$ (three code paths) | Printed Table IV sums to 28–53 % of its largest row at three points; corrected Table IV is exactly 0. Its contact content is of counterterm form (G09) | [`../code/G02/`](../code/G02/) |
| **S1** (T04-1) | G02, G07, G11 | prefactor $`-\tilde\kappa^2`$ of A (26) | $`-4\tilde\kappa^2`$ | Definition $`=4\times`$ A (26) off shell (G02, G11); $`\lambda_{\rm CC}=4`$ exactly in $`D`$ from the Ward identities (G07). Invisible on shell; moot after S5 | [`../code/G07/`](../code/G07/) |
| **S3** (T07-1) | G01, G02 | A Table VII $`\varepsilon_1`$: $`+4(D-1)(\dots)`$; Table XVI Total $`3/5`$, $`27/32`$ | $`-4(D-1)(\dots)`$; $`-2/5`$, $`-21/32`$ | G02's inverse problem pins $`(-2/5,-21/32,9/32,-1/32)`$ uniquely from the $`D=4`$ kernel; undoing it in G01 leaves residuals up to $`5\times10^2`$ | [`../code/G01/`](../code/G01/) |
| **S4** (T09-2) | G02 | (A.114) = (B.147), nonlocal part | $`\tfrac1{24}B\times`$ nonlocal part of (113) | Only the corrected form returns $`y^{-4}`$; its omission is $`-1300.3`$ of the printed Table IV failure at the first point | [`../code/G02/`](../code/G02/) |
| **S2** (T10-4) | G05 | $`c_2`$ vertex $`ic_2\kappa^2H^2a^2\square\delta^D`$ | $`ic_2\kappa^2[H^2a^2\square+(D-2)H^3a\partial_0]\delta^D`$ | Printed results leave an $`H^3a\partial_0`$ divergence $`\Phi_6=245/18`$, $`-331/18`$ (B), $`128/9`$ (C), units $`\mathcal K/(D-4)`$; corrected $`\mathrm{Res}\,d_6=50/3`$ is removed by the corrected vertex | [`../code/G05/`](../code/G05/) |
| **S6** (T11-4) | G05, G09 | finite $`+\tfrac{9}{40}H^3a\partial_0\delta^4`$ kept as physical (A, copied into C) | absent | $`\tfrac9{40}=\tfrac7{40}+\tfrac1{20}`$: the image of the missing $`c_2`$ term plus the Table III $`\gamma_2`$ error; no hidden contact term produces it | [`../code/G05/`](../code/G05/) |
| **S9, S10, S20** (T13-7b, T15-3, T23-4) | G05, G08, G11 | local $`\ln(aa')`$ line of B (152) = (165) = (174) = C (11) = (43): $`(\tfrac{11}4,\tfrac{11}2,-6,-\tfrac32)`$ | 0; the sector is $`\propto(D-4)`$ | The own inputs (57) + (72) give twice the print; with corrected inputs the line cancels, as the constant-metric Ward identity requires | [`../code/G08/`](../code/G08/) |
| **S11** (T15-4) | G03, G08 | B Table I (log part of the kinetic kernel) | $`0;\ 4/x;\ 0;\ -8\ln x`$, no $`\ln(aa')`$ entries | Printed/direct $`=53.4,\,-2.91,\,-28.7`$ at three points; its spurious $`\ln(aa')`$ kernel is copied into B Table VI and C Table II | [`../code/G03/`](../code/G03/) |
| **S12–S14** (T16-10–12) | G03 | B Tables XI–XX, kinetic row groups | ledger (T16) rows with header $`-C_C`$ | Printed groups fail under every reading (residuals 0.03–$`4\times10^2`$, ratios $`-344`$ to $`+300`$); ledger rows exact in 12/12 cases | [`../code/G03/`](../code/G03/) |
| **S24** (T24-4) | G06, G09 | B Table VI: row $`(aa')(a^2+a'^2)\nabla^2\square^2/H^2`$ missing | $`-\lambda/6`$ | Without it the $`H^0`$ kernel of Table VI violates Lorentz invariance (G06); locally it cancels row 11's non-counterterm contact term (G09) | [`../code/G06/`](../code/G06/) |
| **S26** (T18-1) | G04, G06, G07, G11 | $`\tilde\kappa`$ at the kinetic vertex, cross prefactor $`\tilde\kappa^2`$ | $`\kappa`$; cross part $`\propto\kappa\tilde\kappa\to\kappa^2/12`$ | Every cross object of B is $`1/12`$ of its value. Definition $`=\kappa\tilde\kappa\times`$ B (104) (G04); only $`\kappa\tilde\kappa`$ gives the flat kernel (G06); $`\lambda_{3K}=8(D-1)/(D-2)`$ (G07); unique weight fit (G11) | [`../code/G04/`](../code/G04/) |
| **S27, S28** (T19-2, T19-4) | G04, G08 | B (112) and Table II (log part of the cross kernel) | only $`16/x`$ in the $`(aa')(a^2+a'^2)H^2\nabla^2`$ row | Ledger Table II equals the direct log part exactly; printed $`12K_{\log}/T=-0.80,\,-2.89,\,-0.77`$ | [`../code/G04/`](../code/G04/) |
| **S29–S32, S36, S37** (T20-3, T20-4, T21-1, T21-2, T26-1, T26-2) | G04, G06 | B Tables XXI–XXXI (six of eight row groups) and Table X | ledger rows (R2); Table X: $`2\lambda`$, $`4\lambda+2\omega`$, $`-40\lambda+8\omega`$, $`48\lambda-24\omega`$, others 0 | Direct cross kernel $`-1536\kappa\tilde\kappa H^8(aa')^3(y+4)/((4\pi)^4y^4)`$; every printed Table X version fails pointwise and keeps a $`\ln(y/4)`$ component, also C's Table III after Erratum item 3 | [`../code/G04/`](../code/G04/) |
| **S38** (T27-1) | G06, G11 | B (165), (174): $`+(8(D-1)/(D-2))^2\,`$Table X | $`(D-2)/(8(D-1))\to\tfrac1{12}`$ in $`\kappa^2`$ units | Too large by 12 (literal) or 1728 (common unit); 24 or 3456 with B's printed row 1 | [`../code/G11/`](../code/G11/) |
| **S39** (T29-1) | G10, G12 | C (27): $`[\partial_t^2+3H\partial_t+k^2/a^2]\tilde u_1`$ | $`[\partial_t^2+H\partial_t+k^2/a^2]\tilde u_1`$ | A constant source has coefficient 1, not $`\tfrac13`$; exact Hankel mode slope $`-0.99955`$, $`-0.999995`$ (G12); Green's-function solution to $`2\times10^{-7}`$ (G10) | [`../code/G10/`](../code/G10/) |
| **S40** (T29-2) | G10, G12 | C (31): $`a\ln a\to a\ln a/(4H^2)-a/(4H^2)`$ | $`-5a/(16H^2)`$ for the printed operator | The only printed late-time rule that fails for its own operator | [`../code/G12/`](../code/G12/) |
| **S41, S42** (T31-3, T31-6) | G10 | C Tables IX, X: rows 7 (and 8) and Totals | from own inputs: IX Total $`11a/2`$, X Total $`192a`$ raw; corrected: 0 in C's format | Reproduced by an independent engine and transcription; the printed X Total's $`\ln a`$ coefficient differs from its own row sum by 128 | [`../code/G10/`](../code/G10/) |
| **B19**, Erratum item 2 (T29-3, T32-1) | G11, G12 | C (44), (56) = E (6), (58) = E (7) | the chain from C's own inputs | C's late-time step multiplies the **whole** first-order solution by $`-1`$, counterterm and constant alike; (58) inherits it. The (56) bracket is reproduced only with the reversed sign | [`../code/G11/`](../code/G11/) |
| C13 (T04-2) | G01, G02 | A (67): $`C_{1c}`$, $`C_{3c}`$ | $`2(D-1)^2/((D-3)(D-2))`$, $`-2(D-1)/((D-3)(D-2))`$ | none (the appendix used (60)); with the printed (67) the $`D=4`$ identity fails | [`../code/G02/`](../code/G02/) |
| C33, C8 (T13-1, T03-2) | G07 | B (17): $`-\tfrac i4\kappa^2`$; A (21) derivative placement | $`-\tfrac i2\kappa^2`$; T03-2 placement | none on printed results; $`-\tfrac i4`$ violates Weyl invariance at every $`D`$, the A (21) placement for $`D\neq4`$ | [`../code/G07/`](../code/G07/) |

**Erratum classification (G12).** Item 2 ((56), (58) → E (6), (7)) is erratum-wrong. Items 3 and 4 are confirmed (item 3 is
incomplete: C's Table III keeps the row errors inherited from B's Table X), and item 5 is the acknowledgment. Item 1
is mixed: right for $`d_1`$, $`d_5`$ (G06 confirms them against the flat limit), wrong for $`d_2`$–$`d_4`$, and without
consequence because the $`d_i`$ cancel against the counterterms.

## What was confirmed

- **The corrected chain, end to end.** Every ledger correction is individually necessary (leave-one-out in G01–G04), and the
  corrected rows, Totals and tables reproduce the directly computed kernel exactly in every representation (G02–G04, G11).
- **Absolute normalizations and signs.** The three formal prefactors (4, 1, 12) follow from four independent engines (G02, G04,
  G07, G11). B (22) is right as printed, in normalization and sign. All printed parts have the definition sign, KW07's overall-sign
  error is not inherited, and the relative sign of the 4-point and 3-point parts is $`+1`$ and is forced by the $`\ln(aa')`$
  Ward identity (G11).
- **Renormalizability.** The four counterterms of A (93)/(102), with the $`c_2`$ vertex written as $`H^2\partial^2`$, remove every
  divergence. No $`H^3a\partial_0`$ or $`\ln(aa')`$ remnant survives, and no counterterm-independent local term exists (G05, G09).
- **Paper A's local part.** The complete CC–CC 3-point local kernel at $`D=4`$ is $`\tfrac16V[P_2]+\tfrac13S_3-\tfrac29S_4`$
  (units $`i\kappa^2/16\pi^2`$), of counterterm form and independent of the booking (G09).
- **No double counting.** The nonlocal tables, read as distributions, carry contact terms that the papers' local tables do not
  contain; after pairing, all are of counterterm form or compensate exactly (G09).
- **What the papers got right.** The conformal 4-point term and the Feynman rules (G07, G08); A (124), B (153), (160), (166) up to
  the weight, and C (35) = E (1) through $`O(1)`$, against the flat $`d_1`$ (G06); Paper C's key integrals, Tables IV–VII, at their
  printed order (G10, where six remainder estimates are understated by one power of $`\ln a`$); C (54) is consistent with the
  full-$`k`$ solution (G12).

**Limitations.** The kernel tests (G01–G04, G08, G11) are pointwise at $`x\neq x'`$, typically three spacelike points and one
timelike point, in exact rationals at $`D=4,5`$; contact terms and finite local parts rest on G05, G09 and the sequential tasks.
The vanishing of the CC–CC kernel at $`D=4`$ is exact in a reduced form but follows from the definition only at sample points
(three independent code paths), and there is no analytic explanation of it in this gauge. Part of the $`\tfrac23`$ in the late-time
result was not re-derived independently. G12's all-$`a`$ identity is numerical at nine values of $`a`$. Gauge dependence was not
studied. G06 is blind to every $`O(H^2)`$ row error, and G07 does not probe the propagator or the tables.

## Code

All scripts use Python 3 with SymPy (1.14) and mpmath (1.3). Run them **one at a time** from their folder; each stored output is in
`expected_output/<script>.txt`. Each folder's README lists the files and the expected numbers.

| Folder | What it tests | Scripts (runtime) |
|---|---|---|
| [`../code/G01/`](../code/G01/) | Paper A's appendix as one pointwise identity, A (26) → Tables IX–XIX, $`D=4,5`$ | `check_engine.py` (3 s), `check_G01.py` (5 s) |
| [`../code/G02/`](../code/G02/) | A Table IV against the CC–CC kernel from the definition at $`D=4`$; inverse problem and rank | `check_engine.py` (35 s), `check_G02_direct.py` (3 s), `check_G02_tableIV.py` (2 min) |
| [`../code/G03/`](../code/G03/) | Paper B's kinetic part: Tables XI–XX (generic powers) and Table VI against the direct kernel | `check_engine.py` (10 s), `check_G03a.py` (2 s), `check_G03b.py` (2 s) |
| [`../code/G04/`](../code/G04/) | Paper B's cross part: Tables XXI–XXXI, Table X and Table II against the direct kernel | `check_engine.py` (15 s), `check_G04a.py` (**about 16 min**; stored output provided), `check_G04b.py` (4 s) |
| [`../code/G05/`](../code/G05/) | All divergences against the counterterm space; leftover poles; the 9/40 term; the $`\ln(aa')`$ line | `check_G05_basis.py` (3 s), `check_G05_kinetic.py` (5 s), `check_G05_collect.py` (70 s) |
| [`../code/G06/`](../code/G06/) | Independent flat-space self-mass; $`H^0`$ parts of all tables; $`d_1`$; cross weight | `check_G06a_flat.py` (16 s), `check_G06b_tables.py` (11 s), `check_G06c_ycalc.py` (32 s) |
| [`../code/G07/`](../code/G07/) | Weyl, gauge and mixed Ward identities for the 3-point and 4-point parts | `check_G07_formal.py` (7 s), `check_G07_pointwise.py` (25 s), `check_G07_vertices.py` (7 s), `check_G07_fourpoint.py` (1 s) |
| [`../code/G08/`](../code/G08/) | The complete $`\ln(aa')`$ sector, exactly in $`D`$, against every printed log term | `check_G08_vertex.py` (8 s), `check_G08_sector.py` (3.5 min), `check_G08_pointwise.py` (2 s), `check_G08_testfunction.py` (20 s), `check_G08_printed.py` (1 s) |
| [`../code/G09/`](../code/G09/) | Contact terms hidden in the external operators of the nonlocal tables | `check_G09_engine.py` (25 s), `check_G09_tables.py` (2 s), `check_G09_content.py` (3 s), `check_G09_rows.py` (8 s) |
| [`../code/G10/`](../code/G10/) | Paper C's late-time tables with an exact light-cone engine; (56) and Erratum (6) | `check_G10a_keyintegrals.py` (5 s), `check_G10b_resulttables.py` (1 s), `check_G10c_totals_56.py` (1 min) |
| [`../code/G11/`](../code/G11/) | Sign and normalization factor of every printed self-mass object; exact weight fit | `check_G11_direct.py` (1 s), `check_G11_assemblies.py` (1 s), `check_G11_ledger.py` (2 s) |
| [`../code/G12/`](../code/G12/) | Corrected self-mass → late-time mode function, full $`k`$, end to end; Erratum classification | `check_G12a_chain_local.py` (2 s), `check_G12b_fullk_source.py` (45 s), `check_G12c_endtoend.py` (12 s), `check_G12d_printed_erratum.py` (1 s) |

```bash
cd code/G02
python3 check_G02_direct.py | diff - expected_output/check_G02_direct.txt   # the CC-CC kernel is exactly 0
cd ../G11
python3 check_G11_assemblies.py | diff - expected_output/check_G11_assemblies.txt   # printed vs corrected assemblies
cd ../G12
python3 check_G12c_endtoend.py | diff - expected_output/check_G12c_endtoend.txt     # no secular growth, full k
```

## Full derivation

The goal, inputs, method, results, analysis, verdict and limits of each test are in the notes:
[`../notes/notes.pdf`](../notes/notes.pdf), chapter "Global tests, sign and normalization ledger and propagation of corrections"
(the twelve global tests). Sources: [`../notes/chapters/G01.tex`](../notes/chapters/G01.tex) to
[`../notes/chapters/G12.tex`](../notes/chapters/G12.tex).
