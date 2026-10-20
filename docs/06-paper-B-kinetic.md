# 6. Paper B: the kinetic–kinetic part

<sub>[Overview (README)](../README.md) · Full derivation: chapter "Paper B: the kinetic-kinetic part" of the [notes (PDF)](../notes/notes.pdf)</sub>

*Paper B*: S. Boran, E. O. Kahya, S. Park, Phys. Rev. D 96, 025001 (2017), arXiv:1704.05880 (audited version v3). This page covers the sequential tasks T13 to T17. Equation numbers such as (B.57) refer to Paper B; a prime, as in (B.57′), marks our corrected version.

## What this stage computes

In the rescaled frame the conformally coupled scalar couples to the graviton through two kinds of vertices: a *kinetic* one (derivatives of the scalar) and a *conformal* one (the $`\xi R\phi^2`$ term). The kinetic-kinetic part of the one-loop self-mass $`-iM^2(x;x')`$ is everything built from kinetic vertices only. It has a 4-point piece (one quartic vertex, a coincident graviton loop; T13) and a 3-point piece (two cubic vertices joined by a graviton and a scalar propagator). Paper B follows the organization of Kahya and Woodard's minimally coupled calculation (KW07) and splits the 3-point piece into three parts: **local** terms from the $`\delta`$ function hidden in $`\partial_0\partial_0' i\Delta_{\rm cf}`$ (T14), **logarithm** terms from the de Sitter-breaking $`k\ln(aa')`$ of the graviton's $`A`$-type propagator (T15), and **normal** terms, which Paper B reduces to ten external operators $`\alpha,\beta_2,\dots,\zeta`$ acting on coefficient functions listed row by row in Tables XI–XX (T16). The **Totals** of those tables (T17) are the nonlocal input to renormalization (Tables III–VI, next chapter).

In short: the building blocks are right. The vertices, the coincidence limits, the nine-term contraction (B.62) and the structure of every step agree with the definitions, and KW07's overall sign error is not inherited. What goes wrong is the bookkeeping of the conformal factor $`(aa')^{D/2-1}`$ of the rescaled frame. KW07 carried a factor $`(aa')^{D-2}`$ whose time derivatives cancel; here they do not cancel, and Paper B drops the terms they generate. The consequences are a wrong 4-point result (B.57), a wrong logarithm sector (B.72) and Table I, wrong rows in all three groups of Tables XI–XX, and new arithmetic errors in six of the ten Totals. Once the conformal-factor terms are kept, the whole kinetic $`\ln(aa')`$ sector cancels at $`D=4`$. Paper B prints non-zero $`\ln(aa')`$ terms in its final result.

```mermaid
%%{init: {"flowchart": {"htmlLabels": false, "padding": 18}}}%%
flowchart LR
  V["kinetic vertices<br/>(B.14), (B.21)"] --> F4["4-point<br/>(B.57) · T13"]
  V --> L3["3-point local<br/>(B.67) · T14"]
  V --> G3["3-point log<br/>(B.72), Table I · T15"]
  V --> N3["normal rows<br/>Tables XI–XX · T16"]
  N3 --> TT["Totals<br/>XI–XX · T17"]
```

Notation: $`k=\frac{H^{D-2}}{(4\pi)^{D/2}}\frac{\Gamma(D-1)}{\Gamma(D/2)}\to\frac{H^2}{8\pi^2}`$; $`\pi\cot(\pi D/2)=\frac{2}{D-4}+O(D-4)`$; $`\partial^2=a^2\square+(D-2)Ha\partial_0`$ (rescaled-frame d'Alembertian acting on $`\delta^D`$); $`L=\ln(aa')`$; $`n_0=\frac D2-1`$, $`m=\frac{D(D-2)}{4}`$. All results use the definition sign of $`-iM^2`$.

## Key steps

**1. The 4-point part (T13).** The quartic vertex (B.17) contracted with the coincident graviton propagator gives, after the identity (B.54) is used to move $`\ln a`$ through the derivatives, exactly in $`D`$:

```math
-iM^2_{\rm K4pt}=i\kappa^2k\Big\{\tfrac{D(D-1)}{4}\big[\pi\cot(\tfrac{\pi D}{2})-L\big]\partial^2-D\big[\pi\cot(\tfrac{\pi D}{2})-L\big]\nabla^2-\tfrac{D(D-1)}{4}H^2a^2\Big\}\delta^D(x-x')+O(D-4).
```

At $`D=4`$ the brackets are $`3,\,6,\,-4`$ for $`H^2a^2\square,\ H^3a\partial_0,\ H^2\nabla^2`$ and $`-3`$ for $`H^4a^2`$ (units $`i\kappa^2k/H^2`$). The kernel is symmetric under $`x\leftrightarrow x'`$, and its poles have exactly the form removed by the corrected $`c_2`$ and $`c_4`$ counterterms. The step that Paper B gets wrong is the second line of (B.54); the correct form is

```math
\partial^\mu\big[\ln a\,\partial_\mu\delta^D(x-x')\big]=\tfrac12\ln(aa')\,\partial^2\delta^D(x-x')+\tfrac12H^2a^2\,\delta^D(x-x').
```

**2. The 3-point local part (T14).** Only the inner $`\delta`$ of $`\partial_0\partial_0' i\Delta_{\rm cf}`$ counts as local in KW07's organization. It sets the outer propagators to their coincidence limits and gives, exactly in $`D`$,

```math
-iM^2_{\rm 3ptK,loc}=i\kappa^2k\Big\{X\,\partial_0^2+\tfrac{1}{D-2}\nabla^2\Big\}\delta^D(x-x'),\qquad X=C_A\,\pi\cot(\tfrac{\pi D}{2})+\tfrac{2}{(D-3)^2}.
```

Its $`\square`$, $`\partial_0`$ and $`\nabla^2`$ coefficients agree with (B.64)–(B.67). The extra $`H^4a^2`$ terms printed there do not belong to it.

**3. The logarithm part (T15).** The $`k\ln(aa')`$ piece of the outer propagator, worked out with the propagator equation and exact decompositions of the four structures, gives at $`D=4`$

```math
-iM^2_{\rm 3ptK,log}=\kappa^2\frac{H^2}{8\pi^2}\Big\{2H^2(aa')^2\nabla^2F-(aa')\nabla^4I[F]\Big\}+i\kappa^2\frac{H^2}{8\pi^2}\Big\{L\big[3a^2\square+6Ha\partial_0-4\nabla^2\big]+3H^2a^2\Big\}\delta^4(x-x'),
```

with $`F=\frac{H^2}{16\pi^2}\frac4y`$ and $`I[F]=\int^y\!dy'\,F`$. There is no nonlocal $`\ln(aa')`$ term.

**4. The kinetic $`\ln(aa')`$ sector cancels.** Adding the $`L`$ and $`H^2a^2`$ local terms of steps 1 and 3 gives, exactly in $`D`$,

```math
-\frac{(D-4)(D+1)}{4(D-3)}\,i\kappa^2k\Big\{(D-1)\big[L\,\partial^2+H^2a^2\big]-4L\,\nabla^2\Big\}\delta^D(x-x')\;\xrightarrow{D\to4}\;0 .
```

This is the same cancellation as in KW07, and a constant-metric Ward identity explains it ([G05](../code/G05/)). The kinetic $`\ln(aa')`$ lines of B (152), (165), (174) and of Paper C must therefore be zero.

**5. The normal parts and their Totals (T16, T17).** Every one of the nine terms of (B.62) reduces to the external operators,

```math
-iM^2_{\rm 3ptK}\Big\vert_{\rm normal}=+\kappa^2\sum_X X\big[f_X(y)\big],\qquad f_X=C_A f_{X(A)}+f_{X(A)}\Big\vert_{C_A^{-1}}+f_{X(B)}-C_C\,f_{X(C)} .
```

The derived rows reproduce brute-force differentiation of (B.62) exactly (symbolically in general $`D`$, and pointwise at $`D=4,5`$). The terms Paper B misses come from the rescaled-frame identity

```math
\partial^2\big[a^{n_0}g\big]=a^{D/2+1}\big(\square-mH^2\big)g ,
```

whose mass term $`m`$ and the commutation terms of $`(aa')^{n_0}`$ through $`\partial_0\partial_0'`$ have no counterpart in KW07. T17 then evaluates the ten Totals from the corrected rows, exactly in $`D`$, and compares them with the printed ones.

## The errors found here

The IDs refer to the canonical list of findings (the "Summary of findings" chapter of the [notes](../notes/notes.pdf)). S = substantive, B = absorbable by a counterterm, C = typo or statement-level, K = convention. Units: "$`k/H^2`$" means $`i\kappa^2k/H^2`$ times the listed operator acting on $`\delta^D`$; $`U=H^{2D-4}\pi^{-D}\Gamma(D/2-1)^2`$ for the Totals.

### Substantive and absorbable

| ID | Where | Printed | Corrected | Effect | Code |
|---|---|---|---|---|---|
| S7 | (B.53), finite $`\ln a`$ part | $`\eta`$ in place of $`\bar\eta`$ in the $`A`$ part: $`[\frac{D(D-1)}{4}-D]\,\partial^\mu[\ln a\,\partial_\mu]\delta^D`$ | $`\frac{D(D-1)}{4}\partial^\mu[\ln a\,\partial_\mu]\delta^D-D\ln a\,\nabla^2\delta^D`$ | Difference is not of counterterm form; reaches later results only through (B.57), which (B.57′) supersedes | [T13](../code/T13/) |
| S8 | (B.57), poles | residues $`-1,\,2,\,1`$ (units $`k/H^2`$) with powers $`a^{D/2}`$, $`a^{D/2-1}`$; not $`x\leftrightarrow x'`$ symmetric | $`\pi\cot\{\frac{D(D-1)}{4}H^2\partial^2-DH^2\nabla^2\}`$: residues $`3,\,6,\,-4`$ | As printed no local counterterm cancels it; with (B.57′) the counterterms $`c_2`$, $`c_4`$ remove all kinetic 4-point poles; Paper B's $`d_2`$, $`d_4`$ must be rebuilt | [T13](../code/T13/), [G05](../code/G05/) |
| S9 | (B.54) line 2; (B.57), finite part | (B.54) not symmetric; (B.57) $`L`$ coefficients $`-\frac14,\,-\frac12,\,-\frac12`$ plus a constant $`-\frac12H^3a\partial_0`$ | (B.54′) above; (B.57) $`L`$ coefficients $`-3,\,-6,\,+4`$ (units $`k/H^2`$), no constant $`H^3a\partial_0`$ | With S10 the kinetic $`\ln(aa')`$ sector vanishes at $`D=4`$; the spurious $`-\frac12`$ inside Paper B's $`d_3`$ constant $`-\frac92`$ must be dropped | [T13](../code/T13/), [G08](../code/G08/) |
| S10 | (B.69)–(B.72), $`\ln(aa')`$ terms | nonlocal $`\ln(aa')`$ terms; $`(aa')^3H^4`$ and $`(aa')(a^2+a'^2)H^2\nabla^2`$ structures; local $`L\nabla^2`$ coefficient $`-1`$; spurious $`-6LH^2a^2`$ | (B.72′) above: no nonlocal $`\ln(aa')`$; local $`L\nabla^2`$ coefficient $`-4`$ | Origins: (B.69) drops the regular part of $`\partial_0\partial_0'G`$; (B.70)–(B.71) drop a non-$`\delta`$ part and flip a sign. The kinetic $`\ln(aa')`$ lines of B (152), (165), (174) and of Paper C must be 0 | [T15](../code/T15/), [G03](../code/G03/), [G05](../code/G05/) |
| S11 | Table I | $`(aa')^3H^4`$: $`-\frac{48}{x}-\frac{30L}{x}`$; $`(aa')^2H^2\nabla^2`$: $`12\ln x-\frac{10}{x}+L[\dots]`$; $`(aa')(a^2+a'^2)H^2\nabla^2`$: $`-\frac6x+\frac{12L}{x}`$; $`(aa')\nabla^4`$: $`-\ln x+L[\dots]`$ | $`0`$; $`\frac4x`$; $`0`$; $`-8\ln x`$; no $`\ln(aa')`$ entries | Inherits S10 and evaluates (B.72) with $`d/dx`$, $`\int dx`$ while keeping explicit $`y`$; copied into Table VI rows 4, 9, 12, 14 and Paper C Table II | [T15](../code/T15/), [G03](../code/G03/) |
| S12 | Tables XI–XX, term-2 rows and $`f(C)`$ rows | printed rows | derived rows (T16, Step 10), e.g. $`f_\alpha=G`$; printed = derived minus commutation terms minus conformal-mass terms, plus one slip per row | Feeds every Total of XI–XX, Tables III–VI, Paper B's $`d_i`$ and Paper C Table II | [T16](../code/T16/), [G03](../code/G03/) |
| S13 | Tables XVI–XX, $`C_A^{-1}`$ part | $`\epsilon_1,\epsilon_3,\zeta`$ entries without $`n_0`$ terms | add $`n_0(D-1)G_A`$ to $`\epsilon_1`$, $`n_0yG_A'`$ to $`\epsilon_3`$, $`-\frac{n_0}{2}I[G_A]`$ to $`\zeta`$ | The missing terms come from $`-n_0H(a\partial_0+a'\partial_0')G`$, which vanishes only for KW07's $`(aa')^{D-2}`$; effect as S12 | [T16](../code/T16/) |
| S14 | Tables XVII–XX, $`f(B)`$ rows $`\epsilon_1,\epsilon_2,\epsilon_3,\zeta`$ | printed rows | printed − derived = explicit $`n_0`$ terms (not a null combination) | As S12 | [T16](../code/T16/) |
| S15 | Table XII ($`\beta_2`$) Total, $`(1/y)^{D-2}`$ | $`+\frac{1}{64}U`$ at $`D=4`$ | $`-\frac{3}{64}U`$ at $`D=4`$ (exact in $`D`$ in T17) | The print is $`-1`$ times the Total of its own rows; enters Table III and Table VI | [T17](../code/T17/) |
| S16 | Table XIII ($`\gamma_1`$) Total | both coefficients | $`\frac56`$ and $`-\frac{145}{96}`$ ($`U`$, $`D=4`$) | Matches no version of the rows; also leaves the $`\frac14`$ vs $`\frac12`$ of C47 undecidable | [T17](../code/T17/) |
| S17 | Tables XIV, XV, XVII ($`\gamma_2,\gamma_3,\epsilon_1`$) Totals, $`(1/y)^{D-2}`$ | $`\frac58,\ -\frac{25}{32},\ -\frac{1}{24}`$ ($`U`$, $`D=4`$) | $`\frac{3}{32},\ 0,\ -\frac{1}{48}`$ | Matches no version of the rows; as S15 | [T17](../code/T17/) |
| S18 | Table XIX ($`\epsilon_3`$) Total | $`-\frac{(D-2)^2}{64}U(1/y)^{D-1}-\frac{5H^4}{384\pi^4y}`$, no $`(1/y)^{D-2}`$ | $`(1/y)^{D-1}`$: 0; $`(1/y)^{D-2}`$: $`\frac{7}{96}U`$ at $`D=4`$; finite $`\frac{5}{192}\frac{H^4}{\pi^4y}`$ | A pointwise error, independent of the representation: the $`(1/y)^{D-1}`$ term puts a $`y^{-5}`$ term into the kernel that the true kernel lacks | [T17](../code/T17/) |
| S19 | finite $`1/y`$ parts of Totals XI–XX | ten constants, no $`\ln(y/4)/y`$ | $`[c+l\ln(y/4)]/y`$, with $`\ln(y/4)/y`$ terms for $`\alpha,\gamma_1,\delta,\epsilon_2`$; $`\zeta`$: $`c=-\frac{1}{96}`$ (printed $`-\frac{1}{48}`$) | No finite-part prescription reproduces the print; the $`\zeta`$ constant is wrong pointwise; feeds Table VI and Paper C | [T17](../code/T17/) |
| B2 | (B.52) line 3, finite part | coefficient 1 of $`\bar\eta^{\rho\sigma}`$ | 2 (trace identity) | If used, a finite $`\nabla^2\delta^4`$ term of $`c_4`$ form | [T13](../code/T13/) |
| B3 | (B.53), poles | $`\eta`$ in place of $`\bar\eta`$ (same slip as S7) | $`\pi\cot\{\frac{D(D-1)}{4}\partial^2-D\nabla^2\}`$ | Absorbed by $`c_2`$ (corrected vertex) and $`c_4`$; superseded by (B.57′) | [T13](../code/T13/) |
| B4 | (B.53), finite $`\partial_0^2`$ term | $`-i\kappa^2\frac{H^2}{16\pi^2}\partial_0^2\delta^4`$ | absent ($`O(D-4)`$) | Counterterm form; two possible slip mechanisms remain open | [T13](../code/T13/) |
| B5 | (B.57), $`H^4a^2`$ | absent | $`-\frac{D(D-1)}{4}H^4a^2`$ (units $`k/H^2`$) | Absorbed by $`c_3`$; affects only the $`d_3`$ bookkeeping | [T13](../code/T13/), [G05](../code/G05/) |
| B6 | (B.64), (B.66), (B.67), extra $`H^4a^2`$ | non-zero $`H^4a^2`$ terms | 0 | Double counting: these are $`\delta`$ terms of outer derivatives that the normal parts (B.77), (B.82) contain again; absorbed by $`c_3`$; enter $`d_3`$ (B.155) | [T14](../code/T14/), [G05](../code/G05/) |
| B7 | combination of (B.64)–(B.67) with the Totals | adds the full inner-$`\delta`$ local part | add only $`i\kappa^2k\{2mXH^2a^2+\frac{\nabla^2}{D-2}\}\delta^D`$ | The rows already contain the inner $`\delta`$; all of counterterm form | [T16](../code/T16/) |

### Typos, statements and conventions

None of these changes a result: in each case the paper's later equations use the right form.

| ID | Where | Printed | Corrected | Code |
|---|---|---|---|---|
| C33 | (B.17), third coefficient | $`-\frac i4\kappa^2`$ | $`-\frac i2\kappa^2`$ (also forced by Weyl invariance, [G07](../code/G07/)) | [T13](../code/T13/) |
| C34 | (B.17), (B.52) line 4 | index slips; arguments $`(x;x')`$ | correct indices; coincident $`(x;x)`$ | [T13](../code/T13/) |
| C35 | (B.64), (B.67) | powers $`a^{D/2}`$, $`a^{D/2-1}`$ | $`a^2`$, $`a`$ | [T14](../code/T14/) |
| C36 | (B.66), first term | $`-4H^2a^2\square`$ | $`-4a^2\square`$ | [T14](../code/T14/) |
| C37 | text below (B.22) | "dividing by $`(aa')^{D-2}`$"; "minimally conformally coupled" | $`(aa')^{D-2}\to1`$ with $`i\Delta_A\to i\Delta_{\rm cf}`$; "minimally coupled" | [T14](../code/T14/) |
| C12 | Paper A p. 18 and text before A (30) (same root as T14-6) | KW07's results are the kinetic part of the CC scalar | they are not: the kinetic/conformal split depends on the frame | [T14](../code/T14/) |
| C38 | (B.80), third term | $`\partial_i'F`$ | $`\partial_iF`$ | [T16](../code/T16/) |
| C39 | (B.82), left side | $`+\kappa^2C_C`$ | $`-\kappa^2C_C`$ | [T16](../code/T16/) |
| C40 | (B.83), first term | no $`H^2`$ | $`H^2`$ restored | [T16](../code/T16/) |
| C41 | (B.87) | $`I[F'A']`$ | $`I[f'A']`$ | [T16](../code/T16/) |
| C42 | (B.102), $`\gamma_2`$ | $`y[B'F']'`$ | $`y[B'F']`$ | [T16](../code/T16/) |
| C43 | (B.103), overall sign | $`-\kappa^2`$ | $`+\kappa^2`$ | [T16](../code/T16/) |
| C44 | headers of Tables XI–XX | $`+C_C f(C)`$ | $`-C_C f(C)`$ (the Totals use $`-C_C`$) | [T16](../code/T16/), [T17](../code/T17/) |
| C45 | Table XI | $`2I^2[AF'']`$, $`2I^2[CF'']`$ | coefficient 1 | [T16](../code/T16/) |
| C46 | Tables XII, XIV, XVIII, XIX | row labels and glyphs ($`f_{\beta_2}(A)`$ for the $`B`$ term, $`(aa')^{D2}`$, $`y[BF]`$, XIX $`C`$ row) | $`f_{\beta_2}(B)`$, $`(aa')^{D/2}`$, $`y[BF']`$, $`C`$ letters | [T16](../code/T16/) |
| C47 | Table XIII, $`f_{\gamma_1}(B)`$ | factor $`\frac14`$ | $`\frac12`$ as in (B.102) (typo by default; S16 makes it undecidable) | [T16](../code/T16/) |
| K9 | (B.62), first term | $`\partial_i\partial_i'[\dots\partial_i\partial_i'\dots]`$ | read as $`\nabla\cdot\nabla'[\dots\nabla\cdot\nabla'\dots]`$, as (B.68), (B.101) use it | [T14](../code/T14/) |

## What was confirmed

- **Vertices and signs.** The kinetic vertices (B.14), (B.21), the sign pattern of (B.17), and (B.22) exactly (normalization and sign). (B.22) equals KW07's (I.46) term by term with $`(aa')^{D-2}\to1`$ and $`i\Delta_A\to i\Delta_{\rm cf}`$. KW07's overall sign error is not inherited.
- **Coincidence limits and contractions.** (B.49)–(B.51), identical to KW07 (I.34)–(I.36); (B.52) lines 1, 2 and 4 (KW07's slip in the finite part of line 4 is not inherited); (B.54) line 1, (B.55), (B.56).
- **3-point setup and local part.** All nine terms of (B.62) and (B.63), in the definition sign; the prototype (B.61); the $`\square`$, $`\partial_0`$ and $`\nabla^2`$ coefficients of (B.64)–(B.67) with finite parts 2, 4, $`\frac52`$ (KW07's (I.59) slip is not inherited); (B.65).
- **Logarithm part.** (B.68), (B.73), (B.74), (B.75), and the claim that $`D=4`$ may be set from the start. The printed (B.72) is the correct sum of the printed (B.68)–(B.71); the errors are in the inputs (B.69)–(B.71).
- **Normal parts.** (B.76)–(B.79), (B.81), (B.84)–(B.86), (B.88), (B.89), (B.101), and the operator definitions (B.90)–(B.100), which agree with Paper A's (80)–(90) times $`(aa')^{D/2-1}`$. Some single entries are right: the $`f(B)`$ rows $`\beta_2,\gamma_2,\gamma_3,\delta`$, the $`C_A^{-1}`$ entries $`\delta,\epsilon_2`$ and the term-2 rows $`\alpha,\delta,\epsilon_3`$ (once the commutation and mass terms are removed).
- **Totals.** $`\alpha`$ (XI), $`\delta`$ (XVI) and $`\zeta`$ (XX): both divergent coefficients, exact in $`D`$; the $`(1/y)^{D-1}`$ coefficients of $`\beta_2`$ (XII) and $`\epsilon_1`$ (XVII); no Total has a $`(1/y)^D`$ term, as printed.

Limits of the checks: the pointwise tests of the rows fix $`\sum_X X[f_X]`$ only away from $`x=x'`$; the $`\delta`$ content was fixed separately from the constant parts of the propagators. S15–S17 and most of S19 are shown by exact comparison with the Totals of the rows. Their effect on the kernel enters through Paper B's per-operator localization and cannot be tested pointwise from printed data alone. S18 and the $`\zeta`$ part of S19 are proven pointwise.

## Code

Each folder has a README that lists every script with what it checks, its method and its runtime. Stored outputs are in `expected_output/<script>.txt`. Please run **one script at a time**.

| Folder | What it checks | Run |
|---|---|---|
| [`code/T13/`](../code/T13/) | The kinetic 4-point part: vertex (B.17) by an Euler–Lagrange route, coincidence limits, the four contractions (B.52) by explicit components, the identity (B.54), the kernel (B.57′) exact in $`D`$, its symmetry, the counterterm test; `check_10_sequential.py` is an independent re-derivation that shares no code | `python3 run_all.py` (about 40 s) |
| [`code/T14/`](../code/T14/) | The kinetic 3-point setup: (B.22) from the vertex, the nine terms (B.62) by explicit index sums for $`D=4,\dots,9`$, the local parts (B.64′)–(B.67′) with an exact $`\delta`$ engine, the origin of the extra $`H^4a^2`$ terms, the $`\delta`$ content of all nine terms | `python3 run_all.py` (about 50 s) |
| [`code/T15/`](../code/T15/) | The logarithm terms: exact decompositions for an arbitrary $`G`$, the local term with a nascent $`\delta`$, (B.73)–(B.74), pointwise brute force of terms 1–4 against derived and printed (B.68)–(B.72) and Table I, the diagnosis of (B.70), the cancellation of the kinetic $`\ln(aa')`$ sector | `python3 run_all.py` (about 20 s) |
| [`code/T16/`](../code/T16/) | The rows of Tables XI–XX: an independent brute-force reference in canonical form, the derived rows, exact general-$`D`$ comparison, a pointwise test at $`D=4,5`$, identification of the printed term-2 rows (`diag_term2.py`), the $`\delta`$ content | `python3 run_all.py` (about 3 min) |
| [`code/T17/`](../code/T17/) | The Totals: corrected Totals exact in $`D`$ from the T16 rows, a port check against the T16 code, which rows the printed Totals came from, the representation-independent $`D=4`$ test, finite-part prescriptions | `python3 derived.py`, then `check_port.py`, `diagnose_groups.py`, `compare_seq.py`, `check_D4_seq.py`, `check_canon_D4.py` one by one (15–60 s each) |

```bash
cd code/T15
python3 run_all.py                                        # all scripts, one after the other
python3 check_pointwise.py | diff - expected_output/check_pointwise.txt   # one script against its stored output
```

Related global tests: [`code/G03/`](../code/G03/) (pointwise test of Table I and of the row groups of Tables XI–XX), [`code/G05/`](../code/G05/) (constant-metric Ward identity behind the $`\ln(aa')`$ cancellation, and $`\langle Q^{\mu\nu}\rangle`$ by explicit components), [`code/G07/`](../code/G07/) (Weyl invariance of the 4-point vertex), [`code/G08/`](../code/G08/) (the complete $`\ln(aa')`$ sector by brute force).

## Full derivation

See the chapter "Paper B: the kinetic-kinetic part (4-point, local, logarithm and normal terms; Tables I, XI–XX)" of the [derivation notes (PDF)](../notes/notes.pdf), sections T13–T17 (sources: [`notes/chapters/T13.tex`](../notes/chapters/T13.tex) to [`T17.tex`](../notes/chapters/T17.tex)). It contains every step at general $`D`$, the index bookkeeping, the comparison tables, the verdicts, and the calculation records.
