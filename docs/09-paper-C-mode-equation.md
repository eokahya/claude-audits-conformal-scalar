# 9. Paper C: renormalized input and the Schwinger–Keldysh mode equation (operator H∂t)

<sub>[Overview (README)](../README.md)</sub>

*Tasks T28 and T29 of the audit of Papers A, B and C (S. Boran, E. O. Kahya, S. Park, Phys. Rev. D 90, 124054 (2014);
Phys. Rev. D 96, 025001 (2017); Phys. Rev. D 96, 105003 (2017), with Erratum Phys. Rev. D 98, 029903(E) (2018)).
Paper C is read in its arXiv v3 (1708.01831v3), which already contains every Erratum change.*

## What this stage computes

Paper C does two things before it reaches its late-time result. First, it combines the conformal–conformal part of Paper A
with the kinetic and cross parts of Paper B into one regulated self-mass (C (34)). It lists the divergent coefficients
$`d_1`$–$`d_5`$ (C (35)–(39), the same as Erratum (1)–(5)), cancels them with counterterms (C (40)–(42)), and writes the renormalized
self-mass (C (43) = C (11)) together with its three nonlocal tables (Tables I–III). Second, it puts this self-mass into the
Schwinger–Keldysh (SK) equation for the rescaled mode $`\tilde u=a\,u`$. It converts that equation from conformal time to
physical time (C (27)) and writes the late-time solutions for the sources that appear (C (28)–(33)). It then solves the equation
for the local part of the self-mass (C (44)). The SK set-up is right. The renormalization step is right in structure, and every wrong
value it carries was already wrong in Paper A or B. The one new substantive error sits in a single line: the friction term of the
physical-time operator. Converting $`\partial_\eta=a\,\partial_t`$ gives $`H\partial_t`$. Paper C prints $`3H\partial_t`$, which is the operator of the
minimally coupled field in the *physical* frame (Kahya–Woodard 2008). Every late-time rule built on it is off, and so is Paper C's
nonlocal result (56) (next page). The local correction (44) is, at the end, a de Sitter mass shift whose size is set
by a free counterterm.

```mermaid
%%{init: {"flowchart": {"htmlLabels": false, "padding": 18}}}%%
flowchart LR
  A["Paper A<br/>CC-CC part"] --> R["C (34)-(43)<br/>renormalized<br/>self-mass"]
  B["Paper B<br/>kinetic + cross"] --> R
  R --> S["SK equation<br/>C (20), (26)"]
  S --> O["C (27)<br/>operator H d_t<br/>(printed 3H d_t)"]
  O --> L["local part<br/>C (44)"]
  O --> N["nonlocal part<br/>C (56): next stage"]
```

## Key steps

**1. Renormalized self-mass (T28).** Paper C's rule $`d_i^{C}=-d_i^{A}+d_i^{K}+\tfrac{8(D-1)}{D-2}\,d_i^{X}`$ is right. With the corrected
inputs of the earlier stages the residues of $`d_1,\dots,d_6`$ are $`(-\tfrac13,\ \tfrac{23}3,\ 0,\ -\tfrac{38}3,\ -\tfrac43,\ \tfrac{50}3)`$
($`d_6`$ is missing from C (34)). The counterterms $`c_i=-d_i+\Delta c_i`$ cancel the $`d_i`$ exactly. So the $`d_i`$ cannot reach any
late-time result. At $`D=4`$ the renormalized local part is the four-parameter $`\Delta c`$ family plus the 4-point constant:

```math
-i\tilde M^2_{\rm ren,\,loc}=i\kappa^2a^2\Big(\Delta c_1\big[\Box^2+2H^2\Box+4\tfrac{H}{a}\partial_0\Box\big]+\Delta c_2\big[H^2\Box+2\tfrac{H^3}{a}\partial_0\big]+\Delta c_3H^4+\Delta c_4\tfrac{H^2}{a^2}\nabla^2+\tfrac{2H^4}{(4\pi)^2}\Big)\delta^4(x-x').
```

There is no $`\tfrac{9}{40}`$ term and no $`\ln(aa')`$ term. At $`x\neq x'`$ the nonlocal part (corrected Tables I′ = 0, II′, III′ with weight $`\tfrac1{12}`$) is

```math
-\frac{\kappa^2H^8}{(4\pi)^4}\Big[\frac{512\,(aa')^3}{y^3}+\frac{512\,(aa')^3}{y^4}+\frac{1920\,(aa')^2(a-a')^2}{y^4}\Big].
```

Paper C's printed tables give instead a kernel with $`\ln(aa')`$ and $`\ln y`$ terms. All of that difference is inherited.

**2. The SK set-up and the conformal-time equation (T29).** The polarities of C (15)–(18) follow from the Wightman function. With the
complete rule ($`-i\tilde M^2_{+-}`$ is minus the nonlocal part of $`-i\tilde M^2_{++}`$ at $`y_{+-}`$, with no local terms) the retarded kernel
is real and causal. The tree mode is $`\tilde u_0=e^{-ik\eta}/\sqrt{2k}`$, and C (26) is confirmed.

**3. Physical time: the operator.** From $`dt=a\,d\eta`$, $`\partial_\eta^2=a^2(\partial_t^2+H\partial_t)`$ exactly, so

```math
\Big[\partial_t^2+H\partial_t+\frac{k^2}{a^2}\Big]\tilde u_1=-\frac{1}{a^2}\int_{\eta_i}^{0}\!d\eta'\,\tilde u_0(\eta',k)\int\! d^3x'\,\tilde M_1^2(x;x')\,e^{i\vec k\cdot(\vec x\,'-\vec x)} .
```

The prefactor $`-1/a^2`$ agrees with C (27); the friction term does not ($`3H`$ printed). Three independent checks show $`3H`$ is wrong:
(i) the printed operator does not annihilate the tree mode, since it leaves $`2H\partial_t\tilde u_0=-2ikH\tilde u_0/a`$; (ii) the frame map
$`\tilde u=a\,u`$ gives

```math
\Big[\partial_t^2+H\partial_t+\frac{k^2}{a^2}\Big](a\,u)=a\Big[\partial_t^2+3H\partial_t+2H^2+\frac{k^2}{a^2}\Big]u ,
```

so $`3H\partial_t`$ belongs to the physical field $`u`$ and needs the term $`\xi R=2H^2`$ there; applied to $`\tilde u`$ it matches neither frame;
(iii) the exact massive solution (step 5) needs coefficient 1, not $`\tfrac13`$.

**4. Late-time rules.** For $`\partial_t^2+cH\partial_t`$ and a source $`a^nQ(\ln a)`$ one solves
$`(n^2+cn)Q+(2n+c)Q'+Q''=\text{source}/H^2`$. With the correct $`c=1`$ the source $`1/a`$ is resonant, and the rules change:

| source | correct operator ($`c=1`$) | printed operator ($`c=3`$) | printed in C |
|---|---|---|---|
| $`a`$ (28) | $`a/(2H^2)`$ | $`a/(4H^2)`$ | $`a/(4H^2)`$ |
| $`1`$ (29) | $`\ln a/H^2`$ | $`\ln a/(3H^2)`$ | $`\ln a/(3H^2)`$ |
| $`1/a`$ (30) | $`-\ln a/(H^2a)`$ | $`-1/(2H^2a)`$ | $`-1/(2H^2a)`$ |
| $`a\ln a`$ (31) | $`a\ln a/(2H^2)-3a/(4H^2)`$ | $`a\ln a/(4H^2)-5a/(16H^2)`$ | $`a\ln a/(4H^2)-a/(4H^2)`$ |
| $`\ln a`$ (32) | $`\ln^2a/(2H^2)-\ln a/H^2`$ | $`\ln^2a/(6H^2)-\ln a/(9H^2)`$ | $`\ln^2a/(6H^2)-\ln a/(9H^2)`$ |
| $`\ln a/a`$ (33) | $`-\ln^2a/(2H^2a)-\ln a/(H^2a)`$ | $`-\ln a/(2H^2a)-1/(4H^2a)`$ | $`-\ln a/(2H^2a)-1/(4H^2a)`$ |

All entries are up to homogeneous terms. C (28)–(30), (32), (33) are right for the printed operator. C (31) is wrong even for it:
the printed rule solves the source $`a\ln a+a/4`$.

**5. The local correction (C (44)).** Acting on the tree mode, the corrected local self-mass gives the source $`\tilde Q\,\tilde u_0`$ with

```math
\tilde Q=H^4\Big[\Delta c_3+\frac{2}{(4\pi)^2}\Big]+\frac{k^2H^2}{a^2}\big[8\Delta c_1-\Delta c_4\big],
\qquad
\tilde u_{\rm local}\sim\frac{1}{\sqrt{2k}}\Big\{1+\frac{\kappa^2H^2}{2^4\pi^2}\big(16\pi^2\Delta c_3+2\big)\ln a\Big\}.
```

The $`\Delta c_2`$ vertex annihilates the on-shell tree mode, and the $`\Delta c_1`$, $`\Delta c_4`$ terms fall. The only non-falling piece is a
constant $`H^4a^2`$ term, i.e. a mass term. Then the exact mode is $`\tilde u\propto\sqrt{-\eta}\,H^{(1)}_\nu(-k\eta)`$ with $`\nu=\sqrt{1/4+\mu}`$,
$`\mu=\kappa^2H^2[\Delta c_3+2/(4\pi)^2]`$. So $`\tilde u\propto a^{\nu-1/2}=1+\mu\ln a+\dots`$, a de Sitter-invariant mass shift whose size is the free
$`\Delta c_3`$. In this split the nonlocal part supplies $`-\tfrac{2489}{60}\ln a`$ more (next stage). Only the total,
$`(16\pi^2c_3+\tfrac23)\ln a`$, is independent of how the self-mass is split.

## The errors found here

IDs are those of the canonical list of findings (S = substantive, B = absorbable into counterterms, C = typographical, E = Erratum item).

| ID | Where | Printed | Corrected | Effect | Code |
|---|---|---|---|---|---|
| **S39** (T29-1) | C (27) | operator $`\partial_t^2+3H\partial_t+k^2/a^2`$ | $`\partial_t^2+H\partial_t+k^2/a^2`$ (prefactor $`-1/a^2`$ right) | substantive: all late-time rules (28)–(33) change; a constant source has coefficient 1, not $`\tfrac13`$; enters C (56), (58) | [`T29`](../code/T29/) |
| **S40** (T29-2) | C (31) | $`a\ln a\to a\ln a/(4H^2)-a/(4H^2)`$ | $`-5a/(16H^2)`$ for the printed operator; $`a\ln a/(2H^2)-3a/(4H^2)`$ for the correct one | substantive: enters the $`a`$ coefficient of C (56); superseded by S39 | [`T29`](../code/T29/) |
| **B19** (T29-3) | C (44), text after (56), local term of (58) | $`1-\frac{\kappa^2H^2}{2^4\pi^2}(\Delta c_4-\tfrac34)\ln a`$ | $`1+\frac{\kappa^2H^2}{2^4\pi^2}(16\pi^2\Delta c_3+2)\ln a`$ | absorbable: wrong counterterm ($`\Delta c_4`$ falls like $`k^2/a^2`$), reversed sign; the $`-\tfrac34`$ is inherited (S9, S10, S20). Same family $`\{1+C\kappa^2H^2\ln a\}`$, $`C`$ arbitrary | [`T29`](../code/T29/) |
| E item 1, $`d_2`$ (T28-2) | C (36) = Erratum (2) | $`[-\tfrac{70}9;\,-\tfrac{57749}{2160};\,-\tfrac{98}9]`$ | $`[\tfrac{23}3;\,\tfrac{4487}{180};\,-\tfrac{23}6]`$ | Erratum value wrong; new slips: cross weight $`4(D-1)`$, kinetic $`\gamma`$ sign; no consequence | [`T28`](../code/T28/) |
| E item 1, $`d_3`$ (T28-3) | C (37) = Erratum (3) | $`[-\tfrac{563}{80};\,-\tfrac{64621}{3600};\,\tfrac{2163}{80}]`$ | $`[0;\,\tfrac{803}{20};\,0]`$ | Erratum value wrong; rational part halved; no consequence | [`T28`](../code/T28/) |
| E item 1, $`d_4`$ (T28-4) | C (38) = Erratum (4) | $`[\tfrac{4120}9;\,-\tfrac{42091}{540};\,-\tfrac{2327}9]`$ | $`[-\tfrac{38}3;\,-\tfrac{257}{10};\,\tfrac{19}3]`$ | Erratum value wrong; cross pole $`\tfrac{1292}3`$ instead of $`-\tfrac{110}3`$; no consequence | [`T28`](../code/T28/) |
| C61 (T28-6) | C p. 2, after (10) | every $`c_i`$ has "a divergent part $`-d_i`$" | for $`c_2`$: $`-d_2+(D-2)d_1`$, as C (41) says | none | [`T28`](../code/T28/) |
| C62 (T29-4) | below C (20); also A, B | $`+-`$ rule as a plain substitution | sign reversed and local terms deleted | none (C (49), (50), (55) use the full rule) | [`T29`](../code/T29/) |
| C63 (T29-5) | C (15)–(18) | arguments $`(x;x)`$ | $`(x;x')`$ | none | [`T29`](../code/T29/) |
| C2 (T29-6 merged into T01-2a) | A (130) = B (177) | $`-\tfrac16R\phi`$ without $`\sqrt{-g}`$ | $`a^4(\Box-\tfrac R6)\phi`$ | none (C solves the rescaled equation) | [`T29`](../code/T29/) |
| C29 (T29-7) | A (133) | limits $`\int_t^{t_i}`$ (negative-frequency mode) | $`\int_{t_i}^{t}`$, as in B (2) | none (A (133) is not used) | [`T29`](../code/T29/) |

$`d`$ values are Laurent data $`[\text{residue};\ \text{finite part};\ \gamma\ \text{coefficient}]`$ in units of $`H^{D-4}/(4\pi)^{D/2}`$.

**Inherited here, counted at their source.** The $`\tfrac{9}{40}`$ term of C (34) = (43) (S6); all $`\ln(aa')`$ coefficients of C (43) (S9, S10, S20);
the missing $`d_6`$ and $`2\Delta c_2(H^3/a)\partial_0`$ (S2); the dropped $`2\Delta c_1`$ on $`H^2\Box`$ (K10, a relabelling of $`\Delta c_2`$); and the content
of Tables I–III, which are faithful copies of Paper A Table IV and Paper B Tables VI and X.

## What was confirmed

- **Erratum item 1 for $`d_1`$, $`d_5`$** (T28-1): C (35), (39) equal $`\tfrac{8(D-1)}{D-2}`$ times B (166), (170) exactly in $`D`$, and equal the corrected
  values (residues $`-\tfrac13`$, $`-\tfrac43`$).
- **Erratum item 3** (T28-5): the Table III coupling $`\kappa\tilde\kappa=\tfrac{D-2}{8(D-1)}\kappa^2`$ is right (weight $`\tfrac1{12}`$; the 2017 header gave $`\tfrac1{144}`$).
  Row 1 of Table III is discussed with Paper B's tables (T26-3).
- **Erratum item 2's stated reason cannot hold**: the $`d_i`$ cancel against $`c_i=-d_i+\Delta c_i`$, so C (56), (58) cannot depend on them
  (worked out in the next stage, T32).
- The combination rule of C (34), the counterterm choice C (40)–(42) (with the $`c_2`$ vertex also removing $`d_6`$), and the 4-point constant 2.
- Tables I–III as character-level copies of A Table IV, B Table VI and B Table X; arXiv v3 contains all five Erratum items.
- The SK set-up C (14)–(26): polarities from the Wightman function, reality and causality of the retarded kernel with the full rule,
  the tree mode C (23), and the prefactor $`-1/a^2`$ of C (27).
- C (28)–(30), (32), (33) for the printed operator; A (131), (132), B (2) (up to a constant phase) and B (178).
- The functional form of C (44) (a single $`\ln a`$, no $`\ln^2a`$, no $`k`$ dependence) and its coefficient 1, which follows the correct operator.

## Code

Python 3 with SymPy and mpmath only. Run each script from its folder; outputs are stored in `expected_output/<script>.txt`.

[`../code/T28/`](../code/T28/): renormalized input, $`d_1`$–$`d_5`$, Appendix A.

| Script | What it checks | Runtime |
|---|---|---|
| [`printed_inputs.py`](../code/T28/printed_inputs.py) / [`corrected_inputs.py`](../code/T28/corrected_inputs.py) | printed and corrected inputs, with sources | <1 s |
| [`derived.py`](../code/T28/derived.py) | assembles C (34)–(43) from printed and from corrected inputs; corrected $`d_j`$ and comparison | ~35 s |
| [`check_01_laurent_inputs.py`](../code/T28/check_01_laurent_inputs.py) | Laurent expansions of every printed $`d_i`$ (SymPy and mpmath) | ~8 s |
| [`check_02_combination_scan.py`](../code/T28/check_02_combination_scan.py) | which combination rules reproduce C (35)–(39) | ~20 s |
| [`check_03_forensics.py`](../code/T28/check_03_forensics.py) | exact identities showing how the printed $`d_2`$, $`d_3`$, $`d_4`$ were assembled | ~4 s |
| [`check_04_renormalization.py`](../code/T28/check_04_renormalization.py) | vertices of C (10) by second variation; renormalized local part; (42) | ~9 s |
| [`check_05_finite_local.py`](../code/T28/check_05_finite_local.py) | finite local bracket of C (34) = (43) = (11) from A and B | <1 s |
| [`check_06_tables.py`](../code/T28/check_06_tables.py) | C Tables I–III against A Table IV, B Tables VI, X; Appendix-A weights | <1 s |
| [`check_07_vertex_couplings.py`](../code/T28/check_07_vertex_couplings.py) | linearized couplings: kinetic vertex ∝ κ, conformal ∝ κ̃ | ~70 s |
| [`check_08_sequential.py`](../code/T28/check_08_sequential.py) | exact-fraction re-check of the corrected $`d_j`$ and the γ = −residue/2 rule | ~25 s |
| [`check_09_transcription.py`](../code/T28/check_09_transcription.py) | corrected inputs equal the stored outputs of earlier stages | <1 s |
| [`check_10_nonlocal_canonical.py`](../code/T28/check_10_nonlocal_canonical.py) | canonical form of corrected and printed nonlocal kernels | ~6 s |

```bash
cd code/T28
python3 check_01_laurent_inputs.py   # and so on, one script at a time
```

[`../code/T29/`](../code/T29/): SK mode equation, late-time rules, local correction.

| Script | What it checks | Runtime |
|---|---|---|
| [`check_sk_rules.py`](../code/T29/check_sk_rules.py) | C (15)–(18) from the Wightman function; reality and causality of the retarded kernel | ~2 s |
| [`check_mode_equation.py`](../code/T29/check_mode_equation.py) | C (24)–(27) by the chain rule ($`H\partial_t`$, not $`3H\partial_t`$); tree mode; frame identities; A (133), B (2) | ~1 s |
| [`check_particular_symbolic.py`](../code/T29/check_particular_symbolic.py) | residuals of printed and derived (28)–(33) under both operators | <1 s |
| [`check_ode_numeric.py`](../code/T29/check_ode_numeric.py) | numerical late-time solutions for the six sources, both operators | ~7 s |
| [`check_local_source.py`](../code/T29/check_local_source.py) | local source from the printed inputs; fit of the $`\ln^2a`$, $`\ln a`$ coefficients | ~20 s |
| [`check_massive_exact.py`](../code/T29/check_massive_exact.py) | exact Hankel solution for a constant $`H^4`$ term: coefficient 1 and its sign | <1 s |
| [`check_08_sequential.py`](../code/T29/check_08_sequential.py) | corrected local source from the Lagrangian C (10); 45-digit Green-function solution | ~5 s |
| [`check_input_variants.py`](../code/T29/check_input_variants.py), [`check_09_transcription.py`](../code/T29/check_09_transcription.py), [`compare.py`](../code/T29/compare.py) | input variants, transcription check, printed versus derived | ~5 s |

```bash
cd code/T29
python3 run_all.py   # about 1 min; runs the scripts one after another
```

## Full derivation

Every step, with the comparison and verdict tables, is in the notes: [`../notes/notes.pdf`](../notes/notes.pdf), chapter 9,
"Paper C: renormalized input, Schwinger–Keldysh mode equation and the local correction (Erratum items 1, 3)", sections T28 and T29
(sources [`../notes/chapters/T28.tex`](../notes/chapters/T28.tex), [`../notes/chapters/T29.tex`](../notes/chapters/T29.tex)).
