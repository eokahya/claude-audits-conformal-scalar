# 3. Paper A: derivative extraction and coefficient tables V–XIX

<sub>[Overview (README)](../README.md)</sub>

*Tasks T05–T08. Paper A = S. Boran, E. O. Kahya, S. Park, Phys. Rev. D 90, 124054 (2014), arXiv:1409.7753 (appendix, Tables V–XIX).*

## What this stage computes

The conformal–conformal 3-point part of Paper A is one propagator function $`F(y)`$ multiplied by four derivatives acting on
graviton propagator functions $`A(y)`$, $`B(y)`$, $`C(y)`$ of the de Sitter length $`y(x;x')`$. Products like
$`F\,\partial^4 A`$ are too singular to localize directly. So Paper A pulls the derivatives outside, as Kahya and Woodard did for
the minimally coupled scalar: each product is rewritten as a sum of eleven "external operators" $`X`$ (such as
$`\zeta=\nabla^4`$ or $`\epsilon_1=aa'H^2\nabla^2`$) acting on coefficient functions $`f_X(y)`$, which contain only repeated
integrals $`I^n`$ in $`y`$. Tables V–VIII are the identities that do this rewriting. Tables IX–XIX collect the eleven
coefficient functions and print their "Totals", the parts that are too singular to integrate at $`D=4`$ and need to be
localized later. This stage re-derived the identities and every Total from the paper's inputs, in general $`D`$. In the
process it found that the procedure throws away two logarithms, and that the bracket being decomposed is in fact
**zero at $`D=4`$ for $`x\neq x'`$**. So the nonlocal output of Paper A's conformal–conformal computation (its Table IV) is an
artifact.

## Key steps

**1. The object being decomposed.** Up to its overall factor, Paper A's (66) is a bracket of seven structures with
coefficients $`C_s`$. Each structure becomes a sum over the eleven operators (A.80)–(A.90):

```math
F\Big\{C_{1a}\partial_0^2\partial_0'^2A+C_{2a}\nabla^4A+C_{3a}\nabla^2(\partial_0^2+\partial_0'^2)A+C_b\nabla^2\partial_0\partial_0'B
+C_{1c}\partial_0^2\partial_0'^2C+C_{2c}\nabla^4C+C_{3c}\nabla^2(\partial_0^2+\partial_0'^2)C\Big\}=\sum_X X\big[f_X(y)\big].
```

The appendix computed the $`C_s`$ from (60), not from the printed (67). (67) misprints $`C_{1c}`$ and $`C_{3c}`$
(finding C13, from T04), and only the (60) values have the flat-space structure $`(\partial^2)^2`$.

**2. Extracting derivatives** (A.74), checked for every index choice. Its spatial form (A.78), which gives Table V, reads

```math
F\nabla^4A=\nabla^4 I^4[FA'''']+4(D^2-1)H^4(aa')^2\big\{I[F'A'']-I^2[F'A''']\big\}+4(D+1)H^2aa'\,\nabla^2I^3[F'A'''] .
```

The first term belongs to $`\zeta=\nabla^4`$. Table V labels that row $`\delta`$ (C15), and the last line of (77) prints
$`8(D^2-1)`$ for $`4(D^2-1)`$ (C14). Both are typos: (78), Table V and the Totals use the right values.

**3. Assembly.** If $`\mathrm{Tab}^{T}_X[Y]`$ is row $`X`$ of identity table $`T`$ with $`A\to Y`$, then

```math
f_X=C_{1a}\mathrm{Tab}^{\rm VI}_X[A]+C_{2a}\mathrm{Tab}^{\rm V}_X[A]+C_{3a}\mathrm{Tab}^{\rm VII}_X[A]+C_b\mathrm{Tab}^{\rm VIII}_X[B]
+C_{1c}\mathrm{Tab}^{\rm VI}_X[C]+C_{2c}\mathrm{Tab}^{\rm V}_X[C]+C_{3c}\mathrm{Tab}^{\rm VII}_X[C].
```

**4. What a Total keeps.** For generic $`D`$, $`f_X`$ is a sum of powers $`y^{j-D}`$ and $`y^{j-D/2}`$ with no logarithms. The
Totals keep the coefficients of $`(1/y)^D`$, $`(1/y)^{D-1}`$, $`(1/y)^{D-2}`$ exactly in $`D`$, plus the finite $`D=4`$ coefficient
of $`1/y`$. In units $`U=H^{2D-4}\pi^{-D}\Gamma(D/2-1)^2`$ and $`H^4/\pi^4`$, that is 11 Totals × 4 numbers = 44 numbers.

**5. What the Totals drop.** Higher powers that carry a $`1/(D-4)`$ become logarithms at $`D=4`$. In the decomposition the
appendix uses, exactly two survive:

```math
f_{\epsilon_1}\supset+\frac{9}{32}\frac{H^4}{\pi^4}\ln y,\qquad f_\zeta\supset-\frac{1}{32}\frac{H^4}{\pi^4}\ln y,\qquad
\Delta\equiv\epsilon_1\Big[\tfrac{9}{32}\ln y\Big]+\zeta\Big[-\tfrac{1}{32}\ln y\Big]\neq0 .
```

The $`1/y^4`$ coefficient of $`\Delta`$ is proportional to $`3(u-2)^2`$ with $`u=(a^2+a'^2)/(aa')`$. So $`\Delta`$ is a
non-analytic, nonlocal term that no counterterm can absorb.

**6. The bracket vanishes at $`D=4`$.** A direct evaluation of the bracket in step 1 with the closed-form $`D=4`$ propagators,
and an independent contraction of the full graviton propagator, $`\langle R_1(x)R_1(x')\rangle_0`$, both give zero for
$`x\neq x'`$. Therefore

```math
\sum_X X\big[\mathrm{Total}_X\big]\Big\vert_{D=4,\;x\neq x'}=-\Delta .
```

The kept Totals and the dropped logarithms cancel exactly. A correctly built Table IV is therefore pointwise $`-\Delta`$, and once
its missing entries are added it sums to zero (the decisive test is done in T12, in the next stage). Away from $`D=4`$ the bracket is $`O(D-4)`$.

## Errors found here

The IDs refer to the "Summary of findings" chapter of the [notes](../notes/notes.pdf).

| ID | Where | Printed | Corrected | Effect | Code |
|---|---|---|---|---|---|
| **S3** (T07-1) | Table VII, $`\epsilon_1`$ row, 2nd term (copied into Table XVI) | $`+4(D-1)\big(I^3[F'A'']+I^4[F'A''']\big)`$ | $`-4(D-1)\big(I^3[F'A'']+I^4[F'A''']\big)`$ | **substantive.** Table XVI Total: $`(1/y)^{D-2}`$ coefficient $`3/5\to-2/5`$, $`1/y`$ part $`27/32\to-21/32`$ (at $`D=4`$). Table II $`\epsilon_1`$ entry $`96/5\to-64/5`$, so the $`d_4`$ pole disappears (absorbable) | [T07](../code/T07/), [T08](../code/T08/) |
| **S5** (T08-1) | Totals of Tables IX–XIX; Table IV; A (123), (129) | Totals keep only the most singular powers; Table IV presented as the physical nonlocal part | $`f_{\epsilon_1}\supset+\frac{9}{32}\ln y`$, $`f_\zeta\supset-\frac{1}{32}\ln y`$ are dropped. Table IV lacks $`+72\ln x`$ ($`\epsilon_1`$ row) and $`-8\ln x`$ ($`\zeta`$ row). The bracket of (66) is 0 at $`D=4`$, $`x\neq x'`$ | **substantive.** Paper A's nonlocal CC–CC result, Table IV (= Paper C's Table I), does not exist; only local terms of counterterm form survive | [T08](../code/T08/) |
| C14 (T05-1) | A (77), last line | $`8(D^2-1)[H^2aa']^2\{\dots\}`$ | $`4(D^2-1)[H^2aa']^2\{\dots\}`$ | none: (78) and Table V are right | [T05](../code/T05/) |
| C15 (T05-2) | Table V, 3rd row | label $`\delta`$ on $`I^4[FA^{(4)}]`$ | $`\zeta=\nabla^4`$ | none: Tables XV, XIX use $`\zeta`$ | [T05](../code/T05/) |
| C16 (T05-3) | Table XV caption | $`\delta=(a^2+a'^2)H^2\nabla^2\square`$ | $`(a^2+a'^2)\nabla^2\square`$ | none (caption had mass dimension 6) | [T05](../code/T05/) |
| C17 (T05-4) | Table XIV caption | $`\gamma_3=aa'(a+a)^2H^4`$ | $`aa'(a+a')^2H^4`$ | none | [T05](../code/T05/) |
| C18 (T06-1) | Table VI | $`\beta_1`$ and $`\beta_2`$ rows exchanged | $`\beta_1:-(D-2)(D-1)I^4[FA^{(4)}]`$, $`\beta_2:\tfrac12(D-2)^2I^4[FA^{(4)}]`$ | none: Tables X, XI use the right rows | [T06](../code/T06/) |
| C19 (T06-2) | Table VI $`\gamma_1`$, $`\gamma_2`$ (copied into Tables XII, XIII) | $`yI^2[FA^{(3)}]`$, $`I^2[FA^{(3)}]`$ | $`yI^2[F'A^{(3)}]`$, $`I^2[F'A^{(3)}]`$ | none: the Totals of XII, XIII used $`F'`$ | [T06](../code/T06/), [T08](../code/T08/) |
| C20 (T06-3) | Table VI $`\gamma_2`$, $`\zeta`$ | stray "]" and ")" | removed | none | [T06](../code/T06/) |
| C21 (T07-2) | Table VIII title | $`F\nabla^2(\partial_0\partial_0'^2)B`$ | $`F\nabla^2\partial_0\partial_0'B`$ | none | [T07](../code/T07/) |
| C22 (T07-3) | appendix headings | Tables VI–VIII under the wrong appendix; "Indentities" | Appendix A; "Identities" | none | [T07](../code/T07/) |
| C23 (T08-2) | Table XV header; Table XIII (1c) row | $`C_{1a}f_{\delta(1c)}`$; $`\tfrac12(D-2)^2yI^3[FB^{(4)}]`$ | $`C_{1c}f_{\delta(1c)}`$; $`FC^{(4)}`$ | none: the Totals used $`C_{1c}`$ and $`C`$ | [T08](../code/T08/) |

**Inherited, not counted again here.** The overall factor of (91) is the factor of (66), $`-4\tilde\kappa^2`$ rather than
$`-\tilde\kappa^2`$ (S1, from T04). The Table XVI Total differs from print only because it copies S3.

## What was confirmed

- (A.68)–(A.73) and (A.79) (Kahya–Woodard identities, verified in the prior audit) and the new four-derivative identity (A.74) for
  every index choice. (A.74) also holds as a distributional identity in dimensional regularization. (A.75), (A.76), (A.78) and the
  first two lines of (77) hold.
- The eleven external operators (A.80)–(A.90): all have mass dimension 4 and the right conformal weight. The redundancies
  $`\gamma_3=2\gamma_1+\gamma_2`$ and $`\epsilon_3=2\epsilon_1+\epsilon_2`$ hold. Footnote 1 (power counting) is correct.
- Table VI, after C18 and C19, equals the independently derived table up to an identically vanishing "kernel element", i.e. a
  different but equivalent split between $`\gamma_1`$, $`\gamma_2`$, $`\epsilon_1`$.
- Table VII in six of its seven rows, and Table VIII in all rows.
- 42 of the 44 printed Total coefficients of Tables IX–XIX. The two that differ are the Table XVI ones, which inherit S3.
  The relations $`\mathrm{X}=-(D-2)(D-1)\,\mathrm{IX}`$ and $`\mathrm{XI}=\tfrac12(D-2)^2\,\mathrm{IX}`$ hold exactly.
- The appendix used the coefficients of (60): the printed (67) reproduces only 21 (or 26) of the 44 numbers.

**Limitation.** The statement that the bracket vanishes at $`D=4`$ is checked here numerically, at sample points with 50–60 digits
and with perturbed controls. The exact test is done later in a reduced form (T11, T12).

## Code

Python 3.10 or later, with `sympy` and `mpmath`. Run **one script at a time**, from inside the folder. Each folder's README
explains the scripts, and `expected_output/` holds the stored output of every script.

| Folder | What it checks | Command |
|---|---|---|
| [`../code/T05/`](../code/T05/) | (A.69)–(A.79), with (A.74) for all index choices at $`D=3,4,5,6`$ and at timelike points; Table V and its row label; the operators and captions; which coefficients the printed Totals used | `cd code/T05 && python3 run_all.py` |
| [`../code/T06/`](../code/T06/) | Table VI: derived table exact in $`D`$; printed table fails until C18 and C19 are fixed; three independent test engines | `cd code/T06 && python3 seq_check.py` (then `check_exact.py`, `verify_algebraic.py`, `verify_quasipoly.py`) |
| [`../code/T07/`](../code/T07/) | Tables VII and VIII exact in $`D`$; the $`\epsilon_1`$ sign (S3); its effect on the Table XVI Total and Table II | `cd code/T07 && python3 check_symbolic.py` (then `check_coords.py`, `propagation_xvi.py`, `propagation_tableII.py`) |
| [`../code/T08/`](../code/T08/) | all 44 Totals under input variants; the dropped logarithms; the $`D=4`$ end-to-end test and the direct propagator contraction showing that the bracket vanishes | `cd code/T08 && python3 seq_check.py` (then `check_totals.py`, `check_D4_endtoend.py`, `check_RR_D4.py`) |

The scripts check derivations first done by hand in the notes; printed values are used only for comparison, never as inputs.

## Full derivation

Every step, with the chain-rule bookkeeping, the integration-constant convention, the row-by-row comparisons and the calculation
records, is in [the notes PDF](../notes/notes.pdf), chapter "Paper A: derivative extraction and coefficient functions
(Tables V–XIX)", sections T05–T08.
