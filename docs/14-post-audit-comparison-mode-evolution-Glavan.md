# 14. Post-audit comparison II: Glavan et al.'s full de Sitter result and the late-time mode function

<sub>[Overview (README)](../README.md) · [Page 13: the flat-space comparison with Fröb and with Glavan et al.'s Eq. (101)](13-post-audit-comparison-with-Frob-and-Glavan.md)</sub>

*This page compares the audit's corrected results with the full renormalized one-loop self-mass of D. Glavan, S. P. Miao,
T. Prokopec and R. P. Woodard, Phys. Rev. D 101, 106016 (2020), arXiv:2003.02549, their Eq. (115). It covers the nonlocal
kernel to all orders in $`H`$, the divergences and the local $`\ln(aa')`$ terms, a check of both against the definition of the
self-mass, and the late-time mode function of the conformally coupled scalar. The mode function is computed three ways: from
Paper C as printed, from Glavan et al.'s Eq. (115), and from the audit's corrected result. The flat-space comparison, and the
comparison with M. B. Fröb (2018), are on [page 13](13-post-audit-comparison-with-Frob-and-Glavan.md).*

## Provenance: read this first

> **Glavan et al. was not used in the audit.** The author asked for this comparison after the audit was finished. The audit's
> results were taken as they stand, and nothing in the audit was changed because of the comparison.

- **What the audit used.** The task plan, the 33 derivation tasks (T01–T33), the 12 global tests (G01–G12), the findings list
  and the draft of the paper in preparation were produced only from Papers A, B, C, the Erratum, and the prior audit of
  Kahya–Woodard 2007/2008. Neither Glavan et al. nor Fröb, and no result taken from them, was given to the model or to any of
  its agents. No agent had web access during the audit (the session logs were checked).
- **Timeline** (local time, UTC+3, 20 October 2026):

  | time | event |
  |---|---|
  | 07:31 | global test G06 (the flat-space limit) completed |
  | 10:17 | canonical findings list finalized |
  | 15:23 | draft of the paper in preparation completed |
  | 16:20 | the author supplied the two papers and asked for a comparison |
  | 17:24–18:58 | the scripts of K1–K3, E and W in [`code/post_audit_glavan/`](../code/post_audit_glavan/) produced their stored outputs |
  | about 20:00 | a referee re-check ([`R_referee`](../code/post_audit_glavan/R_referee/)) stored its output, and the figure of Sec. 5.3 was relabelled (values unchanged) |

- **How the audit side enters.** Only through the results, stored outputs and unmodified engines of the audit folders T24,
  T26, T27, T33, G02, G03, G04, G10, G11 and G12. Engines and stored outputs are imported or read in place and never written.
  Task E also uses copies of five G10 and G12 helper modules, byte-identical apart from a marked provenance header.
- **What was not repeated.** Glavan et al.'s derivation. Their equations were transcribed from page renders of
  arXiv:2003.02549v2, because the text extraction garbles the formulas, and their internal consistency was checked.
- **Training data.** We cannot exclude that the language model met this public paper during its training. The audit's
  numbers, however, come from scripts whose stored outputs predate the comparison.

The code is in [`code/post_audit_glavan/`](../code/post_audit_glavan/), with an overview README and one README per part:

| folder | what it does |
|---|---|
| [`K1_nonlocal`](../code/post_audit_glavan/K1_nonlocal/) | compares the nonlocal part of (115) with the corrected kernel, symbolically and numerically |
| [`K2_local`](../code/post_audit_glavan/K2_local/) | compares the counterterms, the poles and the local $`\ln(aa')`$ terms, and checks de Sitter dilatation covariance |
| [`K3_arbiter`](../code/post_audit_glavan/K3_arbiter/) | evaluates the definition of the self-mass at 13 point pairs |
| [`E_evolution`](../code/post_audit_glavan/E_evolution/) | solves the late-time mode equation for the three inputs and draws the figure |
| [`W_writeup_checks`](../code/post_audit_glavan/W_writeup_checks/) | one check made for this page (Sec. 6) |
| [`R_referee`](../code/post_audit_glavan/R_referee/) | an independent referee re-check of the main claims of this page, sharing no code with the folders above |

## The short version

Glavan et al. recomputed the self-mass of Papers A and B. They used the same rescaled field, gauge, propagators, vertices,
definition and dimensional regularization, but organized the calculation differently: flat-space operators $`\partial^2`$ and
$`\nabla^2`$, and localization at a constant comoving scale $`\mu`$. They remark that their result disagrees with that of Papers A
and B. The audit's corrected result agrees with theirs everywhere it was compared:

1. **The nonlocal kernel** of (115) equals the audit's corrected kernel exactly at every $`x\neq x'`$, to all orders in $`H`$, term
   by term and diagram by diagram ([K1](../code/post_audit_glavan/K1_nonlocal/)). This tests the $`H^2`$-suppressed part of the
   kernel, which the flat-space comparison of page 13 cannot see.
2. **The definition** of the self-mass, evaluated with the audit's engines at 13 point pairs, equals both closed forms exactly
   ([K3](../code/post_audit_glavan/K3_arbiter/)).
3. **The poles** of (115) are the audit's corrected residues, not those printed in Paper B or in the Erratum
   ([K2](../code/post_audit_glavan/K2_local/)).
4. **The three local $`\ln(aa')`$ terms** of (115), which the audit's result does not have, belong to Glavan et al.'s
   flat-space representation and are not a physical difference. The two complete results agree up to the finite counterterm
   family ([K2](../code/post_audit_glavan/K2_local/)).
5. **The late-time mode function.** For corresponding counterterm constants, (115) and the audit's result give the same one-loop
   mode function, exactly in $`k`$ ([E](../code/post_audit_glavan/E_evolution/)). The only secular term is a de Sitter mass
   shift. The choice $`\delta_{\rm fin}=0`$ of Glavan et al.'s finite constant removes it (they expected that such a choice
   exists, without solving the equation); this is the audit's no-induced-mass condition $`c_3=-1/(24\pi^2)`$. Paper C's printed
   growth, by contrast, cannot be removed by any finite counterterm.

**No result of the audit changes.** The comparison found two minor slips in the audit's records, neither of which affects a
finding: a line of the stored output of G10, and an illustrative number for the initial-state constant $`C(k)`$. It also showed
that the audit's statement "no local $`\ln(aa')`$ term" holds in the de Sitter representation that the papers and the audit use,
not in every representation. And it corrected three statements of the earlier post-audit text (pages 12 and 13, the notes and the
paper); a referee of the comparison corrected two more wordings. Section 6 lists all of this exactly.

## 1. What Glavan et al. computed

Glavan et al.'s renormalized self-mass of the rescaled field $`\tilde\phi=a\phi`$, in conformal coordinates, is their Eq. (115):

```math
\begin{aligned}
-i\widetilde M^2_{\rm ren}(x;x')={}&\kappa^2\partial^2\partial'^2\Big\{\Big[\frac{\ln(aa')}{96\pi^2}-\alpha_{\rm fin}\Big]\frac{i\delta^4(x-x')}{aa'}\Big\}
+\kappa^2H^2\,\partial\cdot\partial'\Big\{\Big[\frac{19\ln(aa')}{96\pi^2}+\beta_{\rm fin}\Big]i\delta^4(x-x')\Big\}\\
&-\kappa^2H^2\,\vec\nabla\cdot\vec\nabla'\Big\{\Big[\frac{5\ln(aa')}{16\pi^2}+\gamma_{\rm fin}\Big]i\delta^4(x-x')\Big\}
-\delta_{\rm fin}\,\kappa^2H^4a^2\,i\delta^4(x-x')\\
&+\frac{\kappa^2\partial^2\partial'^2}{384\pi^4}\Big(\frac{1}{aa'}\,\partial^2\Big[\frac{\ln(\mu^2\Delta x^2)}{\Delta x^2}\Big]\Big)
-\frac{\kappa^2H^2(19\partial^4-18\nabla^2\partial^2)}{384\pi^4}\Big[\frac{\ln(\mu^2\Delta x^2)}{\Delta x^2}\Big]
+\frac{\kappa^2H^2\partial^2\nabla^2}{16\pi^4}\Big[\frac{\frac12\ln(\frac14H^2\Delta x^2)+1}{\Delta x^2}\Big].
\end{aligned}
```

The first two lines are local. They contain the four finite constants $`\alpha_{\rm fin},\dots,\delta_{\rm fin}`$ of the counterterms
and three terms with $`\ln(aa')`$. The last line is the nonlocal part; it is printed identically in their unrenormalized result,
Eq. (99).

Both calculations use the same setup, so no conversion is needed:
- the rescaled field $`\tilde\phi=a^{D/2-1}\phi`$ on $`\tilde g=\eta+\kappa h`$, with $`\kappa^2=16\pi G`$, and conformal coordinates
  with $`a=-1/(H\eta)`$;
- the gauge of Papers A–C, the same scalar and graviton propagators, and the same kinetic and conformal vertices;
- the same definition of $`-i\widetilde M^2`$, in the audit's definition sign;
- dimensional regularization, and the Feynman interval $`\Delta x^2=\Vert\vec x-\vec x'\Vert^2-(\vert\eta-\eta'\vert-i\epsilon)^2`$.

Their diagrams map one to one onto the audit's sectors: "aa" (two kinetic vertices) is the audit's kinetic part, "ab + ba" (one
kinetic and one conformal vertex, both orderings) is the cross part, and "bb" (two conformal vertices) is the conformal–conformal
(CC–CC) part.

## 2. The nonlocal kernel, to all orders in $`H`$ (K1)

The audit's corrected kernel in the rescaled frame at $`x\neq x'`$ is output (5) of task T27:

```math
-i\widetilde M^2(x;x')\Big|_{x\neq x'}=-\frac{2\kappa^2}{\pi^4}\Big[\frac{H^2}{\Delta x^6}+\frac{1}{aa'\,\Delta x^8}+\frac{15}{4}\,\frac{H^2\Delta\eta^2}{\Delta x^8}\Big].
```

At $`x\neq x'`$ each printed nonlocal term of (115) reduces to a combination of the same three structures. The coefficients below
are in units $`\kappa^2/\pi^4`$:

| printed term of (115) | $`H^2/\Delta x^6`$ | $`1/(aa'\Delta x^8)`$ | $`H^2\Delta\eta^2/\Delta x^8`$ |
|---|---|---|---|
| $`\frac{\kappa^2}{384\pi^4}\partial^2\partial'^2\big(\frac{1}{aa'}\partial^2[\dots]\big)`$ | $`\tfrac16`$ | $`-2`$ | $`0`$ |
| $`-\frac{\kappa^2H^2}{384\pi^4}(19\partial^4-18\nabla^2\partial^2)[\dots]`$ | $`-\tfrac23`$ | $`0`$ | $`-\tfrac92`$ |
| $`\frac{\kappa^2H^2}{16\pi^4}\partial^2\nabla^2[\dots]`$ | $`-\tfrac32`$ | $`0`$ | $`-3`$ |
| **sum, Glavan et al. (115)** | $`-2`$ | $`-2`$ | $`-\tfrac{15}2`$ |
| **audit, T27 output (5)** | $`-2`$ | $`-2`$ | $`-\tfrac{15}2`$ |

- **The difference is zero identically** in $`\eta`$, $`\eta'`$, $`\vec x-\vec x'`$, $`H`$ and $`\mu`$ (`check_K1a_symbolic.py`, exact).
  An independent numerical route agrees to $`7\times10^{-29}`$ relative at three spacelike and three timelike points
  (`check_K1b_numeric.py`: the printed operators applied by finite differences at 90 digits, in eight separate coordinates, with
  complex Feynman logarithms).
- **The printed constants only act at $`x=x'`$.** The scale $`\mu`$, the $`\ln(H^2/4)`$ inside the last logarithm and the
  "$`+1`$" multiply $`\partial^2(1/\Delta x^2)=4\pi^2i\delta^4(x-x')`$. Neither side has a nonlocal $`\ln(aa')`$ or $`\ln y`$.
- **The agreement is sharp.** It needs every printed term, and it needs $`1/(aa')`$ inside the outer $`\partial^2\partial'^2`$,
  as printed; read outside, the result would change by $`-\kappa^2H^2/(6\pi^4\Delta x^6)`$.

Diagram by diagram:

| Glavan et al. | nonlocal part at $`x\neq x'`$ | audit sector | agreement |
|---|---|---|---|
| aa, Eq. (60) | $`-\frac{\kappa^2H^2}{\pi^4}\big[\frac{3}{2\Delta x^6}+\frac{15}{2}\frac{\Delta\eta^2}{\Delta x^8}\big]`$ | kinetic (T24) | exact |
| ab + ba, Eq. (81) | $`-\frac{\kappa^2}{2\pi^4}\big[\frac{H^2}{\Delta x^6}+\frac{4}{aa'\Delta x^8}\big]`$ | cross, weight $`\kappa\tilde\kappa=\kappa^2/12`$ (T26, T27) | exact |
| bb, Eq. (98) | none: finite and purely local | CC–CC, zero at $`x\neq x'`$ (S5) | agree |

The transcription was checked for internal consistency: (60) + (81) + (98) reproduces the nonlocal part of (115), (81) equals
their (78) plus its mirror image, and $`H\to0`$ gives their flat-space limit (101).

This corroborates, at all orders in $`H`$, the corrected kinetic kernel (against S11, S21–S25), the cross coupling
$`\kappa\tilde\kappa`$ and the weight $`\tfrac1{12}`$ of Table X (S26, S38), the absence of nonlocal $`\ln(aa')`$ and $`\ln y`$ terms
(S10, S11, S27, S36), and the vanishing of the CC–CC kernel at $`x\neq x'`$ (S5).

## 3. Arbitration by the definition (K3)

A third evaluation settles the kernel independently of both closed forms. The self-mass was computed directly from its
definition, with the audit's engines imported unchanged: G02 for the conformal–conformal part, G03 for the kinetic part and G04 for
both cross orderings, with the couplings of the definition. The 4-point term and the counterterms are local and do not contribute
at $`x\neq x'`$.

- **Points.** 13 point pairs in exact rational arithmetic, 6 spacelike and 7 timelike. They include points near the light cone,
  large separations on both sides ($`y>4`$ and $`y<-4`$), and a second $`x'`$. Five of them (three spacelike, two timelike) are the
  sample points of G02 and G11; the other eight are new.
- **Result.** At all 13 points the definition equals the audit's kernel and the nonlocal part of (115) with relative residual
  exactly 0. It also agrees part by part: kinetic = Glavan et al.'s (60), cross = their (81), and the conformal–conformal part is
  zero, as their (98) is local. The conformal–conformal zero comes from a cancellation: single terms of the sum reach
  $`6.5\times10^{13}`$.
- **Controls fail everywhere.** The cross weight $`\tilde\kappa^2`$ printed in Paper B leaves relative residuals of
  $`2.7\times10^{-2}`$ to $`0.62`$, and a single cross ordering $`1.5\times10^{-2}`$ to $`0.34`$. Misreadings of (115) leave
  $`7\times10^{-4}`$ to $`1.5`$.

Two further engines, T27's symbolic canonical form and G11's independent Engine4, reproduce every part and every total.

## 4. Divergences and the local $`\ln(aa')`$ terms (K2)

The audit's corrected result has no local $`\ln(aa')`$ term at $`D=4`$ (T27 (3)). Equation (115) has three:

```math
\kappa^2\partial^2\partial'^2\Big\{\frac{\ln(aa')}{96\pi^2}\,\frac{i\delta^4}{aa'}\Big\}
+\kappa^2H^2\,\partial\cdot\partial'\Big\{\frac{19\ln(aa')}{96\pi^2}\,i\delta^4\Big\}
-\kappa^2H^2\,\vec\nabla\cdot\vec\nabla'\Big\{\frac{5\ln(aa')}{16\pi^2}\,i\delta^4\Big\}.
```

K2 asked where they come from and whether either side is wrong.

- **The counterterms are the same.** Glavan et al.'s counterterm Lagrangian, evaluated on de Sitter for $`\tilde\phi`$, gives their
  vertices exactly in $`D`$, with no factor $`a^{D-4}`$. It spans the same four-dimensional space as the audit's counterterms (T10).
  The dictionary is exact in $`D`$: $`\kappa^2c_1=-\alpha`$, $`\kappa^2[c_2+(D-1)(D-2)c_1]=-\beta`$, $`\kappa^2c_3=-\delta`$ and
  $`\kappa^2[c_4-D(D-2)c_1]=\gamma`$.
- **The poles are the audit's corrected residues.** Mapped to the audit's basis, Glavan et al.'s pole terms give the residues
  $`(-\tfrac13,\tfrac{23}3,0,-\tfrac{38}3,-\tfrac43,\tfrac{50}3)`$ of $`d_1,\dots,d_6`$ in units $`H^{D-4}/((4\pi)^{D/2}(D-4))`$. These are
  the values of T27. They are not those printed in Paper B (167)–(169), nor those of the Erratum.
- **The mechanism.** Glavan et al. keep a factor $`(aa')^{(4-D)/2}`$ on every pole of their unrenormalized result. It has two
  sources: the A-type scalar propagator of the graviton sector at coincidence, and flat-space localization at a constant
  comoving scale $`\mu`$. Once the $`D`$-independent counterterm has removed the pole $`R/(D-4)`$, a finite remainder is left:

  ```math
  \frac{R}{D-4}\Big[(aa')^{\frac{4-D}{2}}-1\Big]\;\longrightarrow\;-\frac{R}{2}\,\ln(aa').
  ```

  This rule gives all three coefficients exactly: $`\tfrac1{96\pi^2}`$, $`\tfrac{19}{96\pi^2}`$ and $`-\tfrac5{16\pi^2}`$.
- **Neither side is wrong.** Both complete results are covariant under the de Sitter dilatation that the gauge preserves. In
  (115) the local $`\ln(aa')`$ terms exactly cancel the shifts of the non-covariant logarithms $`\ln(\mu^2\Delta x^2)`$ and
  $`\ln(\tfrac14H^2\Delta x^2)`$ of its nonlocal terms. The audit's result is covariant term by term. The two results agree at
  $`x\neq x'`$, so their difference is a local kernel. It is covariant and symmetric under $`x\leftrightarrow x'`$, and its flat
  limit is Poincaré invariant. Such kernels form exactly the four-dimensional counterterm space (`check_K2f_structure.py`), so
  (115) equals the audit's result up to the finite counterterm family.
- **What the logarithms are.** They belong to the flat-space representation. Rewriting Glavan et al.'s logarithms in the de Sitter
  variable $`y=aa'H^2\Delta x^2`$ removes them exactly, and no allowed counterterm changes them: their coefficients are fixed at
  $`-\tfrac12`$ times the residues. In that representation they are needed, though. Section 5 shows that they carry the same
  counterterm-independent contact terms that the audit's covariant tables carry. They never produce secular growth.

## 5. The late-time mode function (task E)

### 5.1 The question

The one-loop mode function of the rescaled field obeys the Schwinger–Keldysh equation of Paper C, with the operator corrected in
T29 (S39):

```math
\Big[\partial_t^2+H\partial_t+\frac{k^2}{a^2}\Big]\tilde u_1=-\frac{1}{a^2}\int d\eta'\,\tilde u_0(\eta',k)\int d^3x'\,\widetilde M^2_{\rm ret}(x;x')\,e^{i\vec k\cdot(\vec x'-\vec x)},
\qquad \tilde u_0=\frac{e^{-ik\eta}}{\sqrt{2k}} .
```

The physical mode is $`u_{\rm CC}=\tilde u/a`$. The retarded kernel is built from the in-out kernel by the same rule on both sides
(Glavan et al.'s (119); the audit's K17). Task E solved this equation for three inputs:
1. **Paper C**, in three variants: (1a) its result as printed, C (56) = Erratum (6) with the local term (44); (1b) its printed result
   Tables VIII–X with the correct sign and the corrected operator; and (1c) its printed input Tables I–III with every later step done
   correctly.
2. **Glavan et al.'s (115), complete:** the three nonlocal terms exactly in $`k`$, and every local term, the $`\ln(aa')`$ terms
   included, with symbolic $`\alpha_{\rm fin},\dots,\delta_{\rm fin}`$ and $`\mu`$. Paper C's simplification C (54) is not used.
3. **The audit's corrected result**, also exactly in $`k`$.

### 5.2 Results

Leading late-time terms, with $`\tilde u_1/\tilde u_0`$ in units $`\kappa^2H^2/(4\pi)^2=GH^2/\pi`$ and the free constants of input (1)
set to zero. Here $`\tilde u_1`$ is the one-loop part of $`\tilde u`$, so it contains the factor $`\kappa^2`$; the constant $`C(k)`$ is
in the same units.

| input | $`\tilde u_1/\tilde u_0`$ at late times | $`u_{\rm CC}\sqrt{2k}`$ at late times | growth removable by a finite counterterm? |
|---|---|---|---|
| (1a) Paper C (56) with (44), as printed | $`\tfrac{1201}{160}a\ln a-\tfrac{50033}{960}a+\tfrac34\ln a`$ | $`\tfrac1a+GH^2(2.389\ln a-16.59)`$, not redshifting | no; one loop equals tree after 19.6 e-folds for $`GH^2=10^{-10}`$ |
| (1b) printed Tables VIII–X, corrected sign and operator | $`-\tfrac{1201}{80}a\ln a+\tfrac{13409}{120}a-6\ln^2a+\tfrac{45}4\ln a`$ | $`\tfrac1a+GH^2(-4.779\ln a+35.57)`$ | no; 19.0 e-folds |
| (1c) printed Tables I–III, all later steps corrected ($`k\to0`$) | $`-\tfrac1{80}a\ln a+\tfrac{433}{40}a+\tfrac{4349}{240}\ln^3a+\dots`$ | $`\tfrac1a+GH^2(-0.00398\ln a+3.446)`$ | no; 21.8 e-folds |
| (2) Glavan et al. (115) | $`-16\pi^2\delta_{\rm fin}\ln a+C(k)`$ | $`\tfrac{1+(GH^2/\pi)C}{a}-16\pi GH^2\delta_{\rm fin}\tfrac{\ln a}{a}`$ | yes: $`\delta_{\rm fin}=0`$ |
| (3) audit, corrected | $`(16\pi^2c_3+\tfrac23)\ln a+C(k)`$ | $`\tfrac{1+(GH^2/\pi)C}{a}+\tfrac{GH^2}{\pi}(16\pi^2c_3+\tfrac23)\tfrac{\ln a}{a}`$ | yes: $`c_3=-\tfrac1{24\pi^2}`$ |

- **Paper C.** All three variants grow like $`a\ln a`$ relative to the tree mode, and in the physical frame they do not redshift.
  No choice of the finite counterterms removes this: on the tree mode a finite counterterm gives at most a constant source, which
  is a $`\ln a`$ in $`\tilde u_1`$. The $`a\ln a`$ and $`a`$ terms come from the large-distance tails of the printed nonlocal tables,
  and the $`\ln^2a`$ from the printed local $`\ln(aa')H^4`$ term, whose coefficient is fixed. For the printed inputs, C (54) is not
  exact: at finite $`k`$ the coefficients of (1c) become $`k`$-dependent (T33).
- **Glavan et al.** Only $`\delta_{\rm fin}`$ produces a secular term. The nonlocal terms of (115) reduce exactly to initial-time
  boundary terms, and their source falls like $`1/a^2`$ at every $`k`$. The $`\ln(aa')`$ terms, $`\gamma_{\rm fin}`$ and $`\mu`$ enter
  only the constant $`C(k)`$ and falling terms; $`\alpha_{\rm fin}`$ and $`\beta_{\rm fin}`$ have no effect at all. So
  $`\delta_{\rm fin}=0`$ removes every secular term at every $`k`$. Glavan et al. expected that some choice of this constant would do
  so, but did not solve the equation.
  With no bare $`\phi^2R^2`$ counterterm in their normalization ($`\delta_{\rm fin}=-1/(24\pi^2)`$ in (115)), the coefficient is
  $`+\tfrac23`$, the audit's value at $`c_3=0`$. Their diagram (98) contributes $`\tfrac13`$ to it, as the CC–CC part does in the
  audit.
- **The audit.** Unchanged from [page 10](10-paper-C-late-time.md): a de Sitter mass shift fixed by $`c_3`$, absent for
  $`c_3=-1/(24\pi^2)`$.
- **The two agree.** The identification $`c_3=-\delta_{\rm fin}-\tfrac1{24\pi^2}`$ maps (2) onto (3), and the mass shift is
  $`\delta m^2=\kappa^2H^4\delta_{\rm fin}=-\kappa^2H^4[c_3+\tfrac1{24\pi^2}]`$ in both.

The constant $`C(k)`$ depends on the initial state and on the non-secular constants. It is not a prediction without initial-state
corrections, and the secular coefficient does not depend on it.

### 5.3 The figure

![Two panels. Left: the relative one-loop correction on a log scale against the number of e-folds up to 60, for GH^2 = 1e-10. The three Paper C variants rise like a ln a and cross 1 near 20 e-folds; Glavan et al. and the audit stay flat near 2e-9. Right: the real part of the relative correction for three counterterm choices, with slopes +2/3, 0 and -2/3; Glavan et al. (lines) and the audit (markers) coincide.](../code/post_audit_glavan/E_evolution/mode_evolution.png)

*Rescaled frame, corrected operator; $`a\,u_{\rm CC}\sqrt{2k}\,e^{ik\eta}=1+\tilde u_1/\tilde u_0`$, with $`\tilde u_1`$ the one-loop
part of $`\tilde u`$. "GMPW" stands for Glavan, Miao, Prokopec and Woodard.*
- *Panel (a)* shows $`\vert\tilde u_1/\tilde u_0\vert`$ for $`GH^2=10^{-10}`$. Inputs (1a)–(1c) are late-time forms. Inputs (2)
  and (3) are exact solutions at $`k=Ha(\eta_i)`$ with data at $`a_0=1.25`$, for the two constant choices "no bare counterterm" and
  "no induced mass". They stay near $`2\times10^{-9}`$, a level set by $`C(k)`$.
- *Panel (b)* shows $`{\rm Re}\,[\tilde u_1/\tilde u_0]`$ in units $`GH^2/\pi`$ for three corresponding constant choices:
  $`\delta_{\rm fin}=-1/(24\pi^2)\Leftrightarrow c_3=0`$ (slope $`+\tfrac23`$), $`\delta_{\rm fin}=0\Leftrightarrow c_3=-1/(24\pi^2)`$
  (slope 0) and $`\delta_{\rm fin}=+1/(24\pi^2)\Leftrightarrow c_3=-1/(12\pi^2)`$ (slope $`-\tfrac23`$). The non-secular constants,
  which set only the offset, are $`\gamma_{\rm fin}=0`$ and $`\mu=H/2`$, with the audit's free $`H^2\nabla^2`$ constant matched to
  them (its map to $`\gamma_{\rm fin}`$ was not worked out, Sec. 8). Glavan et al. (lines) and the audit (markers) agree to
  $`3\times10^{-19}`$.

A PDF version is [`mode_evolution.pdf`](../code/post_audit_glavan/E_evolution/mode_evolution.pdf).

### 5.4 Glavan et al. against the audit, order by order

The two complete sources were compared exactly in $`k`$. On the tree mode, a local term gives a polynomial in $`k/a`$ of degree at
most 4, possibly with $`\ln a`$. The counterterms act only at $`(k/a)^0`$ (the $`H^4a^2`$ structure) and at $`(k/a)^2`$ (the
$`H^2\nabla^2`$ structure). Every other order is a parameter-free prediction. The table lists the coefficients of the complete
source, each taken relative to the audit's flat-space representation of the nonlocal kernel:

| order | audit, corrected tables | Glavan et al. (115) | status |
|---|---|---|---|
| $`(k/a)^0`$ | $`16\pi^2c_3+\tfrac23`$ | $`-16\pi^2\delta_{\rm fin}`$ | $`H^4a^2`$ counterterm: $`c_3=-\delta_{\rm fin}-\tfrac1{24\pi^2}`$ |
| $`(k/a)^1`$ | $`-9i`$ (kinetic) $`+\tfrac{8i}{3}`$ (cross) $`+0`$ (CC–CC) $`=-\tfrac{19i}{3}`$ | $`-\tfrac{19i}{3}`$, from its $`\partial\cdot\partial'`$ $`\ln(aa')`$ term | **equal** |
| $`(k/a)^2\ln a`$ | $`-10`$ (kinetic) | $`-10`$, from its $`\vec\nabla\cdot\vec\nabla'`$ $`\ln(aa')`$ term | **equal** |
| $`(k/a)^2`$ | a constant | a constant | $`H^2\nabla^2`$ counterterm |
| $`(k/a)^3`$, $`(k/a)^4`$ | 0 | 0 | **equal** |

The nonlocal parts agree term by term: the source of the nonlocal terms of (115) minus the audit's flat-space source is a single
$`H^2\nabla^2`$-type contact term. This holds in series through $`k^6a^{-6}`$ and pointwise to $`4\times10^{-16}`$. With
corresponding constants ($`c_3=-\delta_{\rm fin}-\tfrac1{24\pi^2}`$, and the free $`H^2\nabla^2`$ constants matched) the two complete
one-loop mode functions coincide to $`10^{-21}`$.

So the local $`\ln(aa')`$ terms of (115) are bookkeeping of the flat-space representation, but not empty bookkeeping. In that
representation they carry exactly the counterterm-independent $`O(k/a)`$ and $`O((k/a)^2\ln a)`$ contact terms that the audit's
covariant tables carry. This agreement also confirms, beyond the secular coefficient, the contact content of the audit's corrected
kinetic table ($`-9i`$, $`-10\ln a`$) and cross table ($`\tfrac{8i}3`$).

## 6. What this means for the audit

### Results: unchanged

No finding, classification, corrected value or conclusion of the audit changes. The corrected kernel, the corrected residues and
the counterterm space agree with Glavan et al.'s independent calculation in the same gauge and scheme. The absence of secular
growth, and the late-time mass shift with its coefficient $`16\pi^2c_3+\tfrac23`$, follow equally from their self-mass; the mode
equation for it was solved here (task E), since Glavan et al. did not solve it.

### Two slips in the audit's records

Both are minor, and the audit's files were left as they were. This is exactly what changes:

1. **A line of G10's stored output.** C Table II row 4 prints an entry $`\gamma\ln(aa')/x`$ with $`\gamma=-30`$. G10's code
   (`g10_tables.row_value`, branch `'G'`, through `g10_engine.S_raw(..., lnaprime=True)`) applies the weight $`\ln a'`$ instead of
   $`\ln(aa')=\ln a+\ln a'`$. It therefore omits $`\gamma\ln a\cdot a\,S_3[1/x]`$, whose non-falling part is $`+30\ln^2a-30\ln a`$.
   - What changes: in [`code/G10/expected_output/check_G10b_resulttables.txt`](../code/G10/expected_output/check_G10b_resulttables.txt),
     the Table IX line "complete non-falling source from these rows (raw, beyond paper format)" should read
     $`\tfrac{131}{3}\ln^2a-\tfrac{13}{6}\ln a-\tfrac{461}{12}+\tfrac{8\pi^2}{9}`$ instead of
     $`\tfrac{41}{3}\ln^2a+\tfrac{167}{6}\ln a-\tfrac{461}{12}+\tfrac{8\pi^2}{9}`$. The audit's independent engine T33 already
     gives the corrected value (`code/T33/expected_output/derived_N6.txt`). Task E's `check_E1_paperC.py` adds the missing term
     and agrees with T33.
   - What does not change: the $`a\ln a`$ and $`a`$ coefficients, every diagnosis of a printed Total, the corrected tables (they
     have no $`\ln(aa')`$ entry), and every finding. No document quotes the affected line.
2. **An illustrative number for $`C(k)`$.** The findings list (Sec. 8.4), [page 12](12-complete-list-of-findings.md), the summary
   chapter of the notes, the G12 notes and Sec. 6 of the paper in preparation illustrate the initial-state dependence of $`C(k)`$
   by a change of $`-20.0-46.2i`$ at $`k=H`$ between $`a_0=1.25`$ and $`1.67`$ (from G12c). G12c used the flat-space representation of
   the nonlocal source plus the paired constant only, without the falling contact terms of Sec. 5.4.
   - What changes: with the complete source the example is $`-19.6-47.4i`$ (with the $`H^2\nabla^2`$ constant set to 0) or
     $`-20.7-48.3i`$ (with the constant used in the figure) ([W1](../code/post_audit_glavan/W_writeup_checks/)).
   - What does not change: the statement that $`C(k)`$ depends on $`a_0`$ and is not fixed by the late-time analysis, and every
     secular coefficient.

### A wording refinement

The audit says that no local $`\ln(aa')`$ term survives (T27 (3); the findings list; the paper in preparation). This holds in the de
Sitter representation that Papers A–C and the audit use, with logarithms of $`y`$. It is not a statement about every
representation. In a flat-space representation with a constant comoving scale, such as Glavan et al.'s, local $`\ln(aa')`$ terms
with coefficients $`-\tfrac12`$ times the residues appear together with non-covariant nonlocal logarithms, and the complete result
is the same up to finite counterterms. The audit's diagnosis of the printed $`\ln(aa')`$ line of Paper B (S9, S10, S20) is
unaffected: it concerns the papers' own representation.

### Limitations the comparison bears on

Two limitations of the audit remain true as statements about the audit, but the comparison now bears on them:
- **The vanishing CC–CC kernel (S5)** was established exactly in a reduced form, and from the definition only at sample points.
  K3 adds 8 new point pairs, 5 of them timelike, with the audit's own engines (its other 5 points repeat those of G02 and G11).
  Glavan et al. find their bb diagram finite and purely local by an analytic computation, which was transcribed here, not
  re-derived.
- **The cross ($`-\tfrac53`$) and CC–CC ($`\tfrac13`$) parts of the constant $`\tfrac23`$** were not re-derived in the audit by an
  independent dimensional-regularization computation. Glavan et al.'s finite terms give the same four values, $`2+0-\tfrac53+\tfrac13`$,
  diagram by diagram (K2, E).

### Corrections to the earlier post-audit text

Three statements of the earlier post-audit text (pages 12 and 13, the summary chapter of the notes, and the paper in preparation)
were corrected while this page was written:
- **Eq. (101) prints $`16\pi^{D/2}`$**, not $`16\pi^2`$. A 300 dpi render of arXiv:2003.02549v2 (PDF page 19) shows it; the earlier
  remark came from the garbled text extraction. The pole term agrees exactly as printed.
- **"The later calculations test only the flat-space content"** now holds only for Fröb's results and Eq. (101). Eq. (115) tests
  the full kernel, the divergences and the late-time behaviour.
- **Glavan et al.'s late-time remark** was paraphrased too loosely. They note that Paper C's result grows, and that with their (115)
  the free constant $`\delta_{\rm fin}`$ can be chosen to absorb any such enhancement. This holds for (115), as task E confirms;
  Paper C's printed growth itself cannot be absorbed by any finite counterterm.

The referee of this comparison made two further wording corrections afterwards. Glavan et al. did not choose
$`\delta_{\rm fin}=0`$; they expect that the finite part can be chosen to remove any secular enhancement. "Their choice
$`\delta_{\rm fin}=0`$" on pages 10, 12, 13 and in the overview README was therefore changed to "the choice $`\delta_{\rm fin}=0`$ of
their finite constant". And the statement that K3 adds 13 further evaluations of the definition was corrected: five of its 13 point
pairs are the audit's own G02 and G11 points, so it adds 8 new ones.

## 7. Conclusion

Glavan et al.'s Eq. (115) is an independent calculation of the same self-mass, in the same gauge and scheme. The audit's corrected
result agrees with it at every level tested:
- the nonlocal kernel at $`x\neq x'`$, to all orders in $`H`$ and diagram by diagram;
- the definition of the self-mass at 13 point pairs;
- the divergences;
- the local terms, up to the finite counterterms;
- the late-time mode function.

Inserted into the corrected mode equation, both give the same one-loop mode function for corresponding constants. Its only
secular term is a de Sitter mass shift, $`\kappa^2H^2[c_3+1/(24\pi^2)]\ln a=-\kappa^2H^2\delta_{\rm fin}\ln a`$, which the free finite
counterterm sets and which vanishes for $`c_3=-1/(24\pi^2)`$, i.e. $`\delta_{\rm fin}=0`$. With no bare counterterm both give
$`+\tfrac23\,\kappa^2H^2/(4\pi)^2`$ per unit $`\ln a`$.

Paper C's printed result, and its printed tables even with the corrected operator and sign, grow like $`a\ln a`$ without
redshifting. They would break perturbation theory after about 20 e-folds at $`GH^2=10^{-10}`$, and no finite counterterm can repair
this. The comparison changes no result of the audit. It found two minor slips in the audit's records and refines one statement.

## 8. Limitations of this comparison

- **Gauge.** Both calculations use the same gauge and dimensional regularization, so the comparison says nothing about gauge
  dependence.
- **Glavan et al.'s derivation was not repeated.** Their printed equations were compared with ours and checked for internal
  consistency.
- **Pointwise checks.** The numerical kernel checks are pointwise at $`x\neq x'`$. The symbolic identity of K1 holds at every
  $`x\neq x'`$ off the light cone. Equality on the light cone follows from both sides being boundary values of the same function
  with the same $`i\epsilon`$, and was not tested separately.
- **Finite constants.** The explicit map from $`\alpha_{\rm fin}`$, $`\beta_{\rm fin}`$, $`\gamma_{\rm fin}`$ to the audit's
  $`\Delta c_1`$, $`\Delta c_2`$, $`\Delta c_4`$ was not worked out. Membership of the difference in the counterterm space is
  proved structurally. The bound used there (the difference of two extensions of a kernel of this degree has at most four
  derivatives) is stated, not coded. The $`H^4a^2`$ component is fixed exactly by the late-time comparison. The missing map affects
  only $`C(k)`$.
- **The order-by-order comparison** uses the audit's tables in one representation (kinetic and cross canonical, Paper A booking V5).
  It relies on the audit's result (G09, T25) that their renormalized local part is of counterterm form. The contact orders were
  tested through $`(k/a)^4`$, every order a local term of this dimension can reach.
- **Initial state.** The late-time evaluation ignores initial-surface terms, as the audit does. The constant $`C(k)`$ and the falling
  terms depend on the initial state (a sharp initial surface at $`a=1`$, data at $`a_0=1.25`$) and on the non-secular constants.
- **Paper C's own forms.** Inputs (1a) and (1b) are Paper C's late-time forms, built on C (54); for the printed inputs, (54) is not
  exact (T33).
- **Transcriptions** were made from page renders of arXiv:2003.02549v2, arXiv:1708.01831v3 and the Erratum.

## Where the numbers come from

All scripts are standalone (SymPy and mpmath; the figure also needs matplotlib) and reproduce their stored outputs in
`expected_output/`.

| result | script |
|---|---|
| nonlocal part of (115) = T27 (5), term by term, diagram by diagram, canonical form | [`K1_nonlocal/check_K1a_symbolic.py`](../code/post_audit_glavan/K1_nonlocal/check_K1a_symbolic.py) (~30 s) |
| the same by finite differences at 90 digits; sensitivity to misreadings | [`K1_nonlocal/check_K1b_numeric.py`](../code/post_audit_glavan/K1_nonlocal/check_K1b_numeric.py) (~3 s) |
| counterterm dictionary, exact in $`D`$ | [`K2_local/check_K2a_counterterms.py`](../code/post_audit_glavan/K2_local/check_K2a_counterterms.py) |
| poles = corrected residues | [`K2_local/check_K2b_poles.py`](../code/post_audit_glavan/K2_local/check_K2b_poles.py) |
| mechanism of the local $`\ln(aa')`$ terms; both cross-renormalizations | [`K2_local/check_K2c_ln_mechanism.py`](../code/post_audit_glavan/K2_local/check_K2c_ln_mechanism.py) |
| dilatation covariance; logarithms in $`y`$; covariance of T27's tables | [`K2_local/check_K2e_dilatation.py`](../code/post_audit_glavan/K2_local/check_K2e_dilatation.py) |
| local covariant symmetric kernels = counterterm space | [`K2_local/check_K2f_structure.py`](../code/post_audit_glavan/K2_local/check_K2f_structure.py) |
| per-diagram late-time constants $`2,0,-\tfrac53,\tfrac13`$ | [`K2_local/check_K2g_late_time.py`](../code/post_audit_glavan/K2_local/check_K2g_late_time.py) |
| the definition at 13 point pairs; controls | [`K3_arbiter/check_K3_arbiter.py`](../code/post_audit_glavan/K3_arbiter/check_K3_arbiter.py), [`check_K3_glavan115.py`](../code/post_audit_glavan/K3_arbiter/check_K3_glavan115.py) |
| input (1): Paper C as printed; the G10 slip | [`E_evolution/check_E1_paperC.py`](../code/post_audit_glavan/E_evolution/check_E1_paperC.py) |
| input (2): (115) in the mode equation, exactly in $`k`$ | [`E_evolution/check_E2_glavan.py`](../code/post_audit_glavan/E_evolution/check_E2_glavan.py) |
| input (3) and the order-by-order comparison; equal mode functions | [`E_evolution/check_E3_audit_vs_glavan.py`](../code/post_audit_glavan/E_evolution/check_E3_audit_vs_glavan.py) |
| the figure | [`E_evolution/make_figure.py`](../code/post_audit_glavan/E_evolution/make_figure.py) |
| the $`a_0`$-dependence of $`C(k)`$ with the complete source | [`W_writeup_checks/check_W1_Ck_a0.py`](../code/post_audit_glavan/W_writeup_checks/check_W1_Ck_a0.py) |
| referee re-check: the nonlocal terms and diagrams (60), (81); the counterterm dictionary (re-derived) and the residues; the three $`\ln(aa')`$ coefficients; the per-diagram $`2,0,-\tfrac53,\tfrac13`$; the tree-mode sources; the Paper C rows of the table in Sec. 5.2 | [`R_referee/check_R1_independent.py`](../code/post_audit_glavan/R_referee/check_R1_independent.py) (~3 s) |

On 20 October 2026 the eleven scripts of K1–K3, the three checks of E and the check of W were re-run one at a time while this page
was written, and all reproduced their stored outputs. `make_figure.py` was run by task E. The referee of this comparison re-ran all
fifteen once more, one at a time, with no difference, and re-ran `make_figure.py` after relabelling the figure (its printed output
is unchanged).
