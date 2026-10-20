# 1. Foundations: rescaled frame, Feynman rules, definition of $`-iM^2`$, propagators

<sub>[Overview (README)](../README.md) · Tasks T01, T02 · Papers A, B, C</sub>

## What this stage computes

A conformally coupled scalar does not feel the expansion of de Sitter space at tree level: after the
rescaling $`\tilde\phi=a^{D/2-1}\phi`$, $`g_{\mu\nu}=a^2\tilde g_{\mu\nu}`$ it becomes a massless field in flat
space, and gravity enters only through $`\tilde g_{\mu\nu}=\eta_{\mu\nu}+\kappa h_{\mu\nu}`$. Papers A, B and C do the whole
one-loop calculation in this rescaled frame. This stage rebuilds everything the later steps stand on: the
rescaled action and its vertices (the conformal cubic vertex with coupling $`\tilde\kappa`$, the kinetic cubic vertex with
coupling $`\kappa`$, and the quartic vertices); the precise definition and sign of the self-mass-squared
$`-i\tilde M^2`$; how the rescaled kernel $`\tilde M^2`$ is related to the kernel $`M^2`$ of the physical field (the papers
never say); and the propagators, i.e. the graviton propagator taken over from Kahya–Woodard (KW07), the
flat propagator of $`\tilde\phi`$, and the $`\delta`$-function content of mixed derivatives. All of it is derived from the
papers' stated inputs, for general $`D`$, without using the printed targets.

**Bottom line:** the foundations are right. Everything the later steps use is confirmed. The differences found
here are four typos and four unstated conventions, and none of them changes a number. The stage
does fix three facts that later turn out to matter: the exchange prefactor $`-4\tilde\kappa^2`$, the coupling $`\kappa`$ of the
kinetic vertex, and the rescaled-frame mode operator $`\partial_t^2+H\partial_t+k^2/a^2`$.

```mermaid
%%{init: {"flowchart": {"htmlLabels": false, "padding": 18}}}%%
flowchart LR
    A["Physical field φ<br/>on a²(η + κh)"] --> B["Rescale<br/>φ̃ = a^(D/2−1) φ"]
    B --> C["Flat massless φ̃<br/>on η + κh"]
    C --> D["Compute kernel<br/>M̃²(x;x′)"]
    D --> E["Map back<br/>M² = (aa′)^(D/2−1) M̃²"]
```

## Key steps

**Weyl identity, with the total derivative written out.** For $`g=\Omega^2\tilde g`$, $`\phi=\Omega^{(2-D)/2}\tilde\phi`$ and the
conformal coupling $`\xi=(D-2)/(4(D-1))`$, the matter Lagrangian is invariant up to an explicit divergence, which
A (8) = B (8) = C (6) omit (harmless for the vertices):

```math
\mathcal L_{\rm Mat}(\phi,g)=\mathcal L_{\rm Mat}(\tilde\phi,\tilde g)+\partial_\mu\Big[\tfrac{D-2}{4}\,\tilde\phi^{2}\sqrt{-\tilde g}\,\tilde g^{\mu\nu}\partial_\nu\ln\Omega\Big].
```

**Vertices.** Expanding $`\sqrt{-\tilde g}\,\tilde R`$ pointwise to $`O(\kappa^2)`$ reproduces all ten coefficients of A (15) = B (15).
The two cubic vertices are

```math
\mathcal L_{\rm 3pt}=-\tilde\kappa\,\tilde\phi^2\big(\partial_\mu\partial_\nu h^{\mu\nu}-\partial^2h\big),\quad
\tilde\kappa=\frac{(D-2)\,\kappa}{8(D-1)}\ \Big(\to\frac{\kappa}{12}\Big),\qquad
\mathcal L_{\rm K3pt}=-\tfrac12\kappa\,\partial_\mu\tilde\phi\,\partial_\nu\tilde\phi\big(-h^{\mu\nu}+\tfrac12\eta^{\mu\nu}h\big).
```

A Weyl-mode test ($`h_{\mu\nu}=\sigma\eta_{\mu\nu}`$) checks their relative normalization and sign at every $`D`$, and the
quartic vertices too.

**Definition and sign of the self-mass.** With $`\tilde\Gamma=\tilde S-\tfrac12\iint\tilde\phi\tilde M^2\tilde\phi`$, the one-loop
$`O(\kappa^2)`$ part of the 1PI two-point function is

```math
-i\tilde M^2(x;x')=\Big\langle i\frac{\delta\tilde S_3}{\delta\tilde\phi(x)}\,i\frac{\delta\tilde S_3}{\delta\tilde\phi(x')}\Big\rangle_0
+\Big\langle i\frac{\delta^2\tilde S_4}{\delta\tilde\phi(x)\,\delta\tilde\phi(x')}\Big\rangle_0 ,
```

which is exactly A (13), (14) = B (13). The effective equation is $`\partial^2\tilde\phi-\int d^Dx'\,\tilde M^2\tilde\phi'=0`$ (C (9)). Since
$`\delta\tilde S_3/\delta\tilde\phi=-2\tilde\kappa\,\tilde\phi\,R^{(1)}`$, the conformal–conformal exchange carries the prefactor
$`(i\cdot(-2\tilde\kappa))^2=-4\tilde\kappa^2`$. A (26) prints $`-\tilde\kappa^2`$; that is finding S1, settled in T04.

**Frame map (not stated in the papers).** The rescaling is linear and field independent, so
$`\tilde\Gamma[\tilde\phi]=\Gamma[a^{1-D/2}\tilde\phi]`$, and

```math
M^2(x;x')=(aa')^{\frac D2-1}\,\tilde M^2(x;x')\qquad(M^2=aa'\tilde M^2\ \text{at}\ D=4),
```

with the coordinate measure $`d^Dx'`$ in both frames and for each Schwinger–Keldysh polarity. Mode functions map as
$`u=a^{1-D/2}\tilde u`$ ($`u=\tilde u/a`$ at $`D=4`$).

**Propagators.** The graviton sector A (31)–(50) = B (30)–(48) is KW07 term by term. The papers print the first
coefficient of A (48) correctly; KW07 has a typo there. The tensor factors invert the kinetic operator, and the
$`A,B,C`$ series solve their equations for general $`D`$. The free $`\tilde\phi`$ is a flat massless field, and its Feynman
propagator, normalized by the kink lemma, is

```math
i\Delta_{\rm cf}=\frac{\Gamma(\frac D2-1)}{4\pi^{D/2}\,\Delta x^{D-2}}=(aa')^{\frac D2-1}F(y),
\qquad F(y)=\frac{H^{D-2}}{(4\pi)^{D/2}}\,\Gamma\big(\tfrac D2-1\big)\Big(\frac4y\Big)^{\frac D2-1},
```

where $`F`$ is the de Sitter conformal propagator of the physical field (A (34)).

**$`\delta`$-function rules.** Mixed derivatives produce a contact term whose power of $`a`$ depends on the frame:

```math
\partial_\mu\partial'_\nu\,\mathcal G\supset\delta^0_\mu\delta^0_\nu\,\frac{i}{a^{D-2}}\,\delta^D(x-x')\ \ (\mathcal G=i\Delta_A,i\Delta_B,i\Delta_C,F),
\qquad
\partial_\mu\partial'_\nu\big[(aa')^{\frac D2-1}F\big]\supset\delta^0_\mu\delta^0_\nu\,i\,\delta^D(x-x').
```

The coefficient was obtained in three ways (the kink lemma, the field equations, the mode Wronskian). Paper B uses the
correct net coefficient $`i`$ (B (65) and the third line of B (69) show this).

## The errors found here

All are typos or conventions with no numerical consequence. IDs refer to the canonical findings list (C = typo,
K = convention).

| ID | Where | Printed | Corrected | Effect | Code |
|---|---|---|---|---|---|
| C1 (T01-1) | A (12) = B (12) | the $`O(\kappa^2)`$ bracket labelled $`\tilde R`$ | it is the expansion of $`\sqrt{-\tilde g}\,\tilde R`$; the true $`\tilde R^{(2)}`$ has no $`h\,\partial^2h`$, $`h\,\partial_\mu\partial_\nu h^{\mu\nu}`$ terms (difference $`\tfrac12 h R^{(1)}`$) | none: A (15) = B (15) use the bracket correctly | [`T01`](../code/T01/) |
| C2 (T01-2a) | A (2), its restatement, B (1); also A (130) = B (177), C (9), (20) | $`-\tfrac16 R\phi`$ | $`-\xi\sqrt{-g}R\phi=-\tfrac14 D(D-2)H^2a^D\phi`$ | none: A and B never solve these equations; cosmetic in C, where $`\sqrt{-\tilde g_0}=1`$ | [`T01`](../code/T01/) |
| C30 (T01-2b) | B (1) | $`\partial_\mu(\sqrt{-g}g^{\mu\nu}\partial_\mu\phi)`$ | $`\partial_\nu\phi`$ | none | [`T01`](../code/T01/) |
| C31 (T02-1) | B (29) | $`\hat g=\eta`$, $`\hat R=0`$ | $`\hat g=a^2\eta`$, $`\hat R=D(D-1)H^2`$ (= A (31)) | none: B uses the de Sitter operators throughout | [`T02`](../code/T02/) |
| K1 (T01-2c) | frame of the kernel in A (2), B (1), A (130) = B (177) | $`M^2`$, frame not stated | the papers compute $`\tilde M^2`$; the physical kernel is $`M^2=(aa')^{D/2-1}\tilde M^2`$ | none in A, B; C stays in the rescaled frame; every physical-frame statement must use the map | [`T01`](../code/T01/) |
| K2 (T02-2) | $`i\Delta_{\rm cf}`$ in A (49)–(50), B (47)–(48) | $`i\Delta_{\rm cf}`$, defined in B (32) as $`(aa')^{D/2-1}F`$ | inside the $`B`$, $`C`$ series it must be $`F(y)`$ (A (34)) | none; read literally, B (47)–(48) would not be de Sitter invariant | [`T02`](../code/T02/) |
| K3 (T02-3) | B (18) = A (20) | repeated index $`\nu`$ | it is the $`\nu`$-trace of $`\langle h^{\mu\nu}(x)h_{\rho\sigma}(x')\rangle_0`$, a true identity | none | [`T02`](../code/T02/) |
| K4 (T02-4) | A (64) = B (59) | $`i\Delta_A\equiv A(y)`$ | $`i\Delta_A=A(y)+k\ln(aa')`$ | none: exact in A's 3-point part, and B restores the log in (61) | [`T02`](../code/T02/) |

**Facts fixed here that later steps need** (the verdicts belong to the later tasks):

- conformal–conformal exchange prefactor $`-4\tilde\kappa^2`$, not $`-\tilde\kappa^2`$ (S1, T04);
- the kinetic cubic coupling is $`\kappa`$, so the cross part scales as $`\kappa\tilde\kappa`$ (S26, T18);
- the rescaled-frame mode operator is $`\partial_t^2+H\partial_t+k^2/a^2`$; C (27) prints $`3H\partial_t`$ (S39, T29);
- the inner $`\delta`$ alone does not give the extra $`H^4a^2`$-type terms in the localized lines of B (64), (66), (69) (B6 and related items, T14, T15).

## What was confirmed

- A (7)–(11), (13)–(16) and B (7)–(16): expansions, the diagram definitions with the definition sign, the Weyl
  identity up to a total derivative. A (15) = B (15): prefactor, linear term and all ten $`O(\kappa^2)`$ coefficients.
  A (22) = B (19) with $`\tilde\kappa`$; A (28) = B (21) with $`\kappa`$; B (14); C (6)–(9), (57).
- KW07's overall-sign error is not inherited: A and B carry the definition sign.
- The graviton sector A (31)–(50) = B (30)–(48) = KW07 (I.9)–(I.28), term by term (the operator A (37) is used as
  given, not re-derived from the gauge-fixed action). This includes the first coefficient $`\Gamma(D/2-1)`$ of A (48), the
  tensor algebra, and $`T^A+T^B+T^C`$ = flat de Donder tensor.
- A (62) = B (55) = C (12) (the de Sitter $`\square`$); A (63) = B (32) = B (58) = B (175)–(176) (the flat propagator of
  $`\tilde\phi`$); the $`\delta`$ rule B (60); A (33), C (13).
- A (1) as a literature statement (never used later).

## Code

Each folder holds standalone SymPy/mpmath scripts with stored outputs in `expected_output/`. Printed values are
read only from `printed_inputs.py`, and only for comparison.

[`../code/T01/`](../code/T01/): rescaled action, vertices, definitions, frame map.

| Script | What it checks | Runtime |
|---|---|---|
| [`check_seq_T01.py`](../code/T01/check_seq_T01.py) | Compact re-check with independent code (plain fractions, no SymPy for the curvature): $`\tilde R`$ and $`\sqrt{-\tilde g}\tilde R`$ from exact random jets, Weyl obstructions, vertex tests, the Hessian model, the frame map | ~1 s |
| [`check_curvature_bracket.py`](../code/T01/check_curvature_bracket.py) | Exact $`R`$ and $`\sqrt{-g}R`$ to $`O(\kappa^2)`$ against the printed brackets A (12)/(15); unique rank-10 fit | ~2 min |
| [`check_weyl_identity.py`](../code/T01/check_weyl_identity.py) | Weyl identity with its total derivative, for several metric types, with negative controls | ~10 s |
| [`check_vertices.py`](../code/T01/check_vertices.py) | B (14), A (28) = B (21), A (22) = B (19); polarization and Weyl-mode tests | ~3 min |
| [`check_definitions.py`](../code/T01/check_definitions.py) | Finite-dimensional model: Hessian formula = A (13) + A (14); opposite sign fails; $`\tilde M^2`$ to $`M^2`$ map | ~1 s |
| [`check_frame_map.py`](../code/T01/check_frame_map.py) | Tree identity at symbolic $`D`$; the printed curvature term leaves $`2H^2(a^3-1/a)f`$; kernel map; C (57) | ~10 s |
| [`verify_independent.py`](../code/T01/verify_independent.py) | Verifier's separate routes (covariant Riemann, Jacobi's formula, 0-dimensional model) | ~2–3 min |
| [`derived.py`](../code/T01/derived.py) | Derived targets, `assemble(inputs)`, comparison and verdict table, ledger entries | < 2 s |

[`../code/T02/`](../code/T02/): propagators and $`\delta`$ rules.

| Script | What it checks | Runtime |
|---|---|---|
| [`check_series.py`](../code/T02/check_series.py) | The $`A,B,C`$ series A (48)–(50) solve A (43) for general $`D`$; first coefficient of A (48) | 3 s |
| [`check_tensor.py`](../code/T02/check_tensor.py) | $`P_I\cdot T^J=\delta_{IJ}`$; sum of the $`T^I`$ = flat B (179) tensor | 13 s |
| [`check_rescaled.py`](../code/T02/check_rescaled.py) | A (62); conformal identity; A (63) = B (175); the literal flat reading of B (47) fails | 1 s |
| [`check_delta.py`](../code/T02/check_delta.py) | Kink lemma; nascent-$`\delta`$ numerics for the contact coefficients | 14 s |
| [`check_seq.py`](../code/T02/check_seq.py) | Sequential pass: truncated series in the operator, negative controls, frame consistency with T01 | 2 s |
| [`check_verifier.py`](../code/T02/check_verifier.py) | Verifier's routes: symbolic-$`D`$ tensor algebra, hypergeometric forms, mode Wronskian, hand-off to T14/T15 | 3 s |
| [`derived.py`](../code/T02/derived.py) | `assemble(inputs)`, comparison with the printed targets | 2 s |

```bash
cd code/T01
python3 check_seq_T01.py
python3 derived.py

cd ../T02
python3 check_seq.py
python3 check_verifier.py
```

Expected: every line `True` or residual 0, except the lines meant to fail (the printed A (12) bracket read as
$`\tilde R`$, the opposite-sign controls, the printed curvature term of A (2)). The folder READMEs list them. The
first-pass T01 scripts were not re-run in the sequential pass, to keep the load on the shared machine low;
their stored outputs are those of the first pass, which the verifier had reproduced.

## Full derivation

The step-by-step derivation is in the notes PDF ([`../notes/notes.pdf`](../notes/notes.pdf)), chapter "Foundations:
rescaled frame, Feynman rules, definition of -iM^2, propagators" (sections T01 and T02). It covers the Weyl
rescaling, the five curvature pieces and their coefficient table, the cubic and quartic Weyl-mode tests, the cumulant
derivation of the diagram definitions, the frame map, the tensor inversion, the series recursions and the three
routes to the $`\delta`$ coefficients.
