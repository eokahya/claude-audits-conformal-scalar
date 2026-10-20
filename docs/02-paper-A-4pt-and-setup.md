# 2. Paper A: conformal 4-point term and 3-point setup (normalization S1)

<sub>[Overview (README)](../README.md) · Tasks T03 and T04 of the sequential audit · IDs (S1, C7, ...) refer to the canonical list of findings</sub>

*Paper A = S. Boran, E. O. Kahya, S. Park, Phys. Rev. D 90, 124054 (2014), arXiv:1409.7753 (v2 audited). Equation numbers
(A.n) are Paper A's, (B.n) are Paper B's (arXiv:1704.05880v3).*

## What this stage computes

The conformal coupling $`\tfrac12\xi R\phi^2`$ gives the scalar two kinds of vertices with the graviton: a quartic
$`\tilde\phi^2 h^2`$ "seagull" vertex and a cubic $`\tilde\phi^2 h`$ vertex. This stage takes both apart. For the seagull
(4-point) diagram the graviton loop closes on itself at one point, so the answer is a local term $`\propto\delta^4(x-x')`$
whose size is fixed by the coincidence limits of two derivatives of the graviton propagator. For the exchange (3-point)
diagram this stage only builds the *setup*: the overall factor and sign of the formal expression, the contraction with the
graviton propagator, and the seven coefficients $`C_{1a},\dots,C_{3c}`$ that later stages turn into tables. The 4-point
result of Paper A is confirmed exactly, $`2i\kappa^2(H^4a^2/16\pi^2)\delta^4`$. The 3-point setup has the right structure
and signs, but its overall factor is printed as $`-\tilde\kappa^2`$ instead of $`-4\tilde\kappa^2`$: every
conformal–conformal 3-point number of Paper A is a quarter of its value (finding **S1**). Later stages show that the
nonlocal part this factor multiplies vanishes at $`D=4`$ and its local part is absorbed by counterterms, so S1 is real but
ends up without physical consequence.

```mermaid
%%{init: {"flowchart": {"htmlLabels": false, "padding": 18}}}%%
flowchart LR
    A["Conformal coupling<br/>(A.15), (A.22)"] --> B["4-point vertex<br/>φ̃²h²"]
    A --> C["3-point vertex<br/>φ̃²h"]
    B --> D["Coincidence limits<br/>(A.52)-(A.58)"]
    D --> E["2iκ²(H⁴a²/16π²)δ⁴<br/>confirmed"]
    C --> F["Formal expression (A.26)<br/>factor −4κ̃², not −κ̃² (S1)"]
    F --> G["Seven coefficients (A.67)<br/>to the tables of Paper A"]
```

All fields are in the rescaled frame, $`\tilde\phi=a^{D/2-1}\varphi`$ on $`\tilde g=\eta+\kappa h`$; the physical kernel is
$`M^2=(aa')^{D/2-1}\tilde M^2`$. The coupling is $`\tilde\kappa=\frac{D-2}{8(D-1)}\kappa\to\kappa/12`$, and $`D`$ is kept
general throughout.

## Key steps

**1. The seagull term (T03).** The quartic part of (A.15) is
$`\mathcal L_4=-\frac{D-2}{8(D-1)}\kappa^2\tilde\phi^2\sum_{i=1}^{10}c_iQ_i[h]`$, ten graviton bilinears with two
derivatives. Since no derivative acts on $`\tilde\phi`$, the second variation simply puts the bilinears at coincidence:

```math
-i\tilde M^2_{\rm 4pt}(x;x')=-\frac{i(D-2)}{4(D-1)}\,\kappa^2\,\delta^D(x-x')\sum_{i=1}^{10}c_i\,\big\langle Q_i[h](x)\big\rangle_0 .
```

Five of the ten terms (1, 2, 3, 9, 10) have both derivatives on the same graviton field, five have one derivative per field.

**2. Coincidence limits.** With $`i[{}_{\mu\nu}\Delta_{\rho\sigma}]=\sum_I T^I_{\mu\nu\rho\sigma}\,i\Delta_I`$ ($`I=A,B,C`$),
dimensional regularization kills every $`D`$-dependent power of $`y`$ at coincidence. What survives is the $`(y/4)^1`$ term
of each propagator and the de Sitter-breaking $`k\ln(aa')`$ of $`i\Delta_A`$:

```math
\lim_{x'\to x}\partial_\alpha\partial_\beta\, i\Delta_I=\mathcal P\big(s_I\,\eta_{\alpha\beta}+\delta_{IA}\,u_\alpha u_\beta\big),\qquad
\lim_{x'\to x}\partial_\alpha\partial'_\beta\, i\Delta_I=-\mathcal P\, s_I\,\eta_{\alpha\beta},
```

with $`s_A=\frac{D-1}{D}`$, $`s_B=-\frac1D`$, $`s_C=\frac{2}{D(D-2)}`$, $`u_\mu=\delta^0_\mu`$ and
$`\mathcal P=\frac{H^Da^2}{(4\pi)^{D/2}}\frac{\Gamma(D-1)}{\Gamma(D/2)}`$. This reproduces (A.52)–(A.58).

**3. The 4-point result.** Contracting the ten terms gives the values $`(8,20,-16,-32,16,-8,-8,64,-40,-16)`$ at $`D=4`$
(units $`H^4a^2/16\pi^2`$), whose weighted sum is the bracket 6 of (A.59). Exactly in $`D`$:

```math
-i\tilde M^2_{\rm 4pt}=-\frac{D(D^2-9D+16)}{16}\,\frac{\Gamma(D-1)}{\Gamma(D/2)}\,\frac{H^D}{(4\pi)^{D/2}}\;i\kappa^2a^2\,\delta^D(x-x')
\;\xrightarrow{\;D=4\;}\;2i\kappa^2\,\frac{H^4a^2}{16\pi^2}\,\delta^4(x-x').
```

It is finite, has no $`\ln a`$, and has the form $`H^4a^2\delta^D`$ of the $`c_3`$ counterterm. By origin, $`k\ln(aa')`$
contributes $`+4`$ and the de Sitter-invariant part $`-2`$. In the physical frame it is a de Sitter-invariant mass term
$`m^2=-\kappa^2H^4/(8\pi^2)`$, removable by a finite shift of $`c_3`$.

**4. The cubic vertex (T04).** With $`\mathcal L_{\rm 3pt}=-\tilde\kappa\,\phi^2\mathcal R`$ and
$`\mathcal R=-\partial^2h+\partial_\mu\partial_\nu h^{\mu\nu}`$ (so that $`\tilde R^{(1)}=\kappa\mathcal R`$), the variation
picks up the factor 2 from $`\phi^2`$, which is explicit in (A.24)–(A.25):

```math
\frac{\delta S_3}{\delta\phi(x)}=-2\tilde\kappa\,\phi(x)\,\mathcal R(x).
```

**5. The overall factor of (A.26).** In the definition (A.13), $`-i\tilde M^2_{\rm 3pt}=\langle i\,\delta S/\delta\phi(x)\;i\,\delta S/\delta\phi(x')\rangle_0`$,
the only pairing is $`\langle\phi\phi'\rangle_0\langle\mathcal R\mathcal R'\rangle_0`$, so

```math
-i\tilde M^2_{\rm 3pt}(x;x')=i\cdot i\cdot(2\tilde\kappa)^2\,i\Delta_{\rm cf}\,\langle\mathcal R(x)\mathcal R(x')\rangle_0
=-4\tilde\kappa^2\,i\Delta_{\rm cf}\,\langle\mathcal R(x)\mathcal R(x')\rangle_0 ,
```

whereas (A.26) = (B.20) prints $`-\tilde\kappa^2`$. Two independent toy-model computations (brute-force Wick pairings, and the
second Gateaux derivative of the 1PI effective action) give the same factor 4, and Ward identities of the global tests fix it
exactly in $`D`$.

**6. The seven coefficients of (A.67).** Inserting the graviton propagator and dropping $`k\ln(aa')`$ (annihilated exactly,
since every term has a derivative at each point) gives the seven structures of (A.66), with

```math
C_{1a}=-\tfrac{4(D-1)}{D-3},\;\; C_{2a}=-\tfrac{2(D-2)}{D-3},\;\; C_{3a}=\tfrac{4(D-2)}{D-3},\;\; C_b=4,\;\;
C_{1c}=\tfrac{2(D-1)^2}{(D-3)(D-2)},\;\; C_{2c}=\tfrac{2}{(D-3)(D-2)},\;\; C_{3c}=-\tfrac{2(D-1)}{(D-3)(D-2)},
```

i.e. $`(-12,-4,8,4,9,1,-3)`$ at $`D=4`$. If the printed prefactor $`-\tilde\kappa^2`$ is kept, the coefficients that give the
right answer are 4 times these.

## The errors found here

| ID | Where | Printed | Corrected | Effect | Code |
|---|---|---|---|---|---|
| **S1** (T04-1) | (A.26) = (B.20); repeated in (A.60), (A.66), (A.91) and the multipliers of Tables I–IV | $`-\tilde\kappa^2\,i\Delta_{\rm cf}\{\dots\}`$ | $`-4\tilde\kappa^2=i\cdot i\cdot(2\tilde\kappa)^2=-\xi^2\kappa^2`$, $`\xi=\frac{D-2}{4(D-1)}`$ | Every CC–CC 3-point number of Paper A is $`\tfrac14`$ of its value: $`d_i\to4d_i`$, "+Table IV" $`\to-4\times`$ Table IV, the $`9/40`$ term $`\to-9/10`$. Moot after S5/S6 (the nonlocal part it multiplies vanishes at $`D=4`$; the local part is absorbed). Paper C's Table I inherits the factor. Invisible on shell | [`code/T04`](../code/T04/) |
| C7 (T03-1) | (A.18) | $`\partial^\lambda\partial_\mu h_{\mu\nu}`$ | $`\partial^\lambda\partial_\mu h_{\lambda\nu}`$ | typo; (A.19) is right | [`code/T03`](../code/T03/) |
| C8 (T03-2) | (A.21) | every term with one primed and one unprimed derivative; term 6 with the indices of term 7 | terms 1, 2, 3, 9, 10 have both derivatives on one leg | typo; read literally, the bracket would be 18 instead of 6 ($`6i\kappa^2`$ instead of $`2i\kappa^2`$); later equations use the right placement | [`code/T03`](../code/T03/) |
| C9 (T03-3) | (A.51) | $`\delta^D(x-x')`$ missing on the right | restored | typo | [`code/T03`](../code/T03/) |
| C10 (T03-4) | (A.58) | propagator's $`i`$ missing | restored; value $`\mathcal P(D^4-6D^3+9D^2+4D-16)/(D-2)^2`$ confirmed | typo | [`code/T03`](../code/T03/) |
| C11 (T03-5) | (A.59) | prefactor $`i\tilde\kappa^2/3`$ | $`i\kappa^2/3=48\,i\tilde\kappa^2`$ | typo; the final $`2i\kappa^2(H^4a^2/16\pi^2)\delta^4`$ is right | [`code/T03`](../code/T03/) |
| C12 (T03-6) | Paper A Sec. V ("adding these two results will suffice"); abstract; conclusion | KW07's minimally coupled 4-point result plus (A.59) gives the full 4-point part | false: the kinetic/conformal split is frame dependent; the two conformal 4-point kernels differ by a term containing $`24i\kappa^2(H^4a^2/16\pi^2)\ln a\,\delta^4`$ | statement only; no number depends on it, and Paper B uses the rescaled vertices | [`code/T03`](../code/T03/) |
| C13 (T04-2) | (A.67) | $`C_{1c}=\frac{2(D-2)^2}{(D-3)(D-2)}`$, $`C_{3c}=\frac{D-1}{(D-3)(D-2)}`$ (4 and 3/2 at $`D=4`$) | $`\frac{2(D-1)^2}{(D-3)(D-2)}`$ and $`-\frac{2(D-1)}{(D-3)(D-2)}`$ (9 and $`-3`$) | typo: contradicts the paper's own (A.60) and (A.134); the appendix tables were computed with the correct values | [`code/T04`](../code/T04/) |
| K7 (T04-3) | (A.26) = (B.20), middle bracket | trace placement $`i[{}^{\mu\nu}\Delta^\beta{}_\beta]`$ vs $`i[{}^\alpha{}_\alpha\Delta^{\mu\nu}]`$ as printed | contraction reading | convention; identical for the pair-symmetric propagator in use | [`code/T04`](../code/T04/) |

## What was confirmed

* **4-point part:** (A.17), (A.19), (A.20) (as a trace), the prefactor and all ten relative coefficients of (A.21); the
  coincidence limits (A.52)–(A.57) exactly in $`D`$ and in explicit components for $`D=4,\dots,7`$; the value in (A.58); in
  (A.59) the ten values, the bracket sum 6, the final result $`2i\kappa^2(H^4a^2/16\pi^2)\delta^4`$, its finiteness and its
  $`c_3`$ form. The input bracket (A.15) is the exact $`O(\kappa^2)`$ expansion of $`\sqrt{-\tilde g}\tilde R`$ (exact
  polynomial identity for $`D=4,\dots,14`$).
* **3-point setup:** (A.23)–(A.25); the structure and every sign of (A.26), and its sign relative to the definition; (A.27);
  every coefficient of the bracket of (A.60); (A.61); dropping $`k\ln(aa')`$ (exact); (A.65); the structures of (A.66);
  $`C_{1a},C_{2a},C_{3a},C_b,C_{2c}`$; the flat-space relation (A.134); (B.24)–(B.25).
* Contact terms of (A.60) multiply $`F(y)`$ and vanish in dimensional regularization.
* KW07's overall-sign problem cannot occur here: every derivative in the 3-point vertex acts on the graviton.

Limits of these checks: the coincidence rule ($`\delta^D(0)=0`$, $`D`$-dependent powers vanish) is the standard
dimensional-regularization assumption, checked numerically at sample points for $`\mathrm{Re}\,D<0`$; pointwise de Sitter
tests are at sample points.

## Code

Python 3 with SymPy and mpmath only. Every script is standalone, needs no network, and writes only into its own folder. Each
stored output is in `expected_output/`.

**[`../code/T03/`](../code/T03/)** (4-point part; details in its [README](../code/T03/README.md)):

| Script | What it does | Runtime |
|---|---|---|
| `printed_inputs.py`, `printed_targets.py` | printed inputs (A.15), (A.44)–(A.50) and printed targets (A.18)–(A.21), (A.52)–(A.59) as SymPy objects | <1 s |
| `derived.py` | the derivation pipeline: `assemble(inputs)` recomputes every target from the inputs and compares with the print | ~20 s |
| `check_coincidence_explicit.py` | coincidence limits by explicit differentiation in coordinates, $`D=4,\dots,7`$ | ~6 s |
| `check_coincidence_hypergeometric.py` | series coefficients against the closed-form propagators; numerical limits at $`\mathrm{Re}\,D<0`$ | ~2 s |
| `check_components.py` | (A.52)–(A.54) and the ten values by hand-written index sums; the D = 4 numbers of (A.59) | ~6 s |
| `check_terms_21_vs_15.py` | the prefactor and ten coefficients of (A.21) follow from (A.15); (A.59) for each reading of the primes | ~20 s |
| `check_input_bracket15.py` | input sanity check: (A.15) equals the $`O(\kappa^2)`$ part of $`\sqrt{-\tilde g}\tilde R`$ at random configurations | ~2.5 min |
| `verify_jet_wick.py` | verifier, second route sharing no code: exact jet expansion of $`\sqrt{-g}R`$, Wick contraction, closed forms proved for all $`D`$ by a degree bound | ~25 s |
| `verify_coincidence.py` | verifier check of the coincidence limits | ~3 s |
| `seq_check.py` | sequential pass: ledger status, independent recomputation, the frame-dependence finding T03-6 | ~1 s |

```bash
cd code/T03
python3 derived.py        # main derivation and comparison
python3 run_all.py        # all scripts, one at a time; rewrites expected_output/ (~4 min)
```

**[`../code/T04/`](../code/T04/)** (3-point setup; details in its [README](../code/T04/README.md)):

| Script | What it does | Runtime |
|---|---|---|
| `printed_inputs.py` | printed inputs and targets ((A.13)–(A.67), (A.134), (B.20)) with sources | <1 s |
| `derived.py` | `assemble(inputs)`: vertex variation, overall factor of (A.26), (A.60) bracket, the seven coefficients, comparison with the print | ~1 s |
| `check_normalization_toy.py` | the factor 4 (S1) in a toy model by brute-force Wick pairings and by the 1PI effective action | ~4 s |
| `check_contraction_components.py` | brute-force component contraction at $`D=4,5,6`$: (A.60) and the derived (A.67) pass; printed (A.67) fails only in $`C_{1c},C_{3c}`$ | ~17 s |
| `check_flat.py` | the flat-space relation (A.134) and the flat relations that the printed $`C_{1c},C_{3c}`$ violate | ~6 s |
| `check_klog_contact.py` | $`k\ln(aa')`$ is annihilated; contact terms times $`F(y)`$ vanish | ~1 s |
| `check_pointwise_dS.py` | pointwise test in de Sitter coordinates (30 digits): derived coefficients residual ~1e−31, printed (A.67) O(1) | ~105 s |
| `check_verifier_independent.py` | verifier, shares no code: (A.26) to (A.66) for arbitrary $`f(y)`$; factor 4 from the fluctuation determinant; the appendix used the corrected $`C_{1c},C_{3c}`$; the $`d_i`$ and 9/40 term carry the printed factor | ~5 s |
| `check_seq_T04.py` | sequential pass, 40 checks: ledger status, normalization from T01's vertex data, propagation to Paper C's Table I | ~2 s |

```bash
cd code/T04
python3 check_normalization_toy.py   # the factor 4 of finding S1
python3 run_all.py                   # all scripts, one at a time; rewrites expected_output/ (~2-3 min)
```

## Full derivation

Every step (the ten-term table, the coincidence limits, the frame argument behind C12, both routes to the factor 4, the
component contractions and the ledger of the sequential pass) is in the notes: [`../notes/notes.pdf`](../notes/notes.pdf),
chapter 2, "Paper A: the conformal 4-point part and the 3-point setup" (sections T03 and T04).
