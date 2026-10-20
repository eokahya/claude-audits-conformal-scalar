# E — The one-loop mode function versus the scale factor, for three inputs (post-audit comparison)

This folder solves the corrected one-loop mode equation of the conformally coupled scalar at late times for three
self-masses:
1. Paper C as printed;
2. the renormalized self-mass (115) of D. Glavan, S. P. Miao, T. Prokopec, R. P. Woodard, Phys. Rev. D 101, 106016
   (2020), arXiv:2003.02549 ("GMPW");
3. the audit's corrected result.

**Provenance.** GMPW was not used during the audit. No agent had the paper or web access. The audit's findings were
fixed at 10:17 local time on 20 Oct 2026, and the paper was supplied at 16:20. This comparison was made afterwards, at
the author's request. Nothing in the audit was changed.

## The question

The mode equation is the Schwinger–Keldysh equation of the rescaled field, with the operator corrected in T29:

```math
\Big[\partial_t^2+H\partial_t+\frac{k^2}{a^2}\Big]\tilde u_1=-\frac{1}{a^2}\int d\eta'\,\tilde u_0(\eta',k)\int d^3x'\,\tilde M^2_{\rm ret}(x;x')\,e^{i\vec k\cdot(\vec x'-\vec x)},
\qquad \tilde u_0=\frac{e^{-ik\eta}}{\sqrt{2k}} .
```

The physical mode is $`u_{\rm CC}=\tilde u/a`$, so $`a\,u_{\rm CC}\sqrt{2k}\,e^{ik\eta}=1+\tilde u_1/\tilde u_0`$. Here $`\tilde u_1`$
is the one-loop part of $`\tilde u`$, so it contains the factor $`\kappa^2`$ (GMPW's (120) factors it out instead:
$`\tilde u=\tilde u_0+\kappa^2u_1`$). For each input the task asks for:
- the late-time $`\tilde u_1`$ and $`u_{\rm CC}`$;
- which free finite constants matter;
- whether a choice of them removes every secular term;
- a figure of the relative correction against $`\ln a`$.

## Answer in brief

**(1) Paper C, as printed** (`check_E1_paperC.py`).
- (1a) C (56) = Erratum (6), with (44), gives
  $`\tilde u_1/\tilde u_0=\tfrac{1201}{160}a\ln a-\tfrac{50033}{960}a-(\Delta c_4-\tfrac34)\ln a`$ (units
  $`\kappa^2H^2/(4\pi)^2=GH^2/\pi`$). In the physical frame (C (58) = Erratum (7)) this is
  $`u_{\rm CC}\sqrt{2k}\to1/a+GH^2[2.389\ln a-16.59]`$, a term that does not redshift. With $`GH^2=10^{-10}`$
  perturbation theory fails after 19.6 e-folds.
- (1b) C's printed result Tables VIII–X, with the correct sign chain and the corrected operator, give
  $`-\tfrac{1201}{80}a\ln a+\tfrac{13409}{120}a`$. C (43)'s printed local line adds
  $`(16\pi^2\Delta c_3+\tfrac{45}{4})\ln a-6\ln^2a`$. The growth stays, with breakdown after 19.0 e-folds.
- (1c) C's printed input Tables I–III, with every later step done correctly, give
  $`-\tfrac1{80}a\ln a+\tfrac{433}{40}a+\tfrac{4349}{240}\ln^3a+\dots`$, with breakdown after 21.8 e-folds. At finite $`k`$
  the $`a\ln a`$ and $`a`$ coefficients become $`k`$-dependent (T33 closed forms). So C (54) is only the
  $`k\vert\eta_i\vert\to0`$ limit for these inputs.
- **No choice of $`\Delta c_1,\dots,\Delta c_4`$ removes the growth.** A finite counterterm gives at most a constant
  source, i.e. a $`\ln a`$ in $`\tilde u_1`$. The $`a\ln a`$ and $`a`$ terms come from the large-distance tails of the
  printed nonlocal tables, and the $`-6\ln^2a`$ from the printed local $`\ln(aa')H^4`$ term.

**(2) GMPW (115)** (`check_E2_glavan.py`). All of (115) is inserted: its three nonlocal terms, all its local terms
with their $`\ln(aa')`$ weights, and symbolic $`\alpha_{\rm fin},\dots,\delta_{\rm fin}`$ and $`\mu`$. The result is exact in
$`k`$; C (54) is not used.
- On the tree mode, the local terms give the conformal-time source
  $`\Sigma_{\rm loc}/\tilde u_0=\kappa^2[-\delta_{\rm fin}H^4a^2-\tfrac{19}{48\pi^2}ikH^3a-(\tfrac{5}{8\pi^2}\ln a+\gamma_{\rm fin})H^2k^2]`$.
  This was checked by two independent methods.
  - $`\alpha_{\rm fin}`$, $`\beta_{\rm fin}`$ and the $`\alpha`$-type $`\ln(aa')`$ term give exactly zero at every $`k`$. Their
    structures contain $`\partial^2`$ or $`\partial'^2`$ acting on the tree mode, and $`\partial^2\tilde u_0=0`$.
- The three nonlocal terms reduce exactly to initial-time boundary terms. Their source falls like $`c_2(k)/a^2`$ at
  every $`k`$. At $`k=0`$ it equals the audit's flat-representation source
  $`-(21a^2-34a+19)/(3(a-1)^4)`$ for every $`a`$.
- The scale $`\mu`$ enters only through $`\gamma_{\rm fin}+\tfrac{3}{16\pi^2}\ln(4\mu^2/H^2)`$.
- Late time:

  ```math
  \tilde u\to\frac{e^{-ik\eta}}{\sqrt{2k}}\Big\{1-\kappa^2H^2\delta_{\rm fin}\ln a+\kappa^2C(k)\Big\},\qquad
  u_{\rm CC}\to\frac{1}{\sqrt{2k}}\Big\{\frac{1+\kappa^2C(k)}{a}-16\pi GH^2\delta_{\rm fin}\frac{\ln a}{a}\Big\}.
  ```

- **Which constants matter.**
  - $`\delta_{\rm fin}`$ alone sets the secular term.
  - $`\gamma_{\rm fin}`$ (together with $`\mu`$) and the $`\ln(aa')`$ terms affect only the constant $`C(k)`$ and falling
    terms.
  - $`\alpha_{\rm fin}`$ and $`\beta_{\rm fin}`$ have no effect at all.
- **$`\delta_{\rm fin}=0`$ removes every secular term, at every $`k`$.** GMPW expect this on pp. 21–22 but do not
  compute it.
- With no bare $`\phi^2R^2`$ counterterm ($`\delta=0`$ in (114)), the coefficient is $`+\tfrac23`$. This $`\tfrac23`$ is the
  finite $`\tfrac12H^2a^2`$ term of (99); (98) contributes $`\tfrac13`$ of it.

**(3) The audit's corrected result** (`check_E3_audit_vs_glavan.py`, part A).
- $`\tilde u\to\tilde u_0\{1+\kappa^2H^2[c_3+\tfrac{1}{24\pi^2}]\ln a+\kappa^2C(k)\}`$ and
  $`u_{\rm CC}\to(2k)^{-1/2}\{(1+\kappa^2C)/a+(GH^2/\pi)(16\pi^2c_3+\tfrac23)\ln(a)/a\}`$.
- **$`c_3=-1/(24\pi^2)`$ removes every secular term.** This is the no-induced-mass condition.
- $`\Delta c_1`$ and $`\Delta c_4`$ enter only $`C(k)`$, and $`\Delta c_2`$ drops out.

**(2) against (3), at the level of the complete source and exactly in $`k`$** (`check_E3_audit_vs_glavan.py`, parts
B–E). Write the source of the equation above as $`R=e^{ik/a}\hat R`$. A local term acting on the tree mode gives a
polynomial in $`x=k/a`$ of degree at most 4, with possible $`\ln a`$. Counterterms act only at $`x^0`$ ($`H^4a^2`$) and at
$`x^2`$ ($`H^2\nabla^2`$, to which $`V[P_1]`$ reduces). Every other order is a parameter-free prediction.

| order | audit, tables (T33 engine) minus the flat representation | GMPW (115) minus the same flat representation | status |
|---|---|---|---|
| $`x^0`$ | $`16\pi^2c_3+\tfrac23`$ | $`-16\pi^2\delta_{\rm fin}`$ | counterterm: $`c_3=-\delta_{\rm fin}-\tfrac{1}{24\pi^2}`$ |
| $`x^1`$ | $`-9i`$ (kinetic) $`+\tfrac{8i}{3}`$ (cross) $`+0`$ (CC–CC) $`=-\tfrac{19i}{3}`$ | $`-\tfrac{19i}{3}`$ (its $`\beta`$-type $`\ln(aa')`$ term) | **equal** |
| $`x^2\ln a`$ | $`-10`$ (kinetic table) | $`-10`$ (its $`\gamma`$-type $`\ln(aa')`$ term) | **equal** |
| $`x^2`$ | $`\tfrac{97}{90}-s_4`$ | $`2\ell-\tfrac{65}{6}-16\pi^2\gamma_{\rm fin}`$ | counterterm ($`H^2\nabla^2`$) |
| $`x^3`$, $`x^4`$ | 0 | 0 | **equal** |

Here $`\ell=\ln(4\mu^2/H^2)`$, and $`s_4`$ is the audit's renormalized $`H^2\nabla^2`$ coefficient in the representation
II′ canonical + III′ canonical + I′ V5.

The nonlocal parts agree term by term: GMPW's nonlocal source minus the flat one is exactly
$`(2\ell-\tfrac{65}{6})x^2e^{ik/a}`$. This holds in series through $`k^6a^{-6}`$, and pointwise to $`4\times10^{-16}`$ at sample points
($`\eta`$ from $`-0.7`$ to $`-0.001`$, $`k/H=0.3,1,3`$). For corresponding constants the two complete one-loop mode functions coincide, to $`10^{-21}`$
(part E and the figure).

This sharpens K2's conclusion. The local $`\ln(aa')`$ terms of (115) are bookkeeping of the flat representation and
carry no separate physics. In that representation, however, they carry exactly the counterterm-independent $`O(k/a)`$
and $`O(k^2\ln a/a^2)`$ source that the audit's covariant tables carry. They are needed for the agreement, and they
never produce secular growth.

## Late-time results (units restored)

| input | rescaled frame, $`\tilde u_1/\tilde u_0\to`$ | physical frame, $`u_{\rm CC}\sqrt{2k}\to`$ | growth removable by a free constant? |
|---|---|---|---|
| (1a) C (56)+(44) as printed | $`\tfrac{GH^2}{\pi}[\tfrac{1201}{160}a\ln a-\tfrac{50033}{960}a]+\dots`$ | $`\tfrac1a+GH^2[2.389\ln a-16.59]`$ | no |
| (1b) printed VIII–X, corrected operator | $`\tfrac{GH^2}{\pi}[-\tfrac{1201}{80}a\ln a+\tfrac{13409}{120}a-6\ln^2a+\dots]`$ | $`\tfrac1a+GH^2[-4.779\ln a+35.57]`$ | no |
| (1c) printed I–III, all later steps corrected | $`\tfrac{GH^2}{\pi}[-\tfrac1{80}a\ln a+\tfrac{433}{40}a+\tfrac{4349}{240}\ln^3a+\dots]`$ | $`\tfrac1a+GH^2[-0.00398\ln a+3.446]`$ | no |
| (2) GMPW (115) | $`-\kappa^2H^2\delta_{\rm fin}\ln a+\kappa^2C(k)`$ | $`\tfrac{1+\kappa^2C}{a}-16\pi GH^2\delta_{\rm fin}\tfrac{\ln a}{a}`$ | yes, $`\delta_{\rm fin}=0`$ |
| (3) audit | $`\kappa^2H^2[c_3+\tfrac{1}{24\pi^2}]\ln a+\kappa^2C(k)`$ | $`\tfrac{1+\kappa^2C}{a}+\tfrac{GH^2}{\pi}(16\pi^2c_3+\tfrac23)\tfrac{\ln a}{a}`$ | yes, $`c_3=-\tfrac{1}{24\pi^2}`$ |

The secular terms of (2) and (3) resum into a de Sitter mass shift, $`\tilde u\propto a^{\nu-1/2}`$ with
$`\nu=\sqrt{1/4-\kappa^2H^2\delta_{\rm fin}}=\sqrt{1/4+\kappa^2H^2[c_3+1/(24\pi^2)]}`$. The constant $`C(k)`$ depends on the
initial state: the initial time, $`k`$, and the non-secular constants. It diverges for data placed at the sharp initial
surface (G12c). In this table $`C(k)`$ is defined per $`\kappa^2`$; the stored outputs and docs page 14 quote the same constant
in units $`\kappa^2H^2/(4\pi)^2=GH^2/\pi`$ (for example $`-22.146-60.198i`$ at $`k=H`$, $`a_0=1.25`$, $`\delta_{\rm fin}=0`$), so that
there $`u_{\rm CC}\sqrt{2k}\to[1+(GH^2/\pi)C]/a+\dots`$.

## Method

**Units.** $`H=1`$, $`\eta=-1/a`$, memory from $`\eta_i=-1`$ ($`a=1`$). The conformal-time form is
$`(\partial_\eta^2+k^2)\tilde u_1=\Sigma`$, with $`\Sigma e^{i\vec k\cdot\vec x}=-\int d^4x'\tilde M^2_{\rm ret}\tilde u_0e^{i\vec k\cdot\vec x'}`$,
$`\tilde M^2_{\rm ret}=i[T_{++}-T_{+-}]`$ (GMPW (119), audit K17) and $`R=\eta^2\Sigma`$. The solution with zero data at
$`\eta_0`$ is $`\tilde u_1/\tilde u_0=[e^{2ik\eta}I_-(\eta)-I_+(\eta)]/(2ik)`$, with
$`I_\mp=\int_{\eta_0}^{\eta}e^{\mp ik\eta'}\Sigma\,d\eta'`$ (`modesolve.py`).

**Local terms of (115).** A printed term $`c\,\mathcal O\{w(x,x')\,i\delta^4\}`$ gives $`\Sigma=c\int d^4x'\,\mathcal O\{w\delta^4\}\,g(x')`$
on the tree mode $`g`$. It is evaluated in two ways:
- the $`x'`$-derivatives are integrated by parts onto $`g`$;
- the operator is expanded by the product rule, and every derivative of $`\delta^4`$ is moved onto $`F(x,x')g(x')`$.

**Nonlocal terms of (115).** The tools are the audit's retarded Fourier transforms (T33, G12):
- $`\int d^3r\,e^{i\vec k\cdot\vec r}\,i[f_{++}-f_{+-}]=4\pi^2\Lambda_\mu(\Delta\eta)`$ for $`f=\ln(\mu^2\Delta x^2)/\Delta x^2`$, with
  $`\Lambda_\mu(D)=\int_0^Ddr\cos(kr)\ln(\mu^2(D^2-r^2))`$;
- $`4\pi^2\sin(kD)/k`$ for $`f=1/\Delta x^2`$;
- $`-\partial^2\to P=\partial_D^2+k^2`$, with $`P\Lambda=2\cos(kD)/D`$.

With $`J[g]=\int_{\eta_i}^{\eta}g(\eta')\Lambda_{1/2}(\eta-\eta')d\eta'`$, $`U=e^{-ik\eta}`$, and $`\Sigma`$ in units
$`\kappa^2u_0/(16\pi^2)`$, the three terms give:

```math
\Sigma_1=\tfrac16P\big\{\eta\,[P^2J[\eta'U]-2\partial_\eta PJ[U]]\big\},\qquad
\Sigma_2=\tfrac16\big(19P^2J[U]-18k^2PJ[U]\big)-3\ell k^2U,\qquad
\Sigma_3=-2k^2PJ[U]-4k^2U .
```

- $`\Sigma_1`$ is also computed independently by integrating $`\partial'^2`$ by parts. It agrees exactly and is
  elementary.
- The "+1" of the last term of (115) and the scale of its logarithm give only the local $`-4k^2U`$ ($`\gamma`$-type).
- The derivatives are evaluated with the audit's E-route (`g12_flat.py`, an unchanged copy of `code/G12`). Since
  $`PU=0`$ and $`P^2(\eta U)=0`$, only initial-time boundary terms survive.

**Singular local sources.** Write $`t=-\eta`$ and $`E(t)=\mathrm{Ci}(2kt)+i\,\mathrm{Si}(2kt)`$. Two sources are solved in
closed form:
- the $`H^4a^2`$ source, $`\Sigma=U/\eta^2`$, gives
  $`(e^{2ik(\eta-\eta_0)}-1)/(2ik\eta_0)-e^{2ik\eta}[E(t)-E(t_0)]\to\ln a+{\rm const}`$;
- the $`\beta`$-type source, $`\Sigma=(ik/\eta)U`$, gives $`\tfrac12[e^{2ik\eta}(E(t)-E(t_0))-\ln(t/t_0)]\to{\rm const}`$.

All bounded sources are integrated numerically.

**Approximations and their validity.**
- Inputs (2) and (3) use neither C (54) nor a $`k`$-expansion. The sources are exact in $`k`$ (closed forms with Si, Ci).
  Series in $`k`$ and $`1/a`$ are used only as checks, through $`k^6a^{-6}`$ and $`k^4a^{-4}`$.
- The late-time statements are exact asymptotic expansions. They are confirmed by end-to-end numerical solutions at
  $`k/H=0.3,1,3`$, with data at $`a_0=1.25`$ (as in G12c).
- Input (1) is Paper C's own construction, which rests on C (54). For C's printed inputs, (54) is not exact: T33's
  closed forms give $`a\ln a`$ and $`a`$ coefficients $`\propto F(k)`$ and $`h(k)`$, with $`\vert F\vert=0.99,0.91,0.47`$ at
  $`k/H=0.3,1,3`$. It is the superhorizon limit $`k\vert\eta_i\vert\to0`$.

## The figure

`mode_evolution.png` (200 dpi) and `mode_evolution.pdf`.
- Panel (a) shows $`\vert\tilde u_1/\tilde u_0\vert`$ for $`GH^2=10^{-10}`$ against $`N=\ln a`$.
  - Inputs (1a)–(1c) are late-time forms, with $`\Delta c_3=\Delta c_4=0`$. They grow like $`a\ln a`$ and reach 1 near
    20 e-folds.
  - Inputs (2) and (3) are exact solutions at $`k=Ha(\eta_i)`$. They stay near $`2\times10^{-9}`$ for both constant
    choices, a level set by the constant $`C(k)`$.
- Panel (b) shows $`{\rm Re}[\tilde u_1/\tilde u_0]`$ for GMPW (lines) and the audit (markers) with corresponding
  constants:
  - $`\delta_{\rm fin}=-1/(24\pi^2)\Leftrightarrow c_3=0`$: slope $`+\tfrac23`$;
  - $`\delta_{\rm fin}=0\Leftrightarrow c_3=-1/(24\pi^2)`$: slope 0;
  - $`\delta_{\rm fin}=+1/(24\pi^2)\Leftrightarrow c_3=-1/(12\pi^2)`$: slope $`-\tfrac23`$.

  The two calculations coincide to $`3\times10^{-19}`$. The non-secular constants are set to $`\gamma_{\rm fin}=0`$,
  $`\mu=H/2`$, with the audit's $`H^2\nabla^2`$ constant matched; they change only the offset.

The labels and font sizes were revised by the referee of the comparison at about 20:00: panel (a) and the footer had
$`\kappa^2\tilde u_1/\tilde u_0`$ where panel (b) and the tables use $`\tilde u_1/\tilde u_0`$ (with $`\tilde u_1\propto\kappa^2`$). The
computed curves and the printed output are unchanged.

The figure's colours are the first three slots of the default validated palette, checked with the palette validator.
Aqua sits below 3:1 contrast, so it is direct-labelled, and the values are in the tables above.

## Files

| File | Role | Runtime |
|---|---|---|
| `e_inputs.py` | Every printed and audit value used, with sources: C (43), (44), (56), (58), Erratum (6), (7); GMPW (98), (99), (114), (115), (116)–(120); the audit's pairing, kernel and T33 closed forms. | import |
| `gmpw115.py` | GMPW (115) as the source of the mode equation, exactly in $`k`$: nonlocal $`\Sigma_1`$ (two forms), $`\Sigma_2`$, $`\Sigma_3`$; local terms by two methods; series and numerical evaluators. | import |
| `modesolve.py` | Exact retarded solution, closed forms for the $`H^4a^2`$ and $`(ik/\eta)U`$ sources, cumulative quadrature, late-time fit. | import |
| `check_E1_paperC.py` | Input (1): (1a), (1b), (1c), the local line of C (43), finite-$`k`$ coefficients for the printed inputs (T33 closed forms), counterterms. | ~1 s |
| `check_E2_glavan.py` | Input (2): local terms (two methods); nonlocal terms (two forms of $`\Sigma_1`$, $`k\to0`$ limit, series, $`\mu`$, numerics); late-time solution and end-to-end numerics at $`k/H=0.3,1,3`$; constants. | ~10 s |
| `check_E3_audit_vs_glavan.py` | Input (3), and the source-level comparison (2) against (3). It imports `code/T33` (unchanged, read-only) for the tables' contact terms through $`k^4a^{-4}`$. Includes the end-to-end equality check. | ~30 s |
| `make_figure.py` | `mode_evolution.png` and `.pdf` (needs matplotlib). | ~5 s |
| `g12_flat.py`, `g12_local.py`, `g10_engine.py`, `g10_tables.py`, `printed_G10.py` | Unchanged copies of the audit's `code/G12` and `code/G10` helpers, each with a two-line provenance header. | import |

## How to run

```bash
cd code/post_audit_glavan/E_evolution
python3 check_E1_paperC.py | diff - expected_output/check_E1_paperC.txt
python3 check_E2_glavan.py | diff - expected_output/check_E2_glavan.txt
python3 check_E3_audit_vs_glavan.py | diff - expected_output/check_E3_audit_vs_glavan.txt
python3 make_figure.py | diff - expected_output/make_figure.txt
```

- Run one script at a time; the machine is shared. Runtimes go to stderr, so the stored outputs are reproducible.
- Requirements: Python 3.10 or later, `sympy` and `mpmath`, plus `matplotlib` (with `numpy`) for the figure only.
  The stored outputs used Python 3.13.1, SymPy 1.14.0, mpmath 1.3.0 and matplotlib 3.10.8.
- Do not use isolated mode (`-I`): the scripts import the helper modules of this folder.
- `check_E3` also needs the audit's `code/T33` folder in place.

## Expected results (`expected_output/`)

- `check_E1_paperC.txt`:
  - (1a) $`\tfrac{1201}{160}a\ln a-\tfrac{50033}{960}a`$, breakdown at 19.62 e-folds;
  - (1b) $`A=-\tfrac{1201}{40}`$, $`B=\tfrac{42827}{240}`$, $`-\tfrac{1201}{80}a\ln a+\tfrac{13409}{120}a`$, local
    $`(16\pi^2\Delta c_3+\tfrac{45}4)\ln a-6\ln^2a`$;
  - (1c) $`-\tfrac1{80}a\ln a+\tfrac{433}{40}a+\tfrac{4349}{240}\ln^3a-\tfrac{36239}{480}\ln^2a+\dots`$;
  - the T33 finite-$`k`$ values are reproduced;
  - ends with `E1: ALL CHECKS PASSED`.
- `check_E2_glavan.txt`:
  - local sources $`0,0,-\tfrac{19}{3}ika,0,-10k^2\ln a,-\hat\gamma k^2,-\hat\delta a^2`$;
  - the two forms of $`\Sigma_1`$ agree;
  - $`R_{\rm nl}(k=0)=-(21a^2-34a+19)/(3(a-1)^4)`$;
  - no $`a^0`$ or $`a^{-1}`$ term through $`k^6`$;
  - growth coefficients 0 (nonlocal and all $`\ln(aa')`$ terms) and $`-1`$ per unit $`\hat\delta=16\pi^2\delta_{\rm fin}`$ at
    $`k/H=0.3,1,3`$;
  - $`\delta=0`$ gives $`\tfrac23`$;
  - ends with `E2: ALL CHECKS PASSED`.
- `check_E3_audit_vs_glavan.txt`:
  - the per-table $`\hat R`$ lists of part B;
  - $`\hat R(\text{GMPW nonlocal}-\text{flat})=(2\ell-\tfrac{65}6)x^2`$;
  - the order-by-order table, with equal $`x^1`$, $`x^2\ln a`$, $`x^3`$ and $`x^4`$;
  - $`c_3=-\delta_{\rm fin}-1/(24\pi^2)`$;
  - identical mode functions to $`10^{-21}`$;
  - ends with `E3: ALL CHECKS PASSED`.
- `make_figure.txt`: (2) = (3) to $`3\times10^{-19}`$, and late-time constant $`C=-22.146-60.198i`$ for
  $`\delta_{\rm fin}=0`$ ($`k=H`$, $`a_0=1.25`$).

## A slip found in the audit's G10 code (no effect on any conclusion)

C Table II row 4 prints the entry $`\gamma\ln(aa')/x`$ with $`\gamma=-30`$. G10's `'G'` branch (`g10_tables.row_value`,
using `g10_engine.S_raw(..., lnaprime=True)`) applies the weight $`\ln a'`$ only, and omits the $`\ln a`$ part
$`\gamma\ln a\cdot a\,S_3[1/x]=+30\ln^2a-30\ln a`$. T33's independent engine includes it.

The effect is confined to one line of `code/G10/expected_output/check_G10b_resulttables.txt`, the "complete
non-falling source … beyond paper format" for Table IX. It prints $`\tfrac{41}{3}\ln^2a+\tfrac{167}{6}\ln a`$, where
the correct value is $`\tfrac{131}{3}\ln^2a-\tfrac{13}{6}\ln a`$ (T33). Nothing else is affected:
- the $`a\ln a`$ and $`a`$ coefficients;
- the printed-Total diagnoses;
- the corrected tables, which have no $`\ln(aa')`$ entry;
- any finding.

`check_E1_paperC.py` adds the missing piece explicitly and then agrees with T33.

## Scope and limits

- Every statement holds within the common gauge and dimensional regularization of GMPW and Papers A–C. Gauge
  dependence is not addressed.
- **Input (1)** is evaluated in Paper C's own framework, with late-time forms from C (54) for (1a) and (1b).
- **Inputs (2) and (3)** are exact in $`k`$. The constant $`C(k)`$ and the falling terms depend on the initial state (sharp
  initial surface at $`a=1`$, data at $`a_0=1.25`$) and on the non-secular constants. They are not predictions without
  initial-state corrections; the secular coefficient does not depend on them.
- **The source-level comparison** has these limits:
  - It uses the audit's tables in the representation II′ canonical + III′ canonical + I′ V5. The audit (G09, T25)
    establishes that their renormalized local part is of counterterm form. R2's extra $`x^3`$ term is exactly its known
    non-counterterm content, which its paired local part cancels.
  - The diagonal (contact) orders were tested through $`x^4`$, which is every order a local term of this dimension can
    reach.
  - The nonlocal orders were tested in series and pointwise.
  - The explicit map from $`\gamma_{\rm fin}`$ to the audit's $`\Delta c_1`$, $`\Delta c_4`$ (through $`s_4`$) was not worked
    out; it affects only $`C(k)`$.
- **Transcriptions** of GMPW (98), (99), (114), (115), (116)–(121) and of C (43), (44), (56), (58), Erratum (6), (7) were
  made for this task from 200 dpi renders of arXiv:2003.02549v2, arXiv:1708.01831v3 and the Erratum.
