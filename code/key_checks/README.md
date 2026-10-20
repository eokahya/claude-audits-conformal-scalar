# Key checks: the main results in five short scripts

This folder lets a reader reproduce the headline results of the audit in a few minutes. Each script is short (90–150
lines), heavily commented, needs only `sympy` and `mpmath`, and runs in a few seconds. Each one prints `PASS`/`FAIL` lines
that explain what is being checked and ends with `ALL CHECKS PASS`.

> **Provenance.** These five scripts were written *after* the audit, as compact re-implementations of computations that
> the audit carried out in the task folders (`T08`, `T09`, `T11`, `T12`, `G02`, `G06`, `T29`, `T31`–`T33`, `G12`). Those folders
> remain the record of the audit, with the full derivations in the [notes](../../notes/notes.pdf). The key checks add no new
> result. Only `check_flat_limit.py` contains, in its last and clearly marked part (f), the post-audit comparison with
> Fröb (2018) and Glavan et al. (2020). Neither paper was used in the audit. See
> [docs/13](../../docs/13-post-audit-comparison-with-Frob-and-Glavan.md) for the provenance and the timeline.

Finding IDs (S4, S26, …) refer to the [complete list of findings](../../docs/12-complete-list-of-findings.md).

## What each script shows

| Script | What it shows | Findings | Full audit code | Runtime |
|---|---|---|---|---|
| [`check_cc_kernel_vanishes.py`](check_cc_kernel_vanishes.py) | Paper A's conformal–conformal 3-point kernel vanishes at $`D=4`$ for $`x\neq x'`$. So Paper A's Table IV, its claimed physical nonlocal result, cannot be right. | S5 (with S1) | [`T08`](../T08/), [`T11`](../T11/), [`T12`](../T12/), [`G02`](../G02/) | ~5 s |
| [`check_localization_A114.py`](check_localization_A114.py) | The printed localization formula (A.114) = (B.147) fails the pointwise test at $`D=4`$; the corrected formula passes. | S4 | [`T09`](../T09/) | ~1 s |
| [`check_flat_limit.py`](check_flat_limit.py) | The flat-space kernel is the cross term $`-4\kappa\tilde\kappa\,\partial^2(\partial G\cdot\partial G)`$; its value at $`x\neq x'`$, its pole and its finite part. Paper B's weight $`\tilde\kappa^2`$ is $`1/12`$ of the true $`\kappa\tilde\kappa`$. Post-audit part: agreement with Glavan et al. Eq. (101), and Fröb's factor 12. | S26 | [`G06`](../G06/), [`T18`](../T18/), [`T25`](../T25/) | ~1 s |
| [`check_mode_operator.py`](check_mode_operator.py) | The rescaled-frame mode equation has friction $`H\partial_t`$, not the printed $`3H\partial_t`$. The late-time particular solutions for the sources $`a\ln a`$, $`a`$ and $`1`$ under both operators. | S39, S40 | [`T29`](../T29/), [`G12`](../G12/) | ~1 s |
| [`check_late_time.py`](check_late_time.py) | The corrected nonlocal kernel gives a late-time source that only falls, like $`1/a^2`$. The printed result tables give $`a\ln a`$ growth. The only $`\ln a`$ comes from the local mass term $`c_3`$. | S41–S43 | [`T31`](../T31/), [`T32`](../T32/), [`T33`](../T33/), [`G12`](../G12/) | ~1 s |

### 1. The conformal–conformal kernel vanishes (`check_cc_kernel_vanishes.py`)

With the corrected normalization (S1), Paper A's conformal–conformal 3-point part is

```math
-i\tilde M^2_{\rm 3pt}(x;x')=-4\tilde\kappa^2\,i\Delta_{\rm cf}(x;x')\,\big\langle R_1(x)\,R_1(x')\big\rangle_0 ,
```

where $`R_1`$ is the linearized Ricci scalar. The script contracts the graviton propagator of Papers A and B (three tensor
structures times the $`D=4`$ scalar propagators $`4/y-2\ln y`$ and $`4/y`$) with the two curvature operators.

- **Part 1, from the definition, at sample points.** The full index sum is evaluated in exact rational arithmetic at three
  spacelike points and one timelike point. It is exactly 0, although single terms reach $`2.6\times10^6`$. As controls, each
  propagator type alone, and the C tensor changed by 1 %, give nonzero results.
- **Part 2, exact for every $`x\neq x'`$.** The same contraction reduces to seven structures in $`\partial_0`$, $`\partial_0'`$ and
  $`\nabla^2`$ with coefficients $`(-12,-4,8,4,9,1,-3)`$, those of A (60). Acting on the propagators written as functions of
  $`(\eta,\eta',r)`$, they give 0 identically. The $`\ln y`$ part of the A-type propagator cancels the $`1/y`$ parts of all three types.

### 2. The localization formula (A.114) = (B.147) (`check_localization_A114.py`)

Away from coincidence the local terms vanish, so at $`D=4`$ the nonlocal part of the formula must reproduce $`y^{-4}`$ exactly,
with $`\square/H^2\to(4y-y^2)\partial_y^2+4(2-y)\partial_y`$. The printed (A.112) and (A.113) pass this test. The printed (A.114)
leaves the residual $`[y^2(15-10\ln(y/4))+56y+128]/(384y^3)`$, which no local term can remove. The corrected form passes. It is
$`\tfrac1{24}\,\square/H^2`$ times the nonlocal part of (A.113), because $`(\square/H^2)\,y^{1-D}=2D(D-1)\,y^{-D}`$ exactly in $`D`$.
An independent mpmath route gives relative deviations of $`10^{-31}`$ (corrected) and 15 % to 2000 % (printed).

### 3. The flat-space limit and the cross coupling (`check_flat_limit.py`)

- (a) The $`O(\kappa)`$ term of $`\sqrt{-g}\,g^{\mu\nu}`$ shows that the kinetic vertex has coupling $`\kappa`$, not $`\tilde\kappa`$.
- (b) A brute-force contraction of both vertex orderings gives $`3K=K3`$, with sum $`-4\kappa\tilde\kappa\,\partial^2(\partial G\cdot\partial G)`$.
- (c) At $`x\neq x'`$ this is $`-6144\,\kappa\tilde\kappa/((4\pi)^4\Delta x^8)=-2\kappa^2/(\pi^4\Delta x^8)`$.
- (d) Exactly in $`D`$, the pole is $`-i\kappa\tilde\kappa\,\Gamma(\tfrac D2-1)\mu^{D-4}\partial^4\delta^D/(4\pi^{D/2}(D-3)(D-4))`$ and the finite part
  is $`\kappa\tilde\kappa\,(32\pi^4)^{-1}\,\partial^6[\ln(\mu^2\Delta x^2)/\Delta x^2]`$.
- (e) Paper B's $`\tilde\kappa^2`$ is $`\tilde\kappa/\kappa=(D-2)/(8(D-1))\to1/12`$ of the true weight (S26).
- (f) **Post-audit comparison**, made only after the audit was finished: Glavan et al. Eq. (101) agrees with (d) exactly (pole
  and the coefficient $`\kappa^2/(384\pi^4)`$). The factor 12 between Fröb's Eqs. (59) and (61) is $`\kappa/\tilde\kappa`$, i.e. S26. The
  factor 2 in his (60) is the doubled row 1 of Paper B's Table X (T26-3). His $`+18`$ was not verified.

### 4. The mode operator (`check_mode_operator.py`)

In the rescaled frame the field equation is flat, and with physical time ($`dt=a\,d\eta`$)

```math
-\partial_\eta^2-k^2=-a^2\big[\partial_t^2+H\partial_t+k^2/a^2\big] .
```

Paper C (27) prints $`3H\partial_t`$, the operator of the minimally coupled scalar in the physical frame. The script checks the
identity for an arbitrary function and shows that the printed operator does not annihilate the tree mode $`e^{-ik\eta}/\sqrt{2k}`$.
In the physical frame, $`u=\tilde u/a`$ obeys $`\partial_t^2+3H\partial_t+2H^2+k^2/a^2`$: the $`3H`$ comes only together with $`\xi R=2H^2`$.
Particular solutions, without homogeneous pieces:

| source | derived $`\partial_t^2+H\partial_t`$ | printed $`\partial_t^2+3H\partial_t`$ | printed rule in Paper C |
|---|---|---|---|
| $`a\ln a`$ | $`a\ln a/(2H^2)-3a/(4H^2)`$ | $`a\ln a/(4H^2)-5a/(16H^2)`$ | (31): $`a\ln a/(4H^2)-a/(4H^2)`$, wrong even for its own operator (S40) |
| $`a`$ | $`a/(2H^2)`$ | $`a/(4H^2)`$ | (28): $`a/(4H^2)`$ |
| $`1`$ | $`\ln a/H^2`$ | $`\ln a/(3H^2)`$ | (29): $`\ln a/(3H^2)`$ |

### 5. The late-time source (`check_late_time.py`)

The input is the audit's corrected nonlocal kernel (T27, T28; tested pointwise in G02–G04 and G11), which at $`x\neq x'`$ is a
polynomial in the conformal times times flat powers of $`\Delta x^2`$:

```math
-i\tilde M^2_{\rm nl}=-\frac{2\kappa^2}{\pi^4}\Big[\frac{H^2}{\Delta x^6}+\frac{1}{aa'\,\Delta x^8}+\frac{15}{4}\,\frac{H^2\Delta\eta^2}{\Delta x^8}\Big].
```

In a flat representation of this kernel, with the Schwinger–Keldysh rule and $`k\to0`$ in the source (as in Paper C's (54)),
the source reduces to initial-time terms times $`1/a^2`$. Exactly, for all $`a`$ (with $`a=1`$ at the initial time), the script finds
$`-9/(a-1)^2`$ (kinetic) and $`2(3a^2-10a+4)/(3(a-1)^4)`$ (cross), in total $`-7/a^2+O(a^{-3})`$, in units
$`\kappa^2\tilde u_0(0,k)H^4/(4\pi)^2`$. There is no $`a\ln a`$, $`a`$, $`\ln a`$ or constant term.

Of the local counterterm structures, only the mass term $`H^4a^2\delta^4`$ gives a non-falling source. With the audit's total
constant $`(4\pi)^2c_3+\tfrac23`$ (an input here), the correct operator gives the physical mode

```math
u_{\rm CC}\to\frac{1}{\sqrt{2k}}\Big\{\frac1a+\frac{GH^2}{\pi}\Big(16\pi^2c_3+\frac23\Big)\frac{\ln a}{a}\Big\},
```

a de Sitter mass shift that resums to a power law and vanishes for $`c_3=-1/(24\pi^2)`$. For contrast, the printed Totals of
Paper C's Tables VIII–X give the source $`a[-\tfrac{1201}{40}\ln a+\tfrac{42827}{240}]`$. With Paper C's rules this reproduces exactly the
bracket of C (56), $`-\tfrac{3603}{2^9\cdot15}\,a\ln a+\tfrac{50033}{2^{10}\cdot15}\,a`$ (Paper C prints the opposite overall sign, T32-1).

## How to run

Requirements: Python 3.10 or later with `sympy` and `mpmath` (`pip install -r ../requirements.txt`). The stored outputs were
produced with Python 3.13.1, SymPy 1.14.0 and mpmath 1.3.0 on macOS (Apple silicon). With another SymPy version an expression
may print in a different but equivalent form.

Run the scripts one at a time, from this folder:

```bash
cd code/key_checks
python3 check_cc_kernel_vanishes.py     # ~5 s
python3 check_localization_A114.py      # ~1 s
python3 check_flat_limit.py             # ~1 s
python3 check_mode_operator.py          # ~1 s
python3 check_late_time.py              # ~1 s
```

To compare all five with the stored outputs (they run one after the other):

```bash
cd code/key_checks
for f in check_*.py; do
  python3 "$f" | diff -q - "expected_output/${f%.py}.txt" > /dev/null && echo "$f: same as stored" || echo "$f: DIFFERS"
done
```

The scripts read no files and write nothing; they need no network access.

## Expected output

The stored outputs are in [`expected_output/`](expected_output/), one file `<script>.txt` per script. Every script ends with
`ALL CHECKS PASS`. Each `PASS` line states a claim of the audit and means that the script reproduces it. Some of these claims
are that a *printed* equation fails, for example `PASS  [S4] the printed (A.114) = (B.147) FAILS: ...`. A `FAIL` line would mean
that the claim is not reproduced.

| Script | Lines to look for |
|---|---|
| `check_cc_kernel_vanishes.py` | `<R1R1'> = 0` at P1–P4, largest single terms 5.4e4, 2.6e6, 18, 114; coefficients `(-12, -4, 8, 4, 9, 1, -3)`; ln y part −43008/125 against 1/y parts +43008/125 |
| `check_localization_A114.py` | printed (A.112), (A.113): residual 0; printed (A.114): residual `(y**2*(log(1048576/y**10) + 15) + 56*y + 128)/(384*y**3)`; corrected: residual 0 |
| `check_flat_limit.py` | `3K = K3 = -20155392/(4879681*pi**4)` at the sample point; `-24/pi**4 kappa kappa~/Dx^8`; `true/printed = 12 - 2*eps`; three post-audit `PASS` lines |
| `check_mode_operator.py` | printed operator on the tree mode: `(-2*I*H*k/a) u~0`; the table of particular solutions; residual `a/4` for C (31) |
| `check_late_time.py` | `R = -9/(a - 1)**2` and `2*(3*a**2 - 10*a + 4)/(3*(a - 1)**4)`; `R_nl = -7/a**2 - 50/(3*a**3)`; only `H^4 a^2` has a non-falling source; printed `u~1 = -1201*a*log(a)/160 + 50033*a/960` |

## What these scripts do not show

They are short on purpose. The full evidence and its limits are in the task folders and in the
[complete list of findings](../../docs/12-complete-list-of-findings.md).

- **Kernel vanishing.** Part 2 of script 1 is exact in the reduced seven-structure form. The unreduced definition is tested only
  at sample points (here, and in G02 with the vertex derived from the Lagrangian). There is no structural explanation in this gauge.
- **Late time.** Script 5 takes the corrected kernel and the total local constant $`(4\pi)^2c_3+\tfrac23`$ from the audit. It works at
  $`k\to0`$ in the source and in one (flat) representation. Other representations differ by contact terms, which shift only the
  constant that pairs with the local terms; T33 shows that the non-falling source is exact at every $`k`$. The split of
  $`\tfrac23`$ among the sectors was not re-derived independently.
- **Scope.** Everything holds within the gauge and the dimensional regularization of the papers. Gauge dependence was not studied.
