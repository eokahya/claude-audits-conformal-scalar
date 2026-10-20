# K1: nonlocal part of Glavan et al. (2020) versus the audit's corrected kernel

Post-audit comparison, task K1 (nonlocal parts). "Glavan et al." is D. Glavan, S. P. Miao, T. Prokopec and R. P. Woodard,
Phys. Rev. D 101, 106016 (2020), arXiv:2003.02549. Their renormalized self-mass is Eq. (115). Its nonlocal terms are printed
identically in their primitive result, Eq. (99).

## Provenance

This comparison was made after the audit was finished, at the author's request. Glavan et al. was not used during the audit. No
agent had the paper, and no agent had web access. G06 was completed at 07:31, the findings list at 10:17 and the draft of the
paper in preparation at 15:23. The paper was supplied at 16:20 (local time, 20 October 2026). We cannot exclude that the underlying
language model met this public paper during training. The numbers on both sides, however, come from the explicit computations in
this folder and in [`code/T27`](../../T27/). The audit's results are fixed: the kernel compared here is the corrected output (5) of
task T27, unchanged, and nothing in the audit was changed because of this comparison.

## Result

At every point $`x\neq x'`$ the nonlocal part of Glavan et al.'s Eq. (115) equals the audit's corrected nonlocal kernel exactly:

```math
-i\widetilde M^2(x;x')\Big|_{x\neq x'}=-\frac{2\kappa^2}{\pi^4}\Big[\frac{H^2}{\Delta x^6}+\frac{1}{aa'\,\Delta x^8}+\frac{15}{4}\,\frac{H^2\Delta\eta^2}{\Delta x^8}\Big].
```

- **Exact.** The difference is zero as a closed form, identically in $`\eta,\eta',\vec x-\vec x'`$, $`H`$ and $`\mu`$
  (`check_K1a_symbolic.py`). It is also exactly zero, in rational arithmetic, at six sample points.
- **Numerical, independent route.** The printed operators of (115) were applied by brute-force finite differences, with eight
  separate coordinates and complex Feynman logarithms. At three spacelike and three timelike points the largest relative
  difference from the kernel above is $`7\times10^{-29}`$, set by the finite-difference step (`check_K1b_numeric.py`).
- **The two parts are equal pointwise.** They do not merely differ by terms that vanish at $`x\neq x'`$, and they do not
  genuinely differ. The written forms differ only by constants: $`\mu`$, the $`\ln(H^2/4)`$ inside the last logarithm and the
  "$`+1`$". Each of these multiplies $`\partial^2(1/\Delta x^2)=4\pi^2i\delta^4(x-x')`$, so it contributes only at $`x=x'`$.
- **All orders in $`H`$.** The agreement includes every $`H^2`$-suppressed term. It therefore goes well beyond the flat-space
  comparison with their Eq. (101): the $`H^2/\Delta x^6`$ and $`H^2\Delta\eta^2/\Delta x^8`$ terms test the de Sitter part of the
  kernel.

### Term by term

Coefficients in units $`\kappa^2/\pi^4`$ on the three structures of the audit kernel ($`\Delta\eta=\eta-\eta'`$,
$`1/(aa')=H^2\eta\eta'`$):

| printed term of (115) | $`H^2/\Delta x^6`$ | $`1/(aa'\Delta x^8)`$ | $`H^2\Delta\eta^2/\Delta x^8`$ |
|---|---|---|---|
| $`\frac{\kappa^2}{384\pi^4}\partial^2\partial'^2\big(\frac{1}{aa'}\partial^2\big[\frac{\ln(\mu^2\Delta x^2)}{\Delta x^2}\big]\big)`$ | $`+\frac16`$ | $`-2`$ | $`0`$ |
| $`-\frac{\kappa^2H^2}{384\pi^4}(19\partial^4-18\nabla^2\partial^2)\big[\frac{\ln(\mu^2\Delta x^2)}{\Delta x^2}\big]`$ | $`-\frac23`$ | $`0`$ | $`-\frac92`$ |
| $`\frac{\kappa^2H^2}{16\pi^4}\partial^2\nabla^2\big[\frac{\frac12\ln(\frac14H^2\Delta x^2)+1}{\Delta x^2}\big]`$ | $`-\frac32`$ | $`0`$ | $`-3`$ |
| **sum, Glavan et al. (115)** | $`-2`$ | $`-2`$ | $`-\frac{15}2`$ |
| **audit, T27 corrected output (5)** | $`-2`$ | $`-2`$ | $`-\frac{15}2`$ |

Every printed term is needed: dropping any one of them leaves a nonzero difference. The agreement also needs the printed
placement of $`1/(aa')`$. If it were read outside the outer $`\partial^2\partial'^2`$, the result would differ by
$`-\kappa^2H^2/(6\pi^4\Delta x^6)`$.

### Diagram by diagram

Glavan et al. split the 3-point part by vertex: their (15) is the kinetic vertex and their (16) the conformal vertex. This is the
audit's split into kinetic, cross and conformal–conformal (CC–CC) sectors.

| Glavan et al. | nonlocal part at $`x\neq x'`$ | audit sector | agreement |
|---|---|---|---|
| aa, Eq. (60) | $`-\frac{\kappa^2H^2}{\pi^4}\big[\frac{3}{2\Delta x^6}+\frac{15}{2}\frac{\Delta\eta^2}{\Delta x^8}\big]`$ | kinetic (T24) | exact |
| ab + ba, Eq. (81) | $`-\frac{\kappa^2}{2\pi^4}\big[\frac{H^2}{\Delta x^6}+\frac{4}{aa'\Delta x^8}\big]`$ | cross, weight $`\kappa\tilde\kappa=\kappa^2/12`$ (T26, T27) | exact |
| bb, Eq. (98) | none: "both finite and local" | CC–CC: zero at $`x\neq x'`$ (S5) | exact |

The canonical form also agrees. In units $`(\kappa^2H^8/(4\pi)^4)\,aa'`$, with $`p=aa'`$, $`s=a^2+a'^2`$ and
$`y=aa'H^2\Delta x^2`$: $`\Phi_{pp}=3328/y^4-512/y^3`$, $`\Phi_{ps}=-1920/y^4`$, $`\Phi_{ss}=0`$, as stored by
`code/T27/check_10_nonlocal_total.py`.

### What this corroborates

These statements concern the nonlocal kernel at $`x\neq x'`$ only.

- **The corrected kernel, sector by sector.** This includes the corrected kinetic kernel, which the printed Table VI of Paper B
  does not reproduce (S11, S21–S25). It also includes the absence of $`\ln(aa')`$ and $`\ln y`$ terms in the nonlocal part,
  which the printed kinetic and cross results contain (S10, S11, S27, S36).
- **The cross normalization at all orders in $`H`$.** The coupling is $`\kappa\tilde\kappa`$ (S26) and the weight of Table X
  is $`1/12`$ (S38). Before K1 this was checked against Glavan et al. in the flat limit only.
- **The CC–CC kernel vanishes at $`x\neq x'`$ (S5).** Glavan et al. find the same independently: their bb part is local.
- **The flat limit comes from the cross part alone,** as in G06.

## What exactly is compared

### Glavan et al., Eq. (115)

The nonlocal part, i.e. the three printed terms that contain $`\Delta x^2`$ (identical in (99)), is

```math
N_{\rm G}=\frac{\kappa^2}{384\pi^4}\,\partial^2\partial'^2\Big(\frac{1}{aa'}\,\partial^2\Big[\frac{\ln(\mu^2\Delta x^2)}{\Delta x^2}\Big]\Big)
-\frac{\kappa^2H^2}{384\pi^4}\big(19\partial^4-18\nabla^2\partial^2\big)\Big[\frac{\ln(\mu^2\Delta x^2)}{\Delta x^2}\Big]
+\frac{\kappa^2H^2}{16\pi^4}\,\partial^2\nabla^2\Big[\frac{\frac12\ln(\frac14H^2\Delta x^2)+1}{\Delta x^2}\Big].
```

How the operators act:
- $`\partial^2=\eta^{\mu\nu}\partial_\mu\partial_\nu`$ acts on $`x`$ and $`\partial'^2`$ on $`x'`$. $`\nabla^2`$ is the spatial
  Laplacian on $`x`$, and $`\partial^4=\partial^2\partial^2`$.
- On functions of $`x-x'`$, primed and unprimed second-order operators coincide.
- In the first term, the parentheses put $`1/(aa')=H^2\eta\eta'`$ inside the outer $`\partial^2\partial'^2`$. That operator
  therefore also acts on $`a`$ and $`a'`$; the inner $`\partial^2`$ does not.

The rest of (115) is local. It consists of $`\ln(aa')`$ terms and the finite constants
$`\alpha_{\rm fin},\beta_{\rm fin},\gamma_{\rm fin},\delta_{\rm fin}`$ multiplying $`\delta^4(x-x')`$, and it is not part of K1. The
full transcriptions of (61), (99) and (115) are in [`glavan_printed.py`](glavan_printed.py) (LaTeX strings), together with the
nonlocal terms of the diagrams (60), (78) and (81), the local result (98) and the flat limit (101). They were read from 130 dpi
and 250 dpi renders of the arXiv v2 PDF.

### The audit

The audit side is the corrected output (5) of T27 (notes [`T27.tex`](../../../notes/chapters/T27.tex), code
[`code/T27`](../../T27/)), transcribed in [`audit_kernel.py`](audit_kernel.py). The script `check_K1a_symbolic.py` confirms this
transcription against the stored output of `code/T27/check_10_nonlocal_total.py`; that file is read, never written. The sector
shares come from T24 (kinetic), T26 with weight $`1/12`$ (cross) and S5 (CC–CC).

### Shared conventions

Both sides use the same setup, so no conversion is needed:
- the rescaled field $`\tilde\phi=a^{D/2-1}\phi`$ on $`\tilde g=\eta+\kappa h`$, with $`\kappa^2=16\pi G`$;
- conformal coordinates with $`a=-1/(H\eta)`$;
- the Woodard gauge (their Eq. (21), the gauge of Papers A–C);
- the same definition of $`-i\widetilde M^2`$ (their Eq. (6), the audit's definition sign) and the same map to the physical
  kernel (their Eq. (7));
- the interval $`\Delta x^2=\Vert\vec x-\vec x'\Vert^2-(\vert\eta-\eta'\vert-i\epsilon)^2`$ (their Eq. (20)), with $`D=4`$.

The physical kernels $`aa'\widetilde M^2`$ therefore agree as well. So do the Schwinger–Keldysh kernels: both sides build
them from the same nonlocal function with $`\Delta x^2\to\Delta x^2_{+-}`$ (their Eqs. (117)–(119); the audit's K17).

## Hand derivation

At $`x\neq x'`$, write $`s=\Delta x^2`$. For any constant $`c`$, $`\partial^2[\ln(cs)/s]=-4/s^2`$ and $`\partial^2(1/s)=0`$. Hence:

1. **Constants drop out.** $`\mu`$, $`\ln(H^2/4)`$ and the "$`+1`$" disappear at $`x\neq x'`$.
2. **First term.** $`\partial^2\partial'^2[\eta\eta'g]=\eta\eta'\partial^4g+2\Delta\eta\,\partial_\eta\partial^2g-4\partial_\eta^2g`$.
   With $`g=-4/s^2`$ this gives $`-768\eta\eta'/s^4+64/s^3`$, and the term is
   $`-2\kappa^2/(\pi^4aa's^4)+\kappa^2H^2/(6\pi^4s^3)`$.
3. **Second term.** From $`\partial^4[\ln(\mu^2s)/s]=-32/s^3`$ and $`\nabla^2\partial^2[\ln(\mu^2s)/s]=-48/s^3-96\Delta\eta^2/s^4`$
   the term is $`-(\kappa^2H^2/\pi^4)[2/(3s^3)+\frac92\Delta\eta^2/s^4]`$.
4. **Third term.** From $`\partial^2\nabla^2[\ldots]=-2\nabla^2(1/s^2)=-24/s^3-48\Delta\eta^2/s^4`$ the term is
   $`-(\kappa^2H^2/\pi^4)[3/(2s^3)+3\Delta\eta^2/s^4]`$.

The sum is the kernel above. `check_K1a_symbolic.py`, section (5), checks each identity used here.

## Interpretation and limits

- **Away from $`x=x'`$.** The identity is exact as rational functions of $`(\eta,\eta',\Vert\vec x-\vec x'\Vert^2)`$. Both
  sides are boundary values of the same function with the same Feynman $`i\epsilon`$, so they are also the same distribution
  away from $`x=x'`$.
- **At $`x=x'`$.** The two complete renormalized results can differ only by terms supported at $`x=x'`$: $`\delta^4`$ and its
  derivatives. Each side's local terms are defined relative to that side's extension of the common nonlocal function to
  $`x=x'`$:
  - Glavan et al. extend it through derivatives of $`\ln(\mu^2\Delta x^2)/\Delta x^2`$, with $`1/(aa')`$ placed as printed.
    Their local part consists of $`\ln(aa')`$ terms and $`\alpha_{\rm fin},\dots,\delta_{\rm fin}`$.
  - The audit extends it through Tables VI′ and X′ in $`\ln x/x`$ and $`1/x`$, with the papers' localization. Its local part is
    the $`\Delta c`$ family, with no local $`\ln(aa')`$ at $`D=4`$ (T27 (5)).

  The local parts can only be compared together with these extensions. Local $`\ln(aa')`$ terms present on one side and absent
  on the other are therefore not, by themselves, a contradiction. That comparison is a separate task, and K1 makes no statement
  about it.
- **Glavan et al.'s derivation was not repeated.** Their printed result is compared with ours. The transcription is checked
  internally: (60) + (81) + (98) reproduces the nonlocal part of (115), (81) equals (78) plus its $`x\leftrightarrow x'`$ image,
  and $`H\to0`$ reproduces (101).
- **Scope of the numerical checks.** They are pointwise, at six points off the light cone. The symbolic check holds at every
  $`x\neq x'`$ off the light cone.

## How to run

Requirements: Python 3.10 or later, `sympy` and `mpmath`. The stored outputs were produced with Python 3.13.1, SymPy 1.14.0 and
mpmath 1.3.0. Run the scripts from this folder, one at a time. Do not use isolated mode (`-I`), because the scripts import the
helper modules of this folder.

```bash
cd code/post_audit_glavan/K1_nonlocal
python3 check_K1a_symbolic.py    # ~30 s
python3 check_K1b_numeric.py     # ~3 s
python3 check_K1a_symbolic.py 2>/dev/null | diff - expected_output/check_K1a_symbolic.txt
```

Timing lines go to stderr, so stdout is reproducible. Each script ends with `ALL CHECKS PASSED`, and exits with status 1 if any
check fails.

| file | content | runtime |
|---|---|---|
| `glavan_printed.py` | transcription of Glavan et al.: (61), (99), (115) as LaTeX; the nonlocal terms of (115) = (99), (60), (78), (81), (98) (none), (101), coded as operator sequences | (imported) |
| `audit_kernel.py` | the audit's corrected kernel (T27 (5)), its kinetic, cross and CC–CC shares, the canonical forms, and a read-only check against the stored output of `code/T27` | (imported) |
| `sample_points.py` | six exact sample points: three spacelike, three timelike, different $`H`$ and $`\mu`$ | (imported) |
| `check_K1a_symbolic.py` | exact route: logarithms as a formal symbol $`\ell=\ln\Delta x^2`$ with $`d\ell=d(\Delta x^2)/\Delta x^2`$, explicit conformal coordinates. Checks the transcription; gives each term in closed form and on the basis; shows that the total minus the audit kernel is 0; compares diagram by diagram and in canonical form; checks the flat limit and the hand-derivation identities, the sensitivity (misreading, dropped terms) and the exact point values | ~30 s |
| `check_K1b_numeric.py` | independent route: nested 5-point finite differences on the literal printed expressions, at 90 digits, with eight separate coordinates and complex Feynman logarithms. Checks each term against its hand-derived closed form, the total against the audit kernel, that $`\mathrm{Im}=0`$, that $`\mu`$, $`\ln(H^2/4)`$ and "$`+1`$" have no effect, the diagrams, and the misreading | ~3 s |

## Expected output

- `check_K1a_symbolic.txt`:
  - the term coefficients $`(1/6,-2,0)`$, $`(-2/3,0,-9/2)`$, $`(-3/2,0,-3)`$ and their sum $`(-2,-2,-15/2)`$, equal to the audit's;
  - `(115) - audit = 0`;
  - differences 0 for (60) versus kinetic, (81) versus cross and (98) versus CC–CC;
  - the canonical forms equal to those of `code/T27`;
  - sensitivity lines that are all nonzero;
  - exact point differences of 0.
- `check_K1b_numeric.txt`: worst relative differences $`6.5\times10^{-29}`$ (terms and total), $`7.5\times10^{-30}`$
  (imaginary part), $`5.3\times10^{-30}`$ ($`\mu`$, $`\ln(H^2/4)`$, "$`+1`$") and $`6.1\times10^{-29}`$ (diagrams). The
  misreading of $`1/(aa')`$ moves the value by $`0.3`$ % to $`8`$ %, as predicted by $`-\kappa^2H^2/(6\pi^4\Delta x^6)`$. The
  printed values agree with the exact values of `check_K1a_symbolic.txt` to all 22 printed digits.
