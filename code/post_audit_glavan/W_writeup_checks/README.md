# W — A check made for the write-up of the post-audit comparison

This folder holds one short script, written while the post-audit comparison with Glavan et al. (2020) was written up
([docs page 14](../../../docs/14-post-audit-comparison-mode-evolution-Glavan.md)). It backs one number quoted on that page.

**Provenance.** This is post-audit material, written after the audit was finished, at the author's request. Glavan et al. was
not used during the audit. Nothing in the audit was changed. The script reads the audit's stored output of G12 and imports the
helpers of [`../E_evolution`](../E_evolution/) in place. It never writes outside its own folder, and it does not write
bytecode.

## What it checks

The findings list of the audit (Sec. 8.4; also docs page 12, the summary chapter of the notes, the G12 notes and Sec. 6 of the
paper in preparation) illustrates with an example that the homogeneous constant $`C(k)`$ of the late-time mode function
depends on the initial time. At $`k=H`$ it changes by $`-20.0-46.2i`$ between $`a_0=1.25`$ and $`a_0=1.67`$. That number comes from
global test G12c. G12c solved the mode equation with the flat-representation nonlocal source plus the paired constant
$`S_{\rm tot}`$ only.

The complete corrected source of the mode equation also contains falling contact terms (task E, `check_E3_audit_vs_glavan.py`,
part D). With $`x=k/a`$ they are

```math
\hat R\supset-\frac{19i}{3}\,x+\big(-10\ln a+c\big)\,x^2 ,
```

where $`c`$ belongs to the free $`H^2\nabla^2`$ counterterm. `check_W1_Ck_a0.py` recomputes the $`a_0`$-dependence of $`C(k)`$ with the
complete source, for $`c=0`$ and for the value $`c=-\tfrac{65}{6}`$ used in the figure of task E.

| $`k/H`$ | G12c (flat representation + paired constant) | complete source, $`c=0`$ | complete source, $`c=-\tfrac{65}6`$ |
|---|---|---|---|
| 0.3 | $`-52.620-18.712i`$ | $`-52.584-19.090i`$ | $`-52.717-19.119i`$ |
| 1 | $`-20.011-46.240i`$ | $`-19.613-47.421i`$ | $`-20.674-48.321i`$ |
| 3 | $`21.422+17.015i`$ | $`23.620+16.099i`$ | $`26.286+11.349i`$ |

The entries are $`C(a_0=1.25)-C(a_0=1.667)`$ in units $`\kappa^2H^2/(4\pi)^2=GH^2/\pi`$, with $`S_{\rm tot}=0`$.

**What this changes.** Only the illustrative number. The statement it illustrates, that $`C(k)`$ depends on $`a_0`$ and is not fixed
by the late-time analysis, stands. The secular coefficient does not depend on $`a_0`$ or on these falling terms (G12c, task E).
No finding is affected.

**Checks built in.**
- The flat-only differences reproduce the values stored by G12c at all three $`k`$.
- The complete constant at $`a_0=1.25`$, $`k=H`$, $`c=-\tfrac{65}6`$ reproduces the value stored by task E's `make_figure.py`,
  $`-22.1456-60.1983i`$.

## Method

- Conformal-time mode equation $`(\partial_\eta^2+k^2)\tilde u_1=\Sigma`$, with $`H=1`$, memory from $`a=1`$ and zero data at
  $`a_0`$. It is solved with the retarded Green function, as in G12c and task E (`modesolve.py`).
- The quadrature is that of `E_evolution/make_figure.py`: 16-point Gauss–Legendre per segment in $`\tau=\ln a`$, with segments of
  0.25 e-folds up to $`N=5`$ and of 1 e-fold up to $`N=25`$. The integrals are frozen beyond $`N=25`$, and $`F=\tilde u_1/\tilde u_0`$ is
  evaluated at $`N=60`$. The Gauss–Legendre nodes are computed with mpmath.
- The $`x^1`$ term is taken in closed form (`modesolve.F_inv`); the other pieces are integrated numerically.

## How to run

```bash
cd code/post_audit_glavan/W_writeup_checks
python3 check_W1_Ck_a0.py | diff - expected_output/check_W1_Ck_a0.txt
```

- Runtime about 4 s; the runtime goes to stderr.
- Requirements: `sympy` and `mpmath`. Run one script at a time.
- Do not use isolated mode (`-I`). Keep the folder layout: the script imports `../E_evolution/gmpw115.py` and
  `../E_evolution/modesolve.py`, and it reads `../../G12/expected_output/check_G12c_endtoend.txt` and
  `../E_evolution/expected_output/make_figure.txt`.
- The stored output was produced on 20 October 2026 with Python 3.13.1, SymPy 1.14.0 and mpmath 1.3.0. It ends with
  `W1: ALL CHECKS PASSED`.

## Limits

- The constant $`C(k)`$ depends on the initial state (here a sharp initial surface at $`a=1`$ and data at $`a_0`$) and on the free
  constant $`c`$. It is not a prediction without initial-state corrections.
- The numbers are numerical; the frozen tail beyond $`N=25`$ is below $`10^{-9}`$ of the values shown.
