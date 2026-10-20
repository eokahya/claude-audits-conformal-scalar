# R — Referee re-check of the post-audit comparison with Glavan et al. (2020)

This folder holds one script, written by the referee of the post-audit comparison after the folders K1–K3, E and W and
[docs page 14](../../../docs/14-post-audit-comparison-mode-evolution-Glavan.md) were written. It re-derives the main claims of
that page by routes that share no code with those folders.

**Provenance.** Post-audit material, written on 20 October 2026 at about 20:00 local time (UTC+3), after the audit was finished
and at the author's request. D. Glavan, S. P. Miao, T. Prokopec and R. P. Woodard, Phys. Rev. D 101, 106016 (2020),
arXiv:2003.02549 ("GMPW"), was not used during the audit. Nothing in the audit was changed. The script imports nothing from
the audit's folders or from the other post-audit folders, and it writes nothing. Every GMPW number in it was transcribed again by
the referee from 200 and 400 dpi page renders of arXiv:2003.02549v2: Eqs. (41), (43), (46), (60), (61), (81), (98), (99), (101),
(106)–(115). Audit numbers are quoted from the findings list ([docs page 12](../../../docs/12-complete-list-of-findings.md)) next to
where they are used.

## What it checks

| part | claim of docs page 14 | route used here |
|---|---|---|
| A | the nonlocal part of (115) equals T27 (5) at every $`x\neq x'`$; term coefficients $`(\tfrac16,-2,0)`$, $`(-\tfrac23,0,-\tfrac92)`$, $`(-\tfrac32,0,-3)`$; (60) = kinetic share, (81) = cross share; the misreading of $`1/(aa')`$ shifts the result by $`-\kappa^2H^2/(6\pi^4\Delta x^6)`$; the flat limit (101) | SymPy with genuine logarithms in the radial variables $`(\eta,\eta',r)`$, with $`\nabla^2=\partial_r^2+(2/r)\partial_r`$; logarithms eliminated stage by stage, then exact rational functions |
| B | the counterterm dictionary $`\kappa^2c_1=-\alpha`$, $`\kappa^2[c_2+(D-1)(D-2)c_1]=-\beta`$, $`\kappa^2c_3=-\delta`$, $`\kappa^2[c_4-D(D-2)c_1]=\gamma`$; the residues $`(-\tfrac13,\tfrac{23}3,0,-\tfrac{38}3,-\tfrac43,\tfrac{50}3)`$ | the dictionary re-derived by integrating $`P_1=\tfrac12a^2(\square\tilde\phi)^2`$ by parts on de Sitter; the residues of $`A_0`$ and $`A_1`$ checked numerically at $`D=4+10^{-25}`$ (80 digits) |
| C | the local $`\ln(aa')`$ coefficients $`\tfrac1{96\pi^2}`$, $`\tfrac{19}{96\pi^2}`$, $`-\tfrac5{16\pi^2}`$ (the last split $`-\tfrac2{16\pi^2}`$ from $`A_0`$, $`-\tfrac3{16\pi^2}`$ from $`A_1`$) | the rule pole × $`[(aa')^{(4-D)/2}-1]\to-\tfrac12`$ residue × $`\ln(aa')`$, applied to the poles of (99) |
| D | the finite $`H^4a^2`$ terms by diagram: 4-point 2, kinetic 0, cross $`-\tfrac53`$, CC–CC $`\tfrac13`$, total $`\tfrac23`$ | read off (43)+(46), (41)+(60), (81), (98) and (99) |
| E | on the tree mode, the local terms of (115) give $`\hat R=-\tfrac{19i}3x-10x^2\ln a-\hat\gamma x^2-\hat\delta`$ ($`x=k/a`$); $`\alpha_{\rm fin}`$, $`\beta_{\rm fin}`$ give nothing; a constant source $`S`$ gives $`S\ln a`$ with the corrected operator and $`S\ln a/3`$ with the printed one; $`\delta=0`$ gives $`\tfrac23`$; $`c_3=-\delta_{\rm fin}-1/(24\pi^2)`$ | the $`x'`$-derivatives integrated by parts onto the tree mode, in SymPy |
| F | the Paper C rows of the table in Sec. 5.2: $`\tfrac{1201}{160}`$ and $`-\tfrac{50033}{960}`$ from C (56); $`-\tfrac{1201}{80},\tfrac{13409}{120}`$ and $`-\tfrac1{80},\tfrac{433}{40}`$ from the step Totals with the corrected operator; breakdown after 19.6, 19.0 and 21.8 e-folds for $`GH^2=10^{-10}`$; the $`u_{\rm CC}`$ coefficients | exact particular solutions; mpmath root finding |

Part F takes the Totals $`a[A\ln a+B]`$ of the findings list (Sec. 8.3) as input; it checks the later steps and the arithmetic of the
table, not the Totals themselves. Part B takes the audit's basis $`P_1,\dots,P_4`$ as defined in T10 and the findings list.

## Result

Every claim listed above is reproduced. The referee found no error in the comparison's computations. The issues found by the
referee concerned presentation only (normalization labels of the figure, a mismatched constant in one table column, and a few
wordings); they were corrected in docs page 14, in the paper in preparation, in the notes and in `E_evolution`.

## How to run

```bash
cd code/post_audit_glavan/R_referee
python3 check_R1_independent.py | diff - expected_output/check_R1_independent.txt
```

- Runtime about 3 s; the runtime goes to stderr. Requirements: `sympy` and `mpmath` (the stored output used Python 3.13.1,
  SymPy 1.14.0 and mpmath 1.3.0). Run one script at a time.
- The script ends with `R1: ALL CHECKS PASSED` and exits with status 1 if any check fails.

## Limits

- GMPW's derivation was not repeated; their printed equations were transcribed again and compared.
- Part A works in the spacelike region with the radial variables; equality as rational functions extends it to every
  $`x\neq x'`$ off the light cone. Timelike points were checked by K1 and K3.
- The bound on the number of derivatives in the structural argument of K2 (docs page 14, Sec. 8) is not tested here either.
