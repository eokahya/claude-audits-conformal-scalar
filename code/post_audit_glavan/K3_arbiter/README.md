# K3: arbitration by the definition at x ≠ x′ (post-audit comparison)

At D = 4 and x ≠ x′, this folder evaluates the complete one-loop self-mass of the rescaled conformally coupled scalar directly from its definition, with the audit's own engines. It compares the numbers with two closed forms:

- (i) the audit's corrected kernel;
- (ii) the nonlocal part of Glavan, Miao, Prokopec and Woodard, Eq. (115).

**Result.** Both agree with the definition exactly, at 13 point pairs (6 spacelike, 7 timelike), in exact rational arithmetic. There is nothing to arbitrate at x ≠ x′: (i) and the nonlocal part of (115) are the same function. The agreement also holds part by part. Glavan et al.'s kinetic–kinetic part (60) equals the audit's kinetic share, and their mixed part (81) equals the audit's cross share. Their conformal–conformal part (98) is purely local, which matches the audit's finding that the conformal–conformal kernel vanishes at x ≠ x′. This test found no error in the audit.

## Provenance

This comparison was made after the audit was finished, at the author's request. The paper compared is D. Glavan, S. P. Miao, T. Prokopec, R. P. Woodard, Phys. Rev. D 101, 106016 (2020), arXiv:2003.02549. Neither it nor M. B. Fröb, Class. Quantum Grav. 35, 035005 (2018) was used during the audit: no agent had them, and no agent had web access. G06 finished at 07:31, the findings at 10:17 and the draft at 15:23; the papers were supplied at 16:20 local time on 20 Oct 2026. Nothing in the audit was changed. The audit's engines are imported in place from their folders and are not modified.

## The question

(i) The audit's corrected kernel is T27 corrected output (5); it is the sum of the kinetic share (T24) and the cross share (T26):

```math
-i\widetilde{M}^2(x;x')\Big\vert_{x\neq x'}=-\frac{2\kappa^2}{\pi^4}\left[\frac{H^2}{\Delta x^6}+\frac{1}{aa'\,\Delta x^8}+\frac{15}{4}\,\frac{H^2\Delta\eta^2}{\Delta x^8}\right]
```

(ii) The nonlocal part of (115) is printed identically in the primitive result (99). It was transcribed here from 150–400 dpi renders of the arXiv v2 PDF, printed pages 17–20. The text extraction garbles the formulas and was not used for them:

```math
\frac{\kappa^2\partial^2\partial'^2}{384\pi^4}\left(\frac{1}{aa'}\,\partial^2\left[\frac{\ln(\mu^2\Delta x^2)}{\Delta x^2}\right]\right)-\frac{\kappa^2H^2\left(19\partial^4-18\nabla^2\partial^2\right)}{384\pi^4}\left[\frac{\ln(\mu^2\Delta x^2)}{\Delta x^2}\right]+\frac{\kappa^2H^2\partial^2\nabla^2}{16\pi^4}\left[\frac{\frac12\ln(\frac14H^2\Delta x^2)+1}{\Delta x^2}\right]
```

The two forms describe the same quantity:

- Glavan et al. define $`-i\widetilde{M}^2`$ by their (6): the free expectation value of $`i\delta S/\delta\tilde\phi(x)\,i\delta S/\delta\tilde\phi(x')`$ plus $`i\delta^2S/\delta\tilde\phi\,\delta\tilde\phi'`$. This is the audit's definition, A (13) = B (13).
- They use the same rescaling (4), gauge (21), scalar propagator (20) and graviton propagator (22)–(28) as Papers A–C.
- Their vertices (15) (kinetic) and (16) (conformal) are those of B (21) and B (19).

## Method

**The definition at x ≠ x′.** The 4-point term and all counterterms are proportional to $`\delta^4(x-x')`$ and its derivatives, so they vanish at x ≠ x′. What remains is the product of two cubic vertices, which has four parts:

- CC, two conformal vertices, weight $`\tilde\kappa^2`$;
- KK, two kinetic vertices, weight $`\kappa^2`$;
- the cross orderings 3K and K3, weight $`\kappa\tilde\kappa`$ each.

Here $`\tilde\kappa=\kappa/12`$ at D = 4. The propagators are the exact D = 4 functions, in units $`N=H^2/16\pi^2`$: $`i\Delta_A=4/y-2\ln y+\mathrm{const}+2\ln(aa')`$, $`i\Delta_B=i\Delta_C=4/y`$ and $`i\Delta_{cf}=aa'\,4/y`$. The constant of $`i\Delta_A`$ also carries the $`\mp i\pi`$ of a timelike separation; the scripts check that it drops out.

**Engines** (all from the audit, imported in place by `k3_engines.py`):

| part | primary route | further routes |
|---|---|---|
| CC | G02 `DirectKernel`: Euler–Lagrange vertex of A (22), sympy derivatives in all eight coordinates | G04 `pair_kernel`; G11 `Engine4` |
| KK | G03 `direct_kernel`: Euler–Lagrange vertex of B (21), exact Taylor jets | G04 `pair_kernel`; T27 `canon.py` (nine terms of B (62), symbolic); G11; T24 closed form |
| 3K, K3 | G04 `cross_kernel`: vertices of B (19), (21), both orderings, exact jets | T27 `canon.py` (twelve terms of B (104)); G11; T26 closed form |

The definition value is DEF = CC[G02] + KK[G03] + 3K[G04] + K3[G04]. It is given in units $`\kappa^2N^2=\kappa^2H^4/(4\pi)^4`$, with H = 3/2.

**Evaluating (ii)** (`glavan115.py`, two independent exact evaluators):

1. Rational functions of $`(\eta,\eta',\rho=\vert\vec x-\vec x'\vert^2,H)`$ with a formal logarithm.
   - $`\nabla^2=\nabla'^2=6\partial_\rho+4\rho\,\partial_\rho^2`$, which is exact here because every function in (ii) depends on the spatial coordinates only through ρ.
   - $`\ln\mu^2`$, $`\ln(H^2/4)`$ and an additive $`\mp i\pi`$ are carried as free symbols. They must drop out, and they do.
2. Exact Taylor jets in all eight Cartesian coordinates, built with the `Jet` class of G03. This route uses no radial reduction and no symbolic differentiation.

**Parts.** Glavan et al. split their first variation into a (kinetic, (15)) and b (conformal, (16)). This is the audit's split, so their Sec. 3.2 parts can be compared with the audit's parts one by one:

| Glavan et al. | nonlocal part at x ≠ x′ (own transcription, printed pp. 11, 15, 17) | audit part |
|---|---|---|
| (60), aa | $`\frac{\kappa^2H^2\partial^2\nabla^2}{16\pi^4}\Big[\frac{\frac12\ln(\frac14H^2\Delta x^2)+1}{\Delta x^2}\Big]-\frac{3\kappa^2H^2\partial^2(3\partial^2-2\nabla^2)}{128\pi^4}\Big[\frac{\ln(\mu^2\Delta x^2)}{\Delta x^2}\Big]`$ | KK |
| (81), ab+ba | $`\frac{\kappa^2H^2}{96\pi^4}\Big\{\frac{\partial^2\partial'^2}{4H^2}\Big(\frac{1}{aa'}\partial^2\Big[\frac{\ln(\mu^2\Delta x^2)}{\Delta x^2}\Big]\Big)+2\partial^2\partial'^2\Big[\frac{\ln(\mu^2\Delta x^2)}{\Delta x^2}\Big]\Big\}`$ | 3K + K3 |
| (98), bb | none: (98) is finite and purely local | CC |

**Points.** The test uses 13 point pairs in exact rationals:

- the audit's spacelike points P1–P3;
- the timelike points of G02 (T1) and G11 (P4);
- eight new pairs:
  - S4 (spacelike) and T4 (timelike), near the light cone;
  - S5 (y > 4) and T5 (y ≈ −7.7, beyond y = −4, where the cross part changes sign), at large separation;
  - S6 and T6, with a second x′;
  - T2 (in the past of x′) and T3 (in the future).

**Controls**, which must fail:

- (c1) the cross weight $`\tilde\kappa^2`$, as printed in B (26)–(27);
- (c2) one cross ordering only, as in A (29);
- (c3) KK alone;
- (c4) the cross part alone;
- (g1)–(g3) three misreadings of (115):
  - V1: $`1/(aa')`$ moved to the left of the outer $`\partial^2\partial'^2`$;
  - V2: the ½ in front of $`\ln(\frac14H^2\Delta x^2)`$ dropped;
  - V3: −18 read as +18.

## Running

Requirements: Python 3, sympy (tested with 1.14) and mpmath (1.3). The scripts import the engines from `../../G02`, `../../G03`, `../../G04`, `../../G11` and `../../T27`. Run them one at a time:

```
cd code/post_audit_glavan/K3_arbiter
python3 check_K3_glavan115.py   # ~6 s   part (A): the nonlocal part of (115) and its parts, reduced exactly
python3 check_K3_arbiter.py     # ~15 s  part (B): the definition versus (i) and (ii) at 13 points
```

The outputs are stored in `expected_output/<script>.txt`.

| file | role |
|---|---|
| `glavan115.py` | Transcription of (115), (99), (60), (81), (98), with page references. Evaluator 1 (exact rational functions, formal logarithm) and evaluator 2 (exact jets). The misreadings V1–V3, the flat limit (101), and the audit's kernel (i) and its kinetic and cross shares. |
| `k3_engines.py` | Loads G02, G03, G04, T27 `canon.py` and G11 from their folders, without copying or changing them. Holds the point set, the routes and the closed forms of T24, T26 and (i). |
| `check_K3_glavan115.py` | Part (A): (A1) term-by-term reduction of (115); (A2) identity with (i); (A3) the jet route at the 13 points; (A4) the flat limit (101); (A5) the misreadings; (A6) the parts (60), (81), (98). |
| `check_K3_arbiter.py` | Part (B): the definition at the 13 points by all routes, compared with (i), (ii) and the parts; the controls; T27's canonical form of the definition kernel. |

## Results

**(A) The nonlocal part of (115), reduced exactly** (units $`\kappa^2/\pi^4`$, x ≠ x′):

| term | result |
|---|---|
| first term | $`\frac16H^2/\Delta x^6-2/(aa'\Delta x^8)`$ |
| second term | $`-\frac23H^2/\Delta x^6-\frac92H^2\Delta\eta^2/\Delta x^8`$ |
| third term | $`-\frac32H^2/\Delta x^6-3H^2\Delta\eta^2/\Delta x^8`$ |
| sum | $`-2H^2/\Delta x^6-2/(aa'\Delta x^8)-\frac{15}{2}H^2\Delta\eta^2/\Delta x^8`$, which is (i) |
| (60), aa | $`-\frac32H^2/\Delta x^6-\frac{15}{2}H^2\Delta\eta^2/\Delta x^8`$, the audit's kinetic share (T24) |
| (81), ab+ba | $`-\frac12H^2/\Delta x^6-2/(aa'\Delta x^8)`$, the audit's cross share (T26 × κ̃/κ) |
| (98), bb | 0, the audit's CC result |

- No logarithm survives. Neither μ, nor the constant inside $`\ln(\frac14H^2\Delta x^2)`$, nor the $`\mp i\pi`$ of a timelike $`\Delta x^2`$ affects the result.
- The identities hold as identities of rational functions of $`(\eta,\eta',\vert\vec x-\vec x'\vert^2,H)`$, not only at points. (60) + (81) + (98) reproduces the nonlocal part of (99) and (115).
- The jet route reproduces evaluator 1 exactly at all 13 points, for the sum and for (60) and (81).
- The flat limit (101) gives $`-2\kappa^2/(\pi^4\Delta x^8)`$ at x ≠ x′. This is the H → 0, aa′ → 1 limit of (i).
- Each misreading changes the coefficients of $`(H^2/\Delta x^6,\ 1/(aa'\Delta x^8),\ H^2\Delta\eta^2/\Delta x^8)`$: V1 gives (−13/6, −2, −15/2), V2 (−7/2, −2, −21/2) and V3 (5/2, −2, 3/2). The agreement therefore depends on the exact printed form.

**(B) The definition versus (i) and (ii)** (units $`\kappa^2N^2`$, H = 3/2; DEF to 12 digits, residuals exact):

| point | kind | y | DEF | residual (i) | residual (ii) |
|---|---|---|---|---|---|
| P1 | spacelike | 2.5473 | −3869.74545002 | 0 | 0 |
| P2 | spacelike | 0.54342 | −85694.2018779 | 0 | 0 |
| P3 | spacelike | 5.1535 | −3.10333871266 | 0 | 0 |
| S4 | spacelike, near light cone | 0.017537 | −7.64236906267e11 | 0 | 0 |
| S5 | spacelike, y > 4 | 6.3867 | −0.121678028130 | 0 | 0 |
| S6 | spacelike, second x′ | 1.5600 | −25054.3157199 | 0 | 0 |
| T1 | timelike, future | −0.19917 | −41008664.2553 | 0 | 0 |
| P4 | timelike, future | −0.63619 | −2760168.90304 | 0 | 0 |
| T2 | timelike, past | −0.52829 | −25403.0494956 | 0 | 0 |
| T3 | timelike, future | −0.68093 | −8592543.36028 | 0 | 0 |
| T4 | timelike, near light cone | −0.018792 | −5.69295390891e11 | 0 | 0 |
| T5 | timelike, past, y < −4 | −7.6533 | −0.0406782305601 | 0 | 0 |
| T6 | timelike, second x′ | −0.35344 | −818058321.861 | 0 | 0 |

The residual is $`\vert\mathrm{DEF}-X\vert/\vert\mathrm{DEF}\vert`$ in exact arithmetic, and every entry is exactly 0. At every point the following also hold:

- CC = 0 by G02, G04 and G11. The largest single term of the G02 double sum is up to 6.5e13, so the zero comes from cancellation, not from small terms.
- KK equals the T24 closed form, and 3K + K3 equals the T26 closed form times 1/12.
- 3K = K3 exactly.
- The constant of $`i\Delta_A`$ drops out, and G11's logarithm placeholders cancel.
- All routes give the same total.
- Part by part, KK = (60), 3K + K3 = (81), and CC = 0 = the nonlocal part of (98), exactly.

**Controls** (relative residual against DEF, smallest and largest over the 13 points; none is zero anywhere):

| control | min | max |
|---|---|---|
| (c1) cross weight κ̃² (B (26)–(27)) | 2.7e-2 | 0.62 |
| (c2) one cross ordering only | 1.5e-2 | 0.34 |
| (c3) KK alone | 2.9e-2 | 0.68 |
| (c4) cross alone | 0.32 | 1.03 |
| (g1) (115), misreading V1 | 7.2e-4 | 4.7e-2 |
| (g2) (115), misreading V2 | 0.14 | 0.51 |
| (g3) (115), misreading V3 | 0.42 | 1.52 |

**Symbolic.** T27's `canon.py` gives the canonical form of the definition kernel KK + (1/12) cross. It is $`(\Phi_{pp},\Phi_{ps},\Phi_{ss})=(3328/y^4-512/y^3,\ -1920/y^4,\ 0)`$ identically, which is (i).

## Conclusion

The definition agrees exactly with both the audit's corrected kernel and the nonlocal part of Glavan et al. (115), and these two coincide identically at x ≠ x′. The audit derived its kernel without knowledge of Glavan et al. That kernel is reproduced by the definition, and it coincides with an independent computation organized differently: Glavan et al. use trace-reversed fields, split the first variation into a and b, and work with de Sitter-breaking operators.

The agreement extends to the decomposition:

- kinetic–kinetic = (60);
- cross = (81). In both results this part carries the entire flat limit, which Glavan et al. call the mixed contribution and T27 the flat cross kernel.
- conformal–conformal = no nonlocal part, as in (98).

The audit established the vanishing of the conformal–conformal kernel exactly only in a reduced seven-structure form (T11, T12), and from the definition only at sample points (G02, T12). Glavan et al. obtained this part as finite and local by an analytic computation, and the 13 points here agree with that.

## Limitations

- **Local terms.** The test is pointwise at x ≠ x′ and therefore blind to local terms. (115) contains local $`\ln(aa')`$ terms, multiplying $`\partial^2\partial'^2[\delta^4/(aa')]`$, $`\partial\cdot\partial'\,\delta^4`$ and $`\vec\nabla\cdot\vec\nabla'\,\delta^4`$. T27 (3) states that the audit's corrected result has no local $`\ln(aa')`$ term at D = 4. This difference concerns the local part and the counterterm convention, and K3 does not decide it; [K2](../K2_local/) does (the local $`\ln(aa')`$ terms of (115) belong to its flat-space representation, and the two complete results agree up to the finite counterterm family).
- **Sample points.** The vanishing of the CC part is again established from the definition only at sample points, now 13 of them, 7 timelike. The identity (115) = (i), the part identities and T27's canonical identity are exact.
- **Shared assumptions.** The engines inherit the papers' gauge, propagators and dimensional-regularization rules. Glavan et al. use the same gauge, so this comparison says nothing about gauge dependence.
- **Independence of the engines.**
  - G04's generic jet code is a copy of G03's.
  - G02 and G11 share no code with them or with the T tasks.
  - T27's `canon.py` is the T24/T26 code.
  - The jet route for (ii) reuses G03's `Jet` class, but none of its physics.

## Note on the first run

The first version of `glavan115.py` did the rational-function arithmetic in the eight Cartesian coordinates, and its independent route used plain sympy differentiation. That run reached 11 GB of memory without output after 10 minutes and was stopped. It was replaced by the radial reduction and the jet route described above, and no result depends on the stopped run.
