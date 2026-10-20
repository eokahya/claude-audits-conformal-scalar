# K2 — Local ln(aa′) terms and counterterm conventions (post-audit comparison)

This folder compares the audit's corrected local terms with D. Glavan, S. P. Miao, T. Prokopec, R. P. Woodard,
Phys. Rev. D 101, 106016 (2020), arXiv:2003.02549 ("GMPW" below).

**Provenance.** GMPW was not used during the audit. No agent had the paper, and no agent had web access. In local time on
20 Oct 2026, the global test G06 (the flat-space limit) was completed at 07:31, the audit's findings were fixed at 10:17 and
the draft of the paper in preparation at 15:23; the paper was supplied at 16:20 the same day. The comparison below was made
afterwards, at the author's request. Nothing in the audit was changed. See also [the folder overview](../README.md).

## The question

GMPW's renormalized self-mass of the rescaled field (their Eq. (115)) contains three finite local terms that depend on
$`\ln(aa')`$. They break de Sitter invariance:

```math
\kappa^2\partial^2\partial'^2\Big\{\frac{\ln(aa')}{96\pi^2}\frac{i\delta^4}{aa'}\Big\}
+\kappa^2H^2\,\partial\!\cdot\!\partial'\Big\{\frac{19\ln(aa')}{96\pi^2}\,i\delta^4\Big\}
-\kappa^2H^2\,\vec\nabla\!\cdot\!\vec\nabla'\Big\{\frac{5\ln(aa')}{16\pi^2}\,i\delta^4\Big\}.
```

The audit's corrected result has no local $`\ln(aa')`$ term at $`D=4`$ (T27, corrected outputs (3) and (5)). This raises
three questions:
- (a) Do the counterterms cause the difference?
- (b) Is either side wrong?
- (c) Are such terms physical?

## Answer in brief

1. **The counterterms are not the cause.**
   - GMPW's counterterm Lagrangian (105), evaluated on de Sitter for the rescaled field, gives exactly their (106) in
     $`D`$ dimensions. No factor $`a^{D-4}`$ appears.
   - The audit's counterterms (T10, used in T23, T25, T27) span the same four-dimensional space, also exactly in $`D`$.
     The dictionary is $`\kappa^2c_1=-\alpha`$, $`\kappa^2[c_2+(D-1)(D-2)c_1]=-\beta`$, $`\kappa^2c_3=-\delta`$ and
     $`\kappa^2[c_4-D(D-2)c_1]=\gamma`$.
   - The poles agree exactly. Mapped to the audit's basis, GMPW's (111)–(114) give the residues
     $`(-\tfrac13,\tfrac{23}3,0,-\tfrac{38}3,-\tfrac43,\tfrac{50}3)`$ in units $`H^{D-4}/((4\pi)^{D/2}(D-4))`$. These
     are the audit's corrected values (T27). They are not the printed values of Paper B or of the Erratum.
2. **The mechanism sits in GMPW's primitive (99).**
   - GMPW keep a factor $`(aa')^{(4-D)/2}`$ on every pole. It has two sources:
     - the coincident A-type propagator, $`-k_D[\pi\cot(\pi D/2)-2\ln a]`$, written as $`-A_0a^{4-D}`$;
     - flat-space localization at a constant comoving scale $`\mu`$, applied to the factors $`(aa')^{1-D/2}`$ and
       $`(aa')^{2-D/2}`$ of the propagator expansion.
   - After the counterterm has removed the pole, a finite term is left:

     ```math
     \frac{R}{D-4}\Big[(aa')^{\frac{4-D}{2}}-1\Big]\;\longrightarrow\;-\frac R2\,\ln(aa').
     ```

   - This rule reproduces all three coefficients: $`\tfrac1{96\pi^2}`$, $`\tfrac{19}{96\pi^2}`$ and
     $`-\tfrac5{16\pi^2}`$. The last one splits into $`-\tfrac2{16\pi^2}`$ from $`A_0`$ and $`-\tfrac3{16\pi^2}`$ from
     $`A_1`$. The $`H^4a^2`$ structure has no pole and therefore no logarithm.
   - Both cross-renormalizations asked for give the same picture:
     - the audit's primitive renormalized with GMPW's (105) has no $`\ln(aa')`$ (only the finite constants are
       relabelled);
     - GMPW's (99) renormalized with the audit's counterterms gives (115), with the same logarithms.
3. **Neither side is wrong.**
   - At $`x\neq x'`$, (115) equals the audit's kernel exactly:
     $`-\tfrac{2\kappa^2}{\pi^4}[\tfrac{H^2}{\Delta x^6}+\tfrac1{aa'\Delta x^8}+\tfrac{15}4\tfrac{H^2\Delta\eta^2}{\Delta x^8}]`$.
   - Both complete results are covariant under the de Sitter dilatation that the gauge preserves.
     - In (115), the local $`\ln(aa')`$ terms exactly compensate the non-covariant logarithms of its nonlocal terms,
       $`\ln(\mu^2\Delta x^2)`$ and $`\ln(\tfrac14H^2\Delta x^2)`$. The shift balances are 1, −19 and 18 + 12 = 30.
     - The audit's representation is covariant term by term.
   - Their difference is therefore a local kernel with three properties: it is covariant, it is symmetric under
     $`x\leftrightarrow x'`$, and its flat limit is Poincaré invariant.
   - Such kernels form exactly the four-dimensional counterterm space. The classification gives 9 → 6 → 4 dimensions.
   - So (115) equals the audit's result up to the finite counterterm family.
4. **The local logarithms are an artifact of the representation, not physics.**
   - No allowed counterterm changes them: their coefficients are fixed at $`-\tfrac12`$ × the residue.
   - Rewriting GMPW's logarithms in the de Sitter variable $`y=aa'H^2\Delta x^2`$ removes them exactly.
   - Acting on the tree mode, they give no secular term. The $`\partial^2\partial'^2`$ term gives nothing, the
     $`\partial\cdot\partial'`$ term an $`O(ka)`$ source and the $`\vec\nabla\cdot\vec\nabla'`$ term an
     $`O(k^2\ln a)`$ source.
5. **Late-time cross-check.**
   - Every nonlocal term of (115) has an outermost $`\partial'^2`$, so it annihilates the tree mode. The secular
     coefficient therefore comes only from the finite $`H^4a^2`$ terms.
   - Diagram by diagram, GMPW's finite $`H^4a^2`$ terms give 2 (4-point), 0 (kinetic), −5/3 (cross) and 1/3 (CC–CC).
     These are exactly the audit's numbers ([docs/12](../../../docs/12-complete-list-of-findings.md), "What is physical";
     G12a), and the total is 2/3.
   - The identification $`\kappa^2c_3=-\delta`$ is exact: there is no pole, and $`P_3`$ is untouched by the basis
     change. With it, (115) gives $`\tilde u\to\tilde u_0[1-\kappa^2H^2\delta_{\rm fin}\ln a]`$. This is the audit's
     $`\tilde u_0[1+\kappa^2H^2(c_3+\tfrac1{24\pi^2})\ln a]`$.
   - The choice $`\delta_{\rm fin}=0`$ of GMPW's finite constant (they expect that such a choice exists, pp. 21–22) is the
     audit's no-induced-mass condition $`c_3=-\tfrac1{24\pi^2}`$.
   - This independently confirms the cross (−5/3) and CC–CC (1/3) parts of the 2/3. The audit lists them as not
     re-derived by an independent dimensional-regularization computation (G12).

**Minor notational point in GMPW (no effect).** The finite constants of (111)–(114) and those of (115) differ by a
factor $`\kappa^2`$. In (115) they appear as $`\kappa^2\alpha_{\rm fin}`$, …, $`\kappa^2\delta_{\rm fin}`$.

**Suggested wording for the audit's statements (not an error).** "No local $`\ln(aa')`$ term" holds in the de Sitter
($`y`$-calculus) representation that the audit uses. In a flat representation with a constant comoving scale, such as
GMPW's, local $`\ln(aa')`$ terms with coefficients −½ × residue appear together with non-covariant logarithms. The
complete result is the same.

## Files

| File | Role | Runtime |
|---|---|---|
| `k2common.py` | Helper. Exact-in-$`D`$ operator algebra in conformal coordinates. It covers the de Sitter $`\square`$, the T10 structures S1–S9, GMPW's vertex $`V[J_1]=\partial^2a^{-2}\partial^2`$ and the decomposition of an operator in the S-basis. | import |
| `check_K2a_counterterms.py` | (a) GMPW (103) exactly in $`D`$. The powers of $`a`$ in (105) on de Sitter are all zero. Vertices (107)–(110), with $`V[J_1]`$, $`V[P_1]`$, $`V[I_1]`$ and $`V[I_2]`$ in the T10 basis. Exact dictionary to the audit's $`c_1`$–$`c_4`$. Illustration of how an $`a^{D-4}`$ would arise (the $`D=4`$ rescaling used in $`D`$ dimensions; neither side does this). | ~2 s |
| `check_K2b_poles.py` | Rebuilds the local part of GMPW (99) from (41), (43), (46), (60), (81) and (98), including 139/24, −17/4 and 1/2. Maps the poles (111)–(114) to the audit's residues (T27). Lists the per-diagram finite $`H^2a^2`$ terms. | ~1 s |
| `check_K2c_ln_mechanism.py` | (a) The limits (100). Shows that pole × $`[(aa')^{(4-D)/2}-1]`$ gives −½ Res ln(aa′), reproducing the three ln coefficients of (115) with their $`A_0`$/$`A_1`$ split. Shows $`-A_0a^{4-D}`$ = coincident propagator. Both cross-renormalizations. Covariant scale. Notation. | ~35 s |
| `check_K2d_nonlocal_xneqx.py` | Prerequisite: (115) at $`x\neq x'`$ equals T27 (5). Exact radial computation and an independent Cartesian check at three rational points, one of them timelike. The full nonlocal comparison is task K1 (`../K1_nonlocal`). | ~50 s |
| `check_K2e_dilatation.py` | (b), (c) Dilatation shifts of the nonlocal logarithms and of the local ln(aa′) terms of (115) cancel. The ln-content vanishes after rewriting in $`y`$. Leibniz check for the leading term. Covariance of all 15 rows of T27's combined table and of the counterterm structures, and the Poincaré-invariant flat limit of its $`H^0`$ rows. | ~1 s |
| `check_K2f_structure.py` | (b) Classification of local kernels that are dilatation covariant (weight $`\lambda^{-6}`$) and symmetric: 9 → 6 → 4 after the flat limit. The result equals span{V[P1], V[P2], S3, S4} and span{V[J1], V[P2], S3, S4}. | ~1 s |
| `check_K2g_late_time.py` | (c) Every term of (115) on the tree mode, with GMPW's ordering. Numerical late-time growth per unit ln a (exact retarded solution, mpmath). Per-diagram secular coefficients compared with the audit. Bare identification $`\kappa^2c_3=-\delta`$. | ~1 s |

## How to run

```bash
cd code/post_audit_glavan/K2_local
python3 check_K2a_counterterms.py | diff - expected_output/check_K2a_counterterms.txt
```

- Run one script at a time, on a shared machine. The scripts write nothing.
- Requirements: Python 3.10 or later, `sympy` and `mpmath` (the stored outputs used Python 3.13.1, SymPy 1.14.0 and
  mpmath 1.3.0).
- Do not use isolated mode (`-I`): the scripts import `k2common.py` from this folder.

## Expected results (`expected_output/`)

- `check_K2a_counterterms.txt`:
  - the extra power of $`a`$ is 0 for all four terms of (105);
  - $`V[J_1]=S_1+2(D-2)S_5-(D-2)^2S_2+D(D-2)S_4-(D-1)(D-2)^2S_6`$;
  - $`V[J_1]=V[P_1]-(D-1)(D-2)V[P_2]+D(D-2)S_4`$;
  - $`\kappa^2c_1=-\alpha`$, $`\kappa^2c_2=(D-1)(D-2)\alpha-\beta`$, $`\kappa^2c_3=-\delta`$,
    $`\kappa^2c_4=\gamma-D(D-2)\alpha`$.

  Ends with `K2a: ALL CHECKS PASSED`.
- `check_K2b_poles.txt`:
  - (99) is reproduced;
  - the residue table GMPW = T27 is (−1/3, 23/3, 0, −38/3, −4/3, 50/3);
  - the printed residues of B (167)–(169) and of the Erratum disagree;
  - the per-diagram $`H^2a^2`$ terms are 2, 0, −5/3, 1/3.

  Ends with `K2b: ALL CHECKS PASSED`.
- `check_K2c_ln_mechanism.txt`:
  - the ln coefficients are 1/(96π²), 19/(96π²) and −5/(16π²) = −1/(8π²) (A0) − 3/(16π²) (A1);
  - the remainder of the audit primitive plus (105) is [0, 0, 0, 0, 0, 0];
  - the remainders of (99) plus either counterterm Lagrangian are identical.

  Ends with `K2c: ALL CHECKS PASSED`.
- `check_K2d_nonlocal_xneqx.txt`:
  - T1 = −2κ²/(π⁴aa′Δx⁸) + κ²H²/(6π⁴Δx⁶);
  - T2 + T3 = −(13/6)κ²H²/(π⁴Δx⁶) − (15/2)κ²H²Δη²/(π⁴Δx⁸);
  - the total equals the audit's kernel, and the three rational points agree.

  Ends with `K2d: ALL CHECKS PASSED`.
- `check_K2e_dilatation.txt`:
  - the shifts are {Q1: 1, Q2: −19, Q3: 30} (nonlocal) and {Q1: −1, Q2: 19, Q3: −30} (local);
  - the ln-contents are {1/2, −19/2, 15} and {−1/2, 19/2, −15};
  - all 15 rows have degree −6;
  - the $`H^0`$ rows have a Poincaré-invariant flat limit, $`\tfrac16(\square^3/H^2)\lambda`$, which is GMPW's flat
    kernel (101) with $`\mu=H/2`$.

  Ends with `K2e: ALL CHECKS PASSED`.
- `check_K2f_structure.txt`:
  - the relations are C10 = 0, C11 = −2 C21, C30 = −4 C40;
  - the free parameters are 6, and 4 after the flat limit;
  - the ranks are 4, 4, 4 and the joint ranks 4, 4.

  Ends with `K2f: ALL CHECKS PASSED`.
- `check_K2g_late_time.txt`:
  - the sources are 0, −19iH³ak κ²/(48π²), −κ²H²k²(γ_fin + 5 ln a/(8π²)) and −δ_fin κ²H⁴a²;
  - the growth per ln a is ≈ 1 for the $`H^4a^2`$ source; for the ln(aa′) sources it is below 1e−6 at the last
    decade and falls by a factor 10 per decade;
  - the per-diagram coefficients are (2, 0, −5/3, 1/3), with total 2/3;
  - GMPW and the audit give the same late-time mode for $`c_3=-1/(24\pi^2)-\delta_{\rm fin}`$.

  Ends with `K2g: ALL CHECKS PASSED`.

## Scope and limits

- The membership of the difference in the counterterm span is proved structurally:
  - agreement at $`x\neq x'`$;
  - dilatation covariance of both results;
  - $`x\leftrightarrow x'`$ symmetry;
  - order ≤ 4;
  - Poincaré-invariant flat limits.

  The individual finite constants (the map from $`\alpha_{\rm fin},\beta_{\rm fin},\gamma_{\rm fin}`$ to
  $`\Delta c_1,\Delta c_2,\Delta c_4`$) were not computed. They do not affect the late-time result. The $`H^4a^2`$
  component is fixed through the late-time comparison and the exact identification $`\kappa^2c_3=-\delta`$.
- The late-time evaluation of (115) ignores initial-surface terms, as the audit does. These terms change only the
  homogeneous constant $`C(k)`$.
- All statements hold within the common gauge and regularization of GMPW and Papers A–C. Gauge dependence is not
  addressed.
- Transcriptions of GMPW's equations were read from page renders of arXiv:2003.02549v2.
