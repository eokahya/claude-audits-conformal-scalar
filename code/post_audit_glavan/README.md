# Post-audit comparison with Glavan et al. (2020), Eq. (115), and the late-time mode function

This folder compares the audit's corrected results with the full renormalized self-mass of D. Glavan, S. P. Miao,
T. Prokopec and R. P. Woodard, Phys. Rev. D 101, 106016 (2020), arXiv:2003.02549, Eq. (115), and solves the late-time mode
equation for Paper C, for (115) and for the audit's corrected result. The flat-space comparison with
their Eq. (101) and with M. B. Fröb, Class. Quantum Grav. 35, 035005 (2018), Eqs. (58)–(61), is on
[docs page 13](../../docs/13-post-audit-comparison-with-Frob-and-Glavan.md) and in part (f) of
[`../key_checks/check_flat_limit.py`](../key_checks/check_flat_limit.py).

> **Provenance.** Neither paper was used during the audit: no agent had them, and no agent had web access (the session logs
> were checked). Timeline, local time (UTC+3) on 20 October 2026: global test G06 (the flat-space limit) completed at 07:31,
> the findings list finalized at 10:17, the draft of the paper in preparation completed at 15:23, and at 16:20 the author
> supplied the two papers and asked for a comparison. This folder was written after that, at the author's request: K1–K3, E
> and W produced their stored outputs between 17:24 and 18:58, and the referee re-check R at about 20:00. Nothing in the audit
> was changed because of it. On the audit side it uses only stored outputs and unmodified engines of the audit folders, which
> it reads in place and never writes; E also uses copies of five G10 and G12 helper modules, byte-identical apart from a marked
> provenance header. We cannot exclude that the language model met this public paper during its training; the audit's numbers
> come from scripts whose stored outputs predate the comparison.

## The parts

| Folder | What it compares | Result | Scripts (runtime) |
|---|---|---|---|
| [`K1_nonlocal/`](K1_nonlocal/) | the nonlocal part of (115) with the audit's corrected kernel (T27, output (5)), symbolically and numerically | equal identically at every $`x\neq x'`$, term by term and diagram by diagram: (60) = kinetic, (81) = cross, (98) local = CC–CC zero (S5) | `check_K1a_symbolic.py` (~30 s), `check_K1b_numeric.py` (~3 s) |
| [`K2_local/`](K2_local/) | the local terms: counterterm dictionary, poles, the three local $`\ln(aa')`$ terms, de Sitter dilatation covariance, late time | poles = the audit's corrected residues; the local $`\ln(aa')`$ terms are an artifact of the flat-space representation; the late-time constant is $`2+0-\tfrac53+\tfrac13=\tfrac23`$, diagram by diagram | seven scripts, `check_K2a_…` to `check_K2g_…` (~1.5 min in total) |
| [`K3_arbiter/`](K3_arbiter/) | the self-mass evaluated from its definition with the audit's engines (G02, G03, G04, G11, T27) at 13 point pairs, against both closed forms | both agree with the definition exactly, in rational arithmetic; there is nothing to arbitrate at $`x\neq x'`$ | `check_K3_glavan115.py` (~6 s), `check_K3_arbiter.py` (~15 s) |
| [`E_evolution/`](E_evolution/) | the late-time one-loop mode function for three inputs: Paper C as printed, the complete (115), and the audit's corrected result; a figure | Paper C grows like $`a\ln a`$, and no finite counterterm removes it; (115) and the audit give the same mode function for corresponding constants, whose only secular term is a mass shift, absent for $`\delta_{\rm fin}=0`$, i.e. $`c_3=-1/(24\pi^2)`$ | `check_E1_paperC.py` (~1 s), `check_E2_glavan.py` (~10 s), `check_E3_audit_vs_glavan.py` (~30 s), `make_figure.py` (~5 s, needs matplotlib) |
| [`W_writeup_checks/`](W_writeup_checks/) | one check made for the write-up on [docs page 14](../../docs/14-post-audit-comparison-mode-evolution-Glavan.md): the initial-state dependence of the constant $`C(k)`$ with the complete source | the illustrative number of the findings list changes slightly; nothing else | `check_W1_Ck_a0.py` (~4 s) |
| [`R_referee/`](R_referee/) | a referee re-check of the main claims of docs page 14 (nonlocal terms and diagrams, counterterm dictionary and residues, $`\ln(aa')`$ coefficients, per-diagram constants, tree-mode sources, Paper C rows), sharing no code with the folders above | every claim reproduced; the referee's corrections concerned presentation only | `check_R1_independent.py` (~3 s) |

The full write-up, with the figure, is [docs page 14](../../docs/14-post-audit-comparison-mode-evolution-Glavan.md).

The corrected kernel compared in K1 and K3 is, in the rescaled frame at $`x\neq x'`$,

```math
-i\tilde M^2=-\frac{2\kappa^2}{\pi^4}\Big[\frac{H^2}{\Delta x^6}+\frac{1}{aa'\,\Delta x^8}+\frac{15}{4}\,\frac{H^2\Delta\eta^2}{\Delta x^8}\Big].
```

## How to run

From the repository root, one script at a time:

```bash
python3 code/run_all.py --folder post_audit_glavan    # the 17 scripts of K1-K3, E, W and R, about 3 min
```

Each subfolder's README explains how to run its scripts by hand and what every output line means. The scripts need only
`sympy` and `mpmath`, except `E_evolution/make_figure.py`, which also needs `matplotlib` (with `numpy`) and rewrites the figure
files `mode_evolution.png` and `mode_evolution.pdf` in its folder. Do not use Python's isolated mode (`-I`), and keep the folder
layout:
- K1 reads the stored output of `code/T27`;
- K3 imports the engines of `code/G02`, `G03`, `G04`, `G11` and `T27` from their folders;
- `E_evolution/check_E3_audit_vs_glavan.py` imports `code/T33`, read-only;
- W imports two helpers of `E_evolution` and reads the stored outputs of `code/G12` and `E_evolution`.

The 11 scripts of K1–K3 were run on 20 October 2026 (Python 3.13.1, SymPy 1.14.0, mpmath 1.3.0) and reproduced their stored
outputs; they were re-run, together with the three checks of E and the check of W, while docs page 14 was written, again with
no difference. `make_figure.py` was run by task E. The referee of the comparison re-ran these fifteen once more
(no difference), added `R_referee`, and re-ran `make_figure.py` after correcting the figure's labels (printed output unchanged).

## Limits

- Glavan et al.'s derivation was not repeated. Their printed equations were transcribed from page renders of
  arXiv:2003.02549v2 and checked for internal consistency ((60) + (81) + (98) reproduces the nonlocal part of (115), and
  $`H\to0`$ reproduces (101)).
- The kernel comparisons at sample points (K1 numerical, K3) are pointwise at $`x\neq x'`$; the symbolic identity of K1 holds
  at every $`x\neq x'`$ off the light cone.
- The individual finite constants of (115) were not mapped onto the audit's $`\Delta c_1`$, $`\Delta c_2`$, $`\Delta c_4`$; they do not
  affect the late-time result (K2).
- The late-time evaluations ignore initial-surface terms, as the audit does; the constant $`C(k)`$ and the falling terms depend on
  the initial state and on the non-secular constants (E, W).
- The comparison found two minor slips in the audit's records (a line of G10's stored output, and an illustrative number for
  $`C(k)`$); neither affects a finding. Docs page 14, Sec. 6, lists them; the audit's files were left as they were.
- Both calculations use the same gauge and dimensional regularization, so this comparison says nothing about gauge dependence.
