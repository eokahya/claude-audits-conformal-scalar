# 13. Post-audit comparison with Fröb (2018) and Glavan et al. (2020)

<sub>[Overview (README)](../README.md) · [Page 14: Glavan et al.'s full result and the late-time mode function](14-post-audit-comparison-mode-evolution-Glavan.md)</sub>

*A comparison of our corrected results with two later, independent computations: M. B. Fröb,
Class. Quantum Grav. 35, 035005 (2018), arXiv:1706.01891, Eqs. (58)–(61); and D. Glavan, S. P. Miao, T. Prokopec,
R. P. Woodard, Phys. Rev. D 101, 106016 (2020), arXiv:2003.02549, Eq. (101) (the flat-space limit, compared with global
test G06) and Eq. (115) (the full renormalized self-mass on de Sitter).*

*The full write-up of the Eq. (115) comparison, with the late-time mode function computed from Paper C, from Glavan et al. and
from the audit, is on [page 14](14-post-audit-comparison-mode-evolution-Glavan.md).*

## Provenance: read this first

> **Neither paper was used in the audit.** The comparison on this page was made only after the audit was finished, at the
> author's request. Nothing in the audit was changed because of it.

- **What the audit used.** The task plan, the 33 derivation tasks (T01–T33), the 12 global tests (G01–G12, including G06),
  the findings list and the draft of the paper in preparation were produced only from Papers A, B, C, the Erratum, and the
  prior audit of Kahya–Woodard 2007/2008.
- **What the agents had.** Neither paper, and no result taken from either of them, was given to the model or to any of its
  agents. No agent had web access during the audit (the session logs were checked). Paper C lists Fröb's preprint as its
  reference [36], without citing it in the text, and thanks him in its acknowledgments. No agent opened that preprint.
- **Timeline** (local time, UTC+3, 20 October 2026):

  | time | event |
  |---|---|
  | 07:31 | global test G06 (the flat-space limit) completed |
  | 10:17 | canonical findings list finalized |
  | 15:23 | draft of the paper in preparation completed |
  | 16:20 | the author supplied the two papers and asked for this comparison |

- **Training data.** We cannot exclude that the underlying language model met these public papers during its training.
  The numbers on our side, however, come from explicit computations with the scripts of
  [`G06`](../code/G06/) and [`T25`](../code/T25/) (for Eq. (115) and the mode function also T24, T26, T27, T33, G02–G04 and G10–G12), whose stored outputs
  predate the comparison. They do not come from recall.
- **No feedback.** No task, test, finding, table or conclusion of the audit was edited after 16:20 because of this
  comparison. It is reported only in places marked as post-audit: this page and [page 14](14-post-audit-comparison-mode-evolution-Glavan.md),
  the [README](../README.md), the last section of the summary chapter of the notes, part (f) of
  [`check_flat_limit.py`](../code/key_checks/check_flat_limit.py), the folder
  [`code/post_audit_glavan/`](../code/post_audit_glavan/) (Eq. (115) and the late-time mode function), short notes on docs
  pages 07, 08, 10, 11 and 12, and two subsections of the paper in preparation.

## The short version

Fröb's results and Glavan et al.'s flat limit, Eq. (101), test only the short-distance (flat-space, $`H\to0`$) content of the
self-mass. There, our corrected result agrees exactly with Glavan et al.: the same origin, the same nonlocal kernel and the same
pole. It also explains two of the three
discrepancies that Fröb found when he converted the flat-space limit of Papers A and B, and whose cause he left open:

- the factor 12 in the counterterm is the cross-coupling error S26 ($`\tilde\kappa^2`$ instead of $`\kappa\tilde\kappa`$);
- the factor 2 in the nonlocal term ($`\tfrac16`$ instead of $`\tfrac1{12}`$) is the doubled row 1 of Paper B's Table X (T26-3);
- the extra $`+18`$ is **not verified**. We did not repeat his conversion. A plausible origin is the spurious, Lorentz-violating
  $`H^0`$ kernel of the printed Table VI of Paper B (S24, C56).

Most of the errors found in the audit are suppressed by $`H^2`$ and are invisible to a flat-space test. Among them are the
localization formula (S4), the conformal–conformal tables, Paper C's mode operator (S39) and its result tables. Those errors
decide the late-time conclusion, so the flat-space comparison does not test it. Glavan et al.'s full de Sitter result, their
Eq. (115), does. In a second comparison ([below](#glavan-et-als-full-de-sitter-result-eq-115), and in full on
[page 14](14-post-audit-comparison-mode-evolution-Glavan.md)) its nonlocal part equals our corrected kernel exactly at every
$`x\neq x'`$, its poles equal our corrected residues, and its finite local terms give our late-time constant $`\tfrac23`$.
Inserted into the corrected mode equation, (115) gives the same one-loop mode function as our corrected result for
corresponding constants: a de Sitter mass shift fixed by a free finite counterterm ([doc 10](10-paper-C-late-time.md)).
Glavan et al. note that with their result the free constant $`\delta_{\rm fin}`$ can be chosen to absorb any $`\ln a`$
enhancement; the growth printed in Paper C, however, cannot be removed by any finite counterterm (page 14).

## Comparison table

Units: $`\kappa^2=16\pi G`$, $`\tilde\kappa=(D-2)\kappa/(8(D-1))\to\kappa/12`$. Fröb's entries are in his normalization, after
convolution with two external propagators.

| Quantity | Papers A–B (as converted by Fröb, Eqs. (60), (61)) | Fröb, Eqs. (58), (59) | Glavan et al., Eq. (101) | This work (G06) |
|---|---|---|---|---|
| nonlocal coefficient | $`\frac{\kappa^2}{32\pi^4}\left(\frac16+18\right)`$ | $`\frac{\kappa^2}{384\pi^4}=\frac{\kappa^2}{32\pi^4}\cdot\frac1{12}`$ | $`\frac{\kappa^2}{384\pi^4}`$ | $`\frac{\kappa^2}{384\pi^4}`$ |
| kernel at $`x\neq x'`$ | — | — | $`-2\kappa^2/(\pi^4\Delta x^8)`$ | $`-2\kappa^2/(\pi^4\Delta x^8)`$ |
| counterterm | $`\frac{\kappa^2}{2304\pi^2}\frac{2}{n-4}`$ | $`\frac{\kappa^2}{192\pi^2}\frac{2}{n-4}`$ | pole of (101) | equal to (101); $`d_1`$ residue $`-\frac13`$ |
| origin of the difference | S26 (factor 12), T26-3 (factor 2), Table VI (S24, C56) | — | — | — |

## Fröb (2018)

In Feynman gauge, which is what the papers' gauge reduces to as $`H\to0`$, Fröb finds for the conformally coupled scalar the finite
nonlocal term $`i\frac{\kappa^2}{384\pi^4}\partial^2[\ln(\mu^2x^2)/x^2]`$ (his Eq. (58)) and the higher-derivative counterterm
$`\frac{\kappa^2}{192\pi^2}\frac{2}{n-4}`$ (Eq. (59)). Converting the flat-space limit of Papers A and B to his normalization, he
obtains $`i\frac{\kappa^2}{32\pi^4}\left(\frac16+18\right)\partial^2[\ln(\mu^2x^2)/x^2]`$ and $`\frac{\kappa^2}{2304\pi^2}\frac{2}{n-4}`$
(Eqs. (60), (61)), which disagree with his own result. He states that the cause is unknown. The audit identifies it:

- **Factor 12 in the counterterm: S26.** Paper B puts $`\tilde\kappa`$ where $`\kappa`$ belongs at the kinetic vertex, so every
  cross object carries $`\tilde\kappa^2`$ instead of $`\kappa\tilde\kappa`$, i.e. a factor $`\tilde\kappa/\kappa=\frac1{12}`$ at $`D=4`$.
  G06 finds B (160) and B (166) to be exactly $`\tilde\kappa/\kappa`$ times the flat value, exactly in $`D`$. The Erratum restores
  this weight in Paper C, and C (35) = E (1) then equals the flat $`d_1`$ through $`O(1)`$.
- **$`\tfrac16`$ instead of $`\tfrac1{12}`$: T26-3.** The printed row 1 entry $`2\ln x/x`$ of Paper B's Table X doubles its $`H^0`$
  kernel. Erratum item 3 removes this entry from Paper C's Table III.
- **$`+18`$: not verified.** G06 shows that the flat parts of the corrected kinetic and conformal–conformal sectors vanish in
  dimensional regularization. The printed Table VI of Paper B, however, carries a spurious $`H^0`$ kernel that is not Lorentz
  invariant (S24, C56). This is a plausible origin of the extra term, nothing more.

## Glavan, Miao, Prokopec and Woodard (2020)

These authors recomputed the self-mass in a different formalism. Their flat-space limit, Eq. (101), is

```math
\lim_{H\to0}\big[-iM^2\big]=-\frac{\kappa^2\mu^{D-4}\,\Gamma(\frac D2)\,\partial^4\,i\delta^D(x-x')}{16\pi^{D/2}(D-1)(D-3)(D-4)}
+\frac{\kappa^2}{384\pi^4}\,\partial^6\Big[\frac{\ln(\mu^2\Delta x^2)}{\Delta x^2}\Big],
```

and they find that it comes entirely from the kinetic–conformal (cross) part. Our G06 result agrees on all three counts.

**Origin.** In G06 the conformal–conformal and kinetic–kinetic flat parts also vanish in dimensional regularization. The whole
limit is the cross term $`-4\kappa\tilde\kappa\,\partial^2(\partial G\cdot\partial G)=-2\kappa\tilde\kappa\,\partial^4(G^2)`$, with
$`G=\Gamma(\frac D2-1)/(4\pi^{D/2}\Delta x^{D-2})`$.

**Nonlocal term: the $`-768/\Delta x^8`$ identity.** For a function of $`s=\Delta x^2`$ in four dimensions,
$`\partial^2 f(s)=4s\,f''(s)+8f'(s)`$. Applied three times to $`f=\ln(\mu^2 s)/s`$ for $`x\neq x'`$:

```math
\partial^2\frac{\ln(\mu^2s)}{s}=-\frac{4}{s^2},\qquad \partial^2\frac{1}{s^2}=\frac{8}{s^3},\qquad \partial^2\frac{1}{s^3}=\frac{24}{s^4}
\quad\Longrightarrow\quad \partial^6\Big[\frac{\ln(\mu^2\Delta x^2)}{\Delta x^2}\Big]=-\frac{768}{\Delta x^8}.
```

The logarithm drops out at the first step. The second term of Eq. (101) is therefore
$`\frac{\kappa^2}{384\pi^4}\cdot(-768)/\Delta x^8=-2\kappa^2/(\pi^4\Delta x^8)`$. Ours is
$`-6144\,\kappa\tilde\kappa/((4\pi)^4\Delta x^8)`$. With $`(4\pi)^4=256\pi^4`$ and $`\kappa\tilde\kappa=\kappa^2/12`$ this is
$`-\frac{24}{12}\kappa^2/(\pi^4\Delta x^8)=-2\kappa^2/(\pi^4\Delta x^8)`$: the same.

**Pole.** Localizing the cross term exactly in $`D`$ (G06: result 2 in the notes, part (3) of `check_G06a_flat.py`) gives the
pole term

```math
-\frac{i\kappa\tilde\kappa\,\Gamma(\frac D2-1)\,\mu^{D-4}}{4\pi^{D/2}(D-3)(D-4)}\,\partial^4\delta^D .
```

Insert $`\tilde\kappa=(D-2)\kappa/(8(D-1))`$ and use $`(D-2)\,\Gamma(\frac D2-1)=2\,\Gamma(\frac D2)`$. The prefactor becomes
$`-i\kappa^2\Gamma(\frac D2)\mu^{D-4}/(16\pi^{D/2}(D-1)(D-3)(D-4))`$, which is the first term of Eq. (101), exactly in $`D`$ and
exactly as printed. In $`d_1`$ units this pole is the residue $`-\frac13`$ of G06. (An earlier version of this page said that
Eq. (101) prints $`16\pi^2`$ in the denominator; that came from the garbled text extraction. A page render shows
$`16\pi^{D/2}`$.)

**Late times.** Glavan et al. note that Paper C's result grows, and that with their Eq. (115) the free finite constant
$`\delta_{\rm fin}`$ can be chosen to absorb any such enhancement. For (115) this is confirmed by an explicit solution of the mode
equation on [page 14](14-post-audit-comparison-mode-evolution-Glavan.md): the only secular term is a mass shift, as in our
corrected result, where it is fixed by $`c_3`$. The growth printed in Paper C itself cannot be absorbed by any finite counterterm.

## Glavan et al.'s full de Sitter result, Eq. (115)

After the flat-space comparison above, and with the same provenance, our corrected results were also compared with Glavan
et al.'s renormalized self-mass on de Sitter, their Eq. (115). The audit's results were used as they stand: the corrected kernel
is output (5) of T27, checked against T27's stored output. Glavan et al.'s derivation was not repeated; their equations were transcribed
from page renders of arXiv:2003.02549v2. Unlike the flat limit, this comparison also tests the $`H^2`$-suppressed part of the
kernel, the divergences and the late-time behaviour. The code, with an overview README and one README per part, is in
[`code/post_audit_glavan/`](../code/post_audit_glavan/): K1 (nonlocal part), K2 (local terms and late time), K3 (the
definition at 13 point pairs), E (the late-time mode function for Paper C, Glavan et al. and the audit) and W (a check made
for the write-up). [Page 14](14-post-audit-comparison-mode-evolution-Glavan.md) gives the full account; the table below
summarizes it.

| Quantity | Glavan et al. | This work | Result |
|---|---|---|---|
| nonlocal part at $`x\neq x'`$ | nonlocal part of (115), the same as in (99) | corrected kernel, T27 (5) | equal identically in $`\eta`$, $`\eta'`$, $`\vec x-\vec x'`$, $`H`$, $`\mu`$ ([K1](../code/post_audit_glavan/K1_nonlocal/)) |
| kinetic part | (60), "aa" | T24 | equal ([K1](../code/post_audit_glavan/K1_nonlocal/), [K3](../code/post_audit_glavan/K3_arbiter/)) |
| cross part | (81), "ab + ba" | T26, weight $`\kappa\tilde\kappa=\kappa^2/12`$ | equal ([K1](../code/post_audit_glavan/K1_nonlocal/), [K3](../code/post_audit_glavan/K3_arbiter/)) |
| conformal–conformal part | (98), "bb": finite and local | zero at $`x\neq x'`$ (S5) | agree |
| the definition at 13 point pairs (6 spacelike, 7 timelike) | — | — | equal to both, in exact rational arithmetic ([K3](../code/post_audit_glavan/K3_arbiter/)) |
| poles, units $`K/(D-4)`$ | (111)–(114), mapped to the audit's counterterm basis | residues $`(-\tfrac13,\tfrac{23}3,0,-\tfrac{38}3,-\tfrac43,\tfrac{50}3)`$ (T27) | equal; the printed residues of Paper B and the Erratum are not reproduced ([K2](../code/post_audit_glavan/K2_local/)) |
| local $`\ln(aa')`$ terms | three finite terms | none | an artifact of the flat-space representation: they compensate the non-covariant logarithms of the nonlocal terms of (115) and disappear in the de Sitter variable $`y`$; the two complete results agree up to the finite counterterm family ([K2](../code/post_audit_glavan/K2_local/)) |
| late-time constant at $`c_3=0`$ | from their finite $`H^4a^2`$ terms | $`2+0-\tfrac53+\tfrac13=\tfrac23`$ (4-point, kinetic, cross, CC–CC) | equal, diagram by diagram ([K2](../code/post_audit_glavan/K2_local/)) |
| late-time mode function | (115), complete, in the corrected mode equation, exactly in $`k`$ | corrected kernel and local part | the same for corresponding constants, $`c_3=-\delta_{\rm fin}-\tfrac1{24\pi^2}`$; only secular term a mass shift; no growth for $`\delta_{\rm fin}=0`$, i.e. $`c_3=-\tfrac1{24\pi^2}`$ ([E](../code/post_audit_glavan/E_evolution/), [page 14](14-post-audit-comparison-mode-evolution-Glavan.md)) |

Two of these agreements bear on limitations of the audit. The audit established the vanishing of the conformal–conformal kernel
exactly only in a reduced form, and from the definition only at sample points; Glavan et al. find their bb part to be finite and
local by an analytic computation. The cross ($`-\tfrac53`$) and conformal–conformal ($`\tfrac13`$) parts of the constant
$`\tfrac23`$ were not re-derived in the audit by an independent dimensional-regularization computation; Glavan et al.'s finite
terms give the same values. The choice $`\delta_{\rm fin}=0`$ of their finite constant corresponds to the audit's no-induced-mass
condition $`c_3=-1/(24\pi^2)`$, for which there is no $`\ln a`$ at late times. All of this holds in the common gauge and
dimensional regularization of both calculations; gauge dependence is not addressed.

## Where the numbers come from

| Our number | Script (stored output in `expected_output/`) |
|---|---|
| flat parts: CC–CC $`=0`$, KK $`=0`$, cross $`=-6144\,\kappa\tilde\kappa/((4\pi)^4\Delta x^8)`$ | [`../code/G06/check_G06a_flat.py`](../code/G06/check_G06a_flat.py) |
| pole and $`d_1`$ residue $`-\frac13`$, exact in $`D`$ | [`../code/G06/check_G06a_flat.py`](../code/G06/check_G06a_flat.py) (part 3) |
| B (160), (166) $`=(\tilde\kappa/\kappa)\times`$ flat; $`H^0`$ parts of the printed tables | [`../code/G06/check_G06b_tables.py`](../code/G06/check_G06b_tables.py) |
| the cross coupling $`\kappa\tilde\kappa`$ (S26) | [`../code/T18/`](../code/T18/), [`../code/G04/`](../code/G04/), [`../code/G07/`](../code/G07/), [`../code/G11/`](../code/G11/) |
| the cross local terms and divergences $`d_1`$–$`d_5`$ (Paper B, Tables VII–IX) | [`../code/T25/`](../code/T25/) |

The two short derivations of the flat-space comparison (the $`-768`$ identity and the pole match) are elementary and were done by
hand for this page; part (f) of [`check_flat_limit.py`](../code/key_checks/check_flat_limit.py) checks both. They involve no new
computation on the audit side. The Eq. (115) comparison evaluates Glavan et al.'s printed expressions with new scripts
([`../code/post_audit_glavan/`](../code/post_audit_glavan/)); on the audit side it uses only results, stored outputs and
unmodified engines of T24, T26, T27, T33, G02, G03, G04, G10, G11 and G12. Its scripts (eleven in K1–K3, four in E, one in W)
reproduce their stored outputs; page 14 lists them.

## Full derivation

The G06 computation is in the notes, [`../notes/notes.pdf`](../notes/notes.pdf), chapter "Global tests", section G06. The
flat-space comparison, with the same provenance statement, is the last section ("Post-audit comparison") of the chapter "Summary
of findings". The Eq. (115) comparison and the late-time mode function are written up on
[page 14](14-post-audit-comparison-mode-evolution-Glavan.md) and documented in the READMEs of
[`../code/post_audit_glavan/`](../code/post_audit_glavan/) (an overview and one per part); the same section of the notes
summarizes them briefly.
