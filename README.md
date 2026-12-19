# Claude Audits Quantum Gravity II: the conformally coupled scalar

*An AI re-derived three published one-loop quantum gravity papers and their erratum, step by step and blind. The building
blocks hold up. The claimed late-time growth of a conformally coupled scalar during inflation does not survive.*

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.10+](https://img.shields.io/badge/python-3.10%2B-blue.svg)](code/requirements.txt)
[![checks: SymPy + mpmath](https://img.shields.io/badge/checks-SymPy%20%2B%20mpmath-informational.svg)](code/README.md)
[![notes: PDF](https://img.shields.io/badge/notes-PDF-red.svg)](notes/notes.pdf)
[![findings: 158](https://img.shields.io/badge/findings-158-orange.svg)](docs/12-complete-list-of-findings.md)

**Interactive guide** · [English](https://eokahya.github.io/projects/conformal-scalar/) · [Türkçe](https://eokahya.github.io/tr/projeler/konformal-skaler/)

> **The paper** describing this audit is in preparation. It will be linked here once it is on arXiv. Until then, the
> [derivation notes](notes/notes.pdf) and the [complete list of findings](docs/12-complete-list-of-findings.md) are the
> reference.

This repository is a blind, step-by-step audit of three papers on one-loop quantum gravity corrections to a massless,
conformally coupled scalar on de Sitter space, the idealized background of inflation:
the conformal–conformal part of the scalar's self-mass-squared ([Paper A](#papers), Phys. Rev. D 90, 124054 (2014)), its
kinetic–kinetic and kinetic–conformal parts ([Paper B](#papers), Phys. Rev. D 96, 025001 (2017)), and its effect on the
late-time mode function ([Paper C](#papers), Phys. Rev. D 96, 105003 (2017)) together with the [Erratum](#papers) to Paper C
(Phys. Rev. D 98, 029903(E) (2018)). The audit was carried out with Claude (Anthropic's AI model, Claude Opus 5.5) as the
working tool. It is published by E. O. Kahya, one of the three authors of the papers.

The audit was blind: nobody indicated where errors might be. In 33 sequential tasks every printed step was derived again from
its inputs, never from the printed target, with the dimension $`D`$ kept general wherever the papers keep it, and checked with
independent SymPy/mpmath code. Corrections were passed on to later tasks through a ledger, and twelve global tests followed.
Every difference from the print is classified: **43 substantive errors, 19 finite errors absorbed into counterterms,
73 typographical errors, 14 conventions and 9 classifications of Erratum items, 158 findings in all.** The
[complete list of findings](docs/12-complete-list-of-findings.md) gives each one with its evidence. The calculation for the
minimally coupled scalar on which these papers build (Kahya and Woodard, 2007 and 2008) was audited the same way in
[claude-audits-quantum-gravity](https://github.com/eokahya/claude-audits-quantum-gravity).

**Bottom line:** the Feynman rules, the graviton propagator, the coincidence limits, the 4-point term and the late-time key
integrals are right. At $`D=4`$ Paper A's conformal–conformal 3-point kernel vanishes, so its finite nonlocal table and its
finite local $`9/40`$ term are artifacts. Paper B's nonlocal tables, its cross coupling and its final weights are wrong.
Paper C uses a wrong mode operator and wrong late-time tables. Once everything is corrected, there is no secular growth.

**Contents:**
[The question](#the-question-in-one-picture) ·
[Main result](#main-result) ·
[What was found](#what-was-found) ·
[Independent confirmation](#independent-confirmation-after-the-audit) ·
[How the audit was done](#how-the-audit-was-done) ·
[Read it in order](#read-it-in-order) ·
[Reproduce](#reproduce) ·
[Limitations](#limitations) ·
[Papers](#papers) ·
[Citation](#citation)

---

## The question in one picture

```mermaid
%%{init: {"flowchart": {"htmlLabels": false, "padding": 18}}}%%
flowchart LR
    A["Inflation<br/>(de Sitter,<br/>a = −1/Hη)"] --> B["Conformally coupled<br/>scalar: blind to the<br/>expansion at tree level"]
    B --> C["Gravitons couple<br/>through a kinetic and<br/>a conformal vertex"]
    C --> D["One-loop<br/>self-mass M²(x;x′)<br/>Papers A and B"]
    D --> E["Schwinger–Keldysh<br/>mode equation<br/>Paper C"]
    E --> F["Does the mode<br/>function grow<br/>at late times?"]
```

A massless scalar with the conformal coupling $`\tfrac12\xi R\phi^2`$ ($`\xi=\tfrac16`$ at $`D=4`$) does not feel the
expansion of the universe at tree level. After the rescaling $`\tilde\phi=a\phi`$ it is a free field in flat space, and its
mode function simply redshifts: $`u_{CC}=e^{-ik\eta}/(a\sqrt{2k})`$. Gravitons break this conformal invariance. All
one-loop effects are contained in the self-mass-squared $`\tilde M^2(x;x')`$, which enters the effective field equation of the
rescaled field (Paper C, Eq. (9)):

```math
\partial^2\tilde\phi(x)\;-\;\int d^4x'\;\tilde M^2(x;x')\,\tilde\phi(x')\;=\;0 .
```

Paper C concluded that the one-loop correction makes the mode function grow like $`GH^2\ln a`$ without redshifting, a
"secular growth" that eventually breaks perturbation theory and calls for a nonperturbative resummation. Checking this takes
the *full* self-mass: a 4-point diagram and a 3-point diagram with three vertex pairings (conformal–conformal, kinetic–kinetic
and the kinetic–conformal "cross" part), dimensional regularization, the extraction of derivatives into eleven external
operators, localization, counterterms, and finally the Schwinger–Keldysh (in-in) form of the mode equation.

## Main result

> [!IMPORTANT]
> **Paper C's claimed secular growth does not survive.** With the corrected self-mass, the mode function of the conformally
> coupled scalar tends at late times to
>
> ```math
> u_{CC}\;\longrightarrow\;\frac{1}{\sqrt{2k}}\Big\{\frac{1}{a}+\frac{GH^2}{\pi}\Big(16\pi^2c_3+\frac{2}{3}\Big)\frac{\ln a}{a}\Big\}.
> ```
>
> It keeps redshifting. There is no $`a\ln a`$, $`a`$ or $`\ln^2a`$ term at any $`k`$. The only secular term, the relative
> $`\ln a`$, resums into a power law: it is a de Sitter mass shift, $`\delta m^2=-\kappa^2H^4[c_3+2/(3(4\pi)^2)]`$ with
> $`\kappa^2=16\pi G`$.
>
> **What $`c_3`$ is.** $`c_3`$ is the finite coefficient of the mass counterterm $`\tfrac12c_3\kappa^2H^4a^2\tilde\phi^2`$.
> No divergence has to be absorbed into it (its divergent part $`d_3`$ has no pole), so the calculation does not fix $`c_3`$;
> a renormalization condition must. With
> $`c_3=0`$ the mode gains $`+\tfrac{2GH^2}{3\pi}\ln a/a`$. If one demands that gravity induce no mass,
> $`c_3=-1/(24\pi^2)`$, there is no $`\ln a`$ at all. The late-time effect is therefore not a prediction of the calculation.
>
> Paper C (56)/(58), which are Erratum (6)/(7), claims instead a non-redshifting
> $`u_{CC}\to1/a+GH^2[2.389\ln a-16.59]`$ that grows until perturbation theory breaks down (finding S43).

The corrected nonlocal self-mass (rescaled frame, $`x\neq x'`$, all sectors together) is short:

```math
-i\tilde M^2_{\rm nonlocal}=-\frac{2\kappa^2}{\pi^4}\Big[\frac{H^2}{\Delta x^6}+\frac{1}{aa'\,\Delta x^8}+\frac{15}{4}\,\frac{H^2\Delta\eta^2}{\Delta x^8}\Big].
```

It is a polynomial in the conformal times times flat-space powers, with no $`\ln(aa')`$ and no $`\ln y`$, and it produces no
secular growth. Its flat-space limit, $`-2\kappa^2/(\pi^4\Delta x^8)`$, comes entirely from the cross part. Details:
[the late-time result in detail](docs/12-complete-list-of-findings.md#the-corrected-late-time-mode-function-in-detail).

## What was found

**What is right.** The rescaled-frame Feynman rules; the graviton propagator, its coincidence limits and the δ rules (all
identical to KW07); the conformal 4-point term $`2i\kappa^2(H^4a^2/16\pi^2)\delta^4`$; the kinetic 3-point expression; the
derivative-extraction and localization identities; Paper C's Schwinger–Keldysh key integrals; and Paper C's statement that the
minimally coupled scalar gets no significant one-loop correction. The overall sign error of the earlier minimally coupled
calculation (KW07) is not inherited.

**What is wrong.** The most important errors:

| | Finding | Where | Consequence |
|---|---|---|---|
| **S5** | At $`D=4`$ and $`x\neq x'`$ the conformal–conformal 3-point kernel vanishes identically. The Totals of Tables IX–XIX also drop $`D=4`$ logarithms. | Paper A, Table IV | The finite nonlocal "physical" result of Paper A does not exist; its one-loop result reduces to the arbitrary counterterm family. [doc 05](docs/05-paper-A-results.md) |
| **S1** | The conformal–conformal 3-point prefactor is $`-4\tilde\kappa^2`$, not $`-\tilde\kappa^2`$ (a factor 2 at each vertex). | A (26) = B (20) | Every conformal–conformal number of Paper A is ¼ of its value (moot after S5). [doc 02](docs/02-paper-A-4pt-and-setup.md) |
| **S4** | The localization formula for $`(1/y)^D`$ is wrong. | A (114) = B (147) | Entries of Paper A's Table IV and the Total of Paper C's Table VIII are artifacts of it. [doc 04](docs/04-localization-and-counterterms.md) |
| **S2, S6** | The $`c_2`$ counterterm vertex is not symmetric in $`x\leftrightarrow x'`$, which hides an $`H^3a\partial_0`$ divergence that the papers call "non-permitted". The finite "physical" $`\tfrac{9}{40}`$ term ($`\propto H^3a\partial_0\delta^4`$) does not exist. | A (95), A Table III; B; C | With the symmetric vertex, four standard counterterms remove all divergences, and no local effect survives. [doc 04](docs/04-localization-and-counterterms.md), [doc 05](docs/05-paper-A-results.md) |
| **S7–S25** | Kinetic part: the local and nonlocal $`\ln(aa')`$ terms, Table I, the row groups and Totals of Tables XI–XX, and Table VI. | Paper B | The kinetic $`\ln(aa')`$ sector vanishes at $`D=4`$; the kinetic kernel is a short closed form. [doc 06](docs/06-paper-B-kinetic.md), [doc 08](docs/08-paper-B-renormalization.md) |
| **S26** | The kinetic vertex has coupling $`\kappa`$, not $`\tilde\kappa`$. Every cross object carries $`\tilde\kappa^2`$ instead of $`\kappa\tilde\kappa`$ and is $`1/12`$ of its value at $`D=4`$. | B (26)–(27) | The root of the 2017 errors of Paper C that Erratum items 1 and 3 fix. [doc 07](docs/07-paper-B-cross.md) |
| **S27–S37** | Cross part: the logarithm terms, Table II, the rows and Totals of Tables XXI–XXXI, and Table X. | Paper B | The correct cross kernel is a single short term, $`-1536\kappa\tilde\kappa H^8(aa')^3(y+4)/((4\pi)^4y^4)`$. [doc 07](docs/07-paper-B-cross.md), [doc 08](docs/08-paper-B-renormalization.md) |
| **S38** | The final result weights Table X by $`(8(D-1)/(D-2))^2`$, which is 12 or 1728 times too much. | B (165), (174) | The physical cross part is overweighted. [doc 08](docs/08-paper-B-renormalization.md) |
| **S39, S40** | The rescaled mode obeys $`\partial_t^2+H\partial_t+k^2/a^2`$; Paper C uses $`\partial_t^2+3H\partial_t+k^2/a^2`$, the operator of the minimally coupled field in the physical frame. Its late-time rules follow from it. | C (27)–(33) | A constant source gives $`\ln a/H^2`$, not $`\ln a/(3H^2)`$; the late-time coefficients are wrong. [doc 09](docs/09-paper-C-mode-equation.md) |
| **S41, S42** | The late-time result Tables VIII–X. | Paper C | They carry the spurious tails of the printed kernels, which generate the printed $`a\ln a`$ and $`a`$ terms. [doc 10](docs/10-paper-C-late-time.md) |
| **T32-1** | Paper C's late-time step reverses the sign of its own result. | C (44), (56), (58) | Counted under Erratum item 2. [doc 10](docs/10-paper-C-late-time.md) |
| **S43** | Conclusion level: no secular growth; the counterterm arbitrariness is the whole late-time effect; perturbation theory does not break down. | Paper C, Erratum | Paper C's headline result does not survive. [doc 10](docs/10-paper-C-late-time.md) |

| Category | Number | IDs |
|---|---|---|
| [Substantive errors](docs/12-complete-list-of-findings.md#table-s-substantive-errors-43) | 43 | S1–S43 |
| [Finite errors absorbed into counterterms](docs/12-complete-list-of-findings.md#table-b-finite-errors-absorbed-into-counterterms-19) | 19 | B1–B19 |
| [Typographical errors](docs/12-complete-list-of-findings.md#table-c-typographical-errors-73) (including statement-level items) | 73 | C1–C73 |
| [Conventions](docs/12-complete-list-of-findings.md#table-k-conventions-and-clarifications) | 14 | K1–K14 (clarifications K15–K19 not counted) |
| [Erratum classifications](docs/12-complete-list-of-findings.md#table-e-erratum-items) | 9 | items 1 (d1/d5, d2, d3, d4), 2, 3, 4, 5, preamble |
| **Total** | **158** | |

**The Erratum.** All five Erratum items are already in Paper C v3. The Erratum is right in what it fixes: the cross weight
$`\kappa\tilde\kappa`$, the divergent coefficients $`d_1`$ and $`d_5`$, and the factor $`(4\pi)^4`$. It is wrong in $`d_2`$–$`d_4`$
(without consequence, since the $`d_i`$ cancel against the counterterms), in its late-time result (6), (7), and in the reason it
gives for item 2. Its statement that the corrections do not affect the conclusion holds only for its own changes: after the
complete correction the growth is gone, for reasons the Erratum does not touch.
([Table E](docs/12-complete-list-of-findings.md#table-e-erratum-items).)

## Independent confirmation after the audit

> [!NOTE]
> **Provenance: these papers were not used in the audit.** The two later papers below were not given to the model or to any of
> its agents during the audit, and no agent had web access (the session logs were checked). The comparison was made only after
> the audit was finished, at the author's request. Timeline (local time, 20 October 2026): global test G06 (the flat-space
> limit) completed at 07:31, findings list finalized at 10:17, draft of the paper completed at 15:23, papers supplied at 16:20.
> No task, test, finding or conclusion of the audit was changed because of the comparison. We cannot exclude that the language
> model met these public papers during its training; the numbers on our side come from scripts whose stored outputs predate the
> comparison. Details: [doc 13](docs/13-post-audit-comparison-with-Frob-and-Glavan.md).

Two later papers computed the same quantities independently: M. B. Fröb (2018) the flat-space limit, and D. Glavan,
S. P. Miao, T. Prokopec and R. P. Woodard (2020) the full self-mass on de Sitter.

- **Flat-space limit.** Our corrected flat-space limit, $`-2\kappa^2/(\pi^4\Delta x^8)`$ at $`x\neq x'`$ together with its pole,
  agrees exactly with Glavan et al.'s Eq. (101). Both come entirely from the cross part.
- **Fröb's open discrepancies.** Converting Papers A and B to his normalization (his Eqs. (60), (61)), Fröb found disagreements
  with his own result, whose cause he left open. The audit explains two of them: the factor 12 in the counterterm is the
  cross-coupling error S26, and the factor 2 in the nonlocal term is the doubled row 1 of Paper B's Table X (T26-3). His extra
  "+18" is not verified; a plausible origin is the spurious $`H^0`$ kernel of Paper B's printed Table VI (S24, C56).
- **Glavan et al.'s full de Sitter result.** A second comparison, with their renormalized self-mass, Eq. (115), is in
  [`code/post_audit_glavan/`](code/post_audit_glavan/) and is summarized in
  [doc 13](docs/13-post-audit-comparison-with-Frob-and-Glavan.md#glavan-et-als-full-de-sitter-result-eq-115). It has the
  same provenance, and the audit's corrected outputs were compared as they stand.
  - The nonlocal part of their (115) equals our corrected kernel above exactly at every $`x\neq x'`$, to all orders in $`H`$
    and diagram by diagram; their conformal–conformal part is local, as S5 requires. Both agree with the kernel evaluated
    from the definition at 13 point pairs ([K1](code/post_audit_glavan/K1_nonlocal/), [K3](code/post_audit_glavan/K3_arbiter/)).
  - Their poles map onto our corrected residues, not onto those printed in Paper B or the Erratum. Their three local
    $`\ln(aa')`$ terms come from their flat-space representation and disappear when the result is written in the de Sitter
    variable $`y`$; the two complete results agree up to the finite counterterm family. Their finite $`H^4a^2`$ terms give our
    late-time coefficient, $`2+0-\tfrac53+\tfrac13=\tfrac23`$, diagram by diagram ([K2](code/post_audit_glavan/K2_local/)).
  - Inserted into the corrected mode equation, their (115) gives the same one-loop mode function as our corrected result for
    corresponding constants, exactly in $`k`$. The only secular term is a de Sitter mass shift; the choice
    $`\delta_{\rm fin}=0`$ of their finite constant removes it and is our no-induced-mass condition $`c_3=-1/(24\pi^2)`$. Paper C's printed growth, by
    contrast, cannot be removed by any finite counterterm ([E](code/post_audit_glavan/E_evolution/),
    [doc 14](docs/14-post-audit-comparison-mode-evolution-Glavan.md), with a figure).
  - No result of the audit changed. The comparison found two minor slips in the audit's records, neither affecting a finding;
    [doc 14](docs/14-post-audit-comparison-mode-evolution-Glavan.md#6-what-this-means-for-the-audit) lists them.

Fröb's results and Glavan et al.'s flat limit (101) test only the flat-space part of the self-mass, where most of the audit's
errors are invisible because they are suppressed by $`H^2`$. The comparison with their full Eq. (115) also tests the de Sitter
part of the kernel, the divergences and the late-time mode function.

## How the audit was done

The author of this repository is a coauthor of Papers A–C. The audit was therefore organized so that it does not rely on his
memory of the calculation: it was blind, every step was derived again from its inputs, and every result is documented in notes
and code that anyone can check.

- **Blind.** Nobody indicated where errors were. A preliminary reading recorded inconsistencies between printed equations
  ("reader flags"); they served only as orientation and were never taken as established.
- **Sequential, with a corrections ledger.** The papers were split into 33 tasks, T01–T33. Each task re-derived the printed
  equations of its block from their inputs (the Lagrangian, the propagators and the outputs of earlier tasks) and compared with
  the print only at the end. A printed target was never used as an input. Each discrepancy went into the ledger together with
  the corrected result, and later tasks used the corrected outputs. The ledger has 169 entries.
- **General $`D`$, independent code.** The dimension was kept general wherever the papers keep it. Every analytic step was
  cross-checked by code kept separate from the derivation: symbolic identities in general $`D`$ where possible, otherwise exact
  rational arithmetic or 30-digit numerics at sample points.
- **Verification at maximum effort.** Each task was first drafted from the printed inputs and then redone adversarially in the
  sequential pass: the printed equations were re-read from fresh renders of the pages, every hand step was treated as suspect
  and redone or re-checked, the scripts were re-run, and new independent scripts were added where needed. Several early tasks
  also had a separate adversarial verification of their first draft.
- **Twelve global tests**, G01–G12, followed, with engines written for the purpose; four of them (G05, G06, G08, G11) share
  no code with the tasks. All twelve passed. None overturned a ledger entry, and G12 added one entry (S43).
- **Classification.** Every discrepancy was classified as typographical, absorbable (a finite change absorbed by the
  counterterms), substantive or a convention, and every Erratum item as fixed by the Erratum or wrong in the Erratum.
- **CPU-friendly code.** The audit ran on a shared machine with low parallelism: tasks one after the other, scripts one at a
  time. [`code/run_all.py`](code/run_all.py) keeps it that way: it runs one script at a time and waits while the load average
  is high.

**Each task**

```mermaid
%%{init: {"flowchart": {"htmlLabels": false, "padding": 18}}}%%
flowchart LR
    L1["Ledger left by<br/>earlier tasks"] --> D["Re-derive the printed<br/>equations from their<br/>inputs, general D"]
    D --> K["Independent code<br/>SymPy, mpmath"]
    K --> P["Compare with the print<br/>(fresh page renders)"]
    P --> L2["Ledger entries and<br/>corrected outputs<br/>for later tasks"]
```

**The stages**

```mermaid
%%{init: {"flowchart": {"htmlLabels": false, "padding": 18}}}%%
flowchart LR
    F["Foundations<br/>T01–T02"] --> A["Paper A<br/>T03–T12"]
    A --> B["Paper B<br/>T13–T27"]
    B --> C["Paper C and<br/>the Erratum<br/>T28–T33"]
    C --> G["12 global tests<br/>G01–G12"]
```

The tasks are numbered in paper order. In the sequential pass they ran in an order compatible with their dependencies
(T01, T02, T09, T10, T03, T13, T04, T14, …), each only after the tasks whose outputs it uses.

**The global tests**

```mermaid
%%{init: {"flowchart": {"htmlLabels": false, "padding": 18}}}%%
flowchart LR
    G["Global tests"] --> T1["Whole tables against<br/>the kernel from the<br/>definition: G01–G04"]
    G --> T2["Local terms:<br/>counterterms, ln(aa′),<br/>contact terms: G05, G08, G09"]
    G --> T3["Flat-space limit<br/>and Ward identities<br/>G06, G07"]
    G --> T4["Signs and<br/>normalizations<br/>G11"]
    G --> T5["Late-time chain<br/>G10, G12"]
```

**What a human expert should check first.**

- The vanishing of the conformal–conformal kernel (S5): [`check_cc_kernel_vanishes.py`](code/key_checks/check_cc_kernel_vanishes.py),
  [`T08/check_RR_D4.py`](code/T08/check_RR_D4.py) and [`G02`](code/G02/) (the definition with the vertex derived from the
  Lagrangian).
- The cross coupling $`\kappa\tilde\kappa`$ (S26): [`T18/check_vertices_EL.py`](code/T18/check_vertices_EL.py), [`G06`](code/G06/),
  [`G07`](code/G07/), [`G11`](code/G11/).
- The mode operator (S39), a few lines of calculus: [`check_mode_operator.py`](code/key_checks/check_mode_operator.py),
  [`T29/check_mode_equation.py`](code/T29/check_mode_equation.py).
- The late-time assembly and the value $`\tfrac23`$: [`G12`](code/G12/), [`T28`](code/T28/), [`T25`](code/T25/),
  [`T11`](code/T11/), [`G09`](code/G09/).

**Language and provenance.** The derivation notes, the code and these pages were written in English with Claude Opus 5.5. The
notes and the stored script outputs are the record of the audit; the docs pages and the READMEs summarize them. The
[key checks](code/key_checks/) were written after the audit as compact re-implementations, and the post-audit comparison is kept
apart, in [doc 13](docs/13-post-audit-comparison-with-Frob-and-Glavan.md), [doc 14](docs/14-post-audit-comparison-mode-evolution-Glavan.md)
and [`code/post_audit_glavan/`](code/post_audit_glavan/).

## Read it in order

Each page tells the story of one stage first, then gives the key equations, the errors found there, what was confirmed and
links to the code and the full derivation.

1. [**Foundations**](docs/01-foundations.md): the rescaled frame, the Feynman rules, the definition and sign of the self-mass, the graviton propagator. *T01–T02.*
2. [**Paper A: 4-point term and 3-point setup**](docs/02-paper-A-4pt-and-setup.md): the conformal 4-point term (confirmed) and the normalization error S1. *T03–T04.*
3. [**Paper A: derivative extraction**](docs/03-paper-A-derivative-extraction.md): Tables V–XIX, the sign error in Table VII (S3) and the dropped logarithms. *T05–T08.*
4. [**Localization and counterterms**](docs/04-localization-and-counterterms.md): the $`(1/y)^D`$ formula (S4) and the $`c_2`$ vertex (S2). *T09–T10.*
5. [**Paper A: results**](docs/05-paper-A-results.md): Tables I–IV, the vanishing conformal–conformal kernel (S5) and the $`9/40`$ term that does not exist (S6). *T11–T12.*
6. [**Paper B: kinetic part**](docs/06-paper-B-kinetic.md): the 4-point, local, logarithm and normal terms; Tables I and XI–XX (S7–S19). *T13–T17.*
7. [**Paper B: cross part**](docs/07-paper-B-cross.md): the coupling $`\kappa\tilde\kappa`$ (S26); Tables II and XXI–XXXI (S27–S35). *T18–T22.*
8. [**Paper B: renormalization**](docs/08-paper-B-renormalization.md): Tables III–X, the weight of Table X (S38) and the corrected nonlocal kernel. *T23–T27.*
9. [**Paper C: mode equation**](docs/09-paper-C-mode-equation.md): the renormalized input, Erratum items 1 and 3, the operator $`H\partial_t`$ (S39). *T28–T29.*
10. [**Paper C: late time**](docs/10-paper-C-late-time.md): the key integrals, Tables VIII–X, the late-time mode function and the validity of Paper C's simplification (54). *T30–T33.*
11. [**Global tests**](docs/11-global-tests.md): the twelve tests and what each one established. *G01–G12.*
12. [**Complete list of findings**](docs/12-complete-list-of-findings.md): every finding with its evidence, the Erratum, what was confirmed, a summary for non-experts and the limitations. *All.*
13. [**Post-audit comparison**](docs/13-post-audit-comparison-with-Frob-and-Glavan.md): Fröb (2018) and Glavan et al. (2020), with the provenance. *After the audit.*
14. [**Post-audit comparison II**](docs/14-post-audit-comparison-mode-evolution-Glavan.md): Glavan et al.'s full de Sitter result, and the late-time mode function from Paper C, from Glavan et al. and from the audit, with a figure. *After the audit.*

**Full derivations.** Every step, with index tracking, intermediate results and comparison tables, is in
[`notes/notes.pdf`](notes/notes.pdf): eleven chapters with 33 task sections and 12 test sections, and a summary chapter of
findings. The LaTeX sources are in [`notes/`](notes/), with one file per task or test in [`notes/chapters/`](notes/chapters/).
Each statement in the notes carries a label: **P** (given in the paper), **D** (derived here), **A** (assumption or convention)
or **C** (an independent cross-check). To build the PDF: `cd notes && tectonic -X compile notes.tex`.

## Reproduce

```bash
git clone https://github.com/eokahya/claude-audits-conformal-scalar.git
cd claude-audits-conformal-scalar
pip install -r code/requirements.txt                 # sympy, mpmath

# 1. The headline results in five short scripts, a few seconds each
python3 code/key_checks/check_cc_kernel_vanishes.py  # Paper A's conformal-conformal kernel vanishes at D = 4 (S5)
python3 code/key_checks/check_localization_A114.py   # the printed (A.114) = (B.147) fails, the corrected one passes (S4)
python3 code/key_checks/check_flat_limit.py          # the flat-space limit and the cross coupling (S26)
python3 code/key_checks/check_mode_operator.py       # H d_t, not 3H d_t (S39)
python3 code/key_checks/check_late_time.py           # no growth; only the c3 mass term gives ln a

# 2. Compare the scripts with their stored outputs, one at a time
python3 code/run_all.py --folder key_checks          # 5 runs, about 10 s
python3 code/run_all.py --quick                      # key checks + every script under ~60 s: about 400 runs, 1 hour
python3 code/run_all.py --folder G02                 # one folder
python3 code/run_all.py --list                       # every run with its estimated runtime, without running anything
python3 code/run_all.py                              # everything: about 430 runs, 2.5 hours
```

Each key check prints `PASS`/`FAIL` lines that state what is checked and ends with `ALL CHECKS PASS`;
[`code/key_checks/README.md`](code/key_checks/README.md) explains every line. [`code/run_all.py`](code/run_all.py) runs the
scripts folder by folder, one at a time, from inside their folders. Before each script it checks the load average and waits
while it is above 8. It compares each script's output with the stored one in `expected_output/` and prints a pass/fail table.
It never changes the stored outputs.

The stored outputs were produced with Python 3.13, SymPy 1.14.0 and mpmath 1.3.0 on an Apple-silicon Mac. Another SymPy version
may print an equivalent expression in a different form, which shows up as a diff. `run_all.py` was tested with `--list` and on
the key checks (5 of 5 `PASS`). The two scripts that take more than ten minutes, `G04/check_G04a.py` and `T22/check_pairs.py`,
were not re-run in the final repository check; their stored outputs are those of the audit run.
[`code/README.md`](code/README.md) lists every folder, what it checks and how long it takes.

## Limitations

- **The vanishing kernel.** That Paper A's conformal–conformal kernel vanishes at $`D=4`$ is an exact computer-algebra identity in
  a reduced form. From the definition it was evaluated only at sample points (exactly, by three independent code paths). There
  is no analytic explanation for it in this gauge.
- **The value $`\tfrac23`$.** At $`c_3=0`$ the late-time coefficient is $`2`$ (4-point) $`+\,0`$ (kinetic) $`-\tfrac53`$ (cross)
  $`+\tfrac13`$ (conformal–conformal). The cross and conformal–conformal parts rest on the local terms of T25 and T11 and on
  G09; they were not re-derived by an independent dimensional-regularization computation within the audit. (After the audit,
  the finite terms of Glavan et al. gave the same four values; see [K2](code/post_audit_glavan/K2_local/).)
- **Gauge dependence** of the late-time mass shift was not studied. All statements hold within the papers' gauge and
  dimensional regularization.
- **Sample points.** The global tests of the kernels are pointwise at $`x\neq x'`$ (typically three spacelike and one timelike
  point, in exact rational arithmetic), not symbolic identities. Contact terms and finite local parts rest on G05, G09 and the
  tasks.
- **Initial state.** The homogeneous constant $`C(k)`$ of the late-time solution needs initial-state corrections. It does not
  affect the secular coefficient.
- **Inherited assumptions**, re-derived neither here nor in the prior audit: the graviton kinetic operator and the constant
  $`-\pi\cot(\pi D/2)`$ term of the graviton propagator (taken over from KW07), the dimensional-regularization coincidence rule
  (supported numerically at sample points), and Paper C's Eq. (14) beyond tree level (taken from KW08).
- **Open points.** For a few printed numbers no slip mechanism was found, and a few glyph readings remain undecided. The 2017
  journal print of Paper C was not available; every statement about Paper C refers to arXiv v3, which equals the journal
  version plus the Erratum.

The full list is in the [complete list of findings](docs/12-complete-list-of-findings.md#methodological-notes-and-limitations).

## Papers

- **This work.** A paper describing this audit (E. O. Kahya, 2026) is in preparation and will be linked here once it is on arXiv.
- **Paper A.** S. Boran, E. O. Kahya and S. Park, "Quantum gravity corrections to the conformally coupled scalar self-mass-squared
  on de Sitter background", *Phys. Rev. D* **90**, 124054 (2014).
  [doi:10.1103/PhysRevD.90.124054](https://doi.org/10.1103/PhysRevD.90.124054), [arXiv:1409.7753](https://arxiv.org/abs/1409.7753)
  (v2 audited).
- **Paper B.** S. Boran, E. O. Kahya and S. Park, "Quantum gravity corrections to the conformally coupled scalar self-mass-squared
  on de Sitter II: kinetic-conformal cross terms", *Phys. Rev. D* **96**, 025001 (2017).
  [doi:10.1103/PhysRevD.96.025001](https://doi.org/10.1103/PhysRevD.96.025001), [arXiv:1704.05880](https://arxiv.org/abs/1704.05880)
  (v3 audited).
- **Paper C.** S. Boran, E. O. Kahya and S. Park, "One loop corrected conformally coupled scalar mode equations during inflation",
  *Phys. Rev. D* **96**, 105003 (2017). [doi:10.1103/PhysRevD.96.105003](https://doi.org/10.1103/PhysRevD.96.105003),
  [arXiv:1708.01831](https://arxiv.org/abs/1708.01831) (v3 audited; it already contains all five Erratum items).
- **Erratum.** S. Boran, E. O. Kahya and S. Park, "Erratum: One loop corrected conformally coupled scalar mode equations during
  inflation [Phys. Rev. D 96, 105003 (2017)]", *Phys. Rev. D* **98**, 029903(E) (2018).
  [doi:10.1103/PhysRevD.98.029903](https://doi.org/10.1103/PhysRevD.98.029903).
- **KW07 and KW08**, the minimally coupled scalar with the same gauge and techniques: E. O. Kahya and R. P. Woodard,
  "Quantum gravity corrections to the one loop scalar self-mass during inflation", *Phys. Rev. D* **76**, 124005 (2007),
  [arXiv:0709.0536](https://arxiv.org/abs/0709.0536); "Scalar field equations from quantum gravity during inflation",
  *Phys. Rev. D* **77**, 084012 (2008), [arXiv:0710.5282](https://arxiv.org/abs/0710.5282).
- **The prior audit** of KW07 and KW08: E. O. Kahya, "Auditing a quantum gravity calculation with an AI model: corrected scalar
  self-mass and unchanged late-time mode functions during inflation", submitted to arXiv (2026). Repository:
  [github.com/eokahya/claude-audits-quantum-gravity](https://github.com/eokahya/claude-audits-quantum-gravity).
- **Later independent computations**, consulted only after the audit:
  M. B. Fröb, "One-loop quantum gravitational corrections to the scalar two-point function at fixed geodesic distance",
  *Class. Quantum Grav.* **35**, 035005 (2018), [arXiv:1706.01891](https://arxiv.org/abs/1706.01891);
  D. Glavan, S. P. Miao, T. Prokopec and R. P. Woodard, "Single graviton loop contribution to the self-mass of a massless,
  conformally coupled scalar on de Sitter background", *Phys. Rev. D* **101**, 106016 (2020),
  [arXiv:2003.02549](https://arxiv.org/abs/2003.02549).

Equations are cited as A (n), B (n), C (n) and E (n), or (A.n), …, for Papers A, B, C and the Erratum; a prime, as in (A.114′),
marks a corrected version. This repository contains no scans or figures from the papers; where a printed equation is compared,
it is retyped.

## Citation

If you use this audit, please cite the original papers and this repository (the paper in preparation will be added here once it
is on arXiv):

```bibtex
@misc{Kahya2026ClaudeAuditsCC,
  author       = {Kahya, Emre Onur},
  title        = {Claude Audits Quantum Gravity {II}: the conformally coupled scalar},
  year         = {2026},
  howpublished = {\url{https://github.com/eokahya/claude-audits-conformal-scalar}},
  note         = {Blind step-by-step audit of Phys. Rev. D 90, 124054 (2014), Phys. Rev. D 96, 025001 (2017),
                  Phys. Rev. D 96, 105003 (2017) and its Erratum, Phys. Rev. D 98, 029903(E) (2018),
                  carried out with Claude Opus 5.5}
}
```

## License

MIT. See [LICENSE](LICENSE).
