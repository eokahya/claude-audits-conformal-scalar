# 5. Paper A: local divergences, Table IV and the renormalized CC–CC result (the kernel vanishes at D = 4)

<sub>[Overview (README)](../README.md) · Tasks T11 and T12 of the audit · Full derivation: [`../notes/notes.pdf`](../notes/notes.pdf), chapter 5</sub>

*Paper A = S. Boran, E. O. Kahya, S. Park, Phys. Rev. D 90, 124054 (2014), arXiv:1409.7753 (conformal–conformal part). Equation numbers (A.n) refer to arXiv:1409.7753v2.*

## What this stage computes

By the end of the previous stages, the conformal–conformal (CC–CC) 3-point part of Paper A's self-mass-squared has been written as eleven external operators $`X=\alpha,\beta_1,\dots,\zeta`$ acting on coefficient functions $`f_X(y)`$ of the de Sitter length $`y`$ (Tables IX–XIX). Each $`f_X`$ contains powers such as $`(1/y)^{D-2}`$, $`(1/y)^{D-1}`$, $`(1/y)^{D}`$ that are too singular to be integrated at $`D=4`$. This stage does the last step of Paper A: it splits every such power into a **local part** (a $`\delta`$-function with a $`1/(D-4)`$ pole, collected in Tables I–III and the coefficients $`d_1`$–$`d_4`$) and a **finite nonlocal part** (collected in Table IV), adds counterterms, and writes down the renormalized result (A.129). Paper A presents Table IV and a finite term $`\tfrac{9i\kappa^2}{40}\tfrac{H^3a}{16\pi^2}\partial_0\delta^4`$ as the physical, counterterm-independent content of the CC–CC sector.

We re-derived every entry of Tables I–IV from the printed coefficient functions, first with the printed inputs (to see what this step itself got wrong) and then with the corrected inputs from the earlier stages. The outcome is stronger than a list of corrected entries: **at $`D=4`$ and $`x\neq x'`$ the CC–CC 3-point kernel is identically zero.** The corrected Table IV is a combination of 13 rows that sums to zero at every point; the corrected local part has no pole; and every local term that is left over has counterterm form. Table IV and the 9/40 term are artifacts, and Paper A's whole CC–CC result reduces to the arbitrary finite counterterm family.

```mermaid
%%{init: {"flowchart": {"htmlLabels": false, "padding": 18}}}%%
flowchart LR
    A["Coefficient functions<br/>f_X(y), Tables IX–XIX"] --> B["Localize the<br/>singular powers"]
    B --> C["Local part<br/>Tables I–III, d1–d4"]
    B --> D["Finite nonlocal part<br/>Table IV"]
    C --> E["Corrected: no pole,<br/>counterterm form only"]
    D --> F["Corrected: 13 rows<br/>sum to zero"]
```

The IDs below (S, B, C) refer to the canonical list of findings of this audit.

## Key steps

**1. The starting expression, with the corrected normalization.** Paper A writes the CC–CC 3-point part as (A.91). The factor 4 below is finding S1 (an earlier stage): the printed (A.26) = (A.91) has $`-\tilde\kappa^2`$ instead of $`-4\tilde\kappa^2`$, with $`\tilde\kappa=\tfrac{D-2}{8(D-1)}\kappa`$.

```math
-i\widetilde M^2_{\rm 3pt}(x;x')=-4\tilde\kappa^2\,(aa')^{\frac D2-1}\sum_X X\,f_X(y).
```

The entries of Tables I–IV are coefficients of the sum $`\sum_X Xf_X`$ itself (we checked this against the worked example (A.117)–(A.122) and two rows of Table IV), so they enter $`-i\widetilde M^2`$ with $`-4\tilde\kappa^2`$ times the table unit. Paper A's captions and the "$`+`$Table IV" and "$`+\tfrac{9}{40}`$" terms of (A.123) use the opposite sign (C25).

**2. Localization and moving the factors of $`a'`$.** Each singular power is replaced by its local part, e.g. $`(1/y)^{D-2}\to 16(D-2)\,\mathcal K\,\delta^D(x-x')/a^D`$ with $`\mathcal K\propto 1/(D-4)`$. Because $`a'`$ does not depend on $`x`$, $`a'^t\delta^D=a^t\delta^D`$, and every term becomes $`a^s\square^k[a^n\delta^D]`$. The power rule (A.116), which we re-derived and confirmed term by term,

```math
\square^2a^n=a^n\Big[\square^2-4nH\tfrac1a\partial_0\square-2n(3n+D-1)H^2\square+4n^3H^3\tfrac1a\partial_0+4n(n-1)H^2a^{-2}\nabla^2+n^2(n+D-1)^2H^4\Big],
```

reduces everything to six local structures: $`a^2\square^2`$, $`H^2a^2\square`$, $`H^4a^2`$, $`H^2\nabla^2`$, $`Ha\partial_0\square`$, $`H^3a\partial_0`$ acting on $`\delta^D`$ (Table I is the $`H^4a^2`$ column, Table II the first, second and fourth, Table III the last two).

**3. A symmetry test that needs no input data.** The kernel is symmetric under $`x\leftrightarrow x'`$, so each row of Tables II–III must be a formally self-adjoint operator. In the six structures above this means

```math
R_5=2(D-2)R_1,\qquad R_6=(D-2)R_2-(D-2)^2R_1 ,
```

i.e. the $`H^2`$ sector always comes in the symmetric combination $`H^2\partial^2=H^2a^2\square+(D-2)H^3a\partial_0`$. Every derived row passes. The printed rows $`\alpha,\beta_1,\beta_2,\gamma_1`$ pass; the printed $`\gamma_2`$ entry of Table III fails, by exactly $`\tfrac{12(D-4)(D+2)}{(D-2)(D+1)}`$. Its excess is the paper's "physical" 9/40 term (S6). This test does not use Tables IX–XIX or (A.116) at all.

**4. No pole remains.** With the corrected inputs, every column Total carries an exact factor $`(D-4)`$. In the convention of (A.123), units $`1/16\pi^2`$, with the factor 4 of S1:

```math
d_1=d_5=0,\qquad d_2=\tfrac{7}{20},\qquad d_3=\tfrac{47}{20},\qquad d_4=-\tfrac{17}{90},\qquad d_6=(D-2)\,d_2 ,
```

all finite. The pole of $`d_3`$ disappears through the corrected Table I (B9); that of $`d_4`$ through the corrected Table XVI Total (S3, an earlier stage). These finite values depend on how the kernel is split into operators; only the absence of poles is representation independent.

**5. The decisive test: the kernel vanishes at $`D=4`$.** An earlier stage (S5) found that the bracket of (A.66), $`\langle R_1(x)R_1(x')\rangle`$, vanishes at $`D=4`$ for $`x\neq x'`$. Here it was evaluated directly from the $`D=4`$ propagators, without any table, and exactly:

```math
\mathrm{Br}\big\vert_{D=4,\;x\neq x'}=\frac{128N\,(r^2+3\Delta\eta^2)}{(\Delta x^2)^3}-\frac{128N\,(r^2+3\Delta\eta^2)}{(\Delta x^2)^3}=0 ,\qquad N=\frac{H^2}{16\pi^2}.
```

The first term comes from the seven structures acting on the $`1/y`$ parts of the propagators, the second from the $`\ln y`$ part of $`i\Delta_A`$. Controls (the printed coefficients of (A.67), or one propagator type alone) are nonzero.

**6. What went into the printed Table IV.** The nonlocal part of $`(1/y)^D`$ must follow from (A.106) applied to all of (A.113). In units $`4^{-D}`$, with $`\mathsf B=\square/H^2`$, $`\lambda=\ln x/x`$, $`\omega=1/x`$, $`x=y/4`$:

```math
\text{correct: }T_1+T_2+\mathsf B\,T_3,\qquad \text{used for Table IV: }T_1+T_2+T_3,\qquad T_3=-\tfrac13\lambda+\tfrac16\omega .
```

From the printed Totals, the form $`T_1+T_2+T_3`$ reproduces all 13 printed rows exactly, so the assembly itself adds no error. With all corrections (the missing $`\mathsf B`$, S4; the Table XVI Total, S3; the two dropped logarithms $`+72\ln x`$ and $`-8\ln x`$, S5), the 13 rows sum to zero pointwise; removing any one correction breaks the cancellation.

**7. The corrected renormalized result.** The corrected Table IV is supported at $`x=x'`$: it is a finite local distribution, and by symmetry, dilatation covariance and the absence of an $`H^0`$ (flat-space) local term it lies in the span of the counterterm vertices. The 4-point term $`2i\kappa^2\tfrac{H^4a^2}{16\pi^2}\delta^4`$ is of $`c_3`$ form. Everything is absorbed, and (A.129) becomes (vertices added)

```math
-i\widetilde M^2_{\rm ren}=i\kappa^2\Big[\Delta c_1\big(a^2\square^2+2H^2a^2\square+4Ha\partial_0\square\big)+\Delta c_2\,H^2\partial^2+\Delta c_3\,H^4a^2+\Delta c_4\,H^2\nabla^2\Big]\delta^4(x-x') .
```

There is no nonlocal term and no $`H^3a\partial_0\delta^4`$ term: the CC–CC sector of Paper A has no counterterm-independent content at one loop.

## The errors found here

Errors made at this stage (they are present already with the printed inputs):

| ID | Where | Printed | Corrected | Effect | Code |
|---|---|---|---|---|---|
| S6 | Table III, column 2 ($`H^3a\partial_0`$), $`\gamma_2`$ entry and Total; the finite term of (A.123)/(A.129) | $`\gamma_2=\frac{D^4+12D^3-5D^2-64D-232}{(D-2)(D+1)}`$; $`+\frac{9i\kappa^2}{40}\frac{H^3a}{16\pi^2}\partial_0\delta^4`$ kept as physical | $`\gamma_2=\frac{D^4+12D^3-17D^2-40D-136}{(D-2)(D+1)}`$ (forced by $`x\leftrightarrow x'`$ symmetry) | The 9/40 term does not exist in any representation and must be dropped; Paper C copies it into its local source (C (11), (34), (43)). Of the 9/40, 7/40 is the image of the asymmetric $`c_2`$ vertex (S2) and 1/20 comes from this entry | [`code/T11`](../code/T11/) (`check_symmetry.py`, `check_error_mechanism.py`) |
| S5 (decisive test here; origin T08-1) | Table IV; (A.123), (A.129) | Table IV is the finite nonlocal physical part of the CC–CC kernel | $`\langle R_1(x)R_1(x')\rangle=0`$ at $`D=4`$, $`x\neq x'`$; the corrected Table IV is a pointwise null combination of 13 rows | Paper A's claimed physical result does not exist; Paper C's Table I (= A's Table IV) has no correct content | [`code/T12`](../code/T12/) (`check_02_tableIV_exact_yu.py`, `check_07_direct_D4_bracket.py`, `check_08_independent_jets.py`, `check_09_independent_bracket_cartesian.py`); [`code/T11`](../code/T11/) (`check_bracket_D4.py`) |
| B9 | (A.119) term 6; Table I $`\alpha,\gamma_1,\gamma_2`$ and Total; (A.126) | term 6: $`-(D-2)^2D^2H^4a^2`$; $`\alpha=\frac{D^2(D+2)(D+4)}{32(D-2)(D+1)}`$; Total $`\frac{54}{5}`$ at $`D=4`$; $`d_3=\frac{3}{40(D-4)}+\frac{1021}{3600}-\frac{3\gamma}{80}`$ | term 6: $`+D^2(D-2)^3H^4a^2`$; $`\alpha=-\frac{D^2(D+2)(D+4)}{32(D+1)}`$; Total $`\propto(D-4)`$; $`d_3=\frac{47}{80}`$ (printed normalization; $`\frac{47}{20}`$ with S1), no pole | Absorbed by $`c_3`$. Paper A contributes no pole to Paper C's $`d_3`$ | [`code/T11`](../code/T11/) (`check_operator_identities.py`, `compare_tables.py`, `check_numeric_distribution.py`) |
| C24 | (A.119), term 5 | $`16(D-2)DH^2\nabla^2`$ | $`16D(D-2)^2H^2\nabla^2`$ | none (Table II uses the right value) | [`code/T11`](../code/T11/) (`check_operator_identities.py`) |
| C25 | Captions of Tables I–III; "$`+`$Table IV" and "$`+\frac{9i\kappa^2}{40}`$" in (A.123)/(A.129) | entries multiplied by $`+i\tilde\kappa^2\times`$unit | entries enter $`-i\widetilde M^2`$ with $`-4\tilde\kappa^2\times`$unit; the $`d_i`$ and 4-point terms have the right sign, Table IV and the 9/40 term the opposite one | none after correction (Table IV is zero, the 9/40 term absent) | [`code/T11`](../code/T11/) (`check_table_IV_sign.py`); [`code/T12`](../code/T12/) (`check_05_eq129_assembly.py`) |
| C26 | A p. 14, reason for $`d_1=0`$ | "otherwise Poincaré invariance would be broken" | $`d_1=0`$ holds exactly in $`D`$, but $`a^2\square^2\delta\to(\partial^2)^2\delta`$ is Poincaré invariant; the real reason is that the flat CC–CC part is a contact term, zero in dimensional regularization | none (statement level) | [`code/T11`](../code/T11/) (`check_flat_limit.py`) |
| C27 | A p. 18, "the last check is getting zero for $`\nabla^4`$ in Table IV" | zero $`\nabla^4`$ row presented as a check | not a check: the corrected table is a null combination with $`\nabla^4`$ row $`-8\ln x`$, and $`\zeta[f]=\gamma_1[P^2f]+\gamma_2[QPf]+\epsilon_2[Qf]`$ pointwise | none (statement level) | [`code/T12`](../code/T12/) (`check_06_attribution.py`) |

Errors from earlier stages that change the numbers here (counted once, at their origin):

| ID | Origin | Effect on this stage |
|---|---|---|
| S1 | factor $`-\tilde\kappa^2`$ instead of $`-4\tilde\kappa^2`$ in (A.26) = (A.91) | every 3-point number here ($`d_i`$, Table IV, the $`\partial_0\delta^4`$ term) is multiplied by 4 |
| S2 | asymmetric $`c_2`$ vertex (A.95) | the $`H^2`$ sector must be removed by $`H^2\partial^2\delta`$; source of the 7/40 part of the 9/40 term |
| S3 | sign in Table VII, $`\epsilon_1`$ row | Table XVI Total; Table II $`\epsilon_1`$ entry $`\frac{96}{5}\to-\frac{64}{5}`$ at $`D=4`$, the pole of $`d_4`$ disappears; Table IV rows R9, R10 change |
| S4 | nonlocal part of (A.114) | Table IV rows R3, R4, R7, R8 change by $`\pm\frac{12}{5}h`$, $`\pm\frac{9}{5}h`$ with $`h=(1-2\ln x)/x`$ |
| S5 | two dropped $`D=4`$ logarithms in $`f_{\epsilon_1}`$, $`f_\zeta`$ | $`+72\ln x`$ in R9, $`-8\ln x`$ in R13 |
| C3 | $`\square^2/H^2\to\square^2/H^4`$ in (A.114) | none (the tables already use $`H^4`$) |

## What was confirmed

- The block lemma and the power rules (A.115), (A.116), for symbolic $`n`$ and $`D`$; the $`\alpha`$ example (A.117), (A.118) and the prefactor and terms 1–4 of (A.119).
- Table I $`\beta_1`$, $`\beta_2`$; Table II columns 1–2 (16 entries and both Totals) and column 3 except $`\epsilon_1`$; Table III column 1 (Total 0) and column 2 except $`\gamma_2`$. In total 35 of the 39 entries and 4 of the 6 Totals are reproduced exactly in $`D`$ from the printed Totals.
- (A.124) $`d_1=0`$, exactly in $`D`$; (A.125) $`d_2=\tfrac{7}{80}`$ in the printed normalization; (A.126), (A.127) are correct expansions of their printed closed forms; the bookkeeping inside the paper (every Total is the sum of its printed column) is consistent.
- The signs of the $`d_i`$ terms of (A.123) (definition sign) and the 4-point term, a copy of (A.59); this term can indeed be removed by $`\Delta c_3`$.
- The $`\alpha`$ example of Table IV, (A.120)–(A.122).
- The printed Table IV follows exactly, in all 13 rows, from the printed Totals with the form $`T_1+T_2+T_3`$: the assembly step adds no numerical error of its own. With the corrections, rows R1, R2, R5, R6, R11, R12 are unchanged.
- The physical conclusion of an earlier stage (S5) passes its decisive test here, by three methods for the table (one fully independent) and two for the direct bracket.

Limits of these checks: the vanishing of the kernel is exact as an identity in the reduced variables $`(y,u)`$ and symbolically for the direct bracket; its check from the original definition of the self-mass (the global test G02) is at sample points. The finite local parts ($`d_2`$, $`d_3`$, $`d_4`$) depend on how the kernel is split into operators. The values of the local terms hidden in the corrected Table IV were not computed here (they are of counterterm form by the classification argument; their values are a separate global test, G09). Gauge dependence was not studied.

## Code

All scripts need Python 3.10+ with SymPy and mpmath. Each runs on its own from its folder; `run_all.py` runs all scripts of a folder one after the other and stores the outputs in `expected_output/`.

```bash
cd code/T11 && python3 run_all.py     # about 4 min
cd ../T12 && python3 run_all.py       # about 75 s
```

**[`../code/T11/`](../code/T11/)** (local parts, Tables I–III, $`d_1`$–$`d_4`$, the $`\partial_0\delta^4`$ term)

| Script | What it checks |
|---|---|
| [`printed_inputs.py`](../code/T11/printed_inputs.py), [`printed_targets.py`](../code/T11/printed_targets.py) | every printed input with its source, plus the corrected inputs in a separate section; the printed targets, for comparison only |
| [`derived.py`](../code/T11/derived.py) | the derivation in code: all rows, Totals and $`d_i`$ from any inputs dictionary; counterterm remainder (identically zero) |
| [`seq_check.py`](../code/T11/seq_check.py) | independent re-derivation (does not import `derived.py`, does not use (A.115)–(A.116)) |
| [`check_bracket_D4.py`](../code/T11/check_bracket_D4.py) | the bracket of (A.66) vanishes identically at $`D=4`$ (exact, with nonzero controls); the leftover local terms lie in the counterterm span |
| [`check_operator_identities.py`](../code/T11/check_operator_identities.py) | each localized block as an operator identity on a generic test function; (A.115), (A.116); Table I by the constant mode |
| [`check_symmetry.py`](../code/T11/check_symmetry.py) | the $`x\leftrightarrow x'`$ row test; the printed $`\gamma_2`$ row of Table III fails |
| [`check_localization_inputs.py`](../code/T11/check_localization_inputs.py) | local parts of (A.112)–(A.114); $`\square^2/H^4`$ |
| [`check_numeric_distribution.py`](../code/T11/check_numeric_distribution.py) | numerical pairing with test functions at $`D=4,\,3.7,\,5.3`$ (numerical, sample points) |
| [`check_flat_limit.py`](../code/T11/check_flat_limit.py) | the flat CC–CC diagram is a contact term (basis of $`d_1=0`$) |
| [`check_table_IV_sign.py`](../code/T11/check_table_IV_sign.py) | Table IV lists $`+`$bracket coefficients |
| [`check_error_mechanism.py`](../code/T11/check_error_mechanism.py) | hypotheses that reproduce the faulty printed entries (about 2 min) |
| [`variants.py`](../code/T11/variants.py), [`compare_tables.py`](../code/T11/compare_tables.py) | targets for printed and corrected inputs; derived versus printed, with verdicts |

**[`../code/T12/`](../code/T12/)** (Table IV and (A.129))

| Script | What it checks |
|---|---|
| [`printed_inputs.py`](../code/T12/printed_inputs.py), [`corrected_inputs.py`](../code/T12/corrected_inputs.py), [`printed_targets.py`](../code/T12/printed_targets.py) | printed inputs, corrected inputs, printed targets |
| [`derived.py`](../code/T12/derived.py) | the 13 rows of Table IV from any inputs; attribution of printed minus corrected to S4, S3, S5 |
| [`check_01_localization_D4.py`](../code/T12/check_01_localization_D4.py) | (A.106)–(A.114) at $`D=4`$; the nonlocal parts equal $`y^{-2},y^{-3},y^{-4}`$ pointwise |
| [`check_02_tableIV_exact_yu.py`](../code/T12/check_02_tableIV_exact_yu.py) | exact $`D=4`$ test in $`(y,u)`$: the corrected rows sum to zero, the printed ones do not |
| [`check_02_tableIV_y_identities.py`](../code/T12/check_02_tableIV_y_identities.py) | first-draft test, superseded (kept for the record) |
| [`check_03_tableIV_coords.py`](../code/T12/check_03_tableIV_coords.py) | brute force in conformal coordinates, 30 digits, three points (numerical) |
| [`check_04_alpha_example.py`](../code/T12/check_04_alpha_example.py) | (A.120)–(A.122) |
| [`check_05_eq129_assembly.py`](../code/T12/check_05_eq129_assembly.py) | signs and factor of Table IV in $`-i\widetilde M^2`$; 4-point term and $`\Delta c_3`$; corrected (A.129) |
| [`check_06_attribution.py`](../code/T12/check_06_attribution.py) | which form of (A.114) Table IV used; the $`\zeta`$ redundancy (C27) |
| [`check_07_direct_D4_bracket.py`](../code/T12/check_07_direct_D4_bracket.py) | direct $`D=4`$ bracket from the propagators, no tables: exact zero |
| [`check_08_independent_jets.py`](../code/T12/check_08_independent_jets.py) | fully independent exact test with Taylor jets in coordinates; each correction removed in turn |
| [`check_09_independent_bracket_cartesian.py`](../code/T12/check_09_independent_bracket_cartesian.py) | independent direct bracket in Cartesian coordinates, with controls |

Expected outputs are in [`../code/T11/expected_output/`](../code/T11/expected_output/) and [`../code/T12/expected_output/`](../code/T12/expected_output/).

## Full derivation

The step-by-step derivation, with every intermediate result, the comparison tables and the verdicts, is in chapter 5 of the notes, **"Paper A: local divergences, Tables I–IV and the renormalized conformal–conformal result"** (sections T11 and T12): [`../notes/notes.pdf`](../notes/notes.pdf).
