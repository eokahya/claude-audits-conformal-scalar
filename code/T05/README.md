# T05 — Paper A: derivative-extraction identities, Table V and the external operators

Paper A = Boran, Kahya, Park, arXiv:1409.7753v2. Notes: `notes/chapters/T05.tex`.
Requirements: python3, sympy (tested 1.14), mpmath (1.3). Run each script with
`cd code/T05 && python3 <script>.py`; outputs are stored in `expected_output/<script>.txt`
(`python3 run_all.py` regenerates all of them).

| script | checks | method | runtime |
|---|---|---|---|
| `check_74_pointwise.py` | (A.74), every index choice, D = 4, 5 | explicit conformal coordinates, F=y^p, A=y^q (generic powers), 3 spacelike points, 40 digits; perturbed variants must fail | ~80 s |
| `check_74_constants.py` | integration-constant convention in (A.74) | cubic shift of I^4[FA''''] with and without the compensating shifts of the brackets | ~5 s |
| `check_75_78_symbolicD.py` | (A.77) lines 1–2 and last line, (A.78), (A.79), Table V; symbolic D, p, q | radial Laplacian (analytic in D), exact power-series algebra; Cartesian cross-check of the radial formula at D = 4, 5, 6 | ~1 s |
| `check_reused_identities.py` | (A.69)–(A.73), (A.79) (= KW07 (I.70), (I.75)–(I.78), (I.74)), the table (A.76), (A.78) with Cartesian ∇⁴, (A.77) printed vs corrected | explicit coordinates, D = 4, 5, 3 points, 40 digits | ~5 s |
| `check_box_footnote.py` | (A.62) from (A.31); conformal weight of □; footnote 1 power counting | sympy, general D | ~1 s |
| `printed_inputs.py` | the printed inputs (and, separately, the printed targets) as sympy objects with sources | — | <1 s |
| `derived.py` | `assemble(inputs)`: recomputes (76), (77) coefficients, (78) = Table V, the ∇⁴ sector of (91), Tables XII/XVI/XIX (2a),(2c), redundancies (85),(89), dimensions of (80)–(90), the Table XIV caption; `compare()` lists agreement with the printed values | sympy | <1 s |

Verification pass (independent re-checks, added by the verifier; they share no code with the scripts above):

| script | checks | method | runtime |
|---|---|---|---|
| `verify_74_abstract.py` | chain-rule content of (A.74) for an abstract y(x,x'), all coincidence patterns (hence every D); the three IBP relations for y^p, y^q with symbolic p, q | sympy with undefined functions; printed brackets built by an explicit weight-½ symmetrization operator; negative control | ~3 s |
| `verify_exponential_numdiff.py` | (A.69)–(A.74), (A.77) printed vs corrected, (A.78), (A.79) at D = 3 and 6 (all 81 and 1296 index choices of (74)) | F = e^{−μy}, A = e^{−λy} (I[e^{−κy}] = −e^{−κy}/κ), all derivatives by mpmath numerical differentiation at 60 digits, 2 spacelike + 2 timelike points; negative controls | ~20 s |
| `check_totals_leading.py` | which operator the Table V/(78) function I⁴[FA⁽⁴⁾] was assembled under (ζ vs δ), and which coefficient Table XV's (1c) entry carries (C1c vs C1a), from the printed Totals of Tables IX, X, XI, XV, XIX; side result on C1c, C3c of (67) vs (60) (T04 scope) | y^(2−D) coefficient (symbolic D) and 1/y coefficient (D = 4) of the Totals from the leading and first subleading terms of F, A, B, C (A (48)–(50), (63)); re-expansion of (60) | ~10 s |

Sequential pass (corrected inputs from the ledger: T04-1 overall factor −4κ̃², T04-2 C1c, C3c):

| script | checks | method | runtime |
|---|---|---|---|
| `printed_inputs.py` | now also holds the printed prefactor of (66), all seven C's, and `CORRECTED_INPUTS` | — | <1 s |
| `derived.py` | `assemble(which='corrected')`: only the (91) prefactor (−4κ̃², inherited from T04-1), the C-list and the flat relations change; the ∇⁴ sector is unchanged; `corrected_outputs()` for later tasks | sympy | <1 s |
| `check_seq_distributional.py` | exponent bookkeeping for the dim-reg distributional validity of (74): contact terms only from ∂⁴A,B,C on the LHS (≤ 2 derivatives on δ, multiplied by F), none on the RHS for generic D | sympy, Gel'fand–Shilov pole set λ = −D/2 − k | <2 s |

Run the scripts one at a time (`run_all.py` runs them sequentially).

Conventions: I^n acts on powers as I[y^s] = y^{s+1}/(s+1) (no integration constants), which realises the
integration-by-parts-consistent choice the identities need; symmetrization X_(ρσ) = ½(X_ρσ + X_σρ).
In `derived.py`, the "printed" column of the operator-dimension rows is the required value (4, −4), not a printed number.

Main outcomes: (74), (75), (76), (78), (79), (69)–(73) confirmed (naive derivatives; also at D = 3, 6, at timelike
points and with exponential test functions); the last line of (77) prints 8(D²−1) where 4(D²−1) is correct (typo:
line 1 of (77) and (78) are right); the I⁴[FA⁽⁴⁾] row of Table V is labelled δ but belongs to ζ = ∇⁴ (typo; the
printed Totals of Tables XV and XIX are reproduced at their two leading orders only with ζ); the caption of
Table XV carries an extra H² (typo, mass dimension 6 instead of 4); the Table XV header prints C1a in front of
f_δ(1c) (typo: the printed Total requires C1c); the caption of Table XIV prints (a+a)² for (a+a′)² (typo).
Cross-reference for T04: the printed Totals of Tables IX–XI, XV, XIX use C1c = 2(D−1)²/((D−3)(D−2)) and
C3c = −2(D−1)/((D−3)(D−2)), the values implied by (60), not the printed (67); C2a and C2c, the only coefficients in
the ∇⁴ sector, agree between (60) and (67).

Second sequential run (after an interruption, checked against the full ledger T01–T04, T09, T10, T13): no ledger
entry beyond T04-1/T04-2 changes a T05 input; all eleven scripts were re-run one at a time and their outputs are
byte-identical to `expected_output/`.

Re-run check (20 Oct 2026): every script with a stored output was run on its own, one at a time, and its output agrees with `expected_output/<script>.txt` (byte-identical). To compare without touching the stored outputs, run a script and `diff` it: `python3 <script>.py | diff - expected_output/<script>.txt`. `run_all.py` overwrites `expected_output/`.
