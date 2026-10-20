# T03: Paper A, the conformal 4-point contribution (code)

Code checks for task T03 of the audit of the conformally coupled scalar papers.
Paper A is S. Boran, E. O. Kahya, S. Park, arXiv:1409.7753v2. The task covers Eqs. (17)–(21)
and (51)–(59): the seagull diagram from the quartic φ̃²h² vertices of the conformal coupling.
These scripts check the analytic derivation in `notes/chapters/T03.tex`; they do not replace it.

Requirements: Python 3.10+, SymPy, mpmath. The scripts were tested with Python 3.13.1,
SymPy 1.14.0 and mpmath 1.3.0. They need no network access and write nothing outside this
folder (`run_all.py` writes only to `expected_output/`).

## How to run

```bash
cd code/T03
python3 derived.py                 # one script
python3 run_all.py                 # all scripts; regenerates expected_output/*.txt (~4 min)
```

## Files

| File | Role | Equations | Runtime |
|---|---|---|---|
| `printed_inputs.py` | The printed **inputs**, as SymPy objects with their sources: (4), (15) prefactor and ten-term bracket, the κ̃ notation of (19), (33), (44)–(46), (47) k, the (48)–(50) series and their (y/4)¹ coefficients. `as_dict()` gives the default input dictionary. Sequential pass: `LEDGER_STATUS` (effect of each ledger entry on the T03 inputs: none in value) and `CORRECTED_INPUTS` (= `as_dict()`). | inputs | <1 s |
| `printed_targets.py` | The printed **targets**, used only for comparison: (18), (19), the (21) prefactor and ten terms (with the printed primes read literally), (52)–(59). | targets | <1 s |
| `tensor_engine.py` | Helper: abstract contraction of tensors built from η and u = δ⁰, symbolic in D. | — | <1 s |
| `derived.py` | Derivation pipeline. **`assemble(inputs)`** recomputes all targets from an input dictionary. Running it prints the derived targets and compares them with the printed ones. Sequential pass: the main block runs `assemble(CORRECTED_INPUTS)`; **`corrected_outputs(res)`** returns the results later tasks must use. | (19), (21), (52)–(59) | ~20 s |
| `check_coincidence_explicit.py` | Coincidence limits of two derivatives of iΔ_A, iΔ_B, iΔ_C by explicit differentiation in coordinates, D = 4,…,7: same-leg (S^I) and one-per-leg (X^I) limits; printed (55)–(57); the identity S+X = ½∂∂[iΔ(x;x)]; the y² term drops out. | (55)–(57), X^I | ~6 s |
| `check_coincidence_hypergeometric.py` | (a) the ODEs from (38)–(43); (b) the printed coefficients obey their recursions (n = 1 coefficient fixed by k or by the n = 0 coefficient); (c) the connection formula for the closed forms gives the printed (y/4)⁰ and (y/4)¹ coefficients and the δ-function normalization; (d) series against closed forms at D = 3.3, 4.7; (e) the coincidence limits computed numerically from the closed forms at D = −0.6, −1.4 (Re D < 0), along two spacelike directions. | (47)–(50), (55)–(57), X^I | ~2 s |
| `check_components.py` | Explicit-component contractions with hand-written index sums, D = 4,…,7: (52)–(54) component by component; the ten coincident values against the exact-D formulas of `derived.py`; the D = 4 numbers against the printed (59); the literal reading of the primes. | (52)–(54), (59) | ~6 s |
| `check_terms_21_vs_15.py` | Symbolic test that the prefactor and the ten relative coefficients of (21) follow from (15) and (14). A canonical-structure comparison of each printed (21) term with the corresponding term of (15). (59) recomputed with each reading of the primes. | (21), (19), (59) | ~20 s |
| `check_input_bracket15.py` | **Input sanity check** (the full audit of (10)–(15) is T01's): the bracket of (15) equals the exact O(κ²) part of √−g̃ R̃ at random sample configurations (11–12 per D). Exact rational arithmetic, random polynomial h, D = 3, 4, 5. (The exact identity for D = 4,…,14 is in `verify_jet_wick.py`.) | (15) [input], (12) | ~2.5 min |
| `verify_jet_wick.py` | **Verifier check, second route (shares no code with the above).** Builds (√−g R)^(2) for g = η + εh from the metric (Christoffel route) as an exact quadratic form in the jet variables h, ∂h, ∂∂h, explicit components, D = 4,…,14. Compares it monomial by monomial with the bracket of (15) (exact identity, not sampling). Wick-contracts it with S^I, X^I and T^I; compares ⟨B⟩/P, −iM²_4pt, the ten V_i and Σ(D) with the closed forms of `T03.tex`, and evaluates the literal-primes and all-on-one-leg readings and the ln(aa′)/dS-invariant split. Each compared quantity times D(D−2)²(D−3) is a polynomial of degree ≤ 7 in D, so 11 points prove the closed forms for all D. Pure Python (fractions). | (15) [input], (21), (59), general D | ~25 s |
| `verify_coincidence.py` | **Verifier check** of S^I and X^I: explicit coordinates (D = 4, 5); the (y/4)¹ coefficients from the ODE (A) and against the closed-form ₂F₁ propagators (B, C) at D = 3.3, 4.7, −1.3; the printed A series in its ODE; numerical limits of ∂₀∂₀ iΔ_B and ∂₀∂′₀ iΔ_B at D = −1.3 (sample points). | (48)–(50), (55)–(57), X^I | ~3 s |
| `seq_check.py` | **Sequential pass.** (A) no ledger entry changes a T03 input (`CORRECTED_INPUTS` = printed); (B) ledger T02-2: the leading iΔ_cf term of (49)–(50), read as F(y) or as (aa′)^{D/2−1}F(y), has two derivatives scaling like \|Δx\|^{−D}, so it vanishes at coincidence for Re D < 0 (numerical, D = −1.3; contrast D = 3.3); (C) independent recomputation: y and ln(aa′) rules, s_I from the printed (y/4)¹ coefficients, field-equation check of the traces of (55)–(57), the ten values, Σ(D) and the result in explicit components (D = 4,…,7), the literal primes of (21); (D) new item T03-6: the kinetic/conformal split of the 4-point vertex depends on the frame (field-redefinition identity, Weyl identity of T01, coincident ⟨(√−g̃ g̃^{μν})^{(2)}⟩, the difference of the two conformal 4-point kernels and its ln a term); (E) physical-frame form (T01-2c), T10 row test, Δc₃ (T10-6). Shares no code with the other scripts. | ledger; (21), (55)–(59); Sec. V | ~1 s |
| `run_all.py` | Runs all scripts and writes `expected_output/<script>.txt`. | — | ~4 min |

## `assemble(inputs)` (in `derived.py`)

`inputs` is a dictionary; `printed_inputs.as_dict()` gives the default one. Its keys are:

* `LCC_prefactor`: the factor −(D−2)/(8(D−1)) of (15).
* `bracket`: the quartic terms as `(coef, (h_idx, d_idx), (h_idx, d_idx), text)`. A trace h
  is written `('a','a')`, and a repeated index name means a contraction. The derivatives of a
  leg act on that leg's h. The leg placement (same leg or one derivative per leg) is read off
  from this structure.
* `kt_over_k`: κ̃/κ, the notation of (19).
* `a_of`, `y_of`: the functions a(η) of (4) and y(x;x′) of (33).
* `TA_sym`, `TA_trace`, `TB_coef`, `TC_pref`, `TC_inner`: the coefficients in (44)–(46).
* `k`, `cA1`, `cB1`, `cC1`: k of (47) and the (y/4)¹ coefficients of (48)–(50), in units of
  K = H^{D−2}/(4π)^{D/2}.

The function returns a dictionary with the following entries:

* the coincidence rules;
* the tensors S^I and X^I;
* the placement of each term;
* the ten values W_i (units K H²a²) and V_i (units P = H^D a² Γ(D−1)/((4π)^{D/2} Γ(D/2)));
* the (19) and (21) prefactors and the relative coefficients;
* the (21) bracket Σ(D);
* the total coefficient in general D, its value at D = 4 and its expansion about D = 4;
* the pole flag.

There are two optional arguments. `terms=` evaluates another list of terms, for example the
printed (21) read literally (pass `normalization='eq21', pref21=...` with it). `force='same'`
or `force='cross'` forces the placement of every term. A correction of (15) or of the
propagator inputs found by another task can be propagated by changing the corresponding entry.
The input `k = 0` is not supported, because the V_i are given in units of P ∝ k; see the
`__main__` block of `derived.py` for the split into the dS-invariant part and the ln(aa′) part.

## Main results (see `expected_output/`)

* (21): the prefactor 32(D−1)/(D−2) κ̃² and all ten relative coefficients follow from (15).
  Five terms (1, 2, 3, 9, 10) have both derivatives on the same h. The printed (21) gives
  every term one primed and one unprimed derivative, which read literally is incorrect for
  these five terms. (19) has the correct placement for term 1. Term 6 is printed with the
  index structure of term 7; this has no numerical effect.
* (52)–(57): confirmed, exactly in D and in components for D = 4,…,7. The one-per-leg limits
  are X^I = −P s_I η (no ln(aa′) contribution), with s_A = (D−1)/D, s_B = −1/D,
  s_C = 2/(D(D−2)).
* (58): confirmed exactly in D.
* (59): the ten values [8, 20, −16, −32, 16, −8, −8, 64, −40, −16] and the bracket sum 6 are
  confirmed. The prefactor must be iκ²/3 = 48iκ̃²; the printed iκ̃²/3 is a typo. The final
  result is confirmed:
  −iM²_4pt = 2iκ² (H⁴a²/16π²) δ⁴(x−x′).
  It is finite (no pole at D = 4) and has the form of the c₃ counterterm vertex (96).
  In general D:
  −iM²_4pt = −D(D²−9D+16)/16 · Γ(D−1)/Γ(D/2) · iκ² H^D a²/(4π)^{D/2} δ^D(x−x′).
  The ln(aa′) term contributes +4 and the dS-invariant part −2 (units iκ²H⁴a²/16π² δ⁴).
* Readings of the primes: the literal primes give the bracket 18, i.e. 6iκ²(…). With all
  derivatives on one leg the bracket is 3/2, i.e. ½iκ²(…). Only the placement of (15)
  reproduces the printed numbers.
* Input (15): the bracket is the exact √−g̃ R̃ expansion, so no corrected variant is needed.
  The same bracket in (12) is labelled R̃ but is in fact √−g̃ R̃; for R̃ alone the last two
  coefficients would be 0.

## Verification (adversarial re-check)

`verify_jet_wick.py` and `verify_coincidence.py` were added by the verifier. They recompute the
chain by a second route that shares no code with `derived.py`, `tensor_engine.py` or the
`check_*.py` scripts. All nine original scripts were re-run, and each reproduced its stored output
exactly, apart from the relabelled last line of `derived.txt`. Results:

* (15) equals (√−g̃ R̃)^(2) as an exact polynomial identity in the jet variables for every D = 4,…,14.
* The ten values, Σ(D), the general-D result and the split (+4 from ln(aa′), −2 dS-invariant at D = 4)
  agree at all 11 points, which proves the closed forms for all D (degree bound).
* No verdict changed.

## Sequential pass

The sequential pass re-checks T03 with the corrected outputs of the earlier tasks (ledger entries
T01-1, T01-2a–c, T02-1–4, T09-1–2, T10-1–9).

* **Inputs.** No ledger entry changes the value of a T03 input (`printed_inputs.LEDGER_STATUS`), so
  `assemble(CORRECTED_INPUTS)` equals `assemble(printed inputs)`. Three entries change only how an input or the
  result is read:
  * T01-2c: the result is the rescaled-frame kernel M̃²; M²_phys = (aa′)^{D/2−1} M̃².
  * T02-2: iΔ_cf in (49)–(50) means F(y). Either reading gives zero at coincidence (`seq_check.py` (B)).
  * T02-3: (20) is the ν-trace, and is used exactly as such in (19); the (20) verdict is inherited.

  T10-6 (counterterm vertices are added) changes only the sign of the Δc₃ that removes the 4-point term.
* **Result (unchanged).** −iM̃²_4pt = 2iκ²(H⁴a²/16π²)δ⁴(x−x′); in general D,
  −D(D²−9D+16)/16 · Γ(D−1)/Γ(D/2) · iκ²H^D a²/(4π)^{D/2} δ^D. It is finite, a pure H⁴a²δ^D (c₃) term, and has no
  ln a. Physical frame: 2iκ²(H⁴/16π²) a⁴ δ⁴, i.e. m²_4pt = −κ²H⁴/(8π²), removable by Δc₃ = −1/(8π²) with the vertices
  added (+1/(8π²) in A's subtracted convention).
* **New errors (ledger labels T03-1 to T03-6).** T03-1 to T03-5 are the typos of the first draft:
  * T03-1: (18) index;
  * T03-2: (21) placement of the primes;
  * T03-3: (51) δ^D dropped;
  * T03-4: (58) i missing;
  * T03-5: (59) prefactor iκ̃²/3 instead of iκ²/3.

  T03-6 is new in this pass. Paper A, Sec. V, says that "adding" KW07's minimally coupled 4-point result and
  A (59) gives the full 4-point part. The kinetic/conformal split depends on the frame, so this is false. The two
  conformal 4-point kernels differ by 2iκ²δ^D⟨F⟩, which contains D²(D−1)(D−2)/8 · iκ² k H²a² ln a δ^D
  (24iκ²(H⁴a²/16π²) ln a δ⁴ at D = 4). No number of A depends on the remark, and B computes its kinetic 4-point from
  the rescaled vertex (14).
* **Re-run in this pass, one script at a time.** `printed_inputs.py`, `derived.py` and `seq_check.py` were run, with
  outputs regenerated. `check_terms_21_vs_15.py` and `check_components.py` import the modified modules; both were
  re-run, and their outputs are identical. The other scripts are unchanged, import no local module and have
  unchanged inputs, so they were not re-run.

Re-run check (20 Oct 2026): every script with a stored output was run on its own, one at a time, and its output agrees with `expected_output/<script>.txt` (byte-identical). To compare without touching the stored outputs, run a script and `diff` it: `python3 <script>.py | diff - expected_output/<script>.txt`. `run_all.py` overwrites `expected_output/`.
