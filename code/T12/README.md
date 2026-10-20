# T12 — Paper A: finite nonlocal terms (Table IV) and the renormalized result (129)

Scripts for task T12 (sequential pass) of the audit of

- **Paper A**: S. Boran, E. O. Kahya, S. Park, arXiv:1409.7753v2 (conformal–conformal part of the one-loop
  graviton correction to the conformally coupled scalar self-mass-squared on de Sitter).

The derivation is in `notes/chapters/T12.tex`.

## Requirements and how to run

Python 3.10+ with SymPy (tested with SymPy 1.14.0, mpmath 1.3.0, Python 3.13). No other files, no network.

```bash
cd code/T12
python3 run_all.py            # runs every script ONE AT A TIME, writes expected_output/<script>.txt  (~75 s)
```

Every script can also be run on its own (`python3 <script>.py`).

## Files

| File | Role | Runtime |
|---|---|---|
| `printed_inputs.py` | Every printed input used (Totals of Tables IX–XIX, nonlocal and local parts of (112)–(114), (106), operators (80)–(90), (91) sign, κ̃/κ, (59), (123)–(128)), as SymPy objects with page and equation. | < 1 s |
| `corrected_inputs.py` | The ledger-corrected inputs (`CORRECTED_INPUTS`, booking V5): T09-2 (nonlocal part of (114)), T07-1/T08 (Table XVI Total), T08-1 (the two ln y terms), T04-1 and T11-5 (factor and sign of Table IV in −iM̃²), T11, T11-4, T10-3/4/6, T03, T01-2c. `V5B_INPUTS`: T08's alternative booking (cross-check). | < 1 s |
| `printed_targets.py` | The printed targets (Table IV, (122), structure of (129), Discussion claims). Used only for comparison. | — |
| `derived.py` | The derivation. `assemble(inputs, version)` recomputes the 13 rows of Table IV from any inputs dictionary; versions of NL[(1/y)^D]: `'recomposed'`/`'corrected'` ((106) applied to (113), = T09-2), `'printed'` (printed (114)), `'flipped'` (the form T1+T2+T3 that reproduces the printed table). Also `attribution()` (printed − corrected split into T09-2, T07-1, T08-1), `derive_114`, `alpha_example`, `compare`, and `corrected_outputs()` for later tasks. | ~3 s |
| `check_01_localization_D4.py` | (A) the y-form of the de Sitter □ in explicit coordinates (D = 4, 5); (B) exact-D forms of (106)–(109); (C) D → 4 limit of (110) → (111); (D) the pointwise D = 4 identities NL(112) = y⁻², NL(113) = y⁻³, NL(114) = y⁻⁴ for the recomposed, printed and flipped (114); (E) the local part of the recomposed (114). | ~1 s |
| `check_02_tableIV_y_identities.py` | First-draft per-a-structure test (printed inputs); kept for the record, superseded by the next one. | ~1 s |
| `check_02_tableIV_exact_yu.py` | Exact D = 4 pointwise test in the invariants (y, u): (aa′)Σ_X X[f_X] built from the Totals against the 13 rows, for eight input/row pairs (corrected V5, V5b, printed; printed Table IV; flipped and printed (114)). | ~10 s |
| `check_03_tableIV_coords.py` | Brute-force test in explicit conformal coordinates, 30 digits, three spacelike points (numerical, sample points only). | ~30 s |
| `check_04_alpha_example.py` | The α example (120)–(122), re-derived independently of `derived.py`. | < 1 s |
| `check_05_eq129_assembly.py` | Sign conventions: (128) → (129), the convention of Table IV versus (91), printed-vs-printed reference for the signs inside (123), the 4-point term (59) and its removal by Δc3, the ∇⁴ row, the null property, and the corrected (129′) in both insertion conventions (with T11's absorbed form). | ~5 s |
| `check_06_attribution.py` | Attribution of printed − corrected; the mechanism of T09-2 (which form of (114) Table IV used); the ζ redundancy ζ[f] = γ1[P²f] + γ2[QPf] + ε2[Qf] in coordinates (D = 4, 5); V5b as the image of V5. | ~15 s |
| `check_07_direct_D4_bracket.py` | Direct D = 4 evaluation of the bracket of (66) from the propagators (no tables): exact zero at five points and symbolically; the tensor contraction of (44)–(46) at D = 4, 5. | ~20 s |
| `check_08_independent_jets.py` | **Independent** (own transcription, own assembly, no (y,u) reduction): the 13 rows and Σ_X(aa′)X[f_X] evaluated EXACTLY in conformal coordinates by truncated Taylor jets (values A + B log(y0/4) with rational A, B) at four points; variants with each correction (T09-2, T07-1, T08-1) removed; the printed table. | ~25 s |
| `check_09_independent_bracket_cartesian.py` | **Independent** direct check that ⟨R1(x)R1(x′)⟩ = 0 at D = 4, x ≠ x′, in Cartesian coordinates, with P_I contracted here from (44)–(46); controls (C → A, printed (67)). | ~4 s |
| `run_all.py` | Runs all of the above one after the other and stores the outputs. | ~75 s |

## Results in one paragraph

From the printed Totals, the printed Table IV is reproduced exactly in all 13 rows by a nonlocal part of (1/y)^D that
has the correct signs but lacks the operator □/H² on its last group (the form T1+T2+T3); the printed (114) has, in
addition, two sign slips that did not propagate. So the assembly step adds no new numerical error; the row errors are
inherited: rows 3, 4, 7, 8 from T09-2, rows 9, 10 from T07-1, the ln x terms of rows 9 and 13 from T08-1. With all
ledger corrections the 13 rows sum to **zero pointwise** at D = 4 (exact; three methods, one fully independent), and the
direct bracket ⟨R1R1′⟩ vanishes at D = 4 (two methods): this is the decisive test anticipated by T08-1, and it passes.
Each correction alone (T09-2, T07-1 or T08-1) breaks the cancellation. Table IV therefore has no nonlocal content; its
distributional content is a finite local term, of counterterm form by T11's classification (values open, G09). In
−iM̃², Table IV enters with −4κ̃²H⁴/(4π)⁴ (T04-1, T11-5), not "+". The corrected (129) is T11's (A.129′): only the
arbitrary Δc family (with the literal vertices of T10). (120)–(122) and the removability of the 4-point term by Δc3
are confirmed. The Discussion's "∇⁴ row is zero" check fails with the corrected inputs (−8 ln x, T08-1) and is not a
check in any case: the corrected table is itself a pointwise-null representation with a nonzero ∇⁴ row (new
statement-level item T12-1).

## Propagation

`assemble(inputs)` takes a dictionary with the same keys as `printed_inputs.PRINTED_INPUTS` (plus optional `EXTRA_D4`
for non-analytic D = 4 terms and `NL114_CORRECTED`). To propagate a corrected Total or identity:

```python
import copy, corrected_inputs as CI, derived as DV
inp = copy.deepcopy(CI.CORRECTED_INPUTS)
inp['TOTALS']['gamma2']['inv'] = ...          # corrected Total (D=4 coefficient of 1/y), or p0/p1/p2 in exact D
rows, decomp, fine = DV.assemble(inp, version='corrected')
```

`rows[(astruct, nbox, nlap)]` is the coefficient function of x = y/4 multiplying κ̃²H⁴/(4π)⁴ and the row
operator astruct·□^nbox·∇^(2 nlap)·H^(4−2nbox−2nlap), with astruct ∈ {p3=(aa′)³, p2s=(aa′)²(a²+a′²),
p2=(aa′)², p1s=(aa′)(a²+a′²), p1=aa′}. In −iM̃² the rows enter with −4κ̃²H⁴/(4π)⁴ (T04-1, T11-5). Any corrected
set of rows must still sum to zero pointwise at D = 4 (run `check_02_tableIV_exact_yu.py` or `check_08_independent_jets.py`).

Re-run check (20 Oct 2026): every script with a stored output was run on its own, one at a time, and its output agrees with `expected_output/<script>.txt` (byte-identical). To compare without touching the stored outputs, run a script and `diff` it: `python3 <script>.py | diff - expected_output/<script>.txt`. `run_all.py` overwrites `expected_output/`.
