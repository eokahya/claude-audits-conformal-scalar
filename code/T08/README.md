# T08 — Paper A: coefficient functions and their Totals (Tables IX–XIX)

Independent code checks for task T08 of the audit of Paper A (S. Boran, E. O. Kahya, S. Park, arXiv:1409.7753v2).
The analytic derivation is in `../../notes/chapters/T08.tex`. These scripts check it; they do not replace it.

Requirements: Python 3.10+, sympy (tested with 1.14.0) and mpmath (1.3.0). No network access is needed.
Run each script from this folder:

```
cd code/T08
python3 derived.py
python3 check_totals.py
python3 check_identity_tables.py
python3 check_global_sum.py
python3 check_D4_direct.py
python3 check_leading_sympy.py
python3 check_flat.py
python3 seq_check.py
python3 check_D4_endtoend.py
python3 check_RR_D4.py
python3 check_lhs_Ddep.py
```

Run the scripts one at a time (each is a single process; the machine is shared).

## Files

| File | Role | Runtime |
|---|---|---|
| `engine.py` | Exact power-series engine. It handles functions of y written as sums of y^(j+mD/2), with coefficients in the rational-function field QQ(D). It provides d/dy, the canonical integral I (no integration constant), and products F^(a)X^(b). It also holds the propagator series (48)–(50) and F of (63). | — |
| `printed_inputs.py` | Every printed input used, with its page and equation, as sympy objects or functions: (67); the bracket of (60); Tables V–VIII row by row. The reading ambiguities and suspected misprints can be switched (`DEFAULT_VARIANT`). | — |
| `printed_targets.py` | The printed Totals of Tables IX–XIX (pp. 22–27). These are targets and are used only for comparison. | — |
| `derived.py` | `assemble(inputs)` recomputes every T08 target from an inputs dictionary: the coefficients, the variant switches and optional slot overrides. Its defaults are our corrected inputs. Running it prints the derived Totals. | 6 s |
| `check_totals.py` | Main comparison. Totals under the variants V1–V6 (listed below); the slot tests (Table XV C1a/C1c, Table XIII FB/FC); the relations between Totals; the D→4 structure of the first dropped orders. | ~130 s |
| `check_identity_tables.py` | Input check. Pointwise test of the identity Tables V–VIII with generic powers F = y^p, X = y^q, at D = 4.3 and 5, two (p, q) pairs and two spacelike points. | ~20 s |
| `check_global_sum.py` | End-to-end test with the actual propagators. Σ_X X[f_X] is compared with the bracket of (66), evaluated directly; the LHS uses an independent transcription of (48)–(50). D = 4.3. | ~50 s |
| `check_D4_direct.py` | Second method for the finite parts. f_X is computed directly at D = 4 with the closed-form D = 4 propagators, exactly, in the basis y^k ln^l y. Its Laurent coefficients are compared with the exact-D results at D = 4, and the dropped ln y terms are printed. | ~17 s |
| `check_leading_sympy.py` | Second method for the exact-D leading coefficients. Power bookkeeping with sympy expressions (sympy `diff`/`integrate` on single powers), with propagator coefficients taken from their Gamma-function form. | ~20 s |
| `seq_check.py` | Sequential pass. Inputs corrected per the ledger (T04-2, T05-2, T06-1, T06-2, T07-1). A: corrected Totals vs printed (42/44; only Table XVI differs, inherited from T07-1); checks `derived.corrected_outputs()`. B: confirms T06-2 (the printed XII/XIII Totals need the primed Table VI terms). C: complete list of ln y terms of every f_X at D = 4. D: the dropped ε1[(9/32)ln y] + ζ[−(1/32)ln y] in closed form (nonzero, non-analytic) and in Table IV units (+72 ln x, −8 ln x). | ~25 s |
| `check_D4_endtoend.py` | Resumed sequential pass. End-to-end test at D = 4 with the closed-form propagators, independent of the series engine. LHS(66) is built by explicit differentiation; the operators (80)–(90) act on the derived Totals, with and without the two dropped logarithms. | ~3 s |
| `check_RR_D4.py` | Independent check, without (60) and without the T08 helpers: contracts the full propagator (42)–(46) with Π_{μν}(∂)Π_{ρσ}(∂′), i.e. evaluates ⟨R1(x)R1(x′)⟩ at D = 4 in Cartesian coordinates, with a perturbed-tensor control. | ~2 s |
| `check_lhs_Ddep.py` | The bracket of (66) at one point for D = 4.01, 4.1, 4.3 (series of check_global_sum), relative to its largest structure. | ~40 s |
| `check_flat.py` | Flat-space structure (T04 (e)) of the coefficients from (60) and from (67), and its consequences for the leading coefficients of f_α, f_δ and f_ζ. | <5 s |

## Variants used in `check_totals.py`

- **V1**: printed (67), and Tables V–VIII read literally.
- **V2**: coefficients from printed (60), and Tables V–VIII read literally.
- **V3**: coefficients from (60), with typographic fixes: the third row of Table V acts with ζ; the two missing primes in Table VI are restored.
- **V4**: V3, plus the β1/β2 rows of Table VI exchanged. This is what the appendix evidently used.
- **V5**: V4, plus the sign of the Table VII ε1 term 4(D−1)(I³[F′X″]+I⁴[F′X‴]) flipped. These are our corrected inputs.
- **V5b**: V4, plus the same correction placed in the γ1 and γ2 rows of Table VII instead. This uses ε1[g] = γ1[4(y−2)g″+2(D−1)g′] + γ2[4g″] and is an equivalent decomposition.
- **V6**: printed (67) with the V4 tables.

## What the outputs mean

- `check_totals.py`
  - V4 reproduces all 44 printed numbers (Tables IX–XIX: 11 Totals × 4 coefficients).
  - V5 differs only in Table XVI (ε1). With V5 the ε1 Total is (D⁴−12D³+4D²+24D−32)/(64(D²−1)) (1/y)^{D−2} − (21/32)H⁴/π⁴ · 1/y. The printed Total is (D⁴+12D³−24D²−20D+16)/(64(D²−1)) (1/y)^{D−2} + (27/32)H⁴/π⁴ · 1/y.
  - V1 and V6 (printed (67)) reproduce only 21 and 26 of the 44 numbers.
  - Slot tests: with C1a in the (1c) slot of Table XV, a nonzero (1/y)^{D−2} term would remain, so the slot must be C1c. FB⁽⁴⁾ versus FC⁽⁴⁾ in the (1c) row of Table XIII does not change the Total.
  - Relations: f_β1 = −(D−2)(D−1) f_α and f_β2 = ½(D−2)² f_α hold exactly. f_γ3 has no divergent part. The ζ Total is zero, but f_ζ ≠ 0.
  - Dropped orders: at D = 4, f_ε1 contains +(9/32)(H⁴/π⁴) ln y and f_ζ contains −(1/32)(H⁴/π⁴) ln y, and several f_X have 1/(D−4) constants at the orders y⁰, y¹ and y².
- `check_identity_tables.py`
  - Tables V (third row as ζ), VI (primes restored and β rows exchanged) and VIII: residual 0 (exact).
  - Table VII as printed: residual of order 1e-2 to 1. With the ε1 sign flipped, or with the γ-row equivalent: residual 0.
- `check_global_sum.py`: V5 and V5b give a residual of 0; V4 gives a relative residual of order 10 to 10³.
- `check_D4_direct.py`: `ALL AGREE: True`.
- `check_leading_sympy.py`: `ALL AGREE: True`.
- `seq_check.py`: 42/44; XVI differs by −(2D−3)(3D+4)/(16(D+1)) U and −3/2 H⁴/π⁴; unprimed Table VI terms break XII (resp. XIII); only f_ε1 (+9/32 ln y) and f_ζ (−1/32 ln y) contain logarithms; their operator image has 1/y⁴ coefficient 3(u−2)² (u = (a²+a′²)/(aa′)), so it is not annihilated.
- `check_D4_endtoend.py`: LHS(66) and LHS − X[Totals] − X[ln] are both zero to ~1e-61 of the largest structure, at all y from 1e-2 to 1e-7 on two paths. So at D = 4 the CC–CC bracket vanishes for x ≠ x′, and X[Totals] = −Δ pointwise. y⁴(LHS − X[Totals]) → 768(u−2)²(aa′)² (48 and 1.2288 on the two paths), the 1/y⁴ coefficient of +Δ. With the printed Table XVI Total the remainder is −720/y⁴ and −195/y⁴ instead.
- `check_RR_D4.py`: ⟨R1R1′⟩ / (largest term) ~ 1e-50 at three points; the control (C tensor × 1.01) gives 2–4 × 10⁻².
- `check_lhs_Ddep.py`: ratio 8.3e-5, 8.7e-4, 2.8e-3 at D = 4.01, 4.1, 4.3, i.e. O(D−4).
- `check_flat.py`: the coefficients from (60) satisfy C1a+C1c = C2a+C2c = −(2(C3a+C3c)−Cb)/2 = −2(D−1)/(D−2); the printed (67) do not.

`expected_output/<script>.txt` holds the output of each script.

Re-run check (20 Oct 2026): every script with a stored output was run on its own, one at a time, and its output agrees with `expected_output/<script>.txt` (byte-identical).
