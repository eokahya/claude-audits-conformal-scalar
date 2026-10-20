# G04: global test of Paper B's kinetic–conformal cross 3-point part (Tables XXI–XXXI, Table X, Table II)

Paper B is S. Boran, E. O. Kahya, S. Park, arXiv:1704.05880v3. The notes are in `../../notes/chapters/G04.tex`.

## Engine and sources

**Engine.** `g04lib.py` holds the generic machinery, copied verbatim from `code/G03/g03lib.py`:
- exact jets;
- generic powers;
- the tensors B (42)–(44);
- the Euler–Lagrange vertex parser;
- the power sums `PS`;
- the operators B (90)–(100).

G04 adds three things to it:
- the conformal vertex of the printed Lagrangian B (19) and the kinetic vertex of B (21), both obtained with sympy `euler_equations`;
- the cross kernel from the definition (13), for both vertex orderings, contracted component by component;
- the twelve terms of (104) by the Leibniz rule.

**Rows.** `g04rows.py` evaluates the row sets of Tables XXI–XXXI as exact power sums. The sources are:
- **Printed rows.** `g04_printed_rows.py` is a verbatim copy of the T22 transcription, which three independent transcriptions (T20, T21, T22) agree on. G04 spot-checked the headers of all eleven tables, and the rows XXI–XXIII, XXIV (2A, 3A, B), XXVI (B, 4A line 1) and XXVIII (2A, header), against fresh renders.
- **Ledger rows (R2).** These are:
  - T20 derived (2A) and canonical (B), from `g04_upstream_T20.py`, a verbatim copy of `code/T22/upstream_T20.py`;
  - T21 derived (3A), (3C), (4A), (4C);
  - printed (1A), (7A).

The arithmetic is exact (`fractions.Fraction`) throughout.

## Running

Requirements: Python 3, sympy (tested with 1.14) and mpmath (1.3). Run the scripts **one at a time**:

```
cd code/G04
python3 check_engine.py   # ~15 s   E0-E3: jets, vertices (19), (21), definition = kappa kappa~ x (104) off shell
python3 check_G04a.py     # ~16 min part (a): appendix test, D = 4, 5, generic powers, 24 cases x 4 row versions
python3 check_G04b.py     # ~4 s    part (b): Table X / Table II vs the direct D = 4 kernel
```

The outputs are in `expected_output/<script>.txt`.

`check_G04a.py` takes about 16 minutes. It was not re-run during the final repository check; the stored output
`expected_output/check_G04a.txt` is the one from the audit run. The other two scripts were re-run and reproduce their stored
outputs (only the runtime line differs).

## Files

| File | Role |
|---|---|
| `g04lib.py` | Engine; see above. |
| `g04sym.py` | The symbols `X, F, Af, Iop, y, D` in which the rows are written. |
| `g04_printed_rows.py` | Printed rows and headers of Tables XXI–XXXI, with reading switches (copy of the T22 transcription). |
| `g04_upstream_T20.py` | T20 ledger rows, (2A) derived and (B) canonical, plus the minimal fixes `SIMPLE_CORR` (copy). |
| `g04rows.py` | `to_PS` (row expression to exact power sum). Row sets: `printed(variant)`, `ledger()`, `minimal()`. Headers: `headers_printed`, `headers_ledger`. |
| `check_engine.py` | E0 jets vs sympy, and Box. E1: (19) by Euler–Lagrange equals the printed (24)+(25). E2: (21) by Euler–Lagrange equals κ∂[(−h+½ηh)∂φ] (coupling κ). E3: off shell, with generic powers, the definition (13)+(19)+(21) over both orderings equals κκ̃ × (104) exactly, separately for T^A, T^B, T^C, at D = 4, 5. Also the κ̃-coupling variant and the 3K/K3 asymmetry. |
| `check_G04a.py` | Part (a). Each row group of (104) (1A, 2A, 3A, 3C, 4A, 4C, B, 7A, including its C_k) is compared with Σ_op h_op(label) op[f_op(label)], using per-operator header coefficients. The totals are compared with the definition, against +κκ̃Σ (ledger) and −κ̃²Σ (printed (130)). Versions: L (ledger), P0 (printed literally), PT (printed with the typo readings), PM (PT plus the minimal fixes of (2A), (B)). |
| `check_G04b.py` | Part (b), at D = 4 with the actual propagators. The direct kernel K is computed from (13)+(19)+(21) and compared with (104), with T26's closed form, with each ordering, with the normal/log split, and with Table II (ledger and printed). The normal part is checked against T26's complete R2 f_X. Table X is tested with row 1 = 2 ln x/x (B) and with row 1 = 0 (C after Erratum item 3), each with and without an extra Table II, in the κ̃² and κκ̃ units. Also tested: V0 (T26-1), the ledger canonical, R3 and R2 tables, and ablations. |

## Results

**Engine.** Every residual is exactly 0. The definition (13)+(19)+(21) equals κκ̃ × (104) off shell, part by part. With the kinetic coupling κ̃ printed in (26), it equals κ̃² × (104). This confirms T18 (104) and T18-1.

**Part (a).** Relative residuals over 24 cases: D = 4, 5; two power sets; F power generic and 1 − D/2; three points.

| rows | 1A | 2A | 3A | 4A | 7A | B | 3C | 4C | total vs definition |
|---|---|---|---|---|---|---|---|---|---|
| L (ledger R2) | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | **0**; def/[+κκ̃Σ] = **1** exactly |
| P0 (printed) | 0 | 0.17–1.4e2 | 1.1–5.1e3 | 38–2.2e3 | 0 | 0.98–35 | 11–7.5e3 | 5.7–2.1e4 | 1.5–6.5e2 |
| PT (typo readings) | 0 | 0.13–1.4e2 | 1.7–5.2e3 | 38–2.2e3 | 0 | 0.98–35 | 11–7.5e3 | 7.1–2.1e4 | 1.4–6.5e2 |
| PM (PT + T20 fixes) | 0 | **0** | 1.7–5.2e3 | 38–2.2e3 | 0 | **0** | 11–7.5e3 | 7.1–2.1e4 | 4.2–6.4e2 |

- For the ledger rows, def/[−κ̃²Σ] = −8(D−1)/(D−2), which is −12 at D = 4 and −32/3 at D = 5. This is the combined effect of T18-1 and T20-1.
- For the printed rows, the ratio def/[−κ̃²Σ] lies between −0.72 and +20.7 and changes sign from point to point, so no normalization fits.

**Part (b).** K is the kernel in units of κκ̃ H⁴/(4π)⁴.

- The definition, (104) and T26's closed form −1536H⁴(aa′)³(y+4)/y⁴ agree exactly at all three points.
- The constant in iΔ_A drops out.
- Each ordering gives exactly half of the kernel on shell (3K = K3).
- The log part equals the ledger Table II exactly (K_log/T = 1). The printed Table II fails: 12K_log/T = −0.80, −2.89, −0.77.
- The normal part equals Σ_X X[f_X] with T26's complete R2 functions exactly.
- Ratios of K to each table at P1, P2, P3. For tables with the κ̃² header the true-kernel ratio is 12K/T.

| table | K/T at P1, P2, P3 |
|---|---|
| printed B Table X (row 1 = 2L) | −4.37, 0.634, 0.0475 (12K/T: −52.5, 7.61, 0.570) |
| B Table X + Table II | 0.265, 0.612, 0.0176 |
| row 1 = 0 (C Table III), unit κ̃² or κκ̃ | −0.644, 1.68, 0.0533 |
| row 1 = 0 + Table II | 0.408, 1.53, 0.0183 |
| V0 (T26-1) | 0.123, 0.504, 0.0231 |
| **ledger canonical / R3 / R2** | **1, 1, 1 (exact)** |
| R2 without the T26-2 logarithm | 0.997, 1.0008, 0.709 |
| R2 + Table II once more | 1.36, 1.014, −0.767 |
| canonical without row 1 | −3.09, 54.1, −0.761 |

Every printed version, B or C, has a nonzero coefficient of ln(y/4); V0 and the ledger tables have none.
