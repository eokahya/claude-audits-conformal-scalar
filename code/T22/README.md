# T22 — Paper B: cross Totals of Tables XXI–XXXI

Recomputes the "Total" of every cross coefficient function f_op (op = α, β1, β2, γ1, γ2, γ3, δ, ε1, ε2,
ε3, ζ) of Paper B (arXiv:1704.05880v3), Appendix B, from the rows: first from the printed rows (first
draft), then, in the sequential pass, from our corrected rows (ledger T20-2..T20-4, T21-1..T21-3).
The printed Totals (`printed_targets.py`) are used only for comparison.  Notes: `notes/chapters/T22.tex`.

Run from this folder, one script at a time: `python3 <script>.py` (sympy + mpmath only).
The stored output of `<script>.py` is `expected_output/<script>.txt`; compare with
`python3 <script>.py | diff - expected_output/<script>.txt`. Lines starting with `runtime` differ from run to run
and can be ignored. There is no `run_all.py` here. Without `check_pairs.py`, all scripts one after the other take
about 10 minutes. `t20ref/` and `t21ref/` hold unmodified copies of the T20 and T21 code (identical to `../T20`,
`../T21`), so that the folder runs on its own. All scripts except `check_pairs.py` were re-run on 20 Oct 2026, one at a
time, and reproduce `expected_output/` apart from the `runtime` lines.

## Sequential pass

| script | purpose | runtime |
|---|---|---|
| `export_upstream.py` | writes `upstream_T20.py` (T20 derived (2A) rows, canonical (B) rows, SIMPLE_CORR) from unmodified copies of the T20 code in `t20ref/`; re-running it reproduces the stored `upstream_T20.py` byte for byte | ~10 s |
| `upstream_T20.py` | generated data module (written by `export_upstream.py`), imported by `corrected_rows.py` | module |
| `corrected_rows.py` | corrected rows on the full propagator series: R2 (T20/T21 derived rows, primary), R1 (printed decomposition minimally completed), R3 (unique {γ1, γ2, ε2} form); canonical maps (Φ_pp, Φ_ps, Φ_ss) | module |
| `check_port_T21.py` | the DSL port of T21:R34/R56 equals T21's own code (`t21ref/`) on the same truncated series. Expected: `PORT OK: True` | ~10 s – 1 min |
| `check_transcriptions.py` | three independent transcriptions of the printed rows (T22, T20, T21) agree. Expected: `ALL TRANSCRIPTIONS AGREE: True` | ~10 s – 1 min |
| `derived.py` | `assemble(inputs)` for the literal printed, typo-fixed, R1, R2, R3 row sets; `corrected_outputs()` | ~80 s |
| `check_canon.py` | R1 = R2 = R3 in canonical form (exact in D); leading canonical coefficients; general-D and D=4 representation-independent tests of the printed Totals | ~30 s |
| `compare_seq.py` | printed vs corrected Totals; which row groups (printed/literal/R1/R2) and header readings reproduce each printed Total | ~4.5 min |
| `check_hand_seq.py` | hand steps: f_β2 = 8(D−1) I[F'A'] and its Total; f_α = 0. Expected: all True | ~20 s – 1 min |

## First draft (printed rows; unchanged)

| script | purpose | runtime |
|---|---|---|
| `engine.py` | exact series engine in QQ(D, P), P = π cot(πD/2) (from T17; + symbol `Af`; seq. pass: positive integer powers of polynomials in y) | module |
| `printed_inputs.py` | printed rows, headers, C1..C4, reading variants | < 1 s |
| `printed_targets.py` | printed Totals (targets) | module |
| `check_hand.py` | hand derivation of the first draft (closed forms, symbols, XXI, XXII, XXVII, XXIII divergent). Expected: every line ends in True | ~1 s |
| `check_independent.py` | second transcription + mpmath evaluator vs engine. Expected: `ALL AGREE: True` | ~2 min |
| `check_totals.py` | derived Totals of the printed rows vs the printed Totals, with the single-change search (which one-coefficient change of the rows would reproduce a printed Total). Expected: the table in `expected_output/` | ~3.5 min |
| `check_pairs.py` | the same search with pairs of changes. Expected: the table in `expected_output/`. **Long (~12 min); not re-run in the final repository check (20 Oct 2026), stored output kept** | ~12 min |

## Main results (sequential pass)

- Kernel: R1 = R2 = R3 in canonical form, exactly in D. The corrected canonical form has no pole and no π cot;
  its most singular terms are y^{-D} and y^{-1-D/2}.
- Printed Totals confirmed by a correct row set: XXI (α, "0") and XXIII (β2, incl. "+0 1/y") with our derived
  (4A),(4C) rows; XXVII (δ) with the printed rows/R1; divergent parts of XXII and XXXI.
- Inherited: XXIV divergent = printed rows with the sign of 2(D²−1) y I[F'B''] reversed (T20-4);
  XXVIII divergent = printed (2A),(B),(3A) + derived (4) rows with headers −C1 f(2A), −C2 f(3A) (T20-2, T21-3 typos).
- New: T22-1 (XXV, XXVI, XXIX, XXX divergent coefficients), T22-2 (D=4 1/y terms of XXII, XXIV, XXVIII, XXIX,
  XXX), T22-3 (printed set pointwise inconsistent at D=4, order y^-5: (−96, 96, −24) H⁴/π⁴; repair c_ζ = 0).
- Corrected Totals for T25/T26: `derived.corrected_outputs()['R2']` (exact-D slots incl. a3, b1).
