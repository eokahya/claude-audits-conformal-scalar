# T28 — Paper C: renormalized one-loop input, d1–d5 and Appendix A (Erratum items 1 and 3)

How Paper C (arXiv:1708.01831v3 = PRD 96, 105003, with Erratum PRD 98, 029903) combines Paper A
(arXiv:1409.7753v2) and Paper B (arXiv:1704.05880v3) into its regulated self-mass (34), its coefficients
d1–d5 (35)–(39), the counterterm choice (40)–(42), the renormalized result (43) = (11), the Appendix-A
normalizations and Tables I–III.

Sequential pass: the printed-input step is re-checked and every target is recomputed from the corrected
inputs of the ledger (T03, T04, T08, T10, T11, T12, T18, T23–T27).

All scripts use only SymPy and mpmath and run with `cd code/T28 && python3 <script>.py` (one at a time).
Outputs are stored in `expected_output/<script>.txt`.

| Script | What it does | Runtime |
|---|---|---|
| `printed_inputs.py` | Every printed input (A (59), (123)–(127), Table IV; B (152)–(170), (132)–(136), Tables VI, X; erratum) as SymPy objects with source/page; the C targets in a separate block | — |
| `corrected_inputs.py` | The corrected inputs (sequential pass) with their sources: A's d_j (T11), the 4-point term (T03), B kinetic (T23) and cross (T25) brackets and shares, vertices (T10), finite local terms, table weights, corrected Tables I′ (= 0), II′ (T24), III′ (T26), closed forms | <1 s |
| `derived.py` | (I) `assemble(inputs)`: the printed-input step (variants `closed`, `expansions`, `C_like`); (II) `assemble_corrected(ci)`, `compare()`, `corrected_outputs()`: corrected d_j (R3/R2 cross representations, A booking V5), exact relations, γ rule, renormalization with corrected and printed vertices, inherited/new split | ~35 s |
| `check_01_laurent_inputs.py` | Laurent expansions at D = 4 of every printed d_i (SymPy) with an independent mpmath extraction; consistency of B's closed forms and expansions, and of B's totals with kinetic + cross | ~8 s |
| `check_02_combination_scan.py` | Scan of rules s_A d^A + d^K + w d^X (and B totals) against C (35)–(39), component by component | ~20 s |
| `check_03_forensics.py` | Exact identities showing how the printed C d2, d3, d4 were assembled, and where they deviate | ~4 s |
| `check_04_renormalization.py` | Vertices of C (10) by second variation (flat-measure transpose), comparison with B (132)–(136); renormalized local part; (42) | ~9 s |
| `check_05_finite_local.py` | The finite local bracket of C (34)/(43)/(11) from A (59)/(123) and B (152) | <1 s |
| `check_06_tables.py` | C Tables I–III vs A Table IV, B Table VI, B Table X; Appendix-A normalizations; B (165) vs C (34) | <1 s |
| `check_07_vertex_couplings.py` | Linearized couplings (√−g g^{μν} and √−g R at O(κ)) for explicit h_{μν} in D = 3, 4: kinetic vertex ∝ κ, conformal ∝ κ̃ | ~70 s |
| `check_08_sequential.py` | Independent checks of the sequential pass: exact `fractions` arithmetic with re-typed second forms (Laurent data, new parts printed − V2, forensic identities at 12 values of D), the γ = −residue/2 rule, 120-digit mpmath Laurent extraction of the corrected d_j, C (35), (39) = w8 × B (160), (164) | ~25 s |
| `check_09_transcription.py` | `corrected_inputs.py` equals the stored corrected outputs of T03, T11, T23, T24, T25, T26, T27 (read only) | <1 s |
| `check_10_nonlocal_canonical.py` | Canonical forms (D = 4, x ≠ x′) of the corrected tables (→ closed forms) and of Paper C's printed nonlocal input with C's weights; differences | ~6 s |
| `canon.py` | Helper copied unchanged from `code/T27/canon.py` (validated in T24/T26): canonical form of a table of nonlocal rows | — |

Main results (details in `notes/chapters/T28.tex`):
- C's d1 and d5 (= Erratum (1), (5)) follow exactly from d_i^C = −d_i^A + d_i^K + (8(D−1)/(D−2)) d_i^X and equal
  the corrected values: Erratum item 1 is right for d1, d5 (T28-1).
- C's d2, d3, d4 (= Erratum (2)–(4)) are wrong: corrected residues 23/3, 0, −38/3. Beyond the inherited input
  errors, C's step added exactly identified slips (T28-2 to T28-4). No downstream effect (the d_i cancel against
  c_i = −d_i + Δc_i).
- Erratum item 3 (κ̃̃² = κκ̃ for Table III) is right (T28-5). Table III row 1: T26-3.
- Corrected (43) = (11): the Δc family with 2Δc1 H²□ and 2Δc2 (H³/a)∂0 added; no 9/40 term and no ln(aa′) terms;
  the 4-point constant 2 is right (Δc3 form); Table I′ = 0, Table II′ = T24, Table III′ = T26 with weight 1/12 (κ² units);
  nonlocal closed form −(κ²H⁸/(4π)⁴)[512(aa′)³/y³ + 512(aa′)³/y⁴ + 1920(aa′)²(a−a′)²/y⁴].
- Minor typo (T28-6): the text after C (10) gives every c_i "a divergent part −d_i"; for c2 it is −d2 + (D−2)d1.

Not reproduced in this folder: the 400 dpi rendering and pixel comparison of the printed tables (scratch tools using
PIL/numpy; method and results are in the chapter's calculation record).
