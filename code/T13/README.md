# T13 — Paper B: the kinetic 4-point contribution, Eqs. (17)–(18), (49)–(57)

Paper B = Boran, Kahya, Park, arXiv:1704.05880v3. Notes: `notes/chapters/T13.tex`.
Requirements: python3, sympy (tested 1.14.0), mpmath (1.3.0). Run each script with
`cd code/T13 && python3 <script>.py`, or all of them, one after the other, with `python3 run_all.py`
(`python3 run_all.py a.py b.py` runs a subset); outputs are stored in `expected_output/<script>.txt`.
Total runtime about 40 s (sequential; no script runs in parallel).

| script | checks | method | runtime |
|---|---|---|---|
| `printed_inputs.py` | the printed inputs (13), (14), (32), (40)–(48), (55) as sympy objects with sources (`INPUTS`, `SOURCES`); sequential pass: `LEDGER_STATUS` (which ledger entry touches each input) and `CORRECTED_INPUTS` (= `INPUTS` in value) | — | <1 s |
| `printed_targets.py` | the printed targets (17), (49)–(54), (57), used only for comparison | — | <1 s |
| `common.py` | helpers: exact general-D tensor algebra for η̄/u tensors, explicit T^A,B,C components, kernels acting on a test function, ln(aa′) rule, adjoint (x↔x′) test, Laurent expansion | — | — |
| `derived.py` | `assemble(inputs)`: recomputes (17′), (49′)–(51′), (52′) (exact D), (53′), (54′), (57′) (exact D and Laurent) from an inputs dictionary; `corrected_outputs()`: hand-off quantities (kernel, d_j shares in T10's basis, row test, counterterm shares, surviving ln(aa′) terms, B (152)-basis numbers); `__main__` checks `assemble(CORRECTED_INPUTS) == assemble(INPUTS)` | Lemma A (prior KW07 audit) + symbolic tensor algebra + test functions | ~6 s |
| `check_01_vertex_17.py` | (14) from (10)–(11); kernel (17) by the Euler–Lagrange route with a generic pair-symmetric X (21 functions, D = 3), independent of the Lemma-A formula; printed −i/4 fails; calibration with the paper's own vertex (135)→(136) | explicit components | ~3 s |
| `check_02_coincidence.py` | (49)–(51) from the printed series (46)–(48): y⁰ terms; numerical limit at D = 0.6 for both readings of “iΔ_cf” in (47)–(48); equality with KW07 (I.34)–(I.36) | sympy, mpmath (30 digits) | <1 s |
| `check_03_contractions.py` | (52): explicit components at D = 4, 5, 6, 7 vs exact-D closed forms; symmetries; trace identities; D = 4 finite parts vs print | explicit components | ~2 s |
| `check_04_kernel_components.py` | full kernel from (14), (42)–(44), Λ, b, c at D = 4, 5, 6 == derived (53′) and (57′) (exact D); B/C part ∝ (D−4); ln(a²) instead of ln(aa′) fails | explicit components, Euler–Lagrange | ~1 s |
| `check_05_identity_54.py` | (55) from its definition; (54) line 1; derived (54b′) in general D; printed (54) line 2 fails (difference listed); x↔x′ symmetry of both sides | test functions | <1 s |
| `check_06_chain_57.py` | Laurent comparison (pole + finite) of derived (57′), printed (53), printed (57), and the chain printed (53)+(54) → (57); a^{D/2} vs a²; which reading of (17)/(52) gives the printed (53) bracket; finite B/C term of (53) under readings of (52) | test functions, series in ε = D−4 | ~2 s |
| `check_07_symmetry.py` | x↔x′ symmetry (formal self-adjointness) of the derived and printed kernels, pole and finite parts separately | adjoint of local operators | ~2 s |
| `check_08_kw07.py` | correspondence with KW07 (I.41)–(I.44) (prior-audit derived forms) after removing a^{D−2}: exact at the vertex level, not at the level of (I.43)–(I.44) (mass term 3H²a² vs 9H²a²); relation of (57′) to the printed (I.44) | test functions | <1 s |
| `check_09_reconstruction.py` | diagnosis only (not used for any derived value): how the printed (57) can be partly obtained from the printed (53)+(54) — finite part = ¼ × [ln term of (53) through (54)] with the ¼∂₀² term omitted (3 of 4 numbers agree; the ln(aa′)∇² sign does not); □ and ∇² poles = (53) pole with ∂² → a²□ + (D−2)Ha∂₀ − ∇² (the H³a∂₀ pole is not reproduced) | printed coefficients | <1 s |
| `compare_targets.py` | table: derived vs printed for every T13 target; the reading with the printed (17) coefficient −i/4 | — | ~7 s |
| `verify_independent.py` | verification pass by separate routes; imports nothing from the other scripts: (14) at D = 5 with random rational h; <Q^{μν}> by direct Wick contraction at D = 4…8 vs the closed forms; master kernel iκ²∂_μ[<Q>∂_ν f] == (57′) exact in D with an explicit a = −1/(Hη) (both bases); (55) from its definition; (54′) and the printed (54); weight-w identity for symbolic w; Laurent table for (57′), printed (57), printed (53), printed (53)+(54); formal-adjoint test of all four; numerical coincidence limits at D = 1.4 (both readings of iΔ_cf); diagnosis scans for the (1/4)∂₀² term of (53) and for the ¼-reconstruction of the (57) finite part | sympy, mpmath, exact fractions | ~6 s |
| `check_10_sequential.py` | sequential pass, independent route (no shared code): spatial plane waves (∇² → −k²), generic a(η) with a′ = Ha², 1D formal adjoint. (a) ⟨Q^{μν}⟩ by explicit components at D = 4, 5, 6 vs closed forms; (b) kernel decomposed in {ln(aa′)S₂, ln(aa′)S₆, ln(aa′)S₄, S₁…S₉} == (57′) exactly in D; (c) (54′), printed (54) fails, symmetry of the derived kernel and its parts, of the printed (53) pole part, asymmetry of the printed (57) pole part; (d) T10 row test d₅ = 2(D−2)d₁, d₆ = (D−2)[d₂ − (D−2)d₁]: passes for (57′) and printed (53), fails for printed (57); (e) counterterms with T10's corrected vertices remove every non-log term exactly in D, with the printed (133) a divergent H³a∂₀ survives; (f) d_j shares and B (152)-basis numbers; (g) observations: (57′) + printed (72) local ln part (ln(aa′)∂² cancels), and the (53) ¼∂₀² term = ¼ × the KW07 term of finding B1 of the prior KW07 audit | 1D conformal-time algebra, exact | ~3 s |
| `run_all.py` | runs everything (or the named subset) one after the other and refreshes `expected_output/` | — | ~40 s |

Conventions: η = diag(−1, 1, …, 1); rescaled frame (tildes dropped, Paper B (16)); Pc ≡ π cot(πD/2) = 2/(D−4) + O(D−4);
k = H^{D−2}Γ(D−1)/((4π)^{D/2}Γ(D/2)) → H²/8π²; h = H²/16π² (called χ in the chapter, to avoid a clash with the graviton trace); Λ = iΔ_A(x;x); kernels act on f(x′) by
∫d^Dx′ g(x,x′)[c(x)∂^α δ^D(x−x′)] f(x′) = c(x)[∂′^α(g f)]_{x′=x}; in particular ln(aa′)·Xδ acts as L·Xf + X(Lf).

Main outcomes (details in the chapter):
* (17): signs agree with the definition (13) (KW07's sign error, finding S1 of the prior KW07 audit, is not inherited); the third coefficient must be
  −i/2 (printed −i/4; the printed (53) shows −i/2 was used → typo); three index slips; propagators should be at (x;x).
* (49)–(51): confirmed, identical to KW07 (I.34)–(I.36).
* (52): lines 1, 2, 4 confirmed (line 4 has the corrected finite part, finding B1 of the prior KW07 audit not inherited; index typo);
  line 3: the A part lacks η̄^{ρσ} and the finite part has η̄^{ρσ} coefficient 1 instead of 2.
* (53): η̄ → η in the A parts (divergent part changed by a counterterm-form ∂₀² term; finite ln a part changed — not
  absorbable); the finite (1/4)∂₀²δ term is not reproduced (with the derived contractions the B/C finite parts are O(D−4)).
* (54): line 1 correct; line 2 wrong (not even x↔x′ symmetric); correct form ∂^μ(ln a ∂_μ δ) = ½ ln(aa′) ∂²δ + ½ H²a²δ.
* (57): disagrees in the π cot residues, the finite ln(aa′) coefficients, the H⁴a² term and the −½ H³a∂₀ constant; the
  printed kernel is not x↔x′ symmetric; it does not follow from the printed (53)+(54); a^{D/2} in front of the poles is not
  a harmless notation (it shifts the finite part by 3 ln a ∂²δ). Partial reconstruction (check_09): the printed
  finite terms are ¼ × [ln term of the printed (53) through the printed (54)] — ¼ = (H²/(4π)^{D/2})/(H²/(4π^{D/2})) at
  D = 4 — with the ¼∂₀² term omitted and the ln(aa′)∇² sign flipped. Derived, exact in D:
  −iM²_K4pt = iκ²k{¼D(D−1)[π cot(πD/2) − ln(aa′)]∂²δ − D[π cot(πD/2) − ln(aa′)]∇²δ − ¼D(D−1)H²a²δ
  + (D−4)/(2(D−2)(D−3))[D∂₀² + (D−2)∇²]δ}, with ∂² = a²□ + (D−2)Ha∂₀.

Verification pass (verify_independent.py): every main result reproduced by separate routes; one diagnosis added: the finite (1/4)∂₀²δ
of the printed (53) is reproduced exactly by the correct contractions with a single factor-2 slip in a δ⁰δ₀ finite part — line 4 taken as
−δ^σ_0δ^0_α H²/16π², or line 3 with 4δ^ρ_0δ^σ_0 H²/16π² — in both cases with the derived η̄ coefficient 2 of line 3; with the printed
coefficient 1 at least two further changes are needed. Which slip (if any) occurred is not decidable from the print.

Sequential pass (this revision):
* Ledger entries handed in: T01-1, T01-2a–c, T02-1–4, T09-1, T09-2, T10-1–9. None changes the value of a T13 input
  (`CORRECTED_INPUTS == INPUTS`); T01-2c, T02-1, T02-2 change only readings; (18) is ledger T02-3 and is not counted
  again; T10-4/T10-5/T10-6/T10-8 are used only to classify the discrepancies (absorbable or not).
* New errors (labels used in the chapter): T13-1 (17) third coefficient; T13-2 (17)/(52) index slips and (x;x′) arguments;
  T13-3a/b (52) line 3; T13-4a/b (53) η vs η̄ (pole absorbable, finite ln a substantive); T13-5 (53) ¼∂₀²;
  T13-6 (54) line 2; T13-7a/b/c (57) pole part, finite part, missing H⁴a².
* All 14 scripts of the draft were rerun one at a time and reproduce their stored outputs byte for byte; the three
  changed scripts (`printed_inputs.py`, `derived.py`, new `check_10_sequential.py`) have refreshed outputs.
