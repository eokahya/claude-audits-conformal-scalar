# T19 — Paper B: cross logarithm terms (B.109)–(B.112) and Table II

Paper B = Boran, Kahya, Park, arXiv:1704.05880v3. Notes: `notes/chapters/T19.tex`.
Requirements: python3, sympy (tested 1.14), mpmath (1.3). Run each script with
`cd code/T19 && python3 <script>.py`; outputs are stored in `expected_output/<script>.txt`.
`python3 run_all.py` reruns everything and compares with `expected_output/` (`--write` regenerates).

| script | checks | method | runtime |
|---|---|---|---|
| `printed_inputs.py` | the printed inputs (B.45), (B.58), (B.59), (B.60), (B.73), (B.74), (B.83), (B.84), (B.104), (B.105) and, separately, the printed targets (B.109)–(B.112), Table II | sympy objects with sources | <1 s |
| `derived.py` | `assemble(inputs)`: general-D local and nonlocal log terms from the coefficients of terms 2, 5, 6 of (B.104); D = 4 term-by-term forms; Table II (y- and x-calculus). `explicit()` turns basis expressions into explicit functions of (a, a′, y). `compare()`: exact comparison with the printed targets, mass dimensions, origin of printed (112) and of printed Table II | sympy, exact | ~1 s |
| `check_generic_identity.py` | for an arbitrary smooth G(Δη, Δx): log parts of all 12 terms of (B.104); sum = H²{(C4−C1)(a²+a′²)∇²G − C4(a′²S + a²S′)}, S = ∂²G; two negative controls | sympy, exact, D = 3, 4 | ~1 s |
| `check_identities.py` | (B.73), (B.74) for three test functions, D = 3…6; (B.83) as printed (fails) and with H² in its first term (holds); □f(y) formula; operator identity a′²∂₀² + a²∂′₀² = P² − 2aa′∂₀∂′₀ − Haa′P; the paper-route reduction at D = 4 | explicit coordinates, 30 digits | ~4 s |
| `check_pointwise.py` | nonlocal parts of terms 2, 5, 6 (brute force from (B.104)) vs derived (G form and basis), printed (109)–(112), derived and printed Table II, printed (112) as a y-calculus table; general-D formula at D = 5, 6 | explicit coordinates, 3 spacelike + 1 timelike point, 30 digits | ~2 s |
| `check_local_testfunction.py` | the local part: kernel acting on a test function in a spatial Fourier mode, two regularizations of the kink, ε = 1e-2…1e-4; term-by-term; numerical check of the Fourier transform of iΔ_cf used there | mpmath quadrature, 30 digits | ~6 s |
| `check_diagnosis.py` | variants of the printed (110) vs brute force; reconstruction of printed (112) from printed (109)–(111) without the third terms | explicit coordinates, 30 digits | <1 s |
| `seq_check.py` | SEQUENTIAL PASS: (a) prefactor κκ̃ (ledger T18-1) → local term −iκ²kH²(D−2)/(D−3)a²δ^D, d3 = −(D−2)/(D−3), compared with T18's hidden-δ prediction; (b) δ normalization of ∂₀²iΔ_cf analytically from the Fourier mode e^{−iq\|t\|}/(2q); (c) brute force at D = 4 with prefactor κκ̃ vs corrected Table II in κ² units (4/(3x)) | sympy, exact / 30 digits, 2 points | ~1 s |
| `run_all.py` | runs all scripts, compares with expected_output | — | ~15 s |

Conventions: L = ln(aa′); G = iΔ_cf = (aa′)^{D/2−1}F(y), a flat function of x − x′ with ∂²G = iδ^D;
I[f] = ∫^y dy′ f (integration in y, (B.84)); nonlocal terms in units κ̃²k, k → H²/(8π²) at D = 4;
the overall prefactor κ̃² of (B.104) is taken as printed (its normalization is not audited here).

Sequential pass (corrected inputs): the only ledger entry that changes a T19 input is T18-1
(prefactor of (B.104) is κκ̃ = (D−2)κ²/(8(D−1)), not κ̃²). `derived.py` now has CORRECTED_INPUTS,
corrected_outputs() and seq_compare(). Final results:
  −iM̃²_log = κκ̃ kH²{ 8/(D−3)(aa′)^{D/2−1}(a²+a′²)∇²F − 8i(D−1)/(D−3) a²δ^D }
           = κ²kH²{ (D−2)/((D−1)(D−3)) (aa′)^{D/2−1}(a²+a′²)∇²F − i(D−2)/(D−3) a²δ^D };
  d3 share = −(D−2)/(D−3) (T10 units k/H²; −2 at D = 4), as predicted by T18;
  Table II (unit κκ̃H⁴/(4π)⁴): 0, 0, 0, 16/x  (κ² unit: 4/(3x); in the printed κ̃² unit: 192/x).

Main outcomes of the first draft (printed prefactor κ̃² kept there):
- Only terms 2, 5, 6 of (B.104) have a ln(aa′) part (confirmed). Exactly, for general D:
  −iM²_log = κ̃²kH²{ 8/(D−3) (aa′)^{D/2−1}(a²+a′²)∇²F − 8i(D−1)/(D−3) a²δ^D }.
  At D = 4: κ̃²(H²/8π²){8H²(aa′)(a²+a′²)∇²F − 24iH²a²δ⁴}. Setting D = 4 from the start is legitimate.
- (109) confirmed. (110), (111) wrong: the third term lacks ∂₀² (mass dimension 4 instead of 6) and has
  a² where a′²∂₀² belongs; the second term has a where a′ belongs. (112) wrong; it equals (109) plus
  (110)+(111) with their third terms dropped, reduced with (74).
- (112) also omits a finite local term −24iκ̃²(H⁴/8π²)a²δ⁴ (of the c3 counterterm form: absorbable).
- Table II (correct, unit κ̃²H⁴/(4π)⁴): (aa′)³H⁴: 0; (aa′)²(a²+a′²)H⁴: 0; (aa′)²H²∇²: 0; (aa′)(a²+a′²)H²∇²: 16/x.
  The printed Table II equals the printed (112) evaluated with d/dx and ∫dx (x = y/4) while explicit
  factors of y are kept; a consistent conversion of the printed (112) would give 144/x, −48/x, −96 ln x, −8/x.
- Input (B.83): the first term needs a factor H² (verified); this does not affect the result.
