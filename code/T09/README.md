# T09 — Localization identities for non-integrable powers (Papers A and B)

Paper A = arXiv:1409.7753v2, Eqs. (105)–(116); Paper B = arXiv:1704.05880v3, Eqs. (138)–(150).
Notes: `notes/chapters/T09.tex`.

**In plain words.** Powers of the de Sitter length function such as (1/y)^4 are too singular to be integrated against a test
function at D = 4. Papers A and B rewrite them as derivatives (□) of milder powers plus explicit δ-function terms. These scripts
check those rewritings: the pointwise part (away from coincidence), the coefficient of each δ-function term, and the D → 4 limit.

Requirements: Python 3.10+, SymPy (tested 1.14.0), mpmath (tested 1.3.0). No network access.

## How to run

```bash
cd code/T09
python3 check_03_powers.py                                      # one script
python3 check_03_powers.py | diff - expected_output/check_03_powers.txt
```

Run the scripts one at a time. `python3 run_all.py` runs all of them one after the other (about 1 min) but **overwrites**
`expected_output/`. The stored outputs omit the final `runtime ... s` line that some scripts print (`run_all.py` strips it),
so a `diff` shows only that line.

Sequential pass: no entry of the corrections ledger (T01, T02) changes a T09 input (`printed_inputs.LEDGER_STATUS`, `CORRECTED_INPUTS == INPUTS`). The results that later tasks must use are in `derived.corrected_outputs()`.

## Files

| script | what it checks | expected result | runtime |
|---|---|---|---|
| `printed_inputs.py` | printed inputs (A (62), (34), (3), propagator normalization; KW07 (I.153) for cross-check) as SymPy objects, `INPUTS` dict | prints the inputs; `CORRECTED_INPUTS == INPUTS: True` | < 1 s |
| `printed_targets.py` | printed targets (A (105)–(116), B (138)–(150)), for comparison only | helper, no output stored | — |
| `derived.py` | `assemble(inputs)`: recomputes all targets from `INPUTS` (Box on f(y) from A (62) by the chain rule, the delta coefficient from the propagator, extraction, add-zero, D→4, (1/y)^n compositions, a^n commutation rules) | the derived coefficients of (105)–(116), (150) | ~1 s |
| `check_01_box_on_y.py` | A (105)/B (138): pointwise part from A (62); delta coefficient from A (34) and from the flat propagator; residues | all comparisons `True`; residues 0 for generic D, nonzero only for the critical power q = D/2 − 1 | ~1 s |
| `check_02_extraction.py` | A (106)–(109)/B (139)–(142), pointwise, symbolic D | remainders 0, `printed match: True` | ~1 s |
| `check_03_powers.py` | A (110)–(114)/B (143)–(147): formal add-zero, exact local parts, D→4 nonlocal parts, comparison with printed and KW07 (I.153) | all `match: True` except (114): A's local part (□²/H² printed, □²/H⁴ required) and the nonlocal part of A (114) = B (147) are `False`, with the differences printed | ~1 s |
| `check_04_pointwise_D4.py` | nonlocal parts of (112)–(114) reproduce (1/y)^2, (1/y)^3, (1/y)^4 at x≠x′ (SymPy exact + mpmath numerical) | derived (112)–(114) and printed (112), (113): `True` (exact) and relative error ~1e-30; printed (114) and a sign-flipped variant: `False`, O(1) error | ~1 s |
| `check_05_flat_analogue.py` | flat Euclidean analogue, exact in D (Gaussian test function); D=4 residues of the delta terms | all `True` | < 1 s |
| `check_06_move_a.py` | A (115), (116)/B (148), (149), B (150), symbolic n and D, generic f; numerical spot check | all `True`, numerical differences < 1e-25 | ~2 s |
| `check_07_independent.py` | verifier: Cartesian check of (105) for D=3..6; conformal identity for the delta coefficients; D=4 pole residues of all local terms; pointwise D=4 test by rational algebra, which shows the printed (114) cannot be repaired by moving local terms | all `True` except the intended failures: printed A (114) local part and two negative controls (`residues agree: False`), printed (114) not in the solution set (`False`) | ~6 s |
| `check_08_sphere.py` | verifier: distributional test on the Euclidean sphere S^D with zonal test functions (propagator normalization, (106)–(110) exact in D; poles and finite parts of (111)–(113) and derived (114')) | last line `Part 1 OK: True \| Part 2 ... OK: True` | ~35 s |
| `check_09_seq_recheck.py` | sequential pass, self-contained: composition of (114) from (106)+(113) (local exact in D, nonlocal at D=4); pointwise D=4 test; (115), (116), (150) with symbolic n, D | all `True` except `printed (114) gives y^-4: False` | < 1 s |
| `run_all.py` | runs everything one script at a time, **rewrites** `expected_output/` | — | ~1 min |

Main result: everything agrees with the printed equations except A (114) = B (147):
* local part: A prints Box²/H² where Box²/H⁴ is required (B has it right): typo;
* nonlocal part (A and B identical): printed −4^−D{(1/12)B³Lg + B²[Lg/3 − Z/12] − Lg/3 + Z/6}; derived
  −4^−D{(1/12)B³Lg − B²[Lg/3 − Z/12] + B[Lg/3 − Z/6]} (B = Box/H², Lg = (4/y)ln(y/4), Z = 4/y).
  The printed form fails the pointwise test at x≠x′.

To propagate a corrected input: `from derived import assemble; from printed_inputs import INPUTS; inp = dict(INPUTS); inp[...] = ...; assemble(inp)`.

Re-run check (20 Oct 2026): every script above was run on its own, one at a time; all outputs agree with `expected_output/`
(apart from the stripped `runtime` line).
