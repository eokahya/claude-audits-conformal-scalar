# Code checks

This folder holds the independent symbolic and numerical checks of the audit of Papers A (arXiv:1409.7753), B
(arXiv:1704.05880) and C (arXiv:1708.01831 = Phys. Rev. D 96, 105003) and of the Erratum (Phys. Rev. D 98, 029903(E)). The
[top-level README](../README.md) says what was audited and what was found.

There is one folder per sequential task (`T01`–`T33`) and per global test (`G01`–`G12`), plus `key_checks`, five short scripts
that reproduce the headline results in seconds. Each T or G folder matches the section of the same name in
[`../notes/notes.pdf`](../notes/notes.pdf) (source: `../notes/chapters/<id>.tex`) and one of the [docs pages](../docs/). The
scripts **check** derivations that were first done by hand in the notes. They do not replace those derivations.

- A printed target is never used as an input. Printed values sit in `printed_inputs.py` and `printed_targets.py` and are used
  only for comparison.
- In the T folders, `derived.py` recomputes the task's results. `corrected_inputs.py`, where present, holds the corrected
  outputs of earlier tasks, as recorded in the corrections ledger.
- Finding IDs (S1–S43, B1–B19, C1–C73, K1–K19) refer to the
  [complete list of findings](../docs/12-complete-list-of-findings.md).

## Start here: the five key checks

| Script | What it shows | Findings | Runtime |
|---|---|---|---|
| [`check_cc_kernel_vanishes.py`](key_checks/check_cc_kernel_vanishes.py) | Paper A's conformal–conformal 3-point kernel vanishes at $`D=4`$ for $`x\neq x'`$, so its Table IV cannot be right | S5, S1 | ~5 s |
| [`check_localization_A114.py`](key_checks/check_localization_A114.py) | the printed localization formula (A.114) = (B.147) fails the pointwise test at $`D=4`$; the corrected one passes | S4 | ~1 s |
| [`check_flat_limit.py`](key_checks/check_flat_limit.py) | the flat-space kernel is the cross term; Paper B's weight $`\tilde\kappa^2`$ is $`1/12`$ of the true $`\kappa\tilde\kappa`$; last part (post-audit): Glavan et al. Eq. (101) and Fröb's factor 12 | S26 | ~1 s |
| [`check_mode_operator.py`](key_checks/check_mode_operator.py) | the rescaled-frame mode equation has friction $`H\partial_t`$, not the printed $`3H\partial_t`$ | S39, S40 | ~1 s |
| [`check_late_time.py`](key_checks/check_late_time.py) | the corrected kernel gives a late-time source that only falls; the only $`\ln a`$ comes from the mass counterterm $`c_3`$ | S41–S43 | ~1 s |

```bash
cd code/key_checks
python3 check_cc_kernel_vanishes.py      # every script ends with ALL CHECKS PASS
```

The key checks were written after the audit, as compact re-implementations of computations done in the task folders. They add
no new result; see [`key_checks/README.md`](key_checks/README.md), which explains every output line.

## Requirements

- Python 3.10 or later, with `sympy` and `mpmath` (`pip install -r requirements.txt`). No script imports numpy or scipy, and
  no script needs network access.
- The stored outputs were produced with Python 3.13, SymPy 1.14.0 and mpmath 1.3.0 on macOS (Apple silicon). With another
  SymPy version an expression may print in a different but equivalent form. For an exact comparison use
  `pip install sympy==1.14.0 mpmath==1.3.0`.
- Do **not** use Python's isolated mode (`-I`). Many scripts import a helper module from their own folder, for example
  `engine.py`, `g04lib.py` or `canon.py`. `T17/t16ref/`, `T22/t20ref/` and `T22/t21ref/` hold unmodified copies of upstream
  code, so that those folders run on their own.
- Keep the folder layout. A few scripts read the stored outputs of sibling folders (they never write there):
  `T28/check_09_transcription.py` reads T03, T11, T23–T27, and `T29/check_09_transcription.py` reads T01, T03, T10, T25, T28.
  In the post-audit folder, `post_audit_glavan/K1_nonlocal` reads the stored output of T27, `post_audit_glavan/K3_arbiter`
  imports the engines of G02, G03, G04, G11 and T27 from their folders, `post_audit_glavan/E_evolution` imports T33, and
  `post_audit_glavan/W_writeup_checks` reads the stored output of G12.

## Run the checks: `run_all.py`

From the repository root (inside `code/`, drop the `code/` prefix):

```bash
python3 code/run_all.py --list                 # every run with its estimated runtime; runs nothing
python3 code/run_all.py --folder key_checks    # the five key checks, about 10 s
python3 code/run_all.py --folder T08           # one folder (T8 also works); repeat for several
python3 code/run_all.py --quick                # key checks + every script estimated under ~60 s: about 400 runs, 1 hour
python3 code/run_all.py                        # everything: about 430 runs, 2.5 hours, one script at a time
```

| Option | Meaning |
|---|---|
| `--list` | Print every run, the stored file it is compared with and its estimated runtime, then stop. |
| `--folder ID` | Run only folder `ID` (`key_checks`, `T08` or `T8`, `G02`, ...). Can be repeated. |
| `--quick` | Run the key checks and every script estimated at 60 s or less. The 30 longer scripts are listed [below](#long-scripts). |
| `--max-estimate S` | Skip every script estimated longer than `S` seconds. `--max-estimate 600` skips only the two scripts that take more than ten minutes. |
| `--max-load L` | Before each script, wait while the 1-minute load average is above `L` (default 8; `0` switches the check off). |
| `--timeout S` | Per-script time limit in seconds (default 3600). |
| `--keep DIR` | Also save every actual output under `DIR/<folder>/`, for inspecting a mismatch. |

What `run_all.py` does:

- **One script at a time.** Before each script it checks the 1-minute load average and waits while it is above 8. There is no
  parallel mode: the audit ran on a shared machine, and several checks need minutes of single-core SymPy time.
- **One run per stored output.** `expected_output/<stem>.txt` belongs to `<stem>.py`, run from its folder without arguments.
  Eight stored outputs belong to a script run with arguments, for example `T33/expected_output/derived_corrected_N8.txt` =
  `python3 derived.py corrected 8`. `run_all.py` uses the same arguments as the folder drivers `T31/run_all.sh` and
  `T33/run_all.py`.
- **Not run:** the helper modules (Python files without a stored output, which the scripts import) and the per-folder drivers
  described [below](#running-a-single-script-by-hand). A stored output whose script is missing counts as `ERROR`.
- **Comparison.** The script's stdout is compared with the stored file. Line endings, trailing whitespace, trailing blank lines
  and runtime reports (`runtime 12.3 s`, `[177.6 s]`) are normalized on both sides, and a `[stderr]` section that a driver
  appended to a stored file is ignored. Every number, sign and printed expression must agree exactly.
- **The stored outputs are protected.** Three scripts also write into their own `expected_output/` (`T11/compare_tables.py`,
  `T25/derived.py`, `G11/check_G11_ledger.py`). `run_all.py` keeps a copy of the folder's `expected_output/` in memory and
  restores it after each run, also after a timeout or Ctrl-C, so the repository is left as it was. If a script rewrites such a
  file with a different content, the run counts as `FAIL`.
- **Report.** One line per script as it finishes, then a pass/fail table (per script for up to 60 runs, per folder
  otherwise), then a diff for every run that failed. The exit status is 0 only if every run passed.
- Folders added later below `code/` that have an `expected_output/` are found automatically and run after G12, for example the
  post-audit comparison in [`post_audit_glavan/`](post_audit_glavan/).

**What has been run.** `run_all.py` was tested with `--list` and on `key_checks` (5 of 5 `PASS`, 20 October 2026, Python
3.13.1, SymPy 1.14.0, mpmath 1.3.0). A complete run with `run_all.py` has not been made yet. The folder READMEs record the
earlier re-runs of their scripts, folder by folder. The two scripts that take more than ten minutes, `G04/check_G04a.py` and
`T22/check_pairs.py`, were not re-run in the final repository check; their stored outputs are those of the audit run.

The runtimes are taken from the folder READMEs (for a range, the upper end) and were measured on an Apple-silicon Mac. They are
estimates; a slower machine takes longer.

## Running a single script by hand

```bash
cd code/G03                                                   # any folder
python3 check_G03a.py                                         # one script; prints its results
python3 check_G03a.py | diff - expected_output/check_G03a.txt # compare with the stored output
```

Lines that report a runtime differ from run to run; every other line should agree. Each script's docstring gives its purpose,
the equations checked, the method, the expected result and the approximate runtime. Each folder's `README.md` lists every
script with its runtime and explains the expected output, line by line where it matters.

**Most per-folder drivers overwrite the stored outputs.** 23 task folders have a driver (`run_all.py`; `run_all.sh` in T31). It
runs that folder's scripts one after the other. The G folders have none. To compare without touching anything, use the
top-level `code/run_all.py --folder <ID>`, or a driver from the first two rows below.

| Driver behaviour | Folders |
|---|---|
| Compares with `expected_output/` by default (`--write` regenerates in T15, T16, T19) | T15, T16, T19, T20 |
| Rewrites `expected_output/` by default; `--compare` compares instead | T24, T26, T27 |
| Rewrites `expected_output/` | T03, T04, T05, T09, T10, T11, T12, T13, T14, T18, T21, T29, T30, T31, T32, T33 |

## Long scripts

These 30 scripts are estimated at more than 60 s, so `--quick` skips them. Run them on their own.

| Folder | Scripts (estimated runtime) |
|---|---|
| [`T01`](T01/) | `check_vertices.py` (~3 min), `verify_independent.py` (~2–3 min), `check_curvature_bracket.py` (~2 min) |
| [`T03`](T03/) | `check_input_bracket15.py` (~2.5 min) |
| [`T04`](T04/) | `check_pointwise_dS.py` (~105 s) |
| [`T05`](T05/) | `check_74_pointwise.py` (~80 s) |
| [`T06`](T06/) | `compare_tables.py` (~2–3 min), `check_exact.py` (~2 min), `verify_algebraic.py` (~1.5 min), `check_printed_table.py` (~90 s) |
| [`T08`](T08/) | `check_totals.py` (~130 s) |
| [`T11`](T11/) | `check_error_mechanism.py` (~2 min) |
| [`T16`](T16/) | `check_pointwise.py` (~90 s), `check_canonical.py` (~70 s) |
| [`T17`](T17/) | `check_totals.py` (~3 min), `check_D4_direct.py` (~30 s – 3 min), `check_numeric.py` (~35 s – 2 min) |
| [`T22`](T22/) | **`check_pairs.py` (~12 min)**, `compare_seq.py` (~4.5 min), `check_totals.py` (~3.5 min), `check_independent.py` (~2 min), `derived.py` (~80 s) |
| [`T23`](T23/) | `check_independent.py` (~2 min) |
| [`T24`](T24/) | `check_pointwise_tableVI.py` (~70 s) |
| [`T26`](T26/) | `check_03_coords.py` (~75 s) |
| [`T28`](T28/) | `check_07_vertex_couplings.py` (~70 s) |
| [`G02`](G02/) | `check_G02_tableIV.py` (~2 min) |
| [`G04`](G04/) | **`check_G04a.py` (~16 min)** |
| [`G05`](G05/) | `check_G05_collect.py` (~70 s) |
| [`G08`](G08/) | `check_G08_sector.py` (~3.5 min) |

The two scripts in bold take more than ten minutes and were not re-run in the final repository check.

## The folders

"Quick check" names a short script that gives the folder's main verdict. "Total" is the estimated time for the whole folder,
one script after the other (the sum of the per-script estimates that `run_all.py --list` prints).

### Key checks

| Folder | What it checks | Total |
|---|---|---|
| [`key_checks`](key_checks/) | The headline results in five short, commented scripts (table above): the vanishing CC–CC kernel, the localization formula, the flat-space limit and the cross coupling, the mode operator, the late-time source | ~10 s |

### Sequential tasks T01–T33

| Folder | Docs | What it checks | Quick check | Total |
|---|---|---|---|---|
| [`T01`](T01/) | [01](../docs/01-foundations.md) | Exact O(κ²) curvature from jets; A (12)/(15) brackets (C1); the Weyl identity with its total derivative; the vertices A (22), (28), B (14), with κ̃ and κ; diagram definitions in a finite-dimensional model; the frame map M² = (aa′)^{D/2−1}M̃² | `check_seq_T01.py` (~1 s) | ~8.5 min |
| [`T02`](T02/) | [01](../docs/01-foundations.md) | Graviton propagator series and tensor algebra (= KW07), the rescaled conformal propagator, δ rules | `check_seq.py` (2 s) | ~40 s |
| [`T03`](T03/) | [02](../docs/02-paper-A-4pt-and-setup.md) | Coincidence limits A (52)–(58), exact in D; the conformal 4-point part A (59); the derivative placements of A (21) (C8); the frame dependence of the kinetic/conformal split (C12) | `seq_check.py` (~1 s) | ~4 min |
| [`T04`](T04/) | [02](../docs/02-paper-A-4pt-and-setup.md) | Normalization of the CC–CC 3-point part (−4κ̃², S1), its sign and contraction; the contraction components of A (67) (C13); pointwise de Sitter checks | `check_seq_T04.py` (~2 s) | ~2.5 min |
| [`T05`](T05/) | [03](../docs/03-paper-A-derivative-extraction.md) | Derivative-extraction identities A (68)–(79), Table V, the external operators (C14–C17) | `check_seq_distributional.py` (<2 s) | ~2 min |
| [`T06`](T06/) | [03](../docs/03-paper-A-derivative-extraction.md) | Identity Table VI, exactly and for generic powers (C18–C20) | `seq_check.py` (~5 s) | ~9.5 min |
| [`T07`](T07/) | [03](../docs/03-paper-A-derivative-extraction.md) | Identity Tables VII and VIII, symbolic D; the ε1 sign error (S3) and its propagation into Tables XVI and II | `check_symbolic.py` (~5 s) | ~35 s |
| [`T08`](T08/) | [03](../docs/03-paper-A-derivative-extraction.md) | Coefficient functions and Totals of Tables IX–XIX; the dropped D = 4 logarithms; ⟨R1R1′⟩ = 0 at D = 4 (S5) | `check_RR_D4.py` (~2 s), `check_D4_endtoend.py` (~3 s) | ~5.5 min |
| [`T09`](T09/) | [04](../docs/04-localization-and-counterterms.md) | Localization identities A (105)–(116) = B (138)–(150); pointwise D = 4 test of the (1/y)^D formula (S4); C3 | `check_04_pointwise_D4.py` (~1 s) | ~50 s |
| [`T10`](T10/) | [04](../docs/04-localization-and-counterterms.md) | Background invariants, counterterm vertices and the allowed local structures; the c2 vertex H²∂² (S2); the c1 vertex (B1); K5, K6 | `check_05_allowed_structures.py` (~8 s) | ~1.5 min |
| [`T11`](T11/) | [05](../docs/05-paper-A-results.md) | Paper A Tables I–III and d1–d4: operator identities, the γ2 entry and the 9/40 term (S6), d3 without a pole (B9), the Table IV sign convention (C25) | `check_symmetry.py` (30 s) | ~4 min |
| [`T12`](T12/) | [05](../docs/05-paper-A-results.md) | Table IV exactly in (y, u) and in coordinates; the direct D = 4 bracket by independent routes; the assembly of A (129) (S5, decisive test) | `check_07_direct_D4_bracket.py` (~20 s) | ~2 min |
| [`T13`](T13/) | [06](../docs/06-paper-B-kinetic.md) | Kinetic 4-point part B (17), (49)–(57): vertex, coincidence limits, contractions, identity (54), the chain to (57) and its symmetry (S7–S9, B2–B5) | `check_10_sequential.py` (~3 s) | ~40 s |
| [`T14`](T14/) | [06](../docs/06-paper-B-kinetic.md) | Kinetic 3-point setup and local parts, B (22), (61)–(67); δ content (B6) | `check_05_sequential.py` (~3 s) | ~55 s |
| [`T15`](T15/) | [06](../docs/06-paper-B-kinetic.md) | Kinetic logarithm terms B (68)–(75) and Table I, pointwise and with test functions (S10, S11) | `check_pointwise.py` (~10 s) | ~25 s |
| [`T16`](T16/) | [06](../docs/06-paper-B-kinetic.md) | Kinetic normal parts: rows of Tables XI–XX against brute force (S12–S14, B7) | `check_canonical.py` (~70 s) | ~3 min |
| [`T17`](T17/) | [06](../docs/06-paper-B-kinetic.md) | Kinetic Totals of Tables XI–XX; which rows the printed Totals come from; representation-independent D = 4 test (S15–S19) | `compare_seq.py` (~17 s) | ~11.5 min |
| [`T18`](T18/) | [07](../docs/07-paper-B-cross.md) | Cross terms: Euler–Lagrange vertices, the coupling κ (S26), contractions, Weyl mode, hidden δ sources (C50) | `check_vertices_EL.py` (~5 s) | ~40 s |
| [`T19`](T19/) | [07](../docs/07-paper-B-cross.md) | Cross logarithm terms B (110)–(112) and Table II, pointwise and with test functions (S27, S28, B8) | `check_pointwise.py` (~2 s) | ~15 s |
| [`T20`](T20/) | [07](../docs/07-paper-B-cross.md) | Cross identity (121), worked example, rows (1A), (2A), (7A), (B), exactly and pointwise (S29, S30) | `check_rows_pointwise.py` (~15 s) | ~1.2 min |
| [`T21`](T21/) | [07](../docs/07-paper-B-cross.md) | Cross rows (3A)/(3C), (4A)/(4C): derived against brute force; free fit of the printed coefficients (S31, S32) | `check_derived.py` (~10 s) | ~2 min |
| [`T22`](T22/) | [07](../docs/07-paper-B-cross.md) | Cross Totals of Tables XXI–XXXI for all row sets; canonical form; the spurious y⁻⁵ term (S33–S35) | `check_canon.py` (~30 s) | ~27 min |
| [`T23`](T23/) | [08](../docs/08-paper-B-renormalization.md) | Kinetic local terms, Tables III–V, kinetic d1–d5, Laurent expansions (S20, B10–B13) | `compare_seq.py` (~15 s) | ~3 min |
| [`T24`](T24/) | [08](../docs/08-paper-B-renormalization.md) | Kinetic Table VI: pointwise against the direct D = 4 kernel, dropped logarithms, localization (S21–S25) | `check_direct_D4.py` (~10 s) | ~2 min |
| [`T25`](T25/) | [08](../docs/08-paper-B-renormalization.md) | Cross local terms, Tables VII–IX, cross d1–d5, flat limit, symmetry (B14–B16, C57–C60) | `check_tables_vs_printed.py` (~20 s) | ~3 min |
| [`T26`](T26/) | [08](../docs/08-paper-B-renormalization.md) | Cross Table X: diagnosis, direct kernel, dropped logarithm, corrected table (S36, S37) | `check_06_direct_kernel.py` (~2 s) | ~3 min |
| [`T27`](T27/) | [08](../docs/08-paper-B-renormalization.md) | Total regulated and renormalized result B (165)–(174): sums, Laurent forms, the Table X weight (S38), the corrected nonlocal total | `check_10_nonlocal_total.py` (~6 s) | ~40 s |
| [`T28`](T28/) | [09](../docs/09-paper-C-mode-equation.md) | Paper C input: d1–d5, Erratum items 1 and 3, renormalization, vertex couplings, the canonical nonlocal kernel | `check_04_renormalization.py` (~9 s) | ~3 min |
| [`T29`](T29/) | [09](../docs/09-paper-C-mode-equation.md) | Schwinger–Keldysh rules, the mode operator (S39), late-time particular solutions (S40), the local source of C (44) (B19); numerical ODE check | `check_mode_equation.py` (~1 s) | ~50 s |
| [`T30`](T30/) | [10](../docs/10-paper-C-late-time.md) | Key integrals of C Tables IV–VII and Appendix C, symbolically and numerically (C64–C67) | `numcheck.py` (~6 s) | ~20 s |
| [`T31`](T31/) | [10](../docs/10-paper-C-late-time.md) | C Tables VIII–X and Appendix E: rows, variants, tails, captions, corrected inputs (S41, S42, Erratum item 4) | `check_rows.py` (~1.5 s) | ~1.5 min |
| [`T32`](T32/) | [10](../docs/10-paper-C-late-time.md) | C (56), (58), (59): the sign chain (T32-1), the late-time rules, Erratum item 2, the minimally coupled C (59), the claims of C | `check_56_58.py` (~2 s) | ~35 s |
| [`T33`](T33/) | [10](../docs/10-paper-C-late-time.md) | Validity of the simplification (54) with full k dependence: flat representation, representation independence, k-expansion engine, quadrature | `check_rep_independence.py` (~45 s) | ~5.5 min |

### Global tests G01–G12

All twelve are described on [docs page 11](../docs/11-global-tests.md).

| Folder | What it checks | Scripts (runtime) | Total |
|---|---|---|---|
| [`G01`](G01/) | Paper A's operator decomposition, from A (26) to Tables IX–XIX, pointwise at D = 4, 5 with generic powers | `check_engine.py` (~3 s), `check_G01.py` (~5 s) | ~8 s |
| [`G02`](G02/) | Table IV at D = 4 against the definition with the Euler–Lagrange vertex, in exact rationals: the kernel and the corrected Table IV vanish, the printed one does not | `check_engine.py` (~35 s), `check_G02_direct.py` (~3 s), `check_G02_tableIV.py` (~2 min) | ~2.5 min |
| [`G03`](G03/) | Paper B kinetic part: Tables XI–XX against brute force, Table VI against the direct D = 4 kernel | `check_engine.py` (~10 s), `check_G03a.py` (~2 s), `check_G03b.py` (~2 s) | ~15 s |
| [`G04`](G04/) | Paper B cross part: Tables XXI–XXXI (24 cases × 4 row versions), Table X and Table II against the direct kernel | `check_engine.py` (~15 s), `check_G04a.py` (**~16 min**), `check_G04b.py` (~4 s) | ~16 min |
| [`G05`](G05/) | Divergences and counterterms: allowed span, kinetic constant parts and logs, global collection of all local terms, printed and corrected | `check_G05_basis.py` (~3 s), `check_G05_kinetic.py` (~5 s), `check_G05_collect.py` (~70 s) | ~1.5 min |
| [`G06`](G06/) | Flat-space limit, computed independently; H⁰ parts of the tables; cross normalization; y-calculus | `check_G06a_flat.py` (~16 s), `check_G06b_tables.py` (~11 s), `check_G06c_ycalc.py` (~32 s) | ~1 min |
| [`G07`](G07/) | Weyl-mode and gauge Ward identities of the three 3-point parts and the 4-point vertex, symbolic in D | `check_G07_formal.py` (~7 s), `check_G07_pointwise.py` (~25 s), `check_G07_vertices.py` (~7 s), `check_G07_fourpoint.py` (~1 s) | ~40 s |
| [`G08`](G08/) | The ln(aa′) sector of the complete self-mass, exact in D and pointwise; printed local terms and tables against direct | `check_G08_vertex.py` (~8 s), `check_G08_sector.py` (~3.5 min), `check_G08_pointwise.py` (~2 s), `check_G08_testfunction.py` (~20 s), `check_G08_printed.py` (~1 s) | ~4 min |
| [`G09`](G09/) | Contact terms hidden in the external operators of A Table IV, B Tables VI and X | `check_G09_engine.py` (~25 s), `check_G09_tables.py` (~2 s), `check_G09_content.py` (~3 s), `check_G09_rows.py` (~8 s) | ~40 s |
| [`G10`](G10/) | An independent exact late-time engine for C Tables IV–X, the Totals and C (56) | `check_G10a_keyintegrals.py` (~5 s), `check_G10b_resulttables.py` (~1 s), `check_G10c_totals_56.py` (~1 min) | ~1 min |
| [`G11`](G11/) | Sign and normalization ledger of 59 printed objects; direct kernels; unique weight fit | `check_G11_direct.py` (~1 s), `check_G11_assemblies.py` (~1 s), `check_G11_ledger.py` (~2 s) | ~4 s |
| [`G12`](G12/) | Propagation to the late-time mode function: local chain with the exact Hankel mode, exact-in-k source, end-to-end ODE solution, the printed Erratum values | `check_G12a_chain_local.py` (~2 s), `check_G12b_fullk_source.py` (~45 s), `check_G12c_endtoend.py` (~12 s), `check_G12d_printed_erratum.py` (~1 s) | ~1 min |

### Added after the audit

[`post_audit_glavan/`](post_audit_glavan/) holds the comparison with the full de Sitter result of Glavan, Miao, Prokopec and
Woodard, Phys. Rev. D 101, 106016 (2020), Eq. (115), in five subfolders, each with its own README, and an
[overview README](post_audit_glavan/README.md): `K1_nonlocal`, `K2_local` and `K3_arbiter` (the self-mass), `E_evolution` (the
late-time mode function for Paper C, for (115) and for the audit, with a figure) and `W_writeup_checks` (one check made for
the write-up). It was written after the audit was finished, at the author's request; the paper was not used during the audit,
and nothing in the audit was changed because of the comparison. Its 16 scripts take about 3 min
(`python3 code/run_all.py --folder post_audit_glavan`) and reproduced their stored outputs on 20 October 2026;
`E_evolution/make_figure.py` also needs `matplotlib` and rewrites the figure files in its folder. See
[docs page 13](../docs/13-post-audit-comparison-with-Frob-and-Glavan.md) for the provenance and the timeline, and
[docs page 14](../docs/14-post-audit-comparison-mode-evolution-Glavan.md) for the full write-up.

## Conventions used in the outputs

- **Conventions.** Each script states its sign, frame and unit conventions in its docstring. The corrected results use those of
  the [complete list of findings](../docs/12-complete-list-of-findings.md#conventions): rescaled frame, definition sign of
  $`-i\tilde M^2`$, $`\kappa^2=16\pi G`$.
- **"Expected" means "recorded".** A stored output is what the script printed; it is not a target. Many outputs deliberately
  report that a *printed* equation fails, for example `printed (114)=(147) -> (1/y)^4: False` in `T09/check_04_pointwise_D4.py`,
  or `PASS  [S4] the printed (A.114) = (B.147) FAILS: ...` in the key checks (there, `PASS` means that the audit's claim was
  reproduced). The folder README explains each such line.
- **Sample points.** The pointwise checks use fixed rational points or fixed seeds, so their output is reproducible. They are
  checks at sample points (typically three spacelike and one timelike point, in exact rational arithmetic or with 30 or more
  digits), not symbolic identities.

## Provenance

- The scripts of the T and G folders are those run during the audit: the first drafts, the sequential pass with the corrected
  inputs of the ledger, and the global tests. Each has a docstring with its purpose, the equations checked, the method, the
  expected result and the runtime. The folder READMEs list which scripts were added or re-run in the sequential pass.
- The key checks and the post-audit comparison were written after the audit (see above).
- The scripts write nothing outside their own folder. The per-folder drivers write only to their folder's `expected_output/`,
  and `code/run_all.py` restores whatever a script writes there.
