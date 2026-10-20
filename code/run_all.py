#!/usr/bin/env python3
"""Run the code checks of this repository one at a time and compare each output with the stored one.

What it does
    For every folder (first ``key_checks``, then the sequential tasks ``T01``-``T33``, then the global tests
    ``G01``-``G12``) and for every stored output ``<folder>/expected_output/<name>.txt`` it

    1. checks the 1-minute load average of the machine and, if it is above 8 (``--max-load``), waits until
       it drops;
    2. runs the script that produced the stored output from inside its folder
       (``cd <folder> && python3 <script>.py [args]``), with the interpreter that runs this file;
    3. compares what the script prints on stdout with the stored output;
    4. prints PASS, FAIL, ERROR or TIMEOUT for the script, and a pass/fail table at the end.

    The scripts run strictly one after the other. There is deliberately no parallel mode: the audit was run
    on a shared machine, and several checks need minutes of single-core SymPy time.

Which scripts are run
    * One run per stored output. Normally ``expected_output/<stem>.txt`` belongs to ``<stem>.py`` run without
      arguments. Eight stored outputs of T31 and T33 belong to a script run with arguments; for example
      ``T33/expected_output/derived_corrected_N8.txt`` is ``python3 derived.py corrected 8``. They are listed in
      ``ARGS`` below, exactly as in the folder drivers ``T31/run_all.sh`` and ``T33/run_all.py``.
    * Python files without a stored output are helper modules (engines, libraries, data) that the scripts
      import. They are not run.
    * The per-folder drivers (``run_all.py`` in 22 task folders, ``run_all.sh`` in T31) are never run. Most of
      them overwrite ``expected_output/``.
    * A stored output whose script is missing is reported as ERROR, so that no stored output is skipped
      silently.
    * Any other folder below ``code/`` (at most two levels deep) that has an ``expected_output/`` is run after
      G12, in the same way.

How the outputs are compared
    Line endings, trailing whitespace and trailing blank lines are normalized. Lines that report nothing but
    a runtime (``runtime 12.3 s``, ``[177.6 s]``, ``(t = 1 s)``) are dropped, and runtimes inside a line are
    masked, on both sides. A ``[stderr]`` or ``STDERR:`` section that a folder driver appended to a stored file
    is not compared. Everything else must agree exactly: every number, sign and printed expression. The
    stored outputs were produced with Python 3.13, SymPy 1.14.0 and mpmath 1.3.0. With another SymPy version
    an expression may print in a different but equivalent form; that shows up as FAIL, with a diff.

The stored outputs are protected
    A few scripts also write files into their own ``expected_output/`` (``T11/compare_tables.py``,
    ``T25/derived.py``, ``G11/check_G11_ledger.py``). Before each run the folder's ``expected_output/`` is copied
    into memory; after the run every changed file is restored and every new file is removed, so this script
    leaves the repository as it found it. If a script rewrites one of these files with a different content,
    the run counts as FAIL.

Usage (from the repository root; inside ``code/`` drop the ``code/`` prefix)
    python3 code/run_all.py --list                  # what would run, with estimated runtimes; runs nothing
    python3 code/run_all.py --folder key_checks     # the five key checks, about 10 s
    python3 code/run_all.py --quick                 # key checks + every script estimated under ~60 s
    python3 code/run_all.py --folder T08 --folder G02   # chosen folders (T8 and g2 work too)
    python3 code/run_all.py                         # everything, about 2.5 hours

Other options
    --max-estimate S   skip every script whose estimated runtime is above S seconds (--quick means 60)
    --max-load L       wait before a script while the 1-minute load average is above L (default 8; 0: never)
    --timeout S        per-script time limit in seconds (default 3600)
    --keep DIR         also save every actual output under DIR/<folder>/

The exit status is 0 if every script that was run passed, and 1 otherwise.
"""
from __future__ import annotations

import argparse
import difflib
import os
import re
import subprocess
import sys
import time
from dataclasses import dataclass, field
from pathlib import Path

CODE_DIR = Path(__file__).resolve().parent

# The folders in the order of the audit: key checks, sequential tasks, global tests.
MAIN_FOLDERS = ["key_checks"] + [f"T{i:02d}" for i in range(1, 34)] + [f"G{i:02d}" for i in range(1, 13)]

# Stored outputs produced by a script run with arguments (from T31/run_all.sh and T33/run_all.py).
ARGS: dict[str, tuple[str, list[str]]] = {
    "T31/derived_corrected.txt": ("derived.py", ["corrected"]),
    "T33/check_rep_independence.txt": ("check_rep_independence.py", ["8"]),
    "T33/derived_N6.txt": ("derived.py", ["6"]),
    "T33/derived_N8.txt": ("derived.py", ["8"]),
    "T33/derived_corrected_N8.txt": ("derived.py", ["corrected", "8"]),
    "T33/flat_rep.txt": ("flat_rep.py", ["8"]),
    "T33/kexp_cc_N6.txt": ("kexp_cc.py", ["6"]),
    "T33/mechanisms_corrected.txt": ("mechanisms.py", ["corrected"]),
}

# Per-folder drivers. They are never run: most of them rewrite expected_output/.
DRIVERS = {"run_all.py", "run_all.sh"}

# Approximate runtime in seconds of each stored output's script on an Apple-silicon Mac, taken from the
# folder READMEs (for a range such as "~30 s - 3 min" the upper end). Used by --list, --quick and
# --max-estimate. A script that is not listed gets the runtime stated in its docstring, or 10 s.
RUNTIME: dict[str, dict[str, float]] = {
    "key_checks": {"check_cc_kernel_vanishes": 5, "check_flat_limit": 1, "check_late_time": 1,
                   "check_localization_A114": 1, "check_mode_operator": 1},
    "T01": {"check_curvature_bracket": 120, "check_definitions": 1, "check_frame_map": 10, "check_seq_T01": 1,
            "check_vertices": 180, "check_weyl_identity": 10, "derived": 2, "printed_inputs": 1,
            "verify_independent": 180},
    "T02": {"check_delta": 14, "check_rescaled": 1, "check_seq": 2, "check_series": 3, "check_tensor": 13,
            "check_verifier": 3, "derived": 2, "printed_inputs": 1},
    "T03": {"check_coincidence_explicit": 6, "check_coincidence_hypergeometric": 2, "check_components": 6,
            "check_input_bracket15": 150, "check_terms_21_vs_15": 20, "derived": 20, "printed_inputs": 1,
            "printed_targets": 1, "seq_check": 1, "tensor_engine": 1, "verify_coincidence": 3,
            "verify_jet_wick": 25},
    "T04": {"check_contraction_components": 17, "check_flat": 6, "check_klog_contact": 1,
            "check_normalization_toy": 4, "check_pointwise_dS": 105, "check_seq_T04": 2,
            "check_verifier_independent": 5, "derived": 1, "printed_inputs": 1},
    "T05": {"check_74_constants": 5, "check_74_pointwise": 80, "check_75_78_symbolicD": 1, "check_box_footnote": 1,
            "check_reused_identities": 5, "check_seq_distributional": 2, "check_totals_leading": 10, "derived": 1,
            "printed_inputs": 1, "verify_74_abstract": 3, "verify_exponential_numdiff": 20},
    "T06": {"check_derived_table": 45, "check_exact": 120, "check_printed_table": 90, "check_steps": 20,
            "compare_tables": 180, "derived": 1, "printed_inputs": 1, "seq_check": 5, "verify_algebraic": 90,
            "verify_nonpower": 15, "verify_quasipoly": 5},
    "T07": {"check_coords": 15, "check_inputs": 5, "check_symbolic": 5, "derived": 5, "propagation_leading": 2,
            "propagation_tableII": 1, "propagation_xvi": 2},
    "T08": {"check_D4_direct": 17, "check_D4_endtoend": 3, "check_RR_D4": 2, "check_flat": 5,
            "check_global_sum": 50, "check_identity_tables": 20, "check_leading_sympy": 20, "check_lhs_Ddep": 40,
            "check_totals": 130, "derived": 6, "seq_check": 25},
    "T09": {"check_01_box_on_y": 1, "check_02_extraction": 1, "check_03_powers": 1, "check_04_pointwise_D4": 1,
            "check_05_flat_analogue": 1, "check_06_move_a": 2, "check_07_independent": 6, "check_08_sphere": 35,
            "check_09_seq_recheck": 1, "derived": 1, "printed_inputs": 1},
    "T10": {"check_01_background_invariants": 3, "check_02_rescaled_invariants": 15, "check_03_vertices": 8,
            "check_04_completeness_CC": 15, "check_05_allowed_structures": 8, "check_06_sign_and_bookkeeping": 5,
            "check_07_consequences": 6, "check_08_flat_limit": 5, "check_09_input_variants": 11,
            "check_10_sequential": 3, "derived": 7, "printed_inputs": 1, "printed_targets": 1},
    "T11": {"check_bracket_D4": 10, "check_error_mechanism": 120, "check_flat_limit": 2,
            "check_localization_inputs": 1, "check_numeric_distribution": 45, "check_operator_identities": 6,
            "check_symmetry": 30, "check_table_IV_sign": 1, "compare_tables": 9, "derived": 9, "printed_inputs": 1,
            "seq_check": 8, "variants": 12},
    "T12": {"check_01_localization_D4": 1, "check_02_tableIV_exact_yu": 10, "check_02_tableIV_y_identities": 1,
            "check_03_tableIV_coords": 30, "check_04_alpha_example": 1, "check_05_eq129_assembly": 5,
            "check_06_attribution": 15, "check_07_direct_D4_bracket": 20, "check_08_independent_jets": 25,
            "check_09_independent_bracket_cartesian": 4, "corrected_inputs": 1, "derived": 3, "printed_inputs": 1},
    "T13": {"check_01_vertex_17": 3, "check_02_coincidence": 1, "check_03_contractions": 2,
            "check_04_kernel_components": 1, "check_05_identity_54": 1, "check_06_chain_57": 2,
            "check_07_symmetry": 2, "check_08_kw07": 1, "check_09_reconstruction": 1, "check_10_sequential": 3,
            "compare_targets": 7, "derived": 6, "printed_inputs": 1, "printed_targets": 1, "verify_independent": 6},
    "T14": {"check_01_vertex_22": 30, "check_02_contraction_62": 4, "check_03_local_delta": 1,
            "check_04_local_engine": 4, "check_05_sequential": 3, "check_06_delta_content_all_terms": 3,
            "compare_targets": 4, "derived": 2, "printed_inputs": 1, "printed_targets": 1},
    "T15": {"check_73_74": 3, "check_diagnosis": 5, "check_generic_identity": 2, "check_kinetic_log_total": 1,
            "check_local_testfunction": 1, "check_pointwise": 10, "derived": 2, "printed_inputs": 1},
    "T16": {"bruteforce": 5, "check_canonical": 70, "check_delta_content": 5, "check_identities": 7,
            "check_pointwise": 90, "derived": 2, "diag_term2": 10, "opmaps": 1, "powcalc": 1, "printed_inputs": 3},
    "T17": {"check_D4_direct": 180, "check_D4_seq": 17, "check_canon_D4": 15, "check_finite_prescriptions": 5,
            "check_independent": 50, "check_numeric": 120, "check_port": 18, "check_subleading_fit": 10,
            "check_totals": 180, "compare_seq": 17, "derived": 55, "diagnose_groups": 20, "printed_inputs": 1},
    "T18": {"check_contractions": 18, "check_gateaux_lattice": 2, "check_local": 3, "check_seq2_delta_sources": 1,
            "check_seq_hidden_delta": 3, "check_vertices_EL": 5, "check_weyl_mode": 2, "derived": 5,
            "printed_inputs": 1, "printed_targets": 1},
    "T19": {"check_diagnosis": 1, "check_generic_identity": 1, "check_identities": 4, "check_local_testfunction": 6,
            "check_pointwise": 2, "derived": 1, "printed_inputs": 1, "seq_check": 1},
    "T20": {"check_2A_relations": 3, "check_exact_P": 20, "check_identities": 2, "check_operators": 2,
            "check_rows_pointwise": 15, "check_worked_example": 3, "derived": 7, "diag_B_root": 20,
            "printed_inputs": 1},
    "T21": {"check_delta": 2, "check_derived": 10, "check_freefit": 55, "check_identities": 20, "check_printed": 15,
            "compare_rows": 2, "correction": 7, "derived": 2, "diag_root": 8, "printed_inputs": 1,
            "printed_targets": 1},
    "T22": {"check_canon": 30, "check_hand": 1, "check_hand_seq": 60, "check_independent": 120, "check_pairs": 720,
            "check_port_T21": 60, "check_totals": 210, "check_transcriptions": 60, "compare_seq": 270, "derived": 80,
            "export_upstream": 10, "printed_inputs": 1},
    "T23": {"check_identities": 1, "check_independent": 120, "check_laurent": 5, "check_shift": 4, "check_slot": 5,
            "check_symmetry": 15, "compare_seq": 15, "corrected_inputs": 1, "derived": 6, "printed_inputs": 1,
            "printed_targets": 1, "variant_inputs": 1},
    "T24": {"check_beta2_local_diagnostic": 2, "check_diagnosis": 10, "check_direct_D4": 10,
            "check_dropped_logs_exactD": 25, "check_localization": 5, "check_pointwise_tableVI": 70,
            "corrected_inputs": 1, "derived": 5, "printed_inputs": 1, "printed_targets": 1},
    "T25": {"check_flat_limit": 25, "check_hidden_delta": 1, "check_identities": 2, "check_inputs": 1,
            "check_laurent": 20, "check_operator_on_delta": 35, "check_symmetry": 40, "check_tables_vs_printed": 20,
            "corrected_inputs": 1, "derived": 40, "printed_inputs": 1, "printed_targets": 1, "t25lib": 1},
    "T26": {"check_01_localization": 2, "check_02_family_identity": 1, "check_03_coords": 75, "check_04_eq158": 1,
            "check_05_diagnosis": 1, "check_06_direct_kernel": 2, "check_07_dropped_log_exactD": 60,
            "check_08_corrected_tableX": 7, "check_09_rows_explicit": 20, "corrected_inputs": 1, "derived": 1,
            "printed_inputs": 1},
    "T27": {"check_01_sums_and_brackets": 1, "check_02_laurent_both_forms": 7, "check_03_numeric_mpmath": 5,
            "check_04_counterterms_symmetry": 2, "check_05_d5_d1_kinematic": 3, "check_06_tableX_weight": 1,
            "check_07_discussion": 1, "check_08_inputs_vs_tables": 1, "check_09_corrected_totals": 3,
            "check_10_nonlocal_total": 6, "check_11_transcription": 1, "corrected_inputs": 1, "derived": 5,
            "printed_inputs": 1, "printed_targets": 1},
    "T28": {"check_01_laurent_inputs": 8, "check_02_combination_scan": 20, "check_03_forensics": 4,
            "check_04_renormalization": 9, "check_05_finite_local": 1, "check_06_tables": 1,
            "check_07_vertex_couplings": 70, "check_08_sequential": 25, "check_09_transcription": 1,
            "check_10_nonlocal_canonical": 6, "corrected_inputs": 1, "derived": 35},
    "T29": {"check_08_sequential": 5, "check_09_transcription": 1, "check_input_variants": 2,
            "check_local_source": 20, "check_massive_exact": 1, "check_mode_equation": 1, "check_ode_numeric": 7,
            "check_particular_symbolic": 1, "check_sk_rules": 2, "compare": 2, "corrected_inputs": 1, "derived": 7,
            "printed_inputs": 1},
    "T30": {"check_appC": 2, "check_corrected_sources": 2, "check_identities": 2, "check_propagation": 3,
            "check_sk_diff": 2, "derived": 1, "numcheck": 6, "printed_inputs": 1, "tables": 2},
    "T31": {"check_captions": 1, "check_corrected": 3, "check_corrected_inputs": 2, "check_corrected_numeric": 50,
            "check_engine": 3, "check_identities": 1, "check_numeric_rows": 10, "check_pairing": 2, "check_rows": 2,
            "check_tails": 1, "check_variants": 1, "corrected_inputs": 1, "derived": 1, "derived_corrected": 2,
            "printed_inputs": 1, "printed_targets": 1},
    "T32": {"check_56_58": 2, "check_claims": 1, "check_corrected": 2, "check_mmc_59": 1, "check_ode_numeric": 20,
            "check_operator": 1, "check_rules": 1, "check_sign_chain": 1, "check_totals_inputs": 1,
            "corrected_inputs": 1, "derived": 1, "inputs_variants": 1, "printed_inputs": 1},
    "T33": {"check_blocks_quadrature": 11, "check_corrected_inputs": 2, "check_flat_numeric": 48,
            "check_kw08_regression": 4, "check_leading_closed_form": 46, "check_printed_polynomial": 1,
            "check_rep_independence": 45, "compare_k0_with_printed": 1, "corrected_inputs": 1, "derived_N6": 25,
            "derived_N8": 40, "derived_corrected_N8": 44, "flat_rep": 10, "kexp_cc_N6": 15, "mechanisms": 11,
            "mechanisms_corrected": 22, "printed_inputs": 1},
    "G01": {"check_G01": 5, "check_engine": 3},
    "G02": {"check_G02_direct": 3, "check_G02_tableIV": 120, "check_engine": 35},
    "G03": {"check_G03a": 2, "check_G03b": 2, "check_engine": 10},
    "G04": {"check_G04a": 960, "check_G04b": 4, "check_engine": 15},
    "G05": {"check_G05_basis": 3, "check_G05_collect": 70, "check_G05_kinetic": 5},
    "G06": {"check_G06a_flat": 16, "check_G06b_tables": 11, "check_G06c_ycalc": 32},
    "G07": {"check_G07_formal": 7, "check_G07_fourpoint": 1, "check_G07_pointwise": 25, "check_G07_vertices": 7},
    "G08": {"check_G08_pointwise": 2, "check_G08_printed": 1, "check_G08_sector": 210, "check_G08_testfunction": 20,
            "check_G08_vertex": 8},
    "G09": {"check_G09_content": 3, "check_G09_engine": 25, "check_G09_rows": 8, "check_G09_tables": 2},
    "G10": {"check_G10a_keyintegrals": 5, "check_G10b_resulttables": 1, "check_G10c_totals_56": 60},
    "G11": {"check_G11_assemblies": 1, "check_G11_direct": 1, "check_G11_ledger": 2},
    "G12": {"check_G12a_chain_local": 2, "check_G12b_fullk_source": 45, "check_G12c_endtoend": 12,
            "check_G12d_printed_erratum": 1},
    # post-audit comparison (written after the audit; see post_audit_glavan/README.md)
    "post_audit_glavan/K1_nonlocal": {"check_K1a_symbolic": 30, "check_K1b_numeric": 3},
    "post_audit_glavan/K2_local": {"check_K2a_counterterms": 2, "check_K2b_poles": 1, "check_K2c_ln_mechanism": 35,
                                   "check_K2d_nonlocal_xneqx": 50, "check_K2e_dilatation": 1, "check_K2f_structure": 1,
                                   "check_K2g_late_time": 1},
    "post_audit_glavan/K3_arbiter": {"check_K3_arbiter": 15, "check_K3_glavan115": 6},
}
QUICK_LIMIT = 60.0      # --quick: key checks + every script estimated at most this long (seconds)
DEFAULT_RUNTIME = 10.0  # a script that is neither listed above nor states its runtime in its docstring

# --- comparison ----------------------------------------------------------------------------------------------
_UNIT = r"(?:ms|s|sec|secs|seconds|min|mins|minutes)"
_NUM = r"~?\d+(?:\.\d+)?"
TIMING_ONLY = [  # whole lines that report nothing but a runtime; dropped on both sides
    re.compile(r"^[\[(]?\s*(?:total\s+)?(?:runtime|elapsed(?:\s+time)?|wall(?:[\s-]*clock)?(?:\s+time)?|"
               r"cpu\s+time|time\s+taken|took)\s*[:=]?\s*" + _NUM + r"\s*" + _UNIT + r"\.?\s*[\])]?$", re.I),
    re.compile(r"^\[\s*" + _NUM + r"\s*s\s*\]$"),
    re.compile(r"^\(\s*t\s*=\s*" + _NUM + r"\s*s\s*\)$"),
    re.compile(r"^\[(?:assembled|done|finished)\s+in\s+" + _NUM + r"\s*s\]$", re.I),
]
TIMING_INLINE = [  # runtimes inside a line; masked on both sides
    (re.compile(r"\b(runtime|elapsed|took|assembled in|done in|finished in)(\s*[:=]?\s*)" + _NUM + r"\s*"
                + _UNIT + r"\b", re.I), r"\1\2<time>"),
    (re.compile(r"\[\s*" + _NUM + r"\s*s\s*\]"), "[<time>]"),
    (re.compile(r"\(\s*t\s*=\s*" + _NUM + r"\s*s\s*\)"), "(t = <time>)"),
    (re.compile(r"\((Part\s+\w+):\s*" + _NUM + r"\s*s\)"), r"(\1: <time>)"),
]
STDERR_MARKER = re.compile(r"^(\[stderr\]|STDERR:)\s*$")


def normalize(text: str, stored: bool = False) -> list[str]:
    """The lines that are compared: see 'How the outputs are compared' in the docstring."""
    lines = text.replace("\r\n", "\n").replace("\r", "\n").split("\n")
    if stored:  # a folder driver may have appended the script's stderr after a marker line
        for i, ln in enumerate(lines):
            if STDERR_MARKER.match(ln.strip()):
                lines = lines[:i]
                break
    out = []
    for ln in lines:
        ln = ln.rstrip()
        if any(p.match(ln.strip()) for p in TIMING_ONLY):
            continue
        for pat, rep in TIMING_INLINE:
            ln = pat.sub(rep, ln)
        out.append(ln)
    while out and not out[-1]:
        out.pop()
    return out


# --- jobs ----------------------------------------------------------------------------------------------------
@dataclass
class Job:
    folder: str              # "T08", "key_checks", ...
    script: str              # "check_totals.py"
    args: list[str] = field(default_factory=list)
    stored: str = ""         # name of the stored output in expected_output/
    estimate: float = DEFAULT_RUNTIME

    @property
    def label(self) -> str:
        return " ".join([self.script, *self.args])

    @property
    def path(self) -> Path:
        return CODE_DIR / self.folder


@dataclass
class Folder:
    name: str
    jobs: list[Job]
    helpers: list[str]
    drivers: list[str]


@dataclass
class Result:
    job: Job
    status: str              # PASS, FAIL, ERROR, TIMEOUT, SKIP
    seconds: float = 0.0
    detail: str = ""
    waited: float = 0.0


def docstring_runtime(script: Path) -> float | None:
    """Runtime stated in a script's docstring ("Runtime: about 20 s", "~3 min"), if any."""
    try:
        head = script.read_text(encoding="utf-8", errors="replace")[:5000]
    except OSError:
        return None
    m = re.search(r"(?i)runtime[^0-9\n]{0,25}(\d+(?:\.\d+)?)\s*(?:[-–]\s*(\d+(?:\.\d+)?)\s*)?" + "(" + _UNIT + r")\b",
                  head)
    if not m:
        return None
    value, unit = float(m.group(2) or m.group(1)), m.group(3).lower()
    return value * 60 if unit.startswith("mi") else value / 1000 if unit == "ms" else value


def collect(folder: str) -> Folder:
    path = CODE_DIR / folder
    stored = sorted(p.name for p in (path / "expected_output").glob("*.txt"))
    jobs, used, drivers = [], set(), []
    for name in stored:
        script, args = ARGS.get(f"{folder}/{name}", (name[:-4] + ".py", []))
        if script in DRIVERS:
            drivers.append(script)
            continue
        used.add(script)
        est = RUNTIME.get(folder, {}).get(name[:-4])
        if est is None:
            est = docstring_runtime(path / script) or DEFAULT_RUNTIME
        jobs.append(Job(folder, script, list(args), name, float(est)))
    helpers = sorted(p.name for p in path.glob("*.py") if p.name not in used and p.name not in DRIVERS)
    drivers += sorted(p.name for p in path.iterdir() if p.name in DRIVERS and p.name not in drivers)
    return Folder(folder, jobs, helpers, drivers)


def discover() -> list[str]:
    names = [f for f in MAIN_FOLDERS if (CODE_DIR / f / "expected_output").is_dir()]
    extra = set()
    for exp in list(CODE_DIR.glob("*/expected_output")) + list(CODE_DIR.glob("*/*/expected_output")):
        rel = exp.parent.relative_to(CODE_DIR).as_posix()
        if rel.split("/")[0] not in MAIN_FOLDERS and exp.is_dir():
            extra.add(rel)
    return names + sorted(extra)


def canonical_id(text: str) -> str:
    text = text.strip().strip("/")
    m = re.fullmatch(r"([TtGg])0*(\d{1,2})", text)
    if m:
        return f"{m.group(1).upper()}{int(m.group(2)):02d}"
    if text.lower() in ("key", "keys", "key_check", "key_checks", "k"):
        return "key_checks"
    return text


def select(available: list[str], requested: list[str] | None) -> list[str]:
    if not requested:
        return available
    chosen: list[str] = []
    for req in requested:
        want = canonical_id(req).lower()
        hits = [f for f in available if f.lower() == want or f.lower().startswith(want + "/")]
        if not hits:
            sys.exit(f"run_all.py: no code folder matches '{req}'. Available: {', '.join(available)}")
        chosen += [h for h in hits if h not in chosen]
    return chosen


# --- running -------------------------------------------------------------------------------------------------
def wait_for_load(max_load: float) -> float:
    """Wait while the 1-minute load average is above max_load. Returns the time waited (seconds)."""
    if max_load <= 0:
        return 0.0
    try:
        load = os.getloadavg()[0]
    except (AttributeError, OSError):  # not available on this platform (e.g. Windows): do not wait
        return 0.0
    if load <= max_load:
        return 0.0
    t0 = time.monotonic()
    print(f"  load average {load:.1f} is above {max_load:g}: waiting before the next script "
          f"(--max-load sets the limit, 0 switches the check off) ...", flush=True)
    last_note = t0
    while load > max_load:
        time.sleep(15)
        load = os.getloadavg()[0]
        if time.monotonic() - last_note > 120 and load > max_load:
            print(f"  ... still waiting, load average {load:.1f}", flush=True)
            last_note = time.monotonic()
    waited = time.monotonic() - t0
    print(f"  load average {load:.1f}: continuing after {fmt_time(waited).strip()}", flush=True)
    return waited


def snapshot(directory: Path) -> dict[str, tuple[bytes, int, int]]:
    snap = {}
    if directory.is_dir():
        for p in directory.iterdir():
            if p.is_file():
                st = p.stat()
                snap[p.name] = (p.read_bytes(), st.st_atime_ns, st.st_mtime_ns)
    return snap


def restore(directory: Path, snap: dict[str, tuple[bytes, int, int]]) -> list[str]:
    """Undo every change a script made in expected_output/. Returns notes on rewritten files that differ."""
    notes = []
    if not directory.is_dir():
        directory.mkdir(parents=True)
    for p in directory.iterdir():
        if p.is_file() and p.name not in snap:
            p.unlink()
            notes.append(f"the script created expected_output/{p.name} (removed again)")
    for name, (data, atime, mtime) in snap.items():
        p = directory / name
        if not p.is_file():
            p.write_bytes(data)
            os.utime(p, ns=(atime, mtime))
            notes.append(f"the script deleted expected_output/{name} (restored)")
            continue
        new = p.read_bytes()
        if new != data:
            if name.endswith(".txt"):
                same = normalize(new.decode("utf-8", "replace")) == normalize(data.decode("utf-8", "replace"))
            else:
                same = False
            p.write_bytes(data)
            if not same:
                notes.append(f"the script rewrote expected_output/{name} with a different content "
                             f"(the stored file was restored)")
        if p.stat().st_mtime_ns != mtime:
            os.utime(p, ns=(atime, mtime))
    return notes


def run_job(job: Job, timeout: float, keep: Path | None, max_load: float) -> Result:
    waited = wait_for_load(max_load)
    exp_dir = job.path / "expected_output"
    snap = snapshot(exp_dir)
    want_text = snap[job.stored][0].decode("utf-8", "replace")
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", PYTHONIOENCODING="utf-8")
    t0 = time.perf_counter()
    proc = None
    try:
        proc = subprocess.run([sys.executable, job.script, *job.args], cwd=job.path, env=env,
                              stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                              timeout=timeout)
    except subprocess.TimeoutExpired:
        pass
    finally:
        side_notes = restore(exp_dir, snap)
    dt = time.perf_counter() - t0
    if proc is None:
        return Result(job, "TIMEOUT", dt, f"no result after {timeout:.0f} s", waited)
    out = proc.stdout.decode("utf-8", "replace")
    err = proc.stderr.decode("utf-8", "replace")
    if keep is not None:
        target = keep / job.folder
        target.mkdir(parents=True, exist_ok=True)
        (target / job.stored).write_text(out, encoding="utf-8")

    want = normalize(want_text, stored=True)
    matches = normalize(out) == want
    if not matches and err.strip():  # some stored files contain stdout and stderr together
        matches = want in (normalize(out + err), normalize(err + out))
    if proc.returncode != 0:
        tail = "\n".join(err.strip().splitlines()[-15:])
        return Result(job, "ERROR", dt, f"exit status {proc.returncode}"
                      + (" (the output did match the stored one)" if matches else "") + f"\n{tail}", waited)
    if matches and not side_notes:
        return Result(job, "PASS", dt, "", waited)
    detail = "\n".join(side_notes)
    if not matches:
        diff = list(difflib.unified_diff(want, normalize(out), fromfile=f"expected_output/{job.stored}",
                                         tofile="actual stdout", lineterm="", n=1))
        detail = "\n".join(diff[:40]) + ("\n  ..." if len(diff) > 40 else "") + ("\n" + detail if detail else "")
        if err.strip():
            detail += "\n  stderr: " + "\n  ".join(err.strip().splitlines()[-5:])
    return Result(job, "FAIL", dt, detail, waited)


# --- output --------------------------------------------------------------------------------------------------
def fmt_time(sec: float) -> str:
    if sec < 90:
        return f"{sec:6.1f} s"
    if sec < 5400:
        return f"{sec / 60:5.1f} min"
    return f"{sec / 3600:5.1f} h"


def fmt_estimate(sec: float) -> str:
    if sec < 90:
        return f"~{max(sec, 1):.0f} s"
    if sec < 5400:
        minutes = f"{sec / 60:.0f}" if sec >= 600 else f"{sec / 60:.1f}".rstrip("0").rstrip(".")
        return f"~{minutes} min"
    return f"~{sec / 3600:.1f} h"


def print_list(folders: list[Folder], limit: float | None) -> None:
    w_f = max(len("folder"), *(len(f.name) for f in folders))
    w_s = max(len("script"), *(len(j.label) for f in folders for j in f.jobs)) if any(f.jobs for f in folders) else 6
    print(f"{'folder':{w_f}}  {'script':{w_s}}  {'estimate':>9}  compared with")
    n_helpers = 0
    for f in folders:
        for j in f.jobs:
            mark = ""
            if limit is not None and j.estimate > limit and j.folder != "key_checks":
                mark = "   [skipped by --quick]" if limit == QUICK_LIMIT else "   [skipped by --max-estimate]"
            elif j.estimate > QUICK_LIMIT and j.folder != "key_checks":
                mark = "   [long: skipped by --quick]"
            print(f"{j.folder:{w_f}}  {j.label:{w_s}}  {fmt_estimate(j.estimate):>9}  expected_output/{j.stored}{mark}")
        n_helpers += len(f.helpers)
    jobs = [j for f in folders for j in f.jobs]
    quick = [j for j in jobs if j.folder == "key_checks" or j.estimate <= QUICK_LIMIT]
    print(f"\n{len(jobs)} runs in {len(folders)} folder(s): estimated {fmt_estimate(sum(j.estimate for j in jobs))} "
          f"one after the other; with --quick {len(quick)} runs, {fmt_estimate(sum(j.estimate for j in quick))}.")
    n_drivers = sum(len(f.drivers) for f in folders)
    print(f"Not run: {n_helpers} helper modules without a stored output (the scripts import them)"
          + (f", and {n_drivers} per-folder drivers (run_all.py, run_all.sh), most of which rewrite "
             f"expected_output/." if n_drivers else "."))


def print_tables(results: list[Result], total: float) -> None:
    if len(results) <= 60:
        w_f = max(len("folder"), *(len(r.job.folder) for r in results))
        w_s = max(len("script"), *(len(r.job.label) for r in results))
        line = f"+-{'-' * w_f}-+-{'-' * w_s}-+---------+-----------+"
        print("\n" + line)
        print(f"| {'folder':{w_f}} | {'script':{w_s}} | result  |      time |")
        print(line)
        for r in results:
            t = fmt_time(r.seconds) if r.status != "SKIP" else "        -"
            print(f"| {r.job.folder:{w_f}} | {r.job.label:{w_s}} | {r.status:7s} | {t:>9s} |")
        print(line)
    else:
        names = list(dict.fromkeys(r.job.folder for r in results))
        w_f = max(len("folder"), *(len(n) for n in names))
        line = f"+-{'-' * w_f}-+------+------+------+------+------+-----------+"
        print("\n" + line)
        print(f"| {'folder':{w_f}} | runs | PASS | FAIL |  ERR | SKIP |      time |")
        print(line)
        for n in names:
            rs = [r for r in results if r.job.folder == n]
            c = {s: sum(r.status == s for r in rs) for s in ("PASS", "FAIL", "SKIP")}
            err = sum(r.status in ("ERROR", "TIMEOUT") for r in rs)
            t = sum(r.seconds for r in rs)
            print(f"| {n:{w_f}} | {len(rs):4d} | {c['PASS']:4d} | {c['FAIL']:4d} | {err:4d} | {c['SKIP']:4d} | "
                  f"{fmt_time(t):>9s} |")
        print(line)
    counts = {s: sum(r.status == s for r in results) for s in ("PASS", "FAIL", "ERROR", "TIMEOUT", "SKIP")}
    waited = sum(r.waited for r in results)
    print("  ".join(f"{k}: {v}" for k, v in counts.items() if v or k == "PASS")
          + f"   (wall time {fmt_time(total).strip()}"
          + (f", of which {fmt_time(waited).strip()} waiting for a lower load" if waited else "") + ")")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter,
                                 epilog="See the docstring of this file, or code/README.md, for details.")
    ap.add_argument("--quick", action="store_true",
                    help=f"key checks plus every script estimated at most {QUICK_LIMIT:.0f} s")
    ap.add_argument("--folder", action="append", metavar="ID",
                    help="run only this folder, e.g. key_checks, T08 (or T8), G02 (repeatable)")
    ap.add_argument("--list", action="store_true", help="list the runs with estimated runtimes and exit")
    ap.add_argument("--max-estimate", type=float, metavar="S",
                    help="skip every script estimated longer than S seconds (key checks are always run)")
    ap.add_argument("--max-load", type=float, default=8.0, metavar="L",
                    help="wait before each script while the 1-minute load average is above L "
                         "(default 8; 0 switches the check off)")
    ap.add_argument("--timeout", type=float, default=3600, metavar="S", help="per-script time limit (default 3600)")
    ap.add_argument("--keep", type=Path, metavar="DIR", help="also save every actual output under DIR/<folder>/")
    opts = ap.parse_args()

    limit = QUICK_LIMIT if opts.quick else None
    if opts.max_estimate is not None:
        limit = opts.max_estimate if limit is None else min(limit, opts.max_estimate)

    folders = [collect(name) for name in select(discover(), opts.folder)]
    if opts.list:
        print_list(folders, limit)
        return 0

    jobs = [j for f in folders for j in f.jobs]
    to_run = [j for j in jobs if limit is None or j.folder == "key_checks" or j.estimate <= limit]
    skipped = [j for j in jobs if j not in to_run]
    print(f"Running {len(to_run)} script(s) from {len(folders)} folder(s) of {CODE_DIR}, one at a time, with "
          f"Python {sys.version.split()[0]} ({sys.executable}). Estimated total "
          f"{fmt_estimate(sum(j.estimate for j in to_run))}.")
    if skipped:
        print(f"Skipping {len(skipped)} script(s) estimated longer than {limit:.0f} s "
              f"({fmt_estimate(sum(j.estimate for j in skipped))} in total).")
    if opts.max_load > 0:
        print(f"Before each script the 1-minute load average is checked; above {opts.max_load:g} the run waits.")
    print(flush=True)

    keep = opts.keep.resolve() if opts.keep else None
    results: dict[int, Result] = {id(j): Result(j, "SKIP", 0.0, "estimated runtime above the limit") for j in skipped}
    t_start = time.perf_counter()
    interrupted = False
    try:
        for i, j in enumerate(to_run, 1):
            if j.estimate > QUICK_LIMIT:
                print(f"  ...      {fmt_estimate(j.estimate):>8}  {j.folder}/{j.label} is running", flush=True)
            r = run_job(j, opts.timeout, keep, opts.max_load)
            results[id(j)] = r
            print(f"  {r.status:7s} {fmt_time(r.seconds)}  {j.folder}/{j.label}   [{i}/{len(to_run)}]", flush=True)
    except KeyboardInterrupt:
        interrupted = True
        print("\nInterrupted. Whatever the interrupted script wrote into expected_output/ was undone.", flush=True)
    total = time.perf_counter() - t_start

    ordered = [results[id(j)] for j in jobs if id(j) in results]
    if not ordered:
        return 1
    print_tables(ordered, total)
    bad = [r for r in ordered if r.status in ("FAIL", "ERROR", "TIMEOUT")]
    for r in bad:
        print(f"\n--- {r.status}: {r.job.folder}/{r.job.label}\n{r.detail}")
    return 1 if (bad or interrupted) else 0


if __name__ == "__main__":
    sys.exit(main())
