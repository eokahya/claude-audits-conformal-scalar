"""run_all.py -- run every T03 script and store its output in expected_output/<script>.txt.

Purpose
    Convenience driver for task T03 (Paper A, conformal 4-point contribution).  Runs the
    scripts listed in README.md with the current Python interpreter, in this folder, and
    writes their standard output to expected_output/.  Prints a one-line status per script.

Runtime
    about 4 min (check_input_bracket15.py takes about 2.5 min, verify_jet_wick.py about 25 s).
    The scripts run one after another (never in parallel).
"""
import os
import subprocess
import sys
import time

SCRIPTS = ['tensor_engine.py', 'printed_inputs.py', 'printed_targets.py', 'derived.py',
           'check_coincidence_explicit.py', 'check_coincidence_hypergeometric.py',
           'check_components.py', 'check_terms_21_vs_15.py', 'check_input_bracket15.py',
           'verify_jet_wick.py', 'verify_coincidence.py', 'seq_check.py']

if __name__ == '__main__':
    here = os.path.dirname(os.path.abspath(__file__))
    os.makedirs(os.path.join(here, 'expected_output'), exist_ok=True)
    for s in SCRIPTS:
        t0 = time.time()
        p = subprocess.run([sys.executable, s], cwd=here, capture_output=True, text=True)
        with open(os.path.join(here, 'expected_output', s.replace('.py', '.txt')), 'w') as fh:
            fh.write(p.stdout)
            if p.stderr:
                fh.write('\n[stderr]\n' + p.stderr)
        print(f"{s:40s} exit {p.returncode}   {time.time() - t0:6.1f} s")
