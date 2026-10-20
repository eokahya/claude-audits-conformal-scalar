"""run_all.py -- T32: run every script and write expected_output/<script>.txt.

Runtime: ~2 min in total (check_ode_numeric.py dominates; everything else takes a few seconds).
Scripts run one after another (never in parallel).
"""
import pathlib
import subprocess
import sys

HERE = pathlib.Path(__file__).resolve().parent
SCRIPTS = ['printed_inputs.py', 'derived.py', 'inputs_variants.py', 'check_sign_chain.py', 'check_operator.py',
           'check_rules.py', 'check_totals_inputs.py', 'check_56_58.py', 'check_ode_numeric.py',
           'check_mmc_59.py', 'check_claims.py', 'corrected_inputs.py', 'check_corrected.py']

if __name__ == '__main__':
    out = HERE/'expected_output'
    out.mkdir(exist_ok=True)
    for s in SCRIPTS:
        r = subprocess.run([sys.executable, s], cwd=HERE, capture_output=True, text=True)
        (out/(s[:-3] + '.txt')).write_text(r.stdout + (('\nSTDERR:\n' + r.stderr) if r.returncode else ''))
        print(f'{s:24s} exit {r.returncode}')
