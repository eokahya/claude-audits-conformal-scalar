"""run_all.py -- T30: run every check script and write expected_output/<script>.txt.

Runtime: ~20 s in total.
"""
import subprocess
import sys
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
SCRIPTS = ['printed_inputs.py', 'derived.py', 'check_identities.py', 'check_sk_diff.py', 'tables.py',
           'numcheck.py', 'check_appC.py', 'check_propagation.py',
           'check_corrected_sources.py']

if __name__ == '__main__':
    out = HERE/'expected_output'
    out.mkdir(exist_ok=True)
    for s in SCRIPTS:
        r = subprocess.run([sys.executable, s], cwd=HERE, capture_output=True, text=True)
        (out/(s[:-3] + '.txt')).write_text(r.stdout + (('\nSTDERR:\n' + r.stderr) if r.returncode else ''))
        print(f'{s:22s} exit {r.returncode}')
