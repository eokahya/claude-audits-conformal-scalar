"""run_all.py -- runs every T20 script and compares its output with expected_output/<script>.txt.

Runtime: ~1 min.
"""
import subprocess
import sys
import os

SCRIPTS = ['printed_inputs.py', 'derived.py', 'check_identities.py', 'check_operators.py',
           'check_worked_example.py', 'check_exact_P.py', 'check_rows_pointwise.py',
           'check_2A_relations.py', 'diag_B_root.py']


def norm(txt):
    return [l for l in txt.splitlines() if 'runtime' not in l]


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ok = True
    for s in SCRIPTS:
        out = subprocess.run([sys.executable, s], cwd=here, capture_output=True, text=True)
        exp_path = os.path.join(here, 'expected_output', s.replace('.py', '.txt'))
        same = os.path.exists(exp_path) and norm(open(exp_path).read()) == norm(out.stdout)
        ok &= same and out.returncode == 0
        print('%-28s exit=%d  matches expected_output: %s' % (s, out.returncode, same))
    print('ALL OK' if ok else 'SOME DIFFERENCES')


if __name__ == '__main__':
    main()
