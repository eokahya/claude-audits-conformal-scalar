"""run_all.py -- run every T11 script and store its output in expected_output/<script>.txt.

Usage:  cd code/T11 && python3 run_all.py      (about 4 minutes; the scripts run one after the other)
"""
import os
import subprocess
import sys

SCRIPTS = ['printed_inputs.py', 'derived.py', 'check_operator_identities.py', 'check_symmetry.py',
           'check_localization_inputs.py', 'check_numeric_distribution.py', 'check_flat_limit.py',
           'check_error_mechanism.py', 'check_table_IV_sign.py', 'variants.py', 'compare_tables.py', 'seq_check.py',
           'check_bracket_D4.py']
here = os.path.dirname(os.path.abspath(__file__))
os.makedirs(os.path.join(here, 'expected_output'), exist_ok=True)
ok = True
for s in SCRIPTS:
    r = subprocess.run([sys.executable, s], cwd=here, capture_output=True, text=True)
    out = r.stdout + (('\n[stderr]\n' + r.stderr) if r.stderr.strip() else '')
    with open(os.path.join(here, 'expected_output', s.replace('.py', '.txt')), 'w') as fh:
        fh.write(out)
    print('%-32s exit %d' % (s, r.returncode))
    ok &= (r.returncode == 0)
print('all scripts ran without error:', ok)
