"""run_all.py -- run every T21 script and store its output in expected_output/<script>.txt.

Usage: cd code/T21 && python3 run_all.py      (about 1-2 min; scripts run one at a time)
"""
import subprocess
import sys
import os

SCRIPTS = ['printed_inputs.py', 'printed_targets.py', 'derived.py', 'check_identities.py', 'diag_root.py', 'check_delta.py', 'correction.py', 'check_freefit.py',
           'check_derived.py', 'check_printed.py', 'compare_rows.py']
here = os.path.dirname(os.path.abspath(__file__))
os.makedirs(os.path.join(here, 'expected_output'), exist_ok=True)
for s in SCRIPTS:
    out = subprocess.run([sys.executable, s], cwd=here, capture_output=True, text=True)
    with open(os.path.join(here, 'expected_output', s.replace('.py', '.txt')), 'w') as fh:
        fh.write(out.stdout + out.stderr)
    print('%-22s exit %d' % (s, out.returncode))
