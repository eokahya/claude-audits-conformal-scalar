"""run_all.py -- T26: run every script of this folder and store its output in expected_output/<script>.txt.

Usage:  python3 run_all.py            (rerun all and overwrite expected_output/)
        python3 run_all.py --compare  (rerun all and compare with the stored outputs, without overwriting)
Runtime: about 3.5 minutes (check_03_coords.py and check_07_dropped_log_exactD.py dominate); scripts run one at a time.
"""
import os
import subprocess
import sys

SCRIPTS = ['printed_inputs.py', 'corrected_inputs.py', 'derived.py', 'check_01_localization.py',
           'check_02_family_identity.py', 'check_03_coords.py', 'check_04_eq158.py', 'check_05_diagnosis.py',
           'check_06_direct_kernel.py', 'check_07_dropped_log_exactD.py', 'check_08_corrected_tableX.py',
           'check_09_rows_explicit.py']

here = os.path.dirname(os.path.abspath(__file__))
outdir = os.path.join(here, 'expected_output')
os.makedirs(outdir, exist_ok=True)
compare = '--compare' in sys.argv
allsame = True
for s in SCRIPTS:
    res = subprocess.run([sys.executable, s], cwd=here, capture_output=True, text=True)
    out = res.stdout + (('\n[stderr]\n' + res.stderr) if res.stderr.strip() else '')
    path = os.path.join(outdir, s.replace('.py', '.txt'))
    if compare:
        old = open(path).read() if os.path.exists(path) else ''
        same = old == out
        allsame = allsame and same
        print('%-30s exit %d  %s' % (s, res.returncode, 'identical to stored output' if same else 'DIFFERS from stored output'))
    else:
        with open(path, 'w') as f:
            f.write(out)
        print('%-30s exit %d  -> %s' % (s, res.returncode, os.path.relpath(path, here)))
if compare:
    print('all outputs identical:', allsame)
