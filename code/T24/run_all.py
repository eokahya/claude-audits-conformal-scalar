"""run_all.py -- T24: run every script of this folder and store its output in expected_output/<script>.txt.

Usage:  cd code/T24 && python3 run_all.py            (rerun and overwrite the stored outputs)
        cd code/T24 && python3 run_all.py --compare  (rerun and compare with the stored outputs)
Runtime: about 2.5 minutes (dominated by check_pointwise_tableVI.py).  Scripts run one at a time.
"""
import subprocess
import sys
import os

SCRIPTS = ['printed_inputs.py', 'printed_targets.py', 'corrected_inputs.py', 'derived.py', 'check_localization.py',
           'check_direct_D4.py', 'check_dropped_logs_exactD.py', 'check_pointwise_tableVI.py', 'check_diagnosis.py',
           'check_beta2_local_diagnostic.py']

here = os.path.dirname(os.path.abspath(__file__))
compare = '--compare' in sys.argv
ok_all = True
for s in SCRIPTS:
    res = subprocess.run([sys.executable, s], cwd=here, capture_output=True, text=True)
    out = res.stdout + (res.stderr if res.returncode else '')
    path = os.path.join(here, 'expected_output', s.replace('.py', '.txt'))
    if compare:
        same = os.path.exists(path) and open(path).read() == out
        ok_all &= same
        print(f"{s:34s} exit {res.returncode}  identical to stored output: {same}")
    else:
        with open(path, 'w') as f:
            f.write(out)
        print(f"{s:34s} exit {res.returncode}  -> expected_output/{os.path.basename(path)}")
    ok_all &= (res.returncode == 0)
print("ALL OK" if ok_all else "SOME SCRIPTS FAILED OR DIFFER")
