"""run_all.py -- run every T29 script and store its output in expected_output/<script>.txt.

Usage:  cd code/T29 && python3 run_all.py
Runtime: ~1-2 min in total (the scripts run one after another, never in parallel).
"""
import subprocess
import sys
import os
import time

SCRIPTS = ['printed_inputs.py', 'corrected_inputs.py', 'derived.py', 'check_sk_rules.py', 'check_mode_equation.py',
           'check_particular_symbolic.py', 'check_ode_numeric.py', 'check_local_source.py',
           'check_massive_exact.py', 'check_input_variants.py', 'check_08_sequential.py',
           'check_09_transcription.py', 'compare.py']

if __name__ == '__main__':
    here = os.path.dirname(os.path.abspath(__file__))
    os.makedirs(os.path.join(here, 'expected_output'), exist_ok=True)
    for s in SCRIPTS:
        t0 = time.time()
        r = subprocess.run([sys.executable, s], cwd=here, capture_output=True, text=True)
        out = r.stdout + (('\n[stderr]\n' + r.stderr) if r.stderr.strip() else '')
        with open(os.path.join(here, 'expected_output', s.replace('.py', '.txt')), 'w') as f:
            f.write(out)
        last = [ln for ln in r.stdout.strip().splitlines() if ln.strip()][-1:] or ['']
        print('%-30s exit %d  %5.1f s   %s' % (s, r.returncode, time.time() - t0, last[0][:90]))
