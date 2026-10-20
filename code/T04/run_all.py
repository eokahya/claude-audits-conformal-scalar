"""run_all.py -- run every T04 script and store its output in expected_output/<script>.txt.

Run:  cd code/T04 && python3 run_all.py        (~2.5 min in total; one script at a time)
"""
import os
import subprocess
import sys
import time

SCRIPTS = ['printed_inputs.py', 'derived.py', 'check_contraction_components.py', 'check_normalization_toy.py',
           'check_flat.py', 'check_klog_contact.py', 'check_pointwise_dS.py', 'check_verifier_independent.py',
           'check_seq_T04.py']
# The scripts are run ONE AT A TIME (sequentially), never in parallel.

here = os.path.dirname(os.path.abspath(__file__))
os.makedirs(os.path.join(here, 'expected_output'), exist_ok=True)
for s in SCRIPTS:
    t0 = time.time()
    r = subprocess.run([sys.executable, s], cwd=here, capture_output=True, text=True)
    out = r.stdout + (('\n[stderr]\n' + r.stderr) if r.stderr.strip() else '')
    with open(os.path.join(here, 'expected_output', s.replace('.py', '.txt')), 'w') as f:
        f.write(out)
    print('%-34s exit=%d  %.1f s' % (s, r.returncode, time.time() - t0))
