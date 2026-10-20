"""run_all.py -- run every T18 script and store its output in expected_output/<script>.txt.

The scripts are run ONE AT A TIME (sequentially, in the foreground), never in parallel.
Run:  cd code/T18 && python3 run_all.py        (~45 s in total)
"""
import os
import subprocess
import sys
import time

SCRIPTS = ['printed_inputs.py', 'printed_targets.py', 'derived.py', 'check_vertices_EL.py',
           'check_contractions.py', 'check_gateaux_lattice.py', 'check_weyl_mode.py', 'check_local.py',
           'check_seq_hidden_delta.py', 'check_seq2_delta_sources.py']

here = os.path.dirname(os.path.abspath(__file__))
os.makedirs(os.path.join(here, 'expected_output'), exist_ok=True)
for s in SCRIPTS:
    t0 = time.time()
    r = subprocess.run([sys.executable, s], cwd=here, capture_output=True, text=True)
    out = r.stdout + (('\n[stderr]\n' + r.stderr) if r.stderr.strip() else '')
    with open(os.path.join(here, 'expected_output', s.replace('.py', '.txt')), 'w') as f:
        f.write(out)
    print('%-28s exit=%d  %.1f s' % (s, r.returncode, time.time() - t0))
