"""run_all.py -- run every T14 script and store its output in expected_output/<script>.txt.

Purpose
    Convenience driver: `cd code/T14 && python3 run_all.py`.  Each script is run in a fresh interpreter
    from this folder, one at a time (never in parallel); stdout (+ stderr, if any) is written to
    expected_output/.

Runtime
    about 50 s in total.
"""
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPTS = ['printed_inputs.py', 'printed_targets.py', 'derived.py',
           'check_01_vertex_22.py', 'check_02_contraction_62.py', 'check_03_local_delta.py',
           'check_04_local_engine.py', 'compare_targets.py', 'check_05_sequential.py',
           'check_06_delta_content_all_terms.py']

os.makedirs(os.path.join(HERE, 'expected_output'), exist_ok=True)
for s in SCRIPTS:
    t0 = time.time()
    res = subprocess.run([sys.executable, s], cwd=HERE, capture_output=True, text=True)
    out = res.stdout + (("\n[stderr]\n" + res.stderr) if res.stderr.strip() else "")
    with open(os.path.join(HERE, 'expected_output', s.replace('.py', '.txt')), 'w') as fh:
        fh.write(out)
    print(f"{s:30s} exit {res.returncode}   {time.time() - t0:6.1f} s")
