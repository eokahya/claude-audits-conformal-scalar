"""run_all.py -- run every T13 script and store its output in expected_output/<script>.txt.

Purpose
    Convenience driver: `cd code/T13 && python3 run_all.py`.  Each script is run in a
    fresh interpreter from this folder, one after the other (never in parallel);
    stdout+stderr are written to expected_output/.  Optional arguments restrict the run
    to the named scripts, e.g. `python3 run_all.py derived.py check_10_sequential.py`.

Runtime
    about 40 s in total (sequential).
"""
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPTS = ['printed_inputs.py', 'printed_targets.py', 'derived.py',
           'check_01_vertex_17.py', 'check_02_coincidence.py', 'check_03_contractions.py',
           'check_04_kernel_components.py', 'check_05_identity_54.py', 'check_06_chain_57.py',
           'check_07_symmetry.py', 'check_08_kw07.py', 'check_09_reconstruction.py',
           'compare_targets.py', 'verify_independent.py', 'check_10_sequential.py']
if len(sys.argv) > 1:
    SCRIPTS = [x for x in sys.argv[1:] if x in SCRIPTS]

os.makedirs(os.path.join(HERE, 'expected_output'), exist_ok=True)
for s in SCRIPTS:
    t0 = time.time()
    res = subprocess.run([sys.executable, s], cwd=HERE, capture_output=True, text=True)
    out = res.stdout + (("\n[stderr]\n" + res.stderr) if res.stderr.strip() else "")
    with open(os.path.join(HERE, 'expected_output', s.replace('.py', '.txt')), 'w') as fh:
        fh.write(out)
    print(f"{s:32s} exit {res.returncode}   {time.time() - t0:6.1f} s")
