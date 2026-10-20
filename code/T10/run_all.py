"""run_all.py -- run every T10 script and store its output in expected_output/<script>.txt.
Runtime: about 90 s (SymPy 1.14, Python 3.13). The scripts run one at a time (sequentially)."""
import subprocess
import sys
import pathlib
import time

here = pathlib.Path(__file__).resolve().parent
scripts = ['printed_inputs.py', 'printed_targets.py', 'derived.py', 'check_01_background_invariants.py',
           'check_02_rescaled_invariants.py', 'check_03_vertices.py', 'check_04_completeness_CC.py',
           'check_05_allowed_structures.py', 'check_06_sign_and_bookkeeping.py', 'check_07_consequences.py',
           'check_08_flat_limit.py', 'check_09_input_variants.py', 'check_10_sequential.py']
(here/'expected_output').mkdir(exist_ok=True)
for s in scripts:
    t0 = time.time()
    out = subprocess.run([sys.executable, s], cwd=here, capture_output=True, text=True)
    txt = out.stdout + (('\n[stderr]\n' + out.stderr) if out.returncode else '')
    txt = '\n'.join(l for l in txt.splitlines() if not l.startswith('runtime '))
    (here/'expected_output'/(s.replace('.py', '.txt'))).write_text(txt + '\n')
    print('%-36s exit %d  %5.1f s' % (s, out.returncode, time.time() - t0))
