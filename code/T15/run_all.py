"""run_all.py -- run every T15 script and compare with expected_output/ (T15).

Purpose   convenience runner; regenerates nothing unless --write is given.
Method    runs each script with the current python, compares stdout with expected_output/<script>.txt.
Expected  every script reports 'same'.
Runtime   ~20 s.
"""
import subprocess, sys, pathlib
here = pathlib.Path(__file__).resolve().parent
scripts = ['printed_inputs.py', 'derived.py', 'check_generic_identity.py', 'check_local_testfunction.py',
           'check_73_74.py', 'check_pointwise.py', 'check_diagnosis.py', 'check_kinetic_log_total.py']
for s in scripts:
    r = subprocess.run([sys.executable, s], cwd=here, capture_output=True, text=True)
    exp = here / 'expected_output' / (s[:-3] + '.txt')
    if '--write' in sys.argv:
        exp.write_text(r.stdout)
    same = exp.exists() and exp.read_text() == r.stdout
    print(f'{s:32s} exit={r.returncode}  {"same" if same else "DIFFERENT"}')
