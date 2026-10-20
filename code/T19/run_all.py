"""run_all.py -- run every T19 script and compare with expected_output/ (T19).

Purpose   convenience runner; rewrites expected_output/ only when --write is given.
Method    runs each script with the current python, compares stdout with expected_output/<script>.txt.
Expected  every script reports exit=0 and 'same'.
Runtime   ~20 s.
"""
import subprocess, sys, pathlib
here = pathlib.Path(__file__).resolve().parent
scripts = ['printed_inputs.py', 'derived.py', 'check_generic_identity.py', 'check_identities.py',
           'check_pointwise.py', 'check_local_testfunction.py', 'check_diagnosis.py', 'seq_check.py']
for s in scripts:
    r = subprocess.run([sys.executable, s], cwd=here, capture_output=True, text=True)
    exp = here / 'expected_output' / (s[:-3] + '.txt')
    if '--write' in sys.argv:
        exp.write_text(r.stdout)
    same = exp.exists() and exp.read_text() == r.stdout
    print(f'{s:32s} exit={r.returncode}  {"same" if same else "DIFFERENT"}')
