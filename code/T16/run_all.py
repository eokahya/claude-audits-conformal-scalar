"""run_all.py -- run every T16 script and compare with expected_output/ (T16).

Purpose   convenience runner; regenerates the reference outputs only with --write.
Method    runs each script with the current python, compares stdout with expected_output/<script>.txt.
Expected  every script reports exit=0 and 'same'.  Scripts run one after another (never in parallel).
Runtime   ~ 4 min.
"""
import subprocess, sys, pathlib
here = pathlib.Path(__file__).resolve().parent
scripts = ['powcalc.py', 'bruteforce.py', 'opmaps.py', 'printed_inputs.py', 'derived.py',
           'check_identities.py', 'check_canonical.py', 'check_pointwise.py',
           'diag_term2.py', 'check_delta_content.py']
for s in scripts:
    r = subprocess.run([sys.executable, s], cwd=here, capture_output=True, text=True)
    exp = here / 'expected_output' / (s[:-3] + '.txt')
    if '--write' in sys.argv:
        exp.write_text(r.stdout)
    same = exp.exists() and exp.read_text() == r.stdout
    print(f'{s:24s} exit={r.returncode}  {"same" if same else "DIFFERENT"}')
