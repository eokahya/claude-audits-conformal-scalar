"""run_all.py -- run every T12 script ONE AT A TIME and store its output in expected_output/<script>.txt.

Usage: cd code/T12 && python3 run_all.py      (total runtime about 90 s; the scripts run sequentially, never in parallel)
"""
import subprocess
import sys
import os

SCRIPTS = ['printed_inputs.py', 'corrected_inputs.py', 'derived.py', 'check_01_localization_D4.py',
           'check_02_tableIV_y_identities.py', 'check_02_tableIV_exact_yu.py', 'check_03_tableIV_coords.py',
           'check_04_alpha_example.py', 'check_05_eq129_assembly.py', 'check_06_attribution.py',
           'check_07_direct_D4_bracket.py', 'check_08_independent_jets.py',
           'check_09_independent_bracket_cartesian.py']
here = os.path.dirname(os.path.abspath(__file__))
os.makedirs(os.path.join(here, 'expected_output'), exist_ok=True)
for s in SCRIPTS:
    res = subprocess.run([sys.executable, s], cwd=here, capture_output=True, text=True)
    out = res.stdout + (('\n[stderr]\n' + res.stderr) if res.stderr.strip() else '')
    with open(os.path.join(here, 'expected_output', s.replace('.py', '.txt')), 'w') as f:
        f.write(out)
    print(f'{s:36s} exit code {res.returncode}')
