"""run_all.py -- run every T05 script and store its output in expected_output/."""
import subprocess, sys, pathlib
here = pathlib.Path(__file__).resolve().parent
for s in ['printed_inputs.py', 'derived.py', 'check_box_footnote.py', 'check_reused_identities.py',
          'check_75_78_symbolicD.py', 'check_74_constants.py', 'check_74_pointwise.py',
          # verification pass (independent re-checks)
          'verify_74_abstract.py', 'verify_exponential_numdiff.py', 'check_totals_leading.py',
          # sequential pass
          'check_seq_distributional.py']:
    out = subprocess.run([sys.executable, s], cwd=here, capture_output=True, text=True)
    (here / 'expected_output' / (s[:-3] + '.txt')).write_text(out.stdout)
    print('%-30s %s' % (s, 'ok' if out.returncode == 0 else 'FAILED\n' + out.stderr))
