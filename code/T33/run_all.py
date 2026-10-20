"""Run every T33 script, one after another, and rewrite expected_output/ (T33: validity of (54) of Paper C, full k).

Usage:  cd code/T33 && python3 run_all.py            (all scripts, about 6 minutes)
        cd code/T33 && python3 run_all.py corrected  (sequential-pass scripts only, about 4 minutes)
The scripts run sequentially (never in parallel), as required on the shared machine.
"""
import subprocess
import sys
import time

JOBS_CORRECTED = [
    ('corrected_inputs.py', [], 'corrected_inputs.txt'),
    ('check_corrected_inputs.py', [], 'check_corrected_inputs.txt'),
    ('check_printed_polynomial.py', [], 'check_printed_polynomial.txt'),
    ('flat_rep.py', ['8'], 'flat_rep.txt'),
    ('check_rep_independence.py', ['8'], 'check_rep_independence.txt'),
    ('derived.py', ['corrected', '8'], 'derived_corrected_N8.txt'),
    ('mechanisms.py', ['corrected'], 'mechanisms_corrected.txt'),
    ('check_flat_numeric.py', [], 'check_flat_numeric.txt'),
]
JOBS_PRINTED = [          # first draft (printed inputs), kept as the step check with the printed inputs
    ('printed_inputs.py', [], 'printed_inputs.txt'),
    ('check_kw08_regression.py', [], 'check_kw08_regression.txt'),
    ('kexp_cc.py', ['6'], 'kexp_cc_N6.txt'),
    ('derived.py', ['6'], 'derived_N6.txt'),
    ('derived.py', ['8'], 'derived_N8.txt'),
    ('mechanisms.py', [], 'mechanisms.txt'),
    ('check_blocks_quadrature.py', [], 'check_blocks_quadrature.txt'),
    ('check_leading_closed_form.py', [], 'check_leading_closed_form.txt'),
    ('compare_k0_with_printed.py', [], 'compare_k0_with_printed.txt'),
]

if __name__ == '__main__':
    jobs = JOBS_CORRECTED if (len(sys.argv) > 1 and sys.argv[1] == 'corrected') else JOBS_CORRECTED + JOBS_PRINTED
    for script, args, out in jobs:
        t0 = time.time()
        with open(f'expected_output/{out}', 'w') as fh:
            r = subprocess.run([sys.executable, script] + args, stdout=fh, stderr=subprocess.STDOUT)
        print(f'{script} {" ".join(args):12s} -> expected_output/{out}  (exit {r.returncode}, {time.time()-t0:.0f} s)', flush=True)
