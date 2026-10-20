"""
run_all.py -- T27: run every script of this folder ONE AT A TIME (no parallelism) and store its output in
expected_output/<script>.txt.  With --compare the outputs are compared with the stored ones instead of overwritten.
Runtime: about 40 s in total.
"""
import subprocess
import sys
import os

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPTS = ['printed_inputs', 'printed_targets', 'corrected_inputs',
           'check_01_sums_and_brackets', 'check_02_laurent_both_forms', 'check_03_numeric_mpmath',
           'check_04_counterterms_symmetry', 'check_05_d5_d1_kinematic', 'check_06_tableX_weight',
           'check_07_discussion', 'check_08_inputs_vs_tables', 'derived', 'check_09_corrected_totals',
           'check_10_nonlocal_total', 'check_11_transcription']

if __name__ == '__main__':
    compare = '--compare' in sys.argv
    ok_all = True
    for s in SCRIPTS:
        res = subprocess.run([sys.executable, s + '.py'], cwd=HERE, capture_output=True, text=True)
        fn = os.path.join(HERE, 'expected_output', s + '.txt')
        if compare:
            same = os.path.exists(fn) and open(fn).read() == res.stdout
            print('%-32s exit %d  %s' % (s, res.returncode, 'same as stored' if same else 'DIFFERS from stored'))
            ok_all &= same and res.returncode == 0
        else:
            with open(fn, 'w') as f:
                f.write(res.stdout)
            print('%-32s exit %d' % (s, res.returncode))
            ok_all &= res.returncode == 0
        if res.returncode != 0:
            print(res.stderr[-2000:])
    print('ALL OK:', ok_all)
