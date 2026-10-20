"""run_all.py -- run every T09 script and store its output in expected_output/<script>.txt.
Runtime: about 1 min (check_08 about 40 s). Scripts run one after another (never in parallel)."""
import subprocess, sys, pathlib, time
here = pathlib.Path(__file__).resolve().parent
scripts = ['printed_inputs.py', 'derived.py', 'check_01_box_on_y.py', 'check_02_extraction.py', 'check_03_powers.py',
           'check_04_pointwise_D4.py', 'check_05_flat_analogue.py', 'check_06_move_a.py',
           'check_07_independent.py', 'check_08_sphere.py', 'check_09_seq_recheck.py']
(here/'expected_output').mkdir(exist_ok=True)
for s in scripts:
    t0 = time.time()
    out = subprocess.run([sys.executable, s], cwd=here, capture_output=True, text=True)
    txt = out.stdout + (('\n[stderr]\n' + out.stderr) if out.returncode else '')
    txt = '\n'.join(l for l in txt.splitlines() if not l.startswith('runtime '))
    (here/'expected_output'/(s.replace('.py', '.txt'))).write_text(txt + '\n')
    print(f'{s:28s} exit {out.returncode}  {time.time() - t0:5.1f} s')
