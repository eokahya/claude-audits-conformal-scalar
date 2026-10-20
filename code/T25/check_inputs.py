"""
check_inputs.py -- T25: checks of the inputs (printed Totals; corrected R2/R3 Totals of T22).

Checks
  (1) The printed Totals of Tables XXI-XXXI used here (printed_inputs.py, first-draft transcription) against the
      independent transcription of T22 (code/T22/printed_targets.py), if that file is present.
  (2) The corrected R2 and R3 Totals (corrected_inputs.py, machine-transcribed) against T22's own output
      (code/T22/expected_output/derived.txt), if present: every coefficient is re-parsed and compared exactly.
  (3) Independent consistency of R2 and R3 at the most singular order that the truncated Totals determine:
      the pointwise kernel sum_X X[f_X] = H^4 (aa')^(D/2-1) [p^2 Phi_pp + p s Phi_ps + s^2 Phi_ss]
      (p = aa', s = a^2+a'^2) is built here from scratch with
         Box f = H^2 Bop f, Bop f = (4y-y^2) f'' + D(2-y) f',  Lap f = aa' H^2 [P f + (s/p) Q f],
         P f = 4(y-2) f'' + 2(D-1) f',  Q f = 4 f''   (exact chain rule; a - a' = aa' H Delta eta),
      and the coefficient of y^(-1-D) (the only order of the integer family that the coefficients up to y^(3-D)
      fix completely: zeta's Lap^2 lowers the power by 4) must agree between R2 and R3 (both must vanish there).
Expected: (1), (2) identical; (3) R2 = R3 = 0 at y^(-1-D) in Phi_pp, Phi_ps, Phi_ss.   Runtime: a few seconds.
Run:  python3 check_inputs.py
"""
import importlib.util
import os
import re
import sympy as sp

import printed_inputs as PI
import corrected_inputs as CI

D = sp.Symbol('D')
HERE = os.path.dirname(os.path.abspath(__file__))
T22 = os.path.join(HERE, '..', 'T22')
ok_all = True


def report(label, ok):
    global ok_all
    ok_all &= bool(ok)
    print('   %-80s %s' % (label, 'OK' if ok else 'FAIL'))


def check_printed():
    path = os.path.join(T22, 'printed_targets.py')
    if not os.path.exists(path):
        print('   (T22 printed_targets.py not found; skipped)')
        return
    spec = importlib.util.spec_from_file_location('t22_printed_targets', path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    for X, (p, q, phi) in PI.TOTALS.items():
        t = mod.PRINTED[X]
        ok = (sp.simplify(p - t['c_Dm1']) == 0 and sp.simplify(q - t['c_Dm2']) == 0 and sp.simplify(phi - t['fin']) == 0
              and t['c_D'] == 0)
        report('printed Total %-7s: T25 transcription = T22 transcription' % X, ok)


def check_corrected():
    path = os.path.join(T22, 'expected_output', 'derived.txt')
    if not os.path.exists(path):
        print('   (T22 derived.txt not found; skipped)')
        return
    txt = open(path).read()
    for key, label in (('R2', 'SEQUENTIAL PASS, R2'), ('R3', 'SEQUENTIAL PASS, R3')):
        sec = [s for s in re.split(r'^=== ', txt, flags=re.M) if s.startswith(label)][0]
        blocks = re.split(r'^Table \S+\s+f_', sec, flags=re.M)[1:]
        src = CI.R2 if key == 'R2' else CI.R3
        for b in blocks:
            lines = b.strip().split('\n')
            op = lines[0].strip()
            vals = {}
            for ln in lines[1:]:
                ln = ln.strip()
                for k, pat in (('c_D', r'\(1/y\)\^D\s+:\s+(.*)$'), ('c_Dm1', r'\(1/y\)\^\{D-1\}\s+:\s+(.*)$'),
                               ('c_Dm2', r'\(1/y\)\^\{D-2\}\s+:\s+(.*)$')):
                    m = re.match(pat, ln)
                    if m:
                        vals[k] = sp.sympify(m.group(1), locals={'D': D})
                m = re.match(r'\(1/y\)\^\{D-3\}\s+:\s+(.*)\s+\[y\^\{1-D/2\} half x int:\s+(.*) \]$', ln)
                if m:
                    vals['a3'] = sp.sympify(m.group(1), locals={'D': D})
                    vals['b1'] = sp.sympify(m.group(2), locals={'D': D})
                m = re.match(r'D=4 1/y\s+:\s+pole (\S+); \[(.*) \+ \((.*)\) ln\(y/4\)\]/y; more singular slots: (.*)$', ln)
                if m:
                    vals['c4'] = sp.sympify(m.group(2))
                    ex = m.group(4)
                    m1 = re.search(r'\(-2, -1\): (.*?)(?=, \(-|\}$)', ex)
                    m2 = re.search(r'\(-1, 0\): (.*?)(?=, \(-|\}$)', ex)
                    vals['c_Dp1'] = sp.sympify(m1.group(1), locals={'D': D}) if m1 else 0
                    vals['h0'] = sp.sympify(m2.group(1), locals={'D': D}) if m2 else 0
            ok = all(sp.simplify(vals[k] - src[op][k]) == 0 for k in vals)
            report('%s %-7s: corrected_inputs = T22 derived.txt' % (key, op), ok)


def canonical(src, order):
    """coefficients of y^(order - D) in Phi_pp, Phi_ps, Phi_ss (integer family; Totals up to y^(3-D))."""
    sig = sp.Symbol('sigma')
    # maps on y^sigma -> {shift: coefficient}
    Bop = {-1: 2 * sig * (2 * sig - 2 + D), 0: -sig * (sig - 1 + D)}
    Pm = {-2: -8 * sig * (sig - 1), -1: 4 * sig * (sig - 1) + 2 * (D - 1) * sig}
    Qm = {-2: 4 * sig * (sig - 1)}

    def apply(mp, f):
        out = {}
        for s0, c in f.items():
            for sh, cc in mp.items():
                out[s0 + sh] = out.get(s0 + sh, 0) + c * cc.subs(sig, s0 - D)
        return out
    # f as {k: c} meaning c y^(k - D)
    def f_of(X):
        r = src[X]
        return {-1: r['c_Dp1'], 0: r['c_D'], 1: r['c_Dm1'], 2: r['c_Dm2'], 3: r['a3']}

    def add(acc, f, c=1):
        for k, v in f.items():
            acc[k] = acc.get(k, 0) + c * v
    pp, ps, ss = {}, {}, {}
    add(pp, apply(Bop, apply(Bop, f_of('alpha'))))
    add(pp, apply(Bop, f_of('beta1')))
    add(ps, apply(Bop, f_of('beta2')))
    add(pp, f_of('gamma1'))
    add(ps, f_of('gamma2'))
    add(ps, f_of('gamma3')); add(pp, f_of('gamma3'), 2)
    add(ps, apply(Pm, apply(Bop, f_of('delta')))); add(ss, apply(Qm, apply(Bop, f_of('delta'))))
    add(pp, apply(Pm, f_of('eps1'))); add(ps, apply(Qm, f_of('eps1')))
    add(ps, apply(Pm, f_of('eps2'))); add(ss, apply(Qm, f_of('eps2')))
    e3 = f_of('eps3')
    add(ps, apply(Pm, e3)); add(ss, apply(Qm, e3)); add(pp, apply(Pm, e3), 2); add(ps, apply(Qm, e3), 2)
    z = f_of('zeta')
    add(pp, apply(Pm, apply(Pm, z))); add(ps, apply(Qm, apply(Pm, z))); add(ps, apply(Pm, apply(Qm, z)))
    add(ss, apply(Qm, apply(Qm, z)))
    return [sp.factor(sp.simplify(acc.get(order, 0))) for acc in (pp, ps, ss)]


def main():
    print('(1) printed Totals: two independent transcriptions')
    check_printed()
    print('(2) corrected Totals: corrected_inputs.py vs T22 output')
    check_corrected()
    print('(3) canonical form at y^(-1-D) (coefficients of p^2, p s, s^2)')
    c2 = canonical(CI.R2, -1)
    c3 = canonical(CI.R3, -1)
    print('   R2:', c2)
    print('   R3:', c3)
    report('R2 = R3 at y^(-1-D)', all(sp.simplify(x - y) == 0 for x, y in zip(c2, c3)))
    print('ALL CHECKS PASSED' if ok_all else 'SOME CHECK FAILED')


if __name__ == '__main__':
    main()
