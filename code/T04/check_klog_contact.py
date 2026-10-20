"""check_klog_contact.py -- A (64): the de Sitter breaking term k ln(aa') and the contact terms.

Paper A = arXiv:1409.7753v2.  Independent of derived.py.

Purpose and equations checked
    (a) Any function of the form f(eta) + g(eta') (in particular k ln(a a') of A (47)) is annihilated by each of the
        four terms of A (26) (component brute force, D = 4, generic f, g, each tensor factor T^A, T^B, T^C), and by
        each of the seven structures of A (66).  Single factors such as d0^2 do not annihilate it: the nabla^2 of the
        structure nabla^2 [d0^2 + d0'^2] is what removes it there.
    (b) Illustration (not a proof) of the dimensional-regularization rule used for the contact terms.  Every contact
        term of the derivative structures acting on A, B, C is a finite sum c(x,x') d^n delta^D(x-x').  Multiplied by
        F(y), and with the derivatives moved off the delta function, it becomes a sum of coincidence values of
        d^m F, i.e. of D-dependent powers y^(1-D/2-j) times smooth factors.  These vanish where Re D is small enough,
        and their analytic continuation is zero.  Shown: the exponents of y in d0 d0' F and d0^2 d0'^2 F, and the
        numerical limit x' -> x of F, d0 d0' F, d0^2 d0'^2 F at D = -5 (-> 0) versus D = 3.5 (diverges).

Expected result   (a) True for all items, plus a nonzero single derivative;  (b) exponents 1-D/2-j, j = 0..4;
                  values -> 0 for D = -5, growing for D = 3.5.
Runtime  ~5 s.     Run: python3 check_klog_contact.py
"""
import itertools
import sympy as sp
import mpmath as mp
import printed_inputs as PI

mp.mp.dps = 30


def part_a():
    Dv = 4
    X = sp.symbols('x0:4', real=True)
    Y = sp.symbols('y0:4', real=True)
    f, g = sp.Function('f'), sp.Function('g')
    h = f(X[0]) + g(Y[0])                                        # e.g. k ln a(eta) + k ln a(eta')
    R = range(Dv)
    etad = [-1, 1, 1, 1]
    Tl = PI.T_components(Dv)
    res = {}
    for I in 'ABC':
        T = lambda m, n, r, s: etad[m] * etad[n] * etad[r] * etad[s] * Tl[I](m, n, r, s)
        box = lambda e, V: sum(etad[m] * sp.diff(e, V[m], 2) for m in R)
        t1 = sum(T(m, m, r, r) * etad[m] * etad[r] for m in R for r in R) * box(box(h, X), Y)
        t2 = -sum(T(m, n, r, r) * etad[r] * sp.diff(box(h, Y), X[m], X[n]) for m, n, r in itertools.product(R, R, R))
        t3 = -sum(T(m, m, r, s) * etad[m] * sp.diff(box(h, X), Y[r], Y[s]) for m, r, s in itertools.product(R, R, R))
        t4 = sum(T(m, n, r, s) * sp.diff(h, X[m], X[n], Y[r], Y[s]) for m, n, r, s in itertools.product(R, R, R, R))
        res[I] = [sp.simplify(e) == 0 for e in (t1, t2, t3, t4)]
    lap = lambda e: sum(sp.diff(e, X[i], 2) for i in range(1, Dv))
    structs = {'d0^2 d0p^2': sp.diff(h, X[0], 2, Y[0], 2), 'nabla^4': lap(lap(h)),
               'nabla^2 (d0^2 + d0p^2)': lap(sp.diff(h, X[0], 2) + sp.diff(h, Y[0], 2)),
               'nabla^2 d0 d0p': lap(sp.diff(h, X[0], Y[0]))}
    s_ok = {k: sp.simplify(v) == 0 for k, v in structs.items()}
    single = sp.diff(h, X[0], 2)
    return res, s_ok, single


def part_b():
    D = sp.Symbol('D')
    y = sp.Symbol('y', positive=True)
    F = (4 / y)**(D / 2 - 1)
    # chain-rule content of d0 d0' F and d0^2 d0'^2 F in terms of F^(j)(y): the powers of y that appear
    powers = []
    for j in range(5):                                                       # F^(j) = c_j y^(1-D/2-j)
        ratio = sp.simplify(sp.diff(F, y, j) / (4 / y)**(D / 2 - 1) * y**j)  # must be y-independent
        assert sp.simplify(sp.diff(ratio, y)) == 0
        powers.append('y^(%s)' % sp.simplify(1 - D / 2 - j))
    # numerical approach x' -> x along a spacelike direction in explicit coordinates (D-independent geometry)
    H = sp.Rational(1)
    x0, x1, y0, y1 = sp.symbols('x0 x1 y0 y1', real=True)
    a, ap = -1 / (H * x0), -1 / (H * y0)
    yy = a * ap * H**2 * ((x1 - y1)**2 - (x0 - y0)**2)
    rows = []
    for Dval in (sp.Integer(-5), sp.Rational(7, 2)):
        Fx = (4 / yy)**(Dval / 2 - 1)
        e1 = sp.diff(Fx, x0, y0)
        e2 = sp.diff(Fx, x0, 2, y0, 2)
        vals = []
        for eps in (sp.Rational(1, 10), sp.Rational(1, 100), sp.Rational(1, 1000)):
            pt = {x0: -1, x1: 0, y0: -1 + eps / 3, y1: eps}
            vals.append(tuple(mp.nstr(mp.mpf(sp.N(abs(e.subs(pt)), 30)), 4) for e in (Fx, e1, e2)))
        rows.append((Dval, vals))
    return powers, rows


if __name__ == '__main__':
    res, s_ok, single = part_a()
    print('(a) f(eta)+g(eta\') through the four terms of (26), per tensor factor:', res)
    print('    through the four structure types of (66):', s_ok)
    print('    but d0^2 [f(eta)+g(eta\')] =', single, '(nonzero)')
    powers, rows = part_b()
    print('(b) F^(j)(y) = c_j y^(1-D/2-j):', powers)
    print('    |F|, |d0 d0\' F|, |d0^2 d0\'^2 F| as x\' -> x (eps = 1e-1, 1e-2, 1e-3), spacelike approach:')
    for Dval, vals in rows:
        print(f'      D = {Dval}:', vals)
    print('    -> the coincidence values vanish where Re D is small enough (D = -5) and diverge near D = 4:')
    print('       their dimensionally regulated value is the analytic continuation of 0, i.e. 0.')
