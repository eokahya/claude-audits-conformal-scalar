"""
check_exact.py -- T06: EXACT symbolic test (generic p, q and general D) of the
derived Table VI and of the printed Table VI (as printed and corrected).

Purpose
    Upgrade the 30-digit pointwise tests to an exact identity in the exponents
    p, q of F = y^p, A = y^q and in the dimension D.

Method (independent of the analytic reduction of the notes)
    y = a a' H^2 (r^2 - (eta-eta')^2) from Paper A (33) with a = -1/(H eta);
    Box from Paper A (62) with the radial Laplacian d_r^2 + (D-2)/r d_r (exact on
    functions of r = ||x - x'|| in D-1 space dimensions).  For a symbolic exponent
    s, the ratio  R_X(s) = X[y^s] / y^s  is computed by brute-force differentiation
    and is a rational function of (eta, eta', r, H, D, s).  Each table entry,
    evaluated with F = y^p, A = y^q (zero integration constants), is a finite sum
    sum_k c_k(p,q,D) y^(p+q+k); hence
        residual / y^(p+q) = sum_X sum_k c_k  y^k R_X(p+q+k) - R_lhs ,
    a rational function that must vanish identically.  It is put over a common
    denominator and the numerator is expanded.

Expected result
    derived table: residual == 0 exactly.
    printed table with primes restored and beta1<->beta2: residual == 0 exactly.
    printed table as printed: residual != 0.
    Runtime: ~2 min.
"""
import sympy as sp
from iops import Y, evalI, _terms
from printed_inputs import D as Dsym, default_inputs
from derived import assemble
from printed_targets import printed_table

H = sp.Symbol('H', positive=True)
t, tp, rr = sp.symbols('t tp rr')
s, p, q, D = sp.symbols('s p q D')
a, ap = -1/(H*t), -1/(H*tp)
yc = a*ap*H**2*(rr**2 - (t - tp)**2)
lap = lambda e: sp.diff(e, rr, 2) + (D - 2)/rr*sp.diff(e, rr)
box = lambda e: -sp.diff(e, t, 2)/a**2 - (D - 2)*H/a*sp.diff(e, t) + lap(e)/a**2
m, n = a*ap, a**2 + ap**2
OPF = {'alpha': lambda f: m**2*box(box(f)), 'beta1': lambda f: m**2*H**2*box(f),
       'beta2': lambda f: m*n*H**2*box(f), 'gamma1': lambda f: m**2*H**4*f,
       'gamma2': lambda f: m*n*H**4*f, 'gamma3': lambda f: m*(a + ap)**2*H**4*f,
       'delta': lambda f: n*lap(box(f)), 'eps1': lambda f: m*H**2*lap(f),
       'eps2': lambda f: n*H**2*lap(f), 'eps3': lambda f: (a + ap)**2*H**2*lap(f),
       'zeta': lambda f: lap(lap(f))}
ys = sp.Symbol('ys', positive=True)   # stands for y(x;x') inside the ratios


def R_of(opname):
    f = sp.Function('f')
    # generic-function route: X[f(y)] = sum_k poly_k * f^(k)(y); then f = y^s
    expr = OPF[opname](f(yc))
    # replace f^(k)(yc) by s(s-1)..(s-k+1) ys^(s-k)  -> divide by ys^s
    expr = expr.doit()
    repl = {}
    for sub in expr.atoms(sp.Subs):
        der = sub.args[0]
        k = sum(c for _, c in der.variable_count)
        repl[sub] = sp.ff(s, k)*ys**(-k)
    expr = expr.xreplace(repl)
    expr = expr.subs(f(yc), 1)
    return sp.cancel(sp.together(expr))


def R_lhs():
    F_, A_ = sp.Function('Ff'), sp.Function('Af')
    expr = (sp.diff(A_(yc), t, 2, tp, 2)).doit()
    repl = {}
    for sub in expr.atoms(sp.Subs):
        k = sum(c for _, c in sub.args[0].variable_count)
        repl[sub] = sp.ff(q, k)*ys**(-k)
    expr = expr.xreplace(repl)
    return sp.cancel(sp.together(expr))   # times y^(p+q) overall (F = y^p factor = 1)


print('computing R_X(s) for the eleven operators ...', flush=True)
RX = {o: R_of(o) for o in OPF}
RL = R_lhs()
# eliminate rr: rr^2 = ys/(a a' H^2) + (t-tp)^2   (ys is y itself)
rr2 = ys/(a*ap*H**2) + (t - tp)**2


def to_y(e):
    e = sp.together(e)
    num, den = sp.fraction(e)
    num = sp.expand(num); den = sp.expand(den)
    # only even powers of rr can appear (functions of r^2) -- check and substitute
    num = sp.Poly(num, rr); den = sp.Poly(den, rr)
    def sub(P):
        out = 0
        for (k,), c in P.terms():
            if k % 2:
                raise ValueError('odd power of r')
            out += c*rr2**(k//2)
        return out
    return sp.cancel(sp.together(sub(num)/sub(den)))


RX = {o: to_y(v) for o, v in RX.items()}
RL = to_y(RL)
print('done.', flush=True)


def exact_residual(table):
    total = -RL
    for o, fX in table.items():
        fX = sp.sympify(fX)
        if fX == 0:
            continue
        fX = evalI(fX.subs(Dsym, D))
        for c, e in _terms(fX):
            k = sp.simplify(e - (p + q))
            total += c*ys**k*RX[o].subs(s, e)
    num, den = sp.fraction(sp.together(total))
    return sp.expand(num)


Fy, Ay = Y**p, Y**q
inp = default_inputs()
T, _ = assemble(inp, Fy, Ay)
print('derived table               : residual numerator =', exact_residual(T))
for primes, swap in [(False, False), (True, False), (False, True), (True, True)]:
    res = exact_residual(printed_table(Fy, Ay, primes, swap))
    print(f'printed, primes={primes!s:5s} swap={swap!s:5s}: residual numerator',
          '== 0' if res == 0 else f'!= 0 ({len(sp.Add.make_args(res))} terms)')
