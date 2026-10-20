"""check_G10a_keyintegrals.py -- G10 part (a): C Tables IV-VII by three independent routes.

Purpose / equations checked
    S_K[f] = -(i H^4/16 pi^2) int d^4x' a'^K {f(y++/4) - f(y+-/4)}, K = 1..4, f = 1/x, ln x/x, ln x, ln^2 x
    (C Tables IV-VII, (49)-(53), Appendix C), with a(eta_i) = 1, H = 1.

Method
    L : g10_engine route L -- light-cone distributions, exact closed forms (all orders in 1/a, with
        ln(1-1/a) and Li2(1/a)); expanded through a^-3 for comparison.
    K : the prior KW08 engine W(q = K, ...) (engine_kw08.py, unchanged), generalized to K = 1, 2 simply
        by calling it with q = K; 1/x and ln x/x from its ln x and ln^2 x through C (45)-(46) and
        Dop = Box/H^2 at k = 0 (C (47) with (54)).
    Q : numerical contour quadrature (no jump formulas, no identities) at a = 50 and a = 400,
        compared with the exact closed forms of route L (mpmath) and with the printed truncated entries.
    Printed entries (printed_G10.KEY) are compared with route L through their retained order; the
    first omitted term is compared with the printed O(.) claim.

Expected result
    L = K exactly through a^-3 for all 16 entries; Q agrees with exact L to <= 1e-9 relative at a = 50,
    400; every retained printed term is correct; the printed O(.) claims understate the remainder by one
    power of ln a in 6 entries (Table IV ln^2 x; Table V 1/x, ln x/x, ln x, ln^2 x; Table VII ln x/x),
    as stated in ledger T30-3.  Final line 'G10a: ALL CHECKS PASSED'.
Runtime ~ 20 s.
"""
import sympy as sp
import mpmath as mp
import g10_engine as G
import engine_kw08 as E
import printed_G10 as P

a, La = G.a, G.La
FS = ['W', 'L', 'ln', 'ln2']
NAME = {'W': '1/x', 'L': 'ln x/x', 'ln': 'ln x', 'ln2': 'ln^2 x'}
TABLE = {1: 'IV', 2: 'V', 3: 'VI', 4: 'VII'}
ok = True


def kw08(K, f, order=5):
    lnx = E.W(K, 'ln', order=order).subs(E.La, La).subs(E.a, a)
    ln2 = E.W(K, 'ln2', order=order).subs(E.La, La).subs(E.a, a)
    if f == 'ln':
        return lnx
    if f == 'ln2':
        return ln2
    if f == 'W':                                  # (45): 1/x = Dop ln x + 3, Delta[3] = 0
        return G.Dop_series(lnx)
    if f == 'L':                                  # (46): ln x/x = Dop[ln^2/2 - ln] + 3 ln x - 2
        return sp.expand(G.Dop_series(ln2/2 - lnx) + 3*lnx)


def lead(expr):
    """leading term (a-power, ln-power) of a Laurent polynomial in a with La"""
    best = None
    for t in sp.Add.make_args(sp.expand(expr)):
        if t == 0:
            continue
        ap = G.apower(t)
        lp = sp.degree(t, La) if t.has(La) else 0
        key = (ap, lp)
        if best is None or key > best[0]:
            best = (key, t)
    return best


print('== (a1) route L (exact light-cone) vs route K (prior KW08 engine via (45)-(46)), through a^-3 ==')
for K in (1, 2, 3, 4):
    for f in FS:
        L3 = G.S_series(K, f, 3)
        K3 = G.truncate(kw08(K, f), 3)
        d = sp.simplify(L3 - K3)
        ok &= (d == 0)
        print('  K=%d %-7s L - K = %s' % (K, NAME[f], d))

print('\n== (a2) route L vs printed Tables IV-VII (retained terms; first omitted term vs printed O(.)) ==')
underst = []
for K in (1, 2, 3, 4):
    for f in FS:
        pr, claim = P.KEY[K][f]
        ser = G.S_series(K, f, 4)
        rem = sp.expand(ser - pr)
        # retained terms must cancel: the remainder must be o(retained order)
        (ap, lp), t = lead(rem)
        retained_ok = ap <= claim[0]
        ok &= retained_ok
        tag = 'as printed' if (ap, lp) == claim or (ap, lp) < claim else 'UNDERSTATED (one more ln a)'
        if tag != 'as printed':
            underst.append((TABLE[K], NAME[f]))
        # first omitted order, all terms
        first = sum(tt for tt in sp.Add.make_args(rem) if G.apower(tt) == ap)
        print('  Table %-4s %-7s retained terms correct: %s;  first omitted: %s ;  printed O(a^%d ln^%d a): %s'
              % (TABLE[K], NAME[f], retained_ok, sp.factor(first), claim[0], claim[1], tag))
print('  understated remainders:', underst)
ok &= (len(underst) == 6)

print('\n== (a3) route Q (numerical contour quadrature) vs exact closed forms (route L) and the print ==')
mp.mp.dps = 30
worst = 0.0
for aval in (50, 400):
    for K in (1, 2, 3, 4):
        for f in FS:
            ex = G.S_exact(K, f)
            exv = complex(sp.N(ex.subs(a, aval), 25))
            q = G.S_quad(K, f, aval)
            pr = P.KEY[K][f][0]
            prv = float(sp.N(pr.subs({La: sp.log(aval), a: aval}), 20))
            rel = abs(q - exv.real)/max(abs(exv.real), 1e-30)
            worst = max(worst, rel)
            print('  a=%3d K=%d %-7s quad = % .14e  exact = % .14e  rel.diff = %.1e  (exact - printed = % .3e;'
                  ' Im exact = %.0e)' % (aval, K, NAME[f], q, exv.real, rel, exv.real - prv, abs(exv.imag)))
print('  worst relative difference quad/exact: %.2e' % worst)
ok &= worst < 1e-9

print('\n== (a4) exact closed forms (route L), a few, for the record ==')
for K, f in ((1, 'W'), (2, 'W'), (2, 'ln'), (2, 'L')):
    print('  S_%d[%s] =' % (K, NAME[f]), sp.simplify(G.S_exact(K, f)))

print('\nG10a: ALL CHECKS PASSED' if ok else '\nG10a: FAILURES')
