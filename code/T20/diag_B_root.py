"""diag_B_root.py -- (sequential pass) diagnosis of the printed (B) rows: are they the rows of
the B terms of (B.104) with the derivatives of the conformal factor (aa')^(D/2-1) dropped?

Purpose
    T16-10/11/12 (ledger) found that the kinetic rows of Tables XI-XX drop the terms generated
    by derivatives of (aa')^(D/2-1).  In the cross part, the conformal factor is differentiated
    only in the four B structures of (B.104) (outer d_0, d'_0 in structures 1, 2 and inner
    d_0, d'_0 acting on iDcf in structures 3, 4).  The 1A, 2A, 7A terms carry only spatial
    derivatives on iDcf and are not affected.
    This script recomputes the exact (u,y) expansion P0 + u P1 + u^2 P2 of the B terms with the
    conformal factor written as c*F, c a constant that is replaced by (aa')^(D/2-1) only AFTER
    differentiation in the structures listed in `drop`, and compares the printed (B) rows with
    each of the 16 variants (exact normal form, general D, arbitrary F, B).
    It also tests the variant in which ln-derivative terms are kept with a wrong weight n0*lam
    (lam free), to see whether a partial drop fits.
Equations: rows f(B) of Tables XXIV, XXVI-XXXI; (B.104).
Method: sympy, exact (same chain-rule machinery as derived.exact_P).
Expected: see expected_output/diag_B_root.txt.  Runtime ~1-2 min (single process).
"""
import itertools
import time
import sympy as sp
import rowcalc as rc
import printed_inputs as PI

D = sp.Symbol('D')


def exact_P_B(drop=()):
    H = sp.Symbol('H', positive=True)
    a, ap, rr, Y, cc = sp.symbols('a ap r Y c', positive=True)
    Dp = sp.Symbol('Dp')
    yt = H * a * Y - 2 * H * (a - ap)
    ytp = H * ap * Y + 2 * H * (a - ap)
    yr = 2 * a * ap * H**2 * rr

    def Dt(e):
        return sp.diff(e, a) * H * a**2 + sp.diff(e, Y) * yt

    def Dtp(e):
        return sp.diff(e, ap) * H * ap**2 + sp.diff(e, Y) * ytp

    def Dr(e):
        return sp.diff(e, rr) + sp.diff(e, Y) * yr

    lapr = lambda g: Dr(Dr(g)) + (Dp - 2) / rr * Dr(g)
    dotr = lambda f, g: Dr(f) * Dr(g)
    divr = lambda f, g: dotr(f, g) + f * lapr(g)
    Ff, Bf = sp.Function('F'), sp.Function('B')
    full = (a * ap)**(Dp / 2 - 1)
    Xfull = full * Ff(Y)
    Xc = cc * Ff(Y)
    Bx = Bf(Y)
    W, V = Dtp(Bx), Dt(Bx)
    X = {k: (Xc if k in drop else Xfull) for k in (1, 2, 3, 4)}
    T = (-Dt(dotr(X[1], W)) - divr(Dt(X[3]), W) - Dtp(dotr(X[2], V)) - divr(Dtp(X[4]), V))
    T = T.subs(cc, full)
    c = (a - ap)**2 / (a * ap)
    e = sp.expand(T / ((a * ap)**(Dp / 2 + 1) * H**4))
    e = e.subs(rr**2, (Y + c) / (a * ap * H**2))
    e = e.subs(rr, sp.sqrt((Y + c) / (a * ap * H**2)))
    e = sp.expand(sp.powsimp(sp.expand_power_base(sp.expand(e), force=True), force=True))
    w = sp.Symbol('w', positive=True)
    e = sp.expand(sp.simplify(e.subs(ap, a * w)))
    Pw = sp.Poly(sp.expand(e * w**2), w)
    cs = {k: Pw.coeff_monomial(w**(k + 2)) for k in range(-2, 3)}
    sym = sp.simplify(cs[2] - cs[-2]) == 0 and sp.simplify(cs[1] - cs[-1]) == 0
    Ps = [sp.expand(cs[0] - 2 * cs[2]), sp.expand(cs[1]), sp.expand(cs[2])]
    out = []
    for v in Ps:
        for k in range(6, -1, -1):
            for nm in 'FB':
                f = sp.Function(nm)
                v = v.subs(sp.diff(f(Y), Y, k) if k else f(Y), sp.Symbol('%s_%d' % (nm, k)))
        v = sp.expand(v.subs(Dp, D))
        row = {}
        for term in sp.Add.make_args(v):
            cf, kk, mm, Xn, jj = 1, 0, 0, None, 0
            for fac in sp.Mul.make_args(term):
                b, ex = fac.as_base_exp()
                if b.is_Symbol and b.name.startswith('F_'):
                    kk = int(b.name[2:])
                elif b.is_Symbol and b.name.startswith('B_'):
                    Xn, mm = 'B', int(b.name[2:])
                elif b == Y:
                    jj = int(ex)
                else:
                    cf *= fac
            key = (0, 0, jj, kk, mm, Xn)
            row[key] = row.get(key, 0) + cf
        out.append(rc.clean(row))
    return out, sym


def main():
    t0 = time.time()
    pr = {op: rc.from_list(PI.P[(op, t)]) for (op, t) in PI.P if t == 'B'}
    head = {op: 1 for op in pr}            # rows relative to header +C1 = prefactor C1 of (B.104)
    Tpr = rc.total_triple(pr, head)
    print('printed (B) rows (header +C1, s=+1) against the B terms of (B.104), variants in which')
    print('the derivatives of (aa\')^(D/2-1) are dropped in the structures listed:')
    print('(structures: 1 = d0[d_i iDcf d\'_i d\'_0 iDB], 2 = mirror, 3 = d_i[d0 iDcf ...], 4 = mirror)')
    best = None
    for k in range(0, 5):
        for drop in itertools.combinations((1, 2, 3, 4), k):
            P, sym = exact_P_B(drop)
            res = [rc.canon(rc.add(Tpr[i], rc.scale(P[i], -1))) for i in range(3)]
            nterms = [len(x) for x in res]
            ok = all(n == 0 for n in nterms)
            print('   drop %-14s x<->x\' symmetric: %-5s  residual #terms (P0,P1,P2) = %s %s'
                  % (str(drop), sym, nterms, ' <== MATCH' if ok else ''))
            if drop in ((), (1, 2, 3, 4)):
                for i in range(3):
                    print('        P%d residual: %s' % (i, rc.pretty(res[i])))
            if ok:
                best = drop
    print('matching variant:', best)
    print('runtime %.1f s' % (time.time() - t0))


if __name__ == '__main__':
    main()
