"""Beyond the simplification (54) of Paper C: the full SK source of (27), expanded exactly in k (T33).

Purpose
    Keep everything that (54) throws away -- the exact tree mode u0(eta',k) = exp(-ik eta')/sqrt(2k) of
    (23), the phase exp(i k.(x'-x)), the k^2/(a^2 H^2) part of (47), and ALL rows of Tables I-III,
    including the nabla^2 rows -- and compute, row by row, the right-hand side of (27),
        R(a,k) = -(1/a^2) int d eta' u0(eta',k) int d^3x' M1^2(x;x') exp(i k.(x'-x)),
    in units of u0(0,k) H^4/(4 pi)^2, through order k^NMAX.  The k^0 term is exactly the result under (54).

Method (H = 1; k stands for k/H)
    M1^2 nonlocal = i c w_T (H^4/(4pi)^4) a^p a'^q H^4 (Box/H^2)^n (Lap/H^2)^l {f(y++/4) - f(y+-/4)}
    (C (43), Tables I-III, SK rule of (55)); scale factors and ln(aa') stand to the left.  Then
        R = sum c w_T a^(p-2) D_k^n (-k^2)^l G_q[f],
        G_q[f] = -(i/16 pi^2) int d eta' a'^q [u0(eta')/u0(0)] int d^3r e^{ik.r} Delta f,
    with
        u0(eta')/u0(0) = exp(i w),  w = k/a'          (C (23), eta' = -1/a'; FIRST order in w)
        angular average of e^{ik.r} = sin(kr)/(kr)     (C (52), with Dx = r)
        Box/H^2 -> D_k = Dop - k^2/a^2,  Lap -> -k^2    (C (47), (48))
        1/x -> D_k ln x,  ln x/x -> D_k(ln^2 x/2 - ln x) + 3 ln x   (C (45), (46); constants drop)
    Each term is reduced to the closed-form engine (engine_cc.py) with shifted a'-power (nu) and r^(2m)
    weight (m).  The integrand is entire in k on a compact region, so the expansion converges for every
    fixed a and k.
    Differences from the KW08 script kexp.py (prior audit): u-ratio exp(iw) instead of (1-iw)exp(iw);
    prefactor a^(p-2) instead of a^(p-4); three tables with weights; ln(aa') factors; f = ln x appears.

Usage
    python3 kexp_cc.py [N]        (N = maximal power of k; default 6)

Expected result (N = 6, see expected_output/kexp_cc_N6.txt)
    Non-falling part per row and per order k^n.  a ln a and a terms occur only in rows 5-8 of each table
    and at every order in k (first correction at k^1); the totals are printed at the end.

Runtime: N = 6: about 1-2 min.
"""
import sys
import sympy as sp
from engine_cc import W, Dop, truncate, La, a

k = sp.Symbol('k', positive=True)
w = sp.Symbol('w')
ORDER = 3


class KExpansionCC:
    """k-expansion of the CC source.  tree_mode='CC': u0(eta')/u0(0) = e^{iw};
    tree_mode='MMC' reproduces the KW08 ratio (1-iw)e^{iw} (used only as a regression test)."""

    def __init__(self, nmax, tree_mode='CC', order=ORDER, keep=None):
        """keep: dict of switches for the four pieces that (54) drops (all True = full calculation):
             'u'     : u0(eta')/u0(0) exact            (False: -> 1)
             'phase' : sin(kr)/(kr) from e^{ik.(x'-x)}  (False: -> 1)
             'k2box' : the -k^2/(a^2 H^2) part of (47)  (False: D_k -> Dop)
             'lap'   : the nabla^2 rows                 (False: dropped)"""
        self.NMAX = nmax
        self.order = order
        self.keep = dict(u=True, phase=True, k2box=True, lap=True)
        self.keep.update(keep or {})
        if tree_mode == 'CC':
            Useries = sp.series(sp.exp(sp.I*w), w, 0, nmax + 1).removeO()
        elif tree_mode == 'MMC':
            Useries = sp.series((1 - sp.I*w)*sp.exp(sp.I*w), w, 0, nmax + 1).removeO()
        else:
            raise ValueError(tree_mode)
        self.cU = {n: Useries.coeff(w, n) for n in range(nmax + 1)}
        self.cS = {m: sp.Rational((-1)**m, sp.factorial(2*m + 1)) for m in range(nmax//2 + 1)}
        if not self.keep['u']:
            self.cU = {n: (1 if n == 0 else 0) for n in range(nmax + 1)}
        if not self.keep['phase']:
            self.cS = {m: (1 if m == 0 else 0) for m in range(nmax//2 + 1)}
        self._G = {}
        self._F = {}

    def ktrunc(self, f):
        f = sp.expand(f)
        return sp.expand(sum(f.coeff(k, n)*k**n for n in range(self.NMAX + 1)))

    def G(self, q, g, lnap=False, j=0):
        """k-expanded -(i/16pi^2) int d eta' a'^q [ln a']^lnap [u0(eta')/u0(0)] int d^3r e^{ik.r} Delta g"""
        key = (q, g, lnap, j)
        if key in self._G:
            return self._G[key]
        res = 0
        for nu in range(self.NMAX + 1):
            if self.cU[nu] == 0:
                continue
            for m in range(self.NMAX//2 + 1):
                if nu + 2*m > self.NMAX or self.cS[m] == 0:
                    continue
                res += self.cU[nu]*self.cS[m]*k**(nu + 2*m)*W(q, g, nu=nu, m=m, j=j, order=self.order, lnap=lnap)
        self._G[key] = sp.expand(res)
        return self._G[key]

    def Dk(self, f):
        """Box/H^2 acting on F(eta) e^{i k.x}, divided by e^{i k.x}:  Dop - k^2/a^2   (C (47))"""
        if not self.keep['k2box']:
            return self.ktrunc(Dop(f))
        return self.ktrunc(Dop(f) - k**2*f/a**2)

    def F(self, q, f, lnap=False):
        """k-expanded G_q[f] for f in {'lnx', '1/x', 'lnx/x'} (and 'ln2x'), optional ln a' weight"""
        key = (q, f, lnap)
        if key in self._F:
            return self._F[key]
        if f == 'lnx':
            v = self.G(q, 'ln', lnap)
        elif f == 'ln2x':
            if lnap:
                raise ValueError
            v = self.G(q, 'ln2')
        elif f == '1/x':
            v = self.Dk(self.G(q, 'ln', lnap))                                            # (45)
        elif f == 'lnx/x':
            if lnap:
                raise ValueError('ln(aa\') x ln x/x does not occur in Tables I-III')
            v = self.ktrunc(self.Dk(self.G(q, 'ln2')/2 - self.G(q, 'ln')) + 3*self.G(q, 'ln'))   # (46)
        elif f == '1/x2':
            # sequential pass (corrected Table III' R3/R2): 1/x^2 = -(Box/H^2)[ln x/x] + 2 ln x/x - 1/x, since
            # (Box/H^2) g(x) = (x - x^2) g'' + (2 - 4x) g' gives (Box/H^2)[ln x/x] = -1/x^2 + (2 ln x - 1)/x.
            # Like (45)-(46) this fixes the distributional extension (Box pulled out of the x' integral).
            if lnap:
                raise ValueError
            gl = self.F(q, 'lnx/x')
            v = self.ktrunc(-self.Dk(gl) + 2*gl - self.F(q, '1/x'))
        elif f == 'xlnx':            # only for the KW08 regression test (x ln x does not occur in C)
            v = self.G(q, 'xj', j=1)
        elif f == 'x2lnx':
            v = self.G(q, 'xj', j=2)
        elif f in ('const', 'x', 'x2'):   # analytic: drops out of f(y++) - f(y+-)
            v = sp.Integer(0)
        else:
            raise ValueError(f)
        self._F[key] = v
        return v

    def term(self, p, q, nb, nl, f, lnaa=False):
        """a^(p-2) [ln(aa')]^lnaa D_k^nb (-k^2)^nl G_q[f]   (ln(aa') to the left of the operators)"""
        if not lnaa:
            v = self.F(q, f)
            for _ in range(nb):
                v = self.Dk(v)
        else:
            v1 = self.F(q, f)
            v2 = self.F(q, f, lnap=True)
            for _ in range(nb):
                v1 = self.Dk(v1)
                v2 = self.Dk(v2)
            v = sp.expand(La*v1 + v2)
        return self.ktrunc(a**(p - 2)*v*(-k**2)**nl)

    def row_rhs(self, row, weight=1):
        """source of one table row, in units of u0(0,k) H^4/(4pi)^2, times the table weight"""
        lab, mono, nb, nl, cf, cl = row
        if nl > 0 and not self.keep['lap']:
            return sp.Integer(0)
        tot = 0
        for f, c in cf.items():
            for (p, q) in mono:
                tot += c*self.term(p, q, nb, nl, f)
        for f, c in cl.items():
            for (p, q) in mono:
                tot += c*self.term(p, q, nb, nl, f, lnaa=True)
        return sp.expand(weight*tot)


def nonfalling_by_order(expr, nmax):
    """{n: non-falling part of the k^n coefficient}"""
    expr = sp.expand(expr)
    return {n: truncate(expr.coeff(k, n), 0) for n in range(nmax + 1)}


def main(nmax):
    import printed_inputs as PI
    E = KExpansionCC(nmax)
    total = 0
    for tname, rows in PI.TABLES.items():
        wT = sp.simplify(PI.WEIGHTS[tname].subs(PI.D, 4)) if hasattr(PI.WEIGHTS[tname], 'subs') else PI.WEIGHTS[tname]
        ttot = 0
        print(f"===== Table {tname} (weight {wT}); non-falling part, units u0(0,k) H^4/(4pi)^2 =====")
        for i, row in enumerate(rows, 1):
            r = E.row_rhs(row, wT)
            ttot += r
            nf = nonfalling_by_order(r, nmax)
            print(f"[{tname}.{i:2d}] {row[0]}")
            for n in range(nmax + 1):
                if nf[n] != 0:
                    print(f"      k^{n}: {sp.collect(sp.expand(nf[n]), [a, La])}")
        nf = nonfalling_by_order(ttot, nmax)
        print(f"  TOTAL Table {tname}:")
        for n in range(nmax + 1):
            print(f"      k^{n}: {sp.collect(sp.expand(nf[n]), [a, La])}")
        total += ttot
    nf = nonfalling_by_order(total, nmax)
    print("===== TOTAL (Tables I+II+III), non-falling part =====")
    for n in range(nmax + 1):
        print(f"  k^{n}: {sp.collect(sp.expand(nf[n]), [a, La])}")
    return E


if __name__ == '__main__':
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 6)
