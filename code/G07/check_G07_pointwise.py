"""check_G07_pointwise.py -- G07 part E2: Weyl-mode and gauge Ward identities, pointwise, with true functions and true
derivatives, explicit components, D = 4 and 5, exact rational arithmetic.

Purpose
    Independent check of part E1 (check_G07_formal.py) with a different engine: explicit index sums over components,
    true functions of (x, x') and exact Taylor tables of their derivatives (no formal vectors, no abstract contraction,
    no shared code).  The printed formal expressions A (26) = B (20), B (22) and B (28) (both orderings) are
    evaluated with the graviton two-point function
        <h^{ab}(x) h^{cd}(x')> for h_{mn} = sigma eta_{mn} + d_m xi_n + d_n xi_m,
    channel by channel:
        WW: eta^{ab} eta^{cd} f_W                         (pure trace; plan entry G07, first part)
        K : eta^{ab} (d'^c k^d + d'^d k^c) f_K            (sigma at x, xi at x')
        L : (d^a l^b + d^b l^a) eta^{cd} f_L              (xi at x, sigma at x')
        M : sum_sym d^a d'^c (m^b n^d f_M)                (pure gauge, <xi^b xi'^d> = m^b n^d f_M)
        E : sum_sym d^a d'^c (eta^{bd} f_E)               (pure gauge d_(m d'_(r [eta_n)s) f_E]; plan entry, second part)
    and compared with the Ward-identity prediction (kappa = 1, a = (D-2)/4):
        off shell:  -<(d^2 Phi + Psi)(x) (d'^2 Phi' + Psi')(x')>, written out channel by channel (see the functions
                    pred_* below), valid for any scalar line S;
        on shell :  -d^2 d'^2 [a^2 f_W S - a k^s f_K d'_s S - a l^n f_L d_n S + M^{ns} f d_n d'_s S]   (EOM form),
                    valid when d^2 S = d'^2 S = 0 at x != x', i.e. for S = i Delta_cf = Gamma(D/2-1)/(4 pi^{D/2}) Dx^{2-D}.

Equations checked
    A (26) = B (20), B (22), B (28); ledger entries T04-1, T04-3, T18-1, T18-4 (and T14's B (22) as printed).

Method
    * Functions: f = a^{p1} a'^{p2} |Dx^2|^q with generic rational exponents (a = -1/eta, H = 1), one function per
      channel; S_on = |Dx^2|^{1-D/2} (the rescaled CC propagator up to its constant), S_off = a^{2/5} a'^{-1/3}
      |Dx^2|^{-4/9} (an arbitrary scalar line), and the control S_F = (aa')^{1-D/2} |Dx^2|^{1-D/2} ~ F(y) of A (34)
      (the de Sitter form, which is not annihilated by the flat d^2).  A polynomial test function is used in addition
      for the channels WW and E.
    * Exact Taylor tables of every function up to bi-degree (3,3) around rational points, with the irrational value
      f(P) factored out (generalized binomial series), so every number below is an exact rational multiple of
      f(P) S(P).  Derivatives of products by the Leibniz rule from the tables.
    * Points: three spacelike pairs and one timelike pair at each D (|Dx^2| is used; a constant phase drops out).
    * Variants: ledger prefactors (-4 kt^2, kappa kt, kappa^2) with the contraction slots (T04-3, T18-4);
      printed prefactors (-kt^2, kt^2, kappa^2) with the printed slots read by A (20)/B (18); and the two mixed variants.
    * Multipliers: from the exact pointwise values, solve channel by channel (E, M -> KK; K -> 3K; L -> K3; WW -> CC).

Expected result
    Ledger: residual exactly 0 in every channel, at every point, for S_on (EOM form) and S_off (off-shell form);
    the EOM form equals the off-shell form for S_on; the control S_F violates the EOM form.
    Printed: nonzero residuals in all channels (WW, K, L from the prefactors; K, L, M, E from the slot reading).
    Multipliers relative to the printed prefactors: CC 4, cross 8(D-1)/(D-2) (12 at D=4, 32/3 at D=5), KK 1.
Runtime
    About 25 seconds.
"""
from fractions import Fraction as Fr
from math import factorial, comb
import itertools
import time

import sympy as sp

NT = 3          # truncation: derivatives up to order 3 at x and 3 at x'
t_start = time.time()


def binom(s, n):
    r = Fr(1)
    for j in range(n):
        r *= (Fr(s) - j)
    return r / factorial(n)


# ============================================================================ truncated bi-polynomials
class Ring:
    def __init__(self, D):
        self.D = D
        self.nv = 2 * D

    def deg(self, k):
        return sum(k[:self.D]), sum(k[self.D:])

    def mul(self, A, B):
        D = self.D
        C = {}
        Bl = [(kb, vb, sum(kb[:D]), sum(kb[D:])) for kb, vb in B.items()]
        for ka, va in A.items():
            d1, d2 = sum(ka[:D]), sum(ka[D:])
            for kb, vb, e1, e2 in Bl:
                if d1 + e1 > NT or d2 + e2 > NT:
                    continue
                k = tuple(x + y for x, y in zip(ka, kb))
                C[k] = C.get(k, 0) + va * vb
        return {k: v for k, v in C.items() if v != 0}

    def add(self, A, B, cb=1):
        C = dict(A)
        for k, v in B.items():
            C[k] = C.get(k, 0) + cb * v
        return {k: v for k, v in C.items() if v != 0}

    def one(self):
        return {(0,) * self.nv: Fr(1)}

    def var(self, i, c=1):
        k = [0] * self.nv
        k[i] = 1
        return {tuple(k): Fr(c)}


class Point:
    """Precomputes u = Dx^2/Dx0^2 - 1 and its powers, so that |Dx^2|^q / |Dx0^2|^q = sum_n binom(q,n) u^n."""

    def __init__(self, D, x, xp):
        self.D = D
        self.R = Ring(D)
        self.x = [Fr(v) for v in x]
        self.xp = [Fr(v) for v in xp]
        self.eta = [-1] + [1] * (D - 1)
        dl = [self.x[m] - self.xp[m] for m in range(D)]
        self.s0 = sum(self.eta[m] * dl[m] ** 2 for m in range(D))
        R = self.R
        u = {}
        for m in range(D):
            lin = R.add(R.var(m, 1), R.var(D + m, -1))                      # t_m - tp_m
            u = R.add(u, lin, 2 * self.eta[m] * dl[m])
            u = R.add(u, R.mul(lin, lin), self.eta[m])
        u = {k: v / self.s0 for k, v in u.items()}
        self.upow = [R.one()]
        for n in range(1, 2 * NT + 1):
            self.upow.append(R.mul(self.upow[-1], u))

    def spow(self, q):
        out = {}
        for n, un in enumerate(self.upow):
            out = self.R.add(out, un, binom(q, n))
        return out

    def apow(self, p, primed):
        """a^p / a0^p with a = -1/eta: (1 + t0/eta0)^(-p), in t0 (or tp0)."""
        D = self.D
        e0 = self.xp[0] if primed else self.x[0]
        idx = D if primed else 0
        out = {}
        tpow = self.R.one()
        for k in range(NT + 1):
            out = self.R.add(out, tpow, binom(-p, k) / e0 ** k)
            tpow = self.R.mul(tpow, self.R.var(idx, 1))
        return out

    def table_power(self, p1, p2, q):
        R = self.R
        P = R.mul(R.mul(self.apow(p1, False), self.apow(p2, True)), self.spow(q))
        return to_table(P, self.D)

    def table_poly(self, expr, X, Y):
        """Exact Taylor table of a polynomial expr(X, Y) around (x, x')."""
        D = self.D
        ts = sp.symbols('t0:%d' % (2 * D))
        sub = {X[m]: sp.Rational(self.x[m].numerator, self.x[m].denominator) + ts[m] for m in range(D)}
        sub.update({Y[m]: sp.Rational(self.xp[m].numerator, self.xp[m].denominator) + ts[D + m] for m in range(D)})
        P = sp.Poly(sp.expand(expr.subs(sub)), *ts)
        out = {}
        for mon, c in P.terms():
            if sum(mon[:D]) <= NT and sum(mon[D:]) <= NT:
                out[tuple(mon)] = Fr(int(c.p), int(c.q))
        return to_table(out, D)


def to_table(P, D):
    """coefficients -> derivatives: T[k] = coeff * prod k_i!"""
    T = {}
    for k, v in P.items():
        f = 1
        for e in k:
            f *= factorial(e)
        T[k] = v * f
    return T


# ============================================================================ evaluator
class Ev:
    def __init__(self, pt, ch, ftab, Stab, vec):
        self.D = pt.D
        self.eta = pt.eta
        self.ch = ch
        self.f = ftab
        self.S = Stab
        self.vec = vec
        self.Z = (0,) * self.D
        self.cache = {}

    # ----- helpers
    def e(self, m, k=1):
        t = [0] * self.D
        t[m] = k
        return tuple(t)

    @staticmethod
    def add(*al):
        return tuple(map(sum, zip(*al)))

    def T(self, tab, al, alp):
        assert sum(al) <= NT and sum(alp) <= NT, (al, alp)
        return tab.get(al + alp, 0)

    def Tf(self, al, alp):
        return self.T(self.f, al, alp)

    def TS(self, al, alp):
        return self.T(self.S, al, alp)

    def ieta(self, a, b):
        return self.eta[a] if a == b else 0

    def dX(self, a, b, c, d, al, alp):
        """d^al d'^alp X^{ab cd}(x;x') (upper indices; first pair at x)."""
        key = (a, b, c, d, al, alp)
        if key in self.cache:
            return self.cache[key]
        eta, ch, add, e = self.eta, self.ch, self.add, self.e
        Tf = self.Tf
        if ch == 'WW':
            v = self.ieta(a, b) * self.ieta(c, d) * Tf(al, alp) if (a == b and c == d) else 0
        elif ch == 'K':
            k = self.vec['k']
            v = 0
            if a == b:
                v = eta[a] * (eta[c] * k[d] * Tf(al, add(alp, e(c))) + eta[d] * k[c] * Tf(al, add(alp, e(d))))
        elif ch == 'L':
            l = self.vec['l']
            v = 0
            if c == d:
                v = (eta[a] * l[b] * Tf(add(al, e(a)), alp) + eta[b] * l[a] * Tf(add(al, e(b)), alp)) * eta[c]
        elif ch == 'M':
            m, n = self.vec['m'], self.vec['n']
            v = (eta[a] * eta[c] * m[b] * n[d] * Tf(add(al, e(a)), add(alp, e(c)))
                 + eta[a] * eta[d] * m[b] * n[c] * Tf(add(al, e(a)), add(alp, e(d)))
                 + eta[b] * eta[c] * m[a] * n[d] * Tf(add(al, e(b)), add(alp, e(c)))
                 + eta[b] * eta[d] * m[a] * n[c] * Tf(add(al, e(b)), add(alp, e(d))))
        elif ch == 'E':
            ie = self.ieta
            v = (eta[a] * eta[c] * ie(b, d) * Tf(add(al, e(a)), add(alp, e(c)))
                 + eta[a] * eta[d] * ie(b, c) * Tf(add(al, e(a)), add(alp, e(d)))
                 + eta[b] * eta[c] * ie(a, d) * Tf(add(al, e(b)), add(alp, e(c)))
                 + eta[b] * eta[d] * ie(a, c) * Tf(add(al, e(b)), add(alp, e(d))))
        else:
            raise ValueError(ch)
        self.cache[key] = v
        return v

    def trx(self, c, d, al, alp):      # X^a_a{}^{cd}   (trace on the x pair)
        return sum(self.eta[a] * self.dX(a, a, c, d, al, alp) for a in range(self.D))

    def trxp(self, a, b, al, alp):     # X^{ab c}_c     (trace on the x' pair)
        return sum(self.eta[c] * self.dX(a, b, c, c, al, alp) for c in range(self.D))

    def trtr(self, al, alp):
        return sum(self.eta[a] * self.trxp(a, a, al, alp) for a in range(self.D))

    def leib(self, A, Ap, F1, F2):
        tot = 0
        for b in itertools.product(*[range(x + 1) for x in A]):
            cb = 1
            for x, y in zip(A, b):
                cb *= comb(x, y)
            rb = tuple(x - y for x, y in zip(A, b))
            for bp in itertools.product(*[range(x + 1) for x in Ap]):
                cbp = 1
                for x, y in zip(Ap, bp):
                    cbp *= comb(x, y)
                rbp = tuple(x - y for x, y in zip(Ap, bp))
                v1 = F1(b, bp)
                if v1 == 0:
                    continue
                tot += cb * cbp * v1 * F2(rb, rbp)
        return tot

    # ----- parts (printed internal coefficients, no prefactor)
    def CC(self, reading):
        D, eta, e, add, Z = self.D, self.eta, self.e, self.add, self.Z
        R = range(D)
        t1 = sum(eta[i] * eta[j] * self.trtr(e(i, 2), e(j, 2)) for i in R for j in R)
        if reading == 'contraction':
            t2 = sum(eta[j] * self.trxp(m, n, add(e(m), e(n)), e(j, 2)) for m in R for n in R for j in R)
        else:
            t2 = sum(eta[j] * self.trx(m, n, add(e(m), e(n)), e(j, 2)) for m in R for n in R for j in R)
        t3 = sum(eta[i] * self.trx(m, n, e(i, 2), add(e(m), e(n))) for m in R for n in R for i in R)
        t4 = sum(self.dX(m, n, a, b, add(e(m), e(n)), add(e(a), e(b))) for m in R for n in R for a in R for b in R)
        return (t1 - t2 - t3 + t4) * self.TS(Z, Z)

    def KK(self):
        D, eta, e, add, Z = self.D, self.eta, self.e, self.add, self.Z
        R = range(D)
        k1 = sum(eta[nu] * self.leib(e(al), e(nu), lambda b, bp, al=al, be=be: self.trxp(al, be, b, bp),
                                     lambda b, bp, be=be, nu=nu: self.TS(add(b, e(be)), add(bp, e(nu))))
                 for al in R for be in R for nu in R)
        k2 = sum(self.leib(e(al), e(rh), lambda b, bp, al=al, be=be, rh=rh, sg=sg: self.dX(al, be, rh, sg, b, bp),
                           lambda b, bp, be=be, sg=sg: self.TS(add(b, e(be)), add(bp, e(sg))))
                 for al in R for be in R for rh in R for sg in R)
        k3 = sum(eta[mu] * eta[nu] * self.leib(e(mu), e(nu), lambda b, bp: self.trtr(b, bp),
                                               lambda b, bp, mu=mu, nu=nu: self.TS(add(b, e(mu)), add(bp, e(nu))))
                 for mu in R for nu in R)
        k4 = sum(eta[mu] * self.leib(e(mu), e(rh), lambda b, bp, rh=rh, sg=sg: self.trx(rh, sg, b, bp),
                                     lambda b, bp, mu=mu, sg=sg: self.TS(add(b, e(mu)), add(bp, e(sg))))
                 for mu in R for rh in R for sg in R)
        return Fr(1, 2) * k1 - k2 - Fr(1, 4) * k3 + Fr(1, 2) * k4

    def X3K(self, reading):
        D, eta, e, add, Z = self.D, self.eta, self.e, self.add, self.Z
        R = range(D)
        if reading == 'contraction':
            g1 = lambda mu, nu, b, bp: sum(eta[r] * self.trx(mu, nu, add(b, e(r, 2)), bp) for r in R)
            g3 = lambda mu, nu, rh, sg, b, bp: self.dX(rh, sg, mu, nu, add(b, e(rh), e(sg)), bp)
            g4 = lambda rh, sg, b, bp: self.trxp(rh, sg, add(b, e(rh), e(sg)), bp)
        else:
            g1 = lambda mu, nu, b, bp: sum(eta[r] * self.trxp(mu, nu, add(b, e(r, 2)), bp) for r in R)
            g3 = lambda mu, nu, rh, sg, b, bp: self.dX(mu, nu, rh, sg, add(b, e(rh), e(sg)), bp)
            g4 = lambda rh, sg, b, bp: self.trx(rh, sg, add(b, e(rh), e(sg)), bp)
        c1 = sum(self.leib(Z, e(mu), lambda b, bp, nu=nu: self.TS(b, add(bp, e(nu))),
                           lambda b, bp, mu=mu, nu=nu: g1(mu, nu, b, bp)) for mu in R for nu in R)
        c2 = sum(eta[mu] * self.leib(Z, e(mu), lambda b, bp, mu=mu: self.TS(b, add(bp, e(mu))),
                                     lambda b, bp: sum(eta[r] * self.trtr(add(b, e(r, 2)), bp) for r in R)) for mu in R)
        c3 = sum(self.leib(Z, e(mu), lambda b, bp, nu=nu: self.TS(b, add(bp, e(nu))),
                           lambda b, bp, mu=mu, nu=nu, rh=rh, sg=sg: g3(mu, nu, rh, sg, b, bp))
                 for mu in R for nu in R for rh in R for sg in R)
        c4 = sum(eta[mu] * self.leib(Z, e(mu), lambda b, bp, mu=mu: self.TS(b, add(bp, e(mu))),
                                     lambda b, bp: sum(g4(rh, sg, b, bp) for rh in R for sg in R)) for mu in R)
        return 2 * c1 - c2 - 2 * c3 + c4

    def XK3(self):
        D, eta, e, add, Z = self.D, self.eta, self.e, self.add, self.Z
        R = range(D)
        c5 = sum(self.leib(e(mu), Z, lambda b, bp, nu=nu: self.TS(add(b, e(nu)), bp),
                           lambda b, bp, mu=mu, nu=nu: sum(eta[r] * self.trxp(mu, nu, b, add(bp, e(r, 2))) for r in R))
                 for mu in R for nu in R)
        c6 = sum(eta[mu] * self.leib(e(mu), Z, lambda b, bp, mu=mu: self.TS(add(b, e(mu)), bp),
                                     lambda b, bp: sum(eta[r] * self.trtr(b, add(bp, e(r, 2))) for r in R)) for mu in R)
        c7 = sum(self.leib(e(mu), Z, lambda b, bp, nu=nu: self.TS(add(b, e(nu)), bp),
                           lambda b, bp, mu=mu, nu=nu, rh=rh, sg=sg: self.dX(mu, nu, rh, sg, b, add(bp, e(rh), e(sg))))
                 for mu in R for nu in R for rh in R for sg in R)
        c8 = sum(eta[mu] * self.leib(e(mu), Z, lambda b, bp, mu=mu: self.TS(add(b, e(mu)), bp),
                                     lambda b, bp: sum(self.trx(rh, sg, b, add(bp, e(rh), e(sg))) for rh in R for sg in R))
                 for mu in R)
        return 2 * c5 - c6 - 2 * c7 + c8

    # ----- predictions (kappa = 1)
    def boxS(self, b, bp, x=0, xp=0):
        """d^b d'^bp of (d^2)^x (d'^2)^xp S, x, xp in {0,1}."""
        R = range(self.D)
        eta, e, add = self.eta, self.e, self.add
        if x and xp:
            return sum(eta[r] * eta[t] * self.TS(add(b, e(r, 2)), add(bp, e(t, 2))) for r in R for t in R)
        if x:
            return sum(eta[r] * self.TS(add(b, e(r, 2)), bp) for r in R)
        if xp:
            return sum(eta[t] * self.TS(b, add(bp, e(t, 2))) for t in R)
        return self.TS(b, bp)

    def outer_boxes(self, F1, F2, nx, nxp, extra=None, extrap=None):
        """sum over boxes: (d^2)^nx (d'^2)^nxp d^extra d'^extrap acting on F1*F2."""
        R = range(self.D)
        eta, e, add, Z = self.eta, self.e, self.add, self.Z
        base = extra or Z
        basep = extrap or Z
        tot = 0
        rr = list(R) if nx else [None]
        tt = list(R) if nxp else [None]
        for r in rr:
            for t in tt:
                A = add(base, e(r, 2)) if r is not None else base
                Ap = add(basep, e(t, 2)) if t is not None else basep
                w = (eta[r] if r is not None else 1) * (eta[t] if t is not None else 1)
                tot += w * self.leib(A, Ap, F1, F2)
        return tot

    def pred(self, a):
        """returns (off-shell prediction, EOM form)."""
        ch, D, e, add = self.ch, self.D, self.e, self.add
        R = range(D)
        Tf = lambda b, bp: self.Tf(b, bp)
        if ch == 'WW':
            P1 = self.outer_boxes(Tf, lambda b, bp: self.boxS(b, bp), 1, 1)
            P2 = self.outer_boxes(Tf, lambda b, bp: self.boxS(b, bp, 0, 1), 1, 0)
            P3 = self.outer_boxes(Tf, lambda b, bp: self.boxS(b, bp, 1, 0), 0, 1)
            P4 = self.Tf(self.Z, self.Z) * self.boxS(self.Z, self.Z, 1, 1)
            return -a**2 * (P1 + P2 + P3 + P4), -a**2 * P1
        if ch == 'K':
            k = self.vec['k']
            Q1 = Q2 = Q3 = Q4 = 0
            for s in R:
                if k[s] == 0:
                    continue
                Q1 += k[s] * self.outer_boxes(Tf, lambda b, bp, s=s: self.boxS(b, add(bp, e(s))), 1, 1)
                Q2 += k[s] * self.outer_boxes(Tf, lambda b, bp: self.boxS(b, bp, 0, 1), 1, 0, None, e(s))
                Q3 += k[s] * self.outer_boxes(Tf, lambda b, bp, s=s: self.boxS(b, add(bp, e(s)), 1, 0), 0, 1)
                Q4 += k[s] * self.outer_boxes(Tf, lambda b, bp: self.boxS(b, bp, 1, 1), 0, 0, None, e(s))
            return -a * (-Q1 + Q2 - Q3 + Q4), a * Q1
        if ch == 'L':
            l = self.vec['l']
            R1 = R2 = R3 = R4 = 0
            for n in R:
                if l[n] == 0:
                    continue
                R1 += l[n] * self.outer_boxes(Tf, lambda b, bp, n=n: self.boxS(add(b, e(n)), bp), 1, 1)
                R2 += l[n] * self.outer_boxes(Tf, lambda b, bp, n=n: self.boxS(add(b, e(n)), bp, 0, 1), 1, 0)
                R3 += l[n] * self.outer_boxes(Tf, lambda b, bp: self.boxS(b, bp, 1, 0), 0, 1, e(n), None)
                R4 += l[n] * self.outer_boxes(Tf, lambda b, bp: self.boxS(b, bp, 1, 1), 0, 0, e(n), None)
            return -a * (-R1 - R2 + R3 + R4), a * R1
        # pure gauge
        if ch == 'M':
            Mt = {(n, s): self.vec['m'][n] * self.vec['n'][s] for n in R for s in R}
        else:
            Mt = {(n, n): self.eta[n] for n in R}
        tot = eom = 0
        for (n, s), w in Mt.items():
            if w == 0:
                continue
            W1 = self.outer_boxes(Tf, lambda b, bp, n=n, s=s: self.boxS(add(b, e(n)), add(bp, e(s))), 1, 1)
            W2 = self.outer_boxes(Tf, lambda b, bp, n=n: self.boxS(add(b, e(n)), bp, 0, 1), 1, 0, None, e(s))
            W3 = self.outer_boxes(Tf, lambda b, bp, s=s: self.boxS(b, add(bp, e(s)), 1, 0), 0, 1, e(n), None)
            W4 = self.outer_boxes(Tf, lambda b, bp: self.boxS(b, bp, 1, 1), 0, 0, e(n), e(s))
            tot += w * (W1 - W2 - W3 + W4)
            eom += w * W1
        return -tot, -eom


# ============================================================================ setup
POINTS = {
    4: [('P1', ('-6/5', '1/3', '-1/2', '2/7'), ('-4/5', '-1/4', '3/5', '-1/3')),
        ('P2', ('-2', '1/2', '0', '3/4'), ('-7/4', '-1/3', '1', '-1/5')),
        ('P3', ('-1/2', '-3/5', '2/3', '1/8'), ('-9/10', '1/7', '1/4', '1')),
        ('T1', ('-3/2', '1/5', '0', '-1/10'), ('-1/3', '1/2', '-1/4', '1/5'))],
    5: [('P1', ('-6/5', '1/3', '-1/2', '2/7', '1/6'), ('-4/5', '-1/4', '3/5', '-1/3', '-2/5')),
        ('P2', ('-2', '1/2', '0', '3/4', '-1/3'), ('-7/4', '-1/3', '1', '-1/5', '1/2')),
        ('P3', ('-1/2', '-3/5', '2/3', '1/8', '3/4'), ('-9/10', '1/7', '1/4', '1', '-1/6')),
        ('T1', ('-3/2', '1/5', '0', '-1/10', '1/8'), ('-1/3', '1/2', '-1/4', '1/5', '-1/7'))],
}
FUNCS = {'WW': ('3/10', '3/10', '-7/10'), 'K': ('1/3', '-2/5', '-3/7'), 'L': ('-1/4', '2/7', '2/9'),
         'M': ('1/5', '1/5', '-5/6'), 'E': ('-3/8', '-3/8', '3/10')}
VECS = {4: {'k': [1, 2, -1, 3], 'l': [-2, 1, Fr(1, 3), -1], 'm': [Fr(1, 2), -1, 2, 1], 'n': [3, 1, -2, Fr(1, 2)]},
        5: {'k': [1, 2, -1, 3, Fr(1, 2)], 'l': [-2, 1, Fr(1, 3), -1, 2], 'm': [Fr(1, 2), -1, 2, 1, -3],
            'n': [3, 1, -2, Fr(1, 2), 1]}}
CH = ('WW', 'K', 'L', 'M', 'E')



def generic_poly(D, X, Y, seed, nterms=40):
    """A deterministic 'generic' polynomial test function: nterms monomials x^al y^be with |al|, |be| <= 3 chosen
    pseudo-randomly (fixed seed), with small rational coefficients, plus 1."""
    import random
    rng = random.Random(seed + 100 * D)
    expr = sp.Integer(1)
    for _ in range(nterms):
        da, db = rng.randint(0, 3), rng.randint(0, 3)
        mon = sp.Integer(1)
        for _ in range(da):
            mon *= X[rng.randrange(D)]
        for _ in range(db):
            mon *= Y[rng.randrange(D)]
        expr += sp.Rational(rng.randint(-9, 9) or 1, rng.randint(1, 7)) * mon
    return expr


def prefactors(which, D):
    kt = Fr(D - 2, 8 * (D - 1))
    if which == 'ledger':
        return {'CC': -4 * kt**2, '3K': kt, 'K3': kt, 'KK': Fr(1)}
    return {'CC': -kt**2, '3K': kt**2, 'K3': kt**2, 'KK': Fr(1)}


def rel(res, ref):
    if res == 0:
        return '0'
    if ref == 0:
        return 'abs %.3g' % float(res)
    return '%.3g' % abs(float(res) / float(ref))


def run():
    summary = {}
    for D in (4, 5):
        a = Fr(D - 2, 4)
        print('\n==================== D = %d ====================' % D)
        X = sp.symbols('x0:%d' % D)
        Y = sp.symbols('y0:%d' % D)
        poly = generic_poly(D, X, Y, seed=7)
        rows = []
        zero_checks = []
        for (pname, x, xp) in POINTS[D]:
            pt = Point(D, x, xp)
            kind = 'spacelike' if pt.s0 > 0 else 'timelike'
            print('\n-- point %s (%s, Dx^2 = %s = %.4f) --' % (pname, kind, pt.s0, float(pt.s0)))
            Stabs = {'S_on': pt.table_power(0, 0, Fr(2 - D, 2)),
                     'S_off': pt.table_power(Fr(2, 5), Fr(-1, 3), Fr(-4, 9)),
                     'S_F': pt.table_power(Fr(2 - D, 2), Fr(2 - D, 2), Fr(2 - D, 2))}
            ftabs = {ch: pt.table_power(*[Fr(v) for v in FUNCS[ch]]) for ch in CH}
            ftabs['WWpoly'] = pt.table_poly(poly, X, Y)
            ftabs['Epoly'] = ftabs['WWpoly']
            ftabs['Mpoly'] = ftabs['WWpoly']
            print('   %-6s %-6s | %-28s | %-30s | %s' % ('chan', 'S', 'ledger residual (rel.)', 'printed literal (rel.)',
                                                       'printed pref.+contr. slots | ledger pref.+eq18 slots'))
            for chk in CH + ('WWpoly', 'Mpoly', 'Epoly'):
                ch = chk.replace('poly', '')
                for sname in ('S_on', 'S_off', 'S_F'):
                    if sname == 'S_F' and chk not in ('WW', 'E'):
                        continue
                    ev = Ev(pt, ch, ftabs[chk], Stabs[sname], VECS[D])
                    P = {'CC_c': ev.CC('contraction'), 'CC_p': ev.CC('eq18'), '3K_c': ev.X3K('contraction'),
                         '3K_p': ev.X3K('eq18'), 'K3': ev.XK3(), 'KK': ev.KK()}
                    pred, eom = ev.pred(a)
                    target = eom if sname == 'S_on' else pred

                    def tot(pfn, rd):
                        pf = prefactors(pfn, D)
                        s = '_c' if rd == 'c' else '_p'
                        return pf['CC'] * P['CC' + s] + pf['3K'] * P['3K' + s] + pf['K3'] * P['K3'] + pf['KK'] * P['KK']

                    r_led = tot('ledger', 'c') - target
                    r_pr = tot('printed', 'p') - target
                    r_m1 = tot('printed', 'c') - target
                    r_m2 = tot('ledger', 'p') - target
                    extra = ''
                    if sname == 'S_on':
                        extra = '  [EOM form = off-shell form: %s]' % (eom == pred)
                    if sname == 'S_F':
                        r_eomF = tot('ledger', 'c') - eom
                        extra = '  [control: EOM form with S_F fails: rel. %s; off-shell form holds: %s]' % (
                            rel(r_eomF, eom), r_led == 0)
                    print('   %-6s %-6s | %-28s | %-30s | %-26s | %s%s' % (
                        chk, sname, rel(r_led, target), rel(r_pr, target), rel(r_m1, target), rel(r_m2, target), extra))
                    summary.setdefault((D, chk, sname), []).append((r_led == 0, r_pr == 0))
                    # multiplier data (contraction slots, printed prefactors)
                    if chk in CH and sname in ('S_on', 'S_off'):
                        pf = prefactors('printed', D)
                        rows.append({'ch': ch, 'S': sname, 'target': target,
                                     'v': {'CC': pf['CC'] * P['CC_c'], '3K': pf['3K'] * P['3K_c'],
                                           'K3': pf['K3'] * P['K3'], 'KK': pf['KK'] * P['KK']}})
                        # parts that must vanish identically in this channel (contraction slots)
                        must0 = {'K': ('CC_c', 'K3'), 'L': ('CC_c', '3K_c'), 'M': ('CC_c', '3K_c', 'K3'),
                                 'E': ('CC_c', '3K_c', 'K3')}.get(ch, ())
                        zero_checks.append(all(P[q] == 0 for q in must0))
        # ---- multipliers, channel cascade
        lam = {}

        def common(vals):
            vals = [v for v in vals if v is not None]
            return (vals[0] if len(set(vals)) == 1 else 'inconsistent') if vals else 'undetermined'

        def ratio(num, den):
            if den == 0:
                return None if num == 0 else 'x'
            return num / den
        vals = [ratio(r['target'], r['v']['KK']) for r in rows if r['ch'] in ('E', 'M')]
        lam['KK'] = common(vals)
        vals = [ratio(r['target'] - lam['KK'] * r['v']['KK'], r['v']['3K']) for r in rows if r['ch'] == 'K']
        lam['3K'] = common(vals)
        vals = [ratio(r['target'] - lam['KK'] * r['v']['KK'], r['v']['K3']) for r in rows if r['ch'] == 'L']
        lam['K3'] = common(vals)
        vals = [ratio(r['target'] - lam['KK'] * r['v']['KK'] - lam['3K'] * r['v']['3K'] - lam['K3'] * r['v']['K3'],
                      r['v']['CC']) for r in rows if r['ch'] == 'WW']
        lam['CC'] = common(vals)
        eon = [r for r in rows if r['ch'] == 'E' and r['S'] == 'S_on']
        n_triv = sum(1 for r in eon if r['target'] == 0 and r['v']['KK'] == 0)
        print('\n  channel E with S_on: prediction and KK part both vanish identically at %d of %d points '
              '(i Delta_cf depends on x - x\' only, so eta^{ns} d_n d\'_s S = -d^2 S = 0): a null test there.'
              % (n_triv, len(eon)))
        nrow = {ch: sum(1 for r in rows if r['ch'] == ch) for ch in CH}
        print('\n  multipliers of the PRINTED prefactors from the exact pointwise values (channel cascade; each value is')
        print('  the common value of all %s equations of its channel(s), null equations skipped):' % nrow)
        print('    lam_KK (E, M) = %s ; lam_3K (K) = %s ; lam_K3 (L) = %s ; lam_CC (WW) = %s'
              % (lam['KK'], lam['3K'], lam['K3'], lam['CC']))
        print('    expected: 1 ; 8(D-1)/(D-2) = %s ; %s ; 4' % (Fr(8 * (D - 1), D - 2), Fr(8 * (D - 1), D - 2)))
        print('    parts that must vanish by transversality (CC, 3K in L, K3 in K, all cross and CC in E, M) are exactly 0 '
              'in all %d cases: %s' % (len(zero_checks), all(zero_checks)))
    print('\n== summary: ledger residual exactly zero in all %d (D, channel, S) cases: %s'
          % (len(summary), all(all(x[0] for x in v) for k, v in summary.items())))
    print('   printed literal exactly zero in any case: %s' % any(any(x[1] for x in v) for v in summary.values()))
    print('total runtime %.1f s' % (time.time() - t_start))


if __name__ == '__main__':
    run()
