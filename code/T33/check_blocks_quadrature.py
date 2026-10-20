"""Check of the k-expanded building blocks against direct quadrature with the exact k dependence (T33).

Purpose
    Validate, at finite a, the ingredients of kexp_cc.py that are new with respect to the verified KW08
    code: the CC tree-mode ratio u0(eta')/u0(0) = e^{ik/a'} (first order in k), the weights a'^q with
    q = 1..4, the ln(a') weight needed for the ln(aa') rows, and the k^2/a^2 part of (47) together with
    the identity (45).  (Adapted from numcheck_k.py of the prior audit.)

Method (H = 1, k = k/H, eta_i = -1, a(eta_i) = 1)
    (a) G_q[g](a;k) = -(i/16pi^2) int d eta' a'^q [ln a']^lnap e^{ik/a'} int d^3r [sin(kr)/(kr)] Delta g,
        g = ln x, ln^2 x; series through k^8 (KExpansionCC(8)) versus mpmath quadrature with the exact
        e^{ik/a'} and sin(kr)/(kr):
            G_q[ln x]   = (1/2) int_1^a da' a'^(q-2) [ln a']^lnap e^{ik/a'} R2(Deta),
                          R2(D) = int_0^D r^2 sinc(kr) dr = (sin kD - kD cos kD)/k^3,
            G_q[ln^2 x] = int_1^a da' a'^(q-2) e^{ik/a'} D^3 int_0^1 dz z^2 sinc(kDz) [ln X0 + ln(1-z^2)],
                          D = Deta = 1/a' - 1/a, X0 = a a' D^2/4.
    (b) G_q[1/x] two ways: the series of D_k G_q[ln x] (identity (45) + (47) with its k^2 part) versus the
        DIRECT light-cone formula (Delta(1/x) = -8 pi i delta(y_r), no use of (45) or (47)):
            G_q[1/x] = -(1/a) int_1^a da' a'^(q-3) e^{ik/a'} Deta sinc(k Deta).
    (c) dilatation: G_q(a, k; a_i) = a_i^(q-4) G_q(a/a_i, k/a_i; 1)  (both sides by quadrature, a_i = 2),
        which shows that the expansion parameter of the k-dependence is k/(H a_i) = k |eta_i|.

Expected result
    (a), (b): differences of the size of the k^9 truncation error (~1e-10 at k = 0.3, ~1e-6..1e-4 at k = 1),
    much smaller than the k-dependent parts themselves; (c): agreement to quadrature precision (~1e-15 or better; the two sides use different subdivisions).

Runtime: about 1-2 min.
"""
import mpmath as mp
import sympy as sp
from kexp_cc import KExpansionCC, k
from engine_cc import La, a

mp.mp.dps = 25
NSER = 8
E = KExpansionCC(NSER)


def U(kk, ap):
    """u0(eta')/u0(0) for the CC tree mode (23): e^{-ik eta'} with eta' = -1/a'"""
    return mp.exp(1j*kk/ap)


def R2(D, kk):
    return (mp.sin(kk*D) - kk*D*mp.cos(kk*D))/kk**3


def sinc(u):
    return mp.sin(u)/u if u != 0 else mp.mpf(1)


def direct(q, g, A, kk, lnap=False, ai=1, pts=None):
    A = mp.mpf(A)

    def inner(ap):
        D = 1/ap - 1/A
        if g == 'ln':
            val = R2(D, kk)/2
        elif g == 'ln2':
            X0 = A*ap*D**2/4
            val = D**3*mp.quad(lambda zz: zz**2*sinc(kk*D*zz)*(mp.log(X0) + mp.log(1 - zz**2)), [0, 1])
        else:
            raise ValueError(g)
        wgt = mp.log(ap) if lnap else 1
        return ap**(q - 2)*wgt*U(kk, ap)*val
    if pts is None:
        pts = [ai, 2*ai, 10*ai, A] if A > 10*ai else [ai, A]
    return mp.quad(inner, pts)


def direct_1x(q, A, kk, ai=1):
    A = mp.mpf(A)

    def inner(ap):
        D = 1/ap - 1/A
        return ap**(q - 3)*U(kk, ap)*D*sinc(kk*D)
    pts = [ai, 2*ai, 10*ai, A] if A > 10*ai else [ai, A]
    return -mp.quad(inner, pts)/A


def ser(expr, A, kk):
    return complex(sp.N(expr.subs({La: sp.log(A), a: A, k: kk}), 22))


if __name__ == '__main__':
    A = 200
    print(f"(a) building blocks, series (k^{NSER}) vs quadrature, a = {A}")
    for (q, g, lnap) in [(1, 'ln', False), (2, 'ln', False), (3, 'ln', False), (4, 'ln', False),
                         (1, 'ln2', False), (2, 'ln2', False), (3, 'ln2', False), (4, 'ln2', False),
                         (1, 'ln', True), (2, 'ln', True), (3, 'ln', True)]:
        s = E.G(q, g, lnap)
        s0 = s.subs(k, 0)
        for kk in (0.3, 1.0):
            sv = ser(s, A, kk)
            dv = complex(direct(q, g, A, mp.mpf(kk), lnap))
            kdep = abs(sv - ser(s0, A, kk))
            print(f"  q={q} {g:3s} lnap={int(lnap)} k={kk}: series={sv:.12e}  quadrature={dv:.12e}  "
                  f"|diff|={abs(sv-dv):.1e}  (size of k-dependent part {kdep:.1e})")
    print(f"(b) G_q[1/x]: D_k G_q[ln x] (series, via (45),(47)) vs direct light-cone formula (quadrature), a = {A}")
    for q in (1, 2, 3, 4):
        s = E.F(q, '1/x')
        s0 = s.subs(k, 0)
        for kk in (0.3, 1.0):
            sv = ser(s, A, kk)
            dv = complex(direct_1x(q, A, mp.mpf(kk)))
            print(f"  q={q} k={kk}: series={sv:.12e}  direct={dv:.12e}  |diff|={abs(sv-dv):.1e}"
                  f"  (size of k-dependent part {abs(sv-ser(s0, A, kk)):.1e})")
    print("(c) dilatation: G_q(a, k; a_i) vs a_i^(q-4) G_q(a/a_i, k/a_i; 1), a = 200, a_i = 2, k = 1")
    for (q, g) in [(2, 'ln'), (4, 'ln'), (2, 'ln2'), (1, 'ln')]:
        lhs = direct(q, g, 200, mp.mpf(1), ai=2, pts=[2, 3, 7, 50, 200])      # different subdivisions
        rhs = mp.mpf(2)**(q - 4)*direct(q, g, 100, mp.mpf(1)/2, ai=1, pts=[1, 2, 10, 100])
        print(f"  q={q} {g:3s}: lhs={complex(lhs):.15e}  rhs={complex(rhs):.15e}  |diff|={mp.nstr(abs(lhs-rhs), 3)}")
    print("  (for ln^2 x the identity holds because X0 = a a' Deta^2/4 is dilatation invariant)")
