"""Exact-in-k leading late-time source: checks of F(k), h(k) and the values of A(k), B(k) (T33).

Purpose
    The notes derive (by hand) that, without (54), the a ln a and a terms of the right-hand side of (27)
    are, for every k,
        A(k) a ln a + B(k) a,   A(k) = -(1/40) F(k),   B(k) = (1723/80) F(k) + (1/40) h(k)
    (units u0(0,k) H^4/(4pi)^2, k = k/H, eta_i = -1/H), with
        F(k) = int_0^1 dv e^{ikv} sin(kv)/(kv) = Si(2k)/(2k) + i[gamma + ln 2k - Ci(2k)]/(2k),
        h(k) = -int_0^1 dv e^{ikv} { sinc(kv) ln(v/4) + 3 int_0^1 dz z^2 sinc(kvz) ln(1-z^2)
                 + v k int_0^1 dz z^3 sinc'(kvz) ln(1-z^2) + 2 int_0^1 dz z^2 sinc(kvz) }
             = sum_{n,m} (i^n/n!)((-1)^m/(2m+1)!) k^(n+2m) [1/(p+1)^2 + 2 O_m/(p+1)],  p = n+2m.
    derived.py shows that the k-expansion of the full calculation reproduces the series of A, B exactly
    through k^8.  Here we check the closed forms / integral representations numerically, independently
    of the series, and evaluate the size of the corrections.

Method
    (a) F: closed form (mpmath si, ci) vs 1D quadrature vs the exact series summed to k^40.
    (b) F from the light-cone integral itself: -a G_2[1/x](a) with the DIRECT formula
        G_2[1/x] = -(1/a) int_1^a da' a'^-1 e^{ik/a'} Deta sinc(k Deta), at a = 1e3..8e3, extrapolated.
    (c) h: 2D quadrature of the integral representation vs the series summed to k^60.
    (d) h from the light-cone integral itself: the 1/a coefficient of G_2[ln^2 x] - 2 ln a G_2[ln x]
        (2D quadrature over a' and z at a = 1e3 ... 1.6e4; fit with 1, 1/a, ln^2 a/a^2, ln a/a^2, 1/a^2).
    (e) A(k), B(k) (total and per table) at several k; truncated k^6 and k^8 series vs exact.

Expected result
    (a), (c): agreement to ~1e-20; (b): ~1e-8, (d): ~1e-6 (limited by the extrapolation in 1/a);
    (e): |A(k)/A(0)| and |B(k)/B(0)| fall from 1 (k -> 0) to ~0.1 at k/H = 10, i.e. (54) is the k|eta_i| -> 0
    limit; at k/H = 1 the truncated series agree with the exact values to ~1e-4 (k^6) and ~1e-6 (k^8).

Runtime: about 2-4 min.
"""
import mpmath as mp
import sympy as sp
from derived import F_series, h_series, F_exact, h_from_series

mp.mp.dps = 30


def sinc(u):
    return mp.sin(u)/u if u != 0 else mp.mpf(1)


def dsinc(u):
    return (u*mp.cos(u) - mp.sin(u))/u**2 if u != 0 else mp.mpf(0)


def F_quad(kk):
    return mp.quad(lambda v: mp.exp(1j*kk*v)*sinc(kk*v), [0, 1])


def h_quad(kk):
    def inner(v):
        t1 = sinc(kk*v)*mp.log(v/4)
        t2 = 3*mp.quad(lambda zz: zz**2*sinc(kk*v*zz)*mp.log(1 - zz**2), [0, 1])
        t3 = v*kk*mp.quad(lambda zz: zz**3*dsinc(kk*v*zz)*mp.log(1 - zz**2), [0, 1])
        t4 = 2*mp.quad(lambda zz: zz**2*sinc(kk*v*zz), [0, 1])
        return mp.exp(1j*kk*v)*(t1 + t2 + t3 + t4)
    return -mp.quad(inner, [0, 1])


def series_sum(coeffs, kk):
    return sum(complex(c)*kk**n for n, c in enumerate(coeffs))


def G2_1x_direct(A, kk):
    A = mp.mpf(A)
    f = lambda ap: (1/ap - 1/A)*sinc(kk*(1/ap - 1/A))*mp.exp(1j*kk/ap)/ap
    return -mp.quad(f, [1, 2, 10, 100, 1000, A] if A > 1000 else [1, 2, 10, 100, A])/A


def G2_ln2_minus(A, kk):
    """G_2[ln^2 x] - 2 ln a G_2[ln x] = int da' e^{ik/a'} D^3 int dz z^2 sinc(kDz) [ln(a' D^2/4) + ln(1-z^2)]"""
    A = mp.mpf(A)

    def inner(ap):
        D = 1/ap - 1/A
        zint = mp.quad(lambda zz: zz**2*sinc(kk*D*zz)*(mp.log(ap*D**2/4) + mp.log(1 - zz**2)), [0, 1])
        return mp.exp(1j*kk/ap)*D**3*zint
    return mp.quad(inner, [1, 2, 10, 100, 1000, A] if A > 1000 else [1, 2, 10, 100, A])


if __name__ == '__main__':
    Fs40 = F_series(40)
    print("(a) F(k): closed form vs quadrature vs series (k^40)")
    for kk in (0.3, 1, 3):
        Fc = F_exact(kk)
        Fq = F_quad(mp.mpf(kk))
        Fser = series_sum(Fs40, kk)
        print(f"  k={kk}: closed={complex(Fc):.15f}  |closed-quad|={mp.nstr(abs(Fc-Fq), 3)}  "
              f"|closed-series|={abs(complex(Fc)-Fser):.1e}")
    print("(b) F(k) from the light-cone integral: -a G_2[1/x](a), Richardson in 1/a (a = 1000, 2000, 4000, 8000)")
    for kk in (0.3, 1):
        vals = {A: -A*G2_1x_direct(A, mp.mpf(kk)) for A in (1000, 2000, 4000, 8000)}
        # fit c0 + c1 ln a/a + c2/a  (exact a-expansion of -a G_2[1/x] starts like that)
        As = sorted(vals)
        M = mp.matrix([[1, mp.log(A)/A, 1/mp.mpf(A)] for A in As[1:]])
        rhs = mp.matrix([vals[A] for A in As[1:]])
        sol = mp.lu_solve(M, rhs)
        print(f"  k={kk}: extrapolated={complex(sol[0]):.10f}   F_exact={complex(F_exact(kk)):.10f}   "
              f"|diff|={mp.nstr(abs(sol[0]-F_exact(kk)), 3)}")
    print("(c) h(k): 2D quadrature of the integral representation vs series (k^60)")
    hq_store = {}
    for kk in (0.3, 1, 3):
        hq = h_quad(mp.mpf(kk))
        hq_store[kk] = hq
        hs = h_from_series(kk, 60)
        print(f"  k={kk}: quad={complex(hq):.15f}  series={complex(hs):.15f}  |diff|={mp.nstr(abs(hq-hs), 3)}")
    print("(d) h(k) from the light-cone integral: 1/a coefficient of G_2[ln^2 x] - 2 ln a G_2[ln x]")
    for kk in (0.3, 1):
        As = [1000, 2000, 4000, 8000, 16000]
        vals = [G2_ln2_minus(A, mp.mpf(kk)) for A in As]
        # the exact expansion (engine_cc at k = 0: -19/36 + 3/a + (-L^2/2 - 3L/2 - pi^2/3 + 1/4)/a^2 + ...)
        # contains ln^2 a/a^2, so the fit basis is 1, 1/a, ln^2 a/a^2, ln a/a^2, 1/a^2
        M = mp.matrix([[1, 1/mp.mpf(A), mp.log(A)**2/mp.mpf(A)**2, mp.log(A)/mp.mpf(A)**2, 1/mp.mpf(A)**2]
                       for A in As])
        sol = mp.lu_solve(M, mp.matrix(vals))
        print(f"  k={kk}: fitted 1/a coefficient={complex(sol[1]):.10f}   h={complex(hq_store[kk]):.10f}   "
              f"|diff|={mp.nstr(abs(sol[1]-hq_store[kk]), 3)}")
    print("(e) leading coefficients A(k) a ln a + B(k) a of the source (units u0(0,k) H^4/(4pi)^2)")
    A0, B0 = -sp.Rational(1, 40), sp.Rational(1729, 80)
    print(f"  (54) [k -> 0]: A = {A0} = {float(A0)}, B = {B0} = {float(B0)}")
    for kk in (0.1, 0.3, 1, 3, 10, 30):
        Fv = complex(F_exact(kk))
        hv = complex(h_from_series(kk, 120)) if kk <= 3 else complex(h_quad(mp.mpf(kk)))
        Av = -Fv/40
        Bv = 1723/80*Fv + hv/40
        BI, BII, BIII = (3/80*Fv + hv/40), 11/2*Fv, 16*Fv
        print(f"  k={kk:5}: F={Fv:.6f} h={hv:.6f}  A={Av:.6f} (|A/A0|={abs(Av/float(A0)):.4f})  "
              f"B={Bv:.6f} (|B/B0|={abs(Bv/float(B0)):.4f});  B_I={BI:.5f} B_II={BII:.5f} B_III={BIII:.5f}")

    print("(f) u1 (non-falling particular solution) a ln a and a coefficients, units u0(0,k) H^2/(4pi)^2:")
    print("    printed operator d_t^2 + 3H d_t: (A/4) a ln a + (B/4 - 5A/16) a;  derived d_t^2 + H d_t: (A/2) a ln a + (B/2 - 3A/4) a")
    for kk in (0, 0.3, 1, 3, 10):
        if kk == 0:
            Av, Bv = -1/40, 1729/80
        else:
            Fv = complex(F_exact(kk))
            hv = complex(h_from_series(kk, 120)) if kk <= 3 else complex(h_quad(mp.mpf(kk)))
            Av, Bv = -Fv/40, 1723/80*Fv + hv/40
        print(f"  k={kk:4}: printed: aL {complex(Av/4):.6f}  a {complex(Bv/4 - 5*Av/16):.5f}   "
              f"derived: aL {complex(Av/2):.6f}  a {complex(Bv/2 - 3*Av/4):.5f}   arg F = "
              f"{(0 if kk == 0 else float(mp.degrees(mp.arg(F_exact(kk))))):.2f} deg")
    print("  truncated series vs exact at k = 0.3 and 1:")
    for N in (6, 8):
        Fs, hs = F_series(N), h_series(N)
        for kk in (0.3, 1):
            Aser = -series_sum(Fs, kk)/40
            Bser = 1723/80*series_sum(Fs, kk) + series_sum(hs, kk)/40
            Fv = complex(F_exact(kk))
            hv = complex(h_from_series(kk, 120))
            print(f"   N={N} k={kk}: |A_N - A|={abs(Aser + Fv/40):.1e}   |B_N - B|={abs(Bser - (1723/80*Fv + hv/40)):.1e}")
