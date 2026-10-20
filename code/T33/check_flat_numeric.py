"""check_flat_numeric.py -- T33 sequential pass: numerical checks (exact k) of the flat-representation route.

Purpose
    flat_rep.py derives the corrected nonlocal source of (C.27') exactly in k from three hand-derived facts.  Each is
    checked here numerically, independently of the derivation, and the exact-in-k source is compared with the
    k-series of the corrected tables at a = 200 (the plan's check: exact k dependence, a = 200, k/H = 0.3 and 1).
    (1) Distributional Fourier transform: FT_ret[ln(mu^2 s)/s](D,k) = 4 pi^2 Lam(D,k), checked with a finite
        i epsilon:  4 pi int_0^inf dr r^2 sinc(kr) i[g(s + i eps) - g(s - i eps)],  g(s) = ln(s/4)/s, s = r^2 - D^2
        (mu = 1/2), for eps -> 0 (Richardson in eps).
    (2) P Lam = 2 cos(kD)/D (D > 0), by numerical differentiation of Lam.
    (3) Boundary-term identity P^n J[U] = P^(n-1) beta[U] (n = 1, 2), with J[U](eta) = int_{-1}^eta d eta' e^{-ik eta'}
        Lam(eta - eta'), by quadrature and numerical differentiation (no use of the identity).
    (4) Exact source at a = 200, k/H = 0.3, 1 (flat_rep.R_exact, Lam by quadrature) versus the k-series through k^8
        of the corrected tables (derived.assemble_corrected), with the table-minus-flat contact terms taken from
        the diagonal coefficients a^-n k^n (n <= 3; they are the only representation-dependent terms).
    (5) The late-time limit a^2 R(a,k) -> c2(k) at a = 10^4, and |c2(k) - c2(0)| for k/H = 0.3 ... 10.

Expected result
    (1) agreement to the eps-extrapolation accuracy (~1e-6 or better); (2) ~1e-20; (3) ~1e-12 or better;
    (4) |table - flat - contact| at the size of the k^9 truncation (<~1e-9 at k = 0.3, ~1e-7 at k = 1, relative
    to the a^-2 scale of the source), while the k-dependent part of the source is O(1e-4);
    (5) a^2 R(1e4) - c2 = O(1e-3) (the next order c3/a).
Runtime: about 2-3 min.
"""
import mpmath as mp
import sympy as sp
import flat_rep as FR
import derived as DV
from engine_cc import La, a
from kexp_cc import k

mp.mp.dps = 30


def Lam_series(Dv, kv, nt=60):
    """Lam(D,k) with mu = 1/2 from its series (exact in k; for checks of the quadrature)"""
    Dv, kv = mp.mpf(Dv), mp.mpf(kv)
    tot = mp.mpf(0)
    Om = mp.mpf(0)
    for m in range(nt):
        Om += mp.mpf(1)/(2*m + 1)
        tot += (-1)**m*(kv*Dv)**(2*m)*Dv/mp.factorial(2*m + 1)*(mp.log(Dv**2) - 2*Om)
    return tot


def check1(Dv, kv):
    Dv, kv = mp.mpf(Dv), mp.mpf(kv)

    def ft(eps):
        def f(r):
            s = r**2 - Dv**2
            gp = mp.log((s + 1j*eps)/4)/(s + 1j*eps)
            gm = mp.log((s - 1j*eps)/4)/(s - 1j*eps)
            sinc = mp.sin(kv*r)/(kv*r) if r != 0 else mp.mpf(1)
            return 4*mp.pi*r**2*sinc*1j*(gp - gm)
        w = eps/Dv
        pts = [0, Dv - 50*w, Dv - 5*w, Dv, Dv + 5*w, Dv + 50*w, 2*Dv, 10*Dv]
        return mp.quad(f, pts) + mp.quadosc(f, [10*Dv, mp.inf], omega=kv)
    vals = [ft(mp.mpf(10)**(-e)) for e in (5, 6, 7)]
    exact = 4*mp.pi**2*FR.Lam_num(Dv, kv)[0]
    return vals, exact


if __name__ == '__main__':
    print("(1) FT_ret[ln(mu^2 s)/s] = 4 pi^2 Lam, finite i eps (mu = 1/2)")
    for (Dv, kv) in ((1, 0.3), (1, 1), (0.6, 2)):
        vals, exact = check1(Dv, kv)
        rich = (10*vals[2] - vals[1])/9          # the error is linear in eps
        print(f"   D={Dv}, k={kv}: eps=1e-5,1e-6,1e-7: " + ", ".join(mp.nstr(v, 12) for v in vals)
              + f";  4 pi^2 Lam = {mp.nstr(exact, 12)};  |eps=1e-7 - exact| = {mp.nstr(abs(vals[-1]-exact), 3)};"
              f"  Richardson |(10 v7 - v6)/9 - exact| = {mp.nstr(abs(rich - exact), 3)}")
    print("   Lam by quadrature vs Lam by series:", mp.nstr(abs(FR.Lam_num(1, 1)[0] - Lam_series(1, 1)), 3))

    print("(2) P Lam = 2 cos(kD)/D")
    for (Dv, kv) in ((0.7, 0.3), (1, 1), (1.5, 3)):
        f = lambda x: Lam_series(x, kv)
        PL = mp.diff(f, Dv, 2) + mp.mpf(kv)**2*f(Dv)
        print(f"   D={Dv}, k={kv}: P Lam = {mp.nstr(PL, 15)};  2cos(kD)/D = {mp.nstr(2*mp.cos(kv*Dv)/Dv, 15)};"
              f"  |diff| = {mp.nstr(abs(PL - 2*mp.cos(kv*Dv)/Dv), 3)}")

    print("(3) boundary-term identity, J[U](eta) = int_{-1}^{eta} d eta' e^{-ik eta'} Lam(eta - eta')")
    for (e0, kv) in ((-0.3, 1), (-0.05, 0.3)):
        kv = mp.mpf(kv)
        J = lambda e: mp.quad(lambda ep: mp.exp(-1j*kv*ep)*Lam_series(e - ep, kv), [-1, e])
        e0 = mp.mpf(e0)
        Di = e0 + 1
        Ui, Upi = mp.exp(1j*kv), -1j*kv*mp.exp(1j*kv)
        lam, lamp = Lam_series(Di, kv), mp.diff(lambda x: Lam_series(x, kv), Di)
        d0, d2, d4 = J(e0), mp.diff(J, e0, 2), mp.diff(J, e0, 4)
        PJ = d2 + kv**2*d0
        P2J = d4 + 2*kv**2*d2 + kv**4*d0
        beta = Ui*lamp + Upi*lam
        PL = 2*mp.cos(kv*Di)/Di
        PLp = -2*kv*mp.sin(kv*Di)/Di - 2*mp.cos(kv*Di)/Di**2
        Pbeta = Ui*PLp + Upi*PL
        print(f"   eta={e0}, k={kv}: |P J - beta| = {mp.nstr(abs(PJ - beta), 3)} (|beta| = {mp.nstr(abs(beta), 5)});"
              f"  |P^2 J - P beta| = {mp.nstr(abs(P2J - Pbeta), 3)} (|P beta| = {mp.nstr(abs(Pbeta), 5)})")

    print("(4) exact-k source at a = 200 (flat route) versus the k^8 series of the corrected tables + contact terms")
    N, M = 8, 3
    reps = [('II', 'canonical'), ('II', 'R'), ('III', 'canonical'), ('III', 'R2')]
    res = DV.assemble_corrected(N=N, order=3, M=M, reps=reps)
    fl = DV.flat_reference(N, M)
    A = 200
    for key in reps:
        T, rep = key
        sec = DV.SECTOR[T]
        tot = res[key]['total']
        bad, diag = DV.contact_test(tot, fl[sec], N, M)
        for kv in (sp.Rational(3, 10), sp.Integer(1)):
            ser = sum(v*sp.Integer(A)**(-m)*sp.log(A)**j*kv**n for (m, j, n), v in tot.items())
            ser = complex(sp.N(ser, 25))
            exact = complex(FR.R_exact(A, mp.mpf(str(float(kv))), sec))
            contact = 0
            for n, d in diag.items():
                contact += (d['table_const'] - d['flat_const_mu_half'] + d['table_ln_a']*sp.log(A))*kv**n*sp.Integer(A)**(-n)
            contact = complex(sp.N(contact, 25))
            ser0 = sum(v*sp.Integer(A)**(-m)*sp.log(A)**j for (m, j, n), v in tot.items() if n == 0)
            kdep = abs(ser - complex(sp.N(ser0, 25)))
            print(f"   {T}' [{rep:9s}] k={float(kv)}: table series = {ser:.12e};  flat exact + contact = {exact + contact:.12e};"
                  f"  |diff| = {abs(ser - exact - contact):.2e}  (k-dependent part of the source {kdep:.2e})")

    print("(5) late-time limit a^2 R(a,k) -> c2(k) (mu = 1/2; total kernel)")
    c20 = FR.c2_num('1e-12')
    for kv in ('0.3', '1', '3', '10'):
        c2 = FR.c2_num(kv)
        r4 = 10**8*FR.R_exact(10**4, kv)
        print(f"   k={kv}: c2 = {mp.nstr(c2, 12)};  a^2 R(1e4) = {mp.nstr(r4, 12)};  |a^2 R - c2| = {mp.nstr(abs(r4 - c2), 3)};"
              f"  |c2(k) - c2(0)| = {mp.nstr(abs(c2 - c20), 6)}")
