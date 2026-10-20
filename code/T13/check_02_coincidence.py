"""check_02_coincidence.py -- Paper B (49)-(51) from the printed propagators (45)-(48).

Purpose
    Check the coincidence limits (49)-(51) of Paper B (arXiv:1704.05880v3) directly from
    the printed series (46)-(48) [inputs], independently of the y^0-term extraction used
    in derived.py, and compare with KW07 (I.34)-(I.36) (Paper B cites [14] = KW07).

Checks
    (a) Symbolic: the y^0 terms of (46)-(48) give Lambda = k(-pi cot(pi D/2)) + 2k ln a,
        b = -k/(D-2), c = k/((D-2)(D-3)); D = 4 values b -> -H^2/16pi^2, c -> +H^2/16pi^2.
    (b) Numerical: at D = 0.6 (Re D < 2, where every non-constant power of y vanishes as
        y -> 0 without analytic continuation), the printed series summed to convergence
        approach the closed forms like (y/4)^{1-D/2}; both readings of the symbol
        "i Delta_cf" in (47)-(48) [F(y) as in KW07, or (aa')^{D/2-1}F(y) as in Paper B (32)]
        are run, with a = a' = 1.7 at coincidence.
    (c) KW07 (I.34)-(I.36) as printed (transcribed in the prior KW07 audit, notes ch02,
        Task 4) coincide with Paper B (49)-(51).

Method
    SymPy (a), mpmath with 30 digits (b).

Expected result
    (a) True x 3, D=4 values -1 and +1 (units H^2/16pi^2); (b) differences -> 0 like
    (y/4)^0.7 for both readings; (c) True.

Runtime
    < 1 s.
"""
import mpmath as mp
import sympy as sp
from printed_inputs import INPUTS, D, H, Pc

mp.mp.dps = 30
N = H**(D - 2)/(4*sp.pi)**(D/2)
k = INPUTS['k']

print("== (a) y^0 terms of (46)-(48) ==")
lam_c = sp.simplify(N*INPUTS['A_y0_over_N']/k)
b_k = sp.gammasimp(N*INPUTS['B_y0_over_N']/k)
c_k = sp.gammasimp(N*INPUTS['C_y0_over_N']/k)
print("  i Delta_A(x;x)/k = %s + 2 ln a     (49): %s" % (lam_c, sp.simplify(lam_c + Pc) == 0))
print("  i Delta_B(x;x)/k = %s            (50): %s" % (sp.factor(b_k), sp.simplify(b_k + 1/(D - 2)) == 0))
print("  i Delta_C(x;x)/k = %s     (51): %s" % (sp.factor(c_k), sp.simplify(c_k - 1/((D - 2)*(D - 3))) == 0))
k4 = sp.simplify(k.subs(D, 4))
print("  D=4: k = %s ; b = %s ; c = %s  (units H^2/16pi^2: %s, %s)" % (
    k4, sp.simplify((b_k*k).subs(D, 4)), sp.simplify((c_k*k).subs(D, 4)),
    sp.simplify((b_k*k).subs(D, 4)*16*sp.pi**2/H**2), sp.simplify((c_k*k).subs(D, 4)*16*sp.pi**2/H**2)))

print("== (b) numerical coincidence limit at D = 0.6, H = 1, a = a' = 1.7 ==")
Dv = mp.mpf('0.6')
Nv = 1/(4*mp.pi)**(Dv/2)
kv = Nv*mp.gamma(Dv - 1)/mp.gamma(Dv/2)
av = mp.mpf('1.7')


def Fy(y):
    return Nv*mp.gamma(Dv/2 - 1)*(4/y)**(Dv/2 - 1)


def A_series(y):
    s = mp.gamma(Dv/2 - 1)*(4/y)**(Dv/2 - 1) + mp.gamma(Dv/2 + 1)/(Dv/2 - 2)*(4/y)**(Dv/2 - 2) \
        - mp.pi*mp.cot(mp.pi*Dv/2)*mp.gamma(Dv - 1)/mp.gamma(Dv/2)
    s += mp.nsum(lambda n: mp.gamma(n + Dv - 1)/(n*mp.gamma(n + Dv/2))*(y/4)**n
                 - mp.gamma(n + Dv/2 + 1)/((n - Dv/2 + 2)*mp.gamma(n + 2))*(y/4)**(n - Dv/2 + 2), [1, mp.inf])
    return Nv*s + kv*mp.log(av*av)


def B_series(y, cf):
    s = mp.nsum(lambda n: mp.gamma(n + Dv - 2)/mp.gamma(n + Dv/2)*(y/4)**n
                - mp.gamma(n + Dv/2)/mp.gamma(n + 2)*(y/4)**(n - Dv/2 + 2), [0, mp.inf])
    return cf(y) - Nv*s


def C_series(y, cf):
    s = mp.nsum(lambda n: (n + 1)*mp.gamma(n + Dv - 3)/mp.gamma(n + Dv/2)*(y/4)**n
                - (n - Dv/2 + 3)*mp.gamma(n + Dv/2 - 1)/mp.gamma(n + 2)*(y/4)**(n - Dv/2 + 2), [0, mp.inf])
    return cf(y) + Nv*s


A_lim = kv*(-mp.pi*mp.cot(mp.pi*Dv/2) + 2*mp.log(av))
B_lim = -kv/(Dv - 2)
C_lim = kv/((Dv - 2)*(Dv - 3))
readings = {'F(y)': Fy, "(aa')^(D/2-1) F(y)": lambda y: (av*av)**(Dv/2 - 1)*Fy(y)}
for name, cf in readings.items():
    print(f"  reading of i Delta_cf in (47)-(48): {name}")
    for y in (mp.mpf('1e-2'), mp.mpf('1e-4'), mp.mpf('1e-6'), mp.mpf('1e-8')):
        dA, dB, dC = A_series(y) - A_lim, B_series(y, cf) - B_lim, C_series(y, cf) - C_lim
        print("    y=%-6s  A-(49) = %11.4e   B-(50) = %11.4e   C-(51) = %11.4e   (y/4)^0.7 = %9.3e"
              % (mp.nstr(y, 2), float(dA), float(dB), float(dC), float((y/4)**(1 - Dv/2))))

print("== (c) KW07 (I.34)-(I.36) as printed (prior audit transcription) vs Paper B (49)-(51) ==")
lna = sp.Symbol('lna')
kw07 = {'(I.34)': -Pc + 2*lna, '(I.35)': -1/(D - 2), '(I.36)': 1/((D - 2)*(D - 3))}
paperB = {'(49)': -Pc + 2*lna, '(50)': -1/(D - 2), '(51)': 1/((D - 2)*(D - 3))}
for (kn, kv_), (bn, bv) in zip(kw07.items(), paperB.items()):
    print(f"  {kn} == {bn} (units of k): {sp.simplify(kv_ - bv) == 0}")
