"""
check_G08_printed.py -- G08 part (e): the printed ln pieces against the direct ln sector.

Purpose
  (e1) LOCAL.  Collect every printed local term of the ln(aa') sector at D = 4 and compare with
       the direct result of check_G08_sector.py (which equals the ledger: zero at D = 4):
         A (55)/(59): conformal 4-point (ln share not printed separately; (59) total correct, T03);
         A (64): ln term dropped in the 3-point (exact, CC-CC ln sector = 0);
         B (57): kinetic 4-point; B (64): drops the 2k ln a of (49), carried instead by (69);
         B (69)-(72): kinetic 3-point log local part; B (108): cross local part = 0;
         B (152) = (165) = (174) and C (11) = (43): the finite ln(aa') line.
       Basis (symmetric ln(aa') convention): L S2, L S6, L S3, L S4 and S2, S6, S3, S4 with
       S2 = H^2 a^2 Box, S6 = H^3 a d0, S3 = H^4 a^2, S4 = H^2 Lap, L = ln(aa').
       The factor-2 question of (152)/(174) is settled by adding the printed inputs.
  (e2) NONLOCAL, pointwise at x != x' (D = 4, three spacelike points, 30 digits):
         printed (72) nonlocal and Table I (kinetic), printed (112) and Table II (cross),
         printed Table I + (kappa~/kappa)^2 Table II, the ln(aa') coefficient kernels,
       against the direct ln sector (check_G08_pointwise.py / check_G08_sector.py):
         N = kappa^2 k Lap{2H(a-a') d0 + (2/3) H^2 (a^2+a'^2)} G ,  k = H^2/8pi^2, G = 1/(4 pi^2 Dx^2).
Expected: printed local line = 1/2 x its own inputs (11/4, 11/2, -6, -3/2 vs 11/2, 11, -12, -3 in
  i kappa^2/(4pi)^2), direct = 0; printed nonlocal pieces fail pointwise, ledger tables pass.
Runtime: ~20 s.
"""
from fractions import Fraction as Fr
import mpmath as mp
import sympy as sp

mp.mp.dps = 30
# --------------------------------------------------------------------------- (e1)
print("=" * 100)
print("(e1) local ln-sector terms at D = 4, units i kappa^2 k/H^2 = i kappa^2/(8 pi^2)")
print("     columns: (L S2, L S6, L S3, L S4 | S2, S6, S3, S4)")
print("=" * 100)
Z = [Fr(0)] * 8


def v(*a):
    return [Fr(x) for x in a]


printed = {
    'B (57) kinetic 4-point': v(Fr(-1, 4), Fr(-1, 2), 0, Fr(-1, 2), 0, Fr(-1, 2), 0, 0),
    'B (64) (2k ln a of (49) dropped)': Z,
    'B (69) term 2 log, local': v(3, 6, -6, -3, 0, 0, 0, 0),
    'B (70)+(71) terms 3,4 log, local': v(0, 0, 0, 2, 0, 0, 0, 0),
    'B (108) cross local': Z,
    'A (64) CC-CC 3-point (ln dropped)': Z,
    'A (59) conformal 4-point, ln share (implicit)': v(0, 0, 0, 0, 0, 0, 2, 0),
}
direct = {   # check_G08_sector.py (b4), D = 4, same units (= ledger T13 (4), T03 (2), T15 (1), T19-3)
    'kinetic 4-point': v(-3, -6, 0, 4, 0, 0, -3, 0),
    'kinetic 3-point': v(3, 6, 0, -4, 0, 0, 3, 0),
    'cross 3-point': v(0, 0, 0, 0, 0, 0, -2, 0),
    'CC-CC 3-point': Z,
    'conformal 4-point': v(0, 0, 0, 0, 0, 0, 2, 0),
}
fmt = lambda r: '(' + ', '.join(str(x) for x in r[:4]) + ' | ' + ', '.join(str(x) for x in r[4:]) + ')'
for k_, r in printed.items():
    print(f"   printed  {k_:46s} {fmt(r)}")
p72 = [a + b for a, b in zip(printed['B (69) term 2 log, local'], printed['B (70)+(71) terms 3,4 log, local'])]
print(f"   printed  {'B (72) = (69)+(70)+(71), local':46s} {fmt(p72)}")
print("            check against the render of (72): L[3a^2Box + 6Ha d0 - 6H^2a^2 - Lap]  ->", p72[:4] == v(3, 6, -6, -1))
ptot = [sum(r[i] for r in printed.values()) for i in range(8)]
print(f"   printed  {'TOTAL (all printed ln-sector local terms)':46s} {fmt(ptot)}")
for k_, r in direct.items():
    print(f"   direct   {k_:46s} {fmt(r)}")
dtot = [sum(r[i] for r in direct.values()) for i in range(8)]
print(f"   direct   {'TOTAL':46s} {fmt(dtot)}")
print()
kin_inputs = [a + b for a, b in zip(printed['B (57) kinetic 4-point'], p72)]
print("   (57) + (72) ln coefficients, units i kappa^2/(8pi^2):", [str(x) for x in kin_inputs[:4]])
print("   same in units i kappa^2/(4pi)^2 (x 2)               :", [str(2 * x) for x in kin_inputs[:4]])
line = v(Fr(11, 4), Fr(11, 2), -6, Fr(-3, 2))
print("   printed line of B (152) = (165) = (174) = C (11) = (43), units i kappa^2/(4pi)^2:", [str(x) for x in line])
print("   ratio printed line / own inputs:", sorted(set(str(l / (2 * x)) for l, x in zip(line, kin_inputs[:4]))),
      " -> the printed line is HALF of its own inputs (T23-4 confirmed)")
print("   direct (= corrected) line at D = 4: (0, 0, 0, 0); exact D: -(D-4)(D+1)/(4(D-3)) x {(D-1) L d^2 - 4 L Lap}"
      " + non-log -(D-4)(D+1)/(4(D-3)) H^2 a^2 (check_G08_sector.py)")
print("   printed non-log local terms of the ln sector: -1/2 S6 (B (57), spurious, T13-7b) and the implicit +2 S3 of A (59);")
print("   direct non-log: kinetic -3 + 3 = 0, conformal/cross +2 - 2 = 0 (S3).")
print("   C (11)/(43) H^4 bracket [2 - 6 ln(aa')]: the 2 is the full conformal 4-point (A (59)); in the ln sector")
print("   its ln share (+4 in i kappa^2/(4pi)^2) is cancelled by the cross local log term (-4, T19-3) that B (108) omits.")

# --------------------------------------------------------------------------- (e1b)
print("\n(e1b) B (64) vs (49): the 2k ln a dropped by (64) is the inner delta of term 2 with i Delta_A -> k ln(aa')")
import g08lib as gl
CA = (gl.D - 1) / (gl.D - 3)
inner = gl.canonical(gl.kmul(gl.d_eta(gl.d_etap({('d', 0): gl.I * (gl.u(gl.eta) + gl.u(gl.etap))})), CA))
# symmetric form i C_A k {-L d0^2 + H^2 a^2}: L d0^2 delta acts as l g'' + (l g)''
Kl = gl.ksum(gl.kmul(gl.d_eta(gl.d_eta({('d', 0): sp.Integer(1)})), gl.u(gl.eta)),
             gl.d_eta(gl.d_eta({('d', 0): gl.u(gl.eta)})))
sym = gl.ksum(gl.kmul(Kl, -gl.I * CA), {('L', 0): gl.I * CA * sp.diff(gl.u(gl.eta), gl.eta, 2)})
print("   kappa^2 C_A d0 d0'[k ln(aa') i delta] == i kappa^2 C_A k {-L d0^2 + H^2a^2} delta (T14 (6)):",
      gl.is_zero(gl.kdiff(inner, gl.canonical(sym))))
print("   at D = 4 (units i kappa^2 k/H^2; L S2, L S6, L S3, L S4 | S3): (3, 6, 0, -3 | +3)")
print("   printed (69) delta term                                    : (3, 6, -6, -3 | 0)")
print("   -> (64) drops the 2k ln a of (49) consistently with B's split (local/log/normal), because (69) carries the")
print("      inner-delta log piece; but (69)'s delta term has a spurious -6 L S3 and lacks +3 S3 (and the kink term")
print("      -3 L S4 of the canonical split, T15-1).")

# --------------------------------------------------------------------------- (e2)
print("\n" + "=" * 100)
print("(e2) nonlocal ln-sector kernels at x != x', D = 4 (units kappa^2 H^8/(4pi)^4 unless stated)")
print("=" * 100)
H = sp.Rational(3, 2)
t, tp, r = sp.symbols('t tp r')
Lsym = sp.Symbol('L')            # ln(aa')
a, ap = -1 / (H * t), -1 / (H * tp)
y = a * ap * H**2 * (r**2 - (t - tp)**2)
xx = y / 4
F = H**2 / (4 * sp.pi**2 * y)
IF = H**2 / (4 * sp.pi**2) * sp.log(y)
G = 1 / (4 * sp.pi**2 * (r**2 - (t - tp)**2))
k = H**2 / (8 * sp.pi**2)
lap = lambda f: sp.diff(f, r, 2) + 2 / r * sp.diff(f, r)
yF1 = sp.diff(F, r) / sp.diff(y, r) * y          # y F'(y) via the chain rule along r
U = H**4 / (4 * sp.pi)**4                        # kappa^2 H^4/(4pi)^4 with kappa = 1
pa = a * ap
ss = a**2 + ap**2

direct_kin = k * 2 * H * (a - ap) * sp.diff(lap(G), t)
direct_cross = k * sp.Rational(2, 3) * H**2 * ss * lap(G)            # kappa^2 units (kappa kappa~ = kappa^2/12)
ledger_kin_T15 = k * (2 * H**2 * pa**2 * lap(F) - pa * lap(lap(IF)))   # T15 (2)
ledgerTabI = U * (pa**2 * H**2 * lap(4 / xx) + pa * lap(lap(-8 * sp.log(xx))))
ledgerTabII = U * sp.Rational(1, 12) * pa * ss * H**2 * lap(16 / xx)    # 16/x per kappa kappa~, x 1/12
pr72 = k * (-15 * (sp.Rational(8, 5) + Lsym) * H**4 * pa**3 * F
            + sp.Rational(9, 2) * (sp.Rational(4, 3) + Lsym) * H**2 * pa**2 * lap(IF)
            - (-sp.Rational(1, 2) + Lsym) * H**2 * pa**2 * lap(6 * F + 4 * yF1)
            - (-sp.Rational(1, 2) + Lsym) * H**2 * pa * ss * lap(2 * F + 2 * yF1)
            + (-sp.Rational(1, 2) + Lsym) * pa * lap(lap(IF)) - Lsym * pa * lap(lap(F)))
prTabI = U * (pa**3 * H**4 * (-48 / xx - Lsym * 30 / xx)
              + pa**2 * H**2 * lap(12 * sp.log(xx) - 10 / xx + Lsym * (9 * sp.log(xx) + 20 / xx))
              + pa * ss * H**2 * lap(-6 / xx + Lsym * 12 / xx)
              + pa * lap(lap(-sp.log(xx) + Lsym * (2 * sp.log(xx) - 2 / xx))))
kt2 = sp.Rational(1, 144)                       # (kappa~/kappa)^2 at D = 4
pr112 = kt2 * k * (24 * H**4 * pa**3 * (5 * F + 2 * yF1) + 24 * H**4 * pa**2 * ss * yF1
                   - 12 * H**2 * pa**2 * lap(IF) - 4 * H**2 * pa * ss * lap(F))
prTabII = kt2 * U * (pa**3 * H**4 * (-144 / xx) + pa**2 * ss * H**4 * (-192 / xx)
                     + pa**2 * H**2 * lap(-24 * sp.log(xx)) + pa * ss * H**2 * lap(-8 / xx))
pts = [(sp.Integer(-1), sp.Rational(-3, 2), sp.sqrt(sp.Rational(1, 4) + sp.Rational(1, 9) + sp.Rational(1, 25))),
       (sp.Integer(-2), sp.Rational(-1, 2), sp.sqrt(sp.Rational(21, 4))),
       (sp.Rational(-1, 3), sp.Rational(-1, 4), sp.sqrt(sp.Rational(1, 49) + sp.Rational(1, 121) + sp.Rational(1, 169)))]
unit = H**8 / (4 * sp.pi)**4


def ev(e, pt):
    tv, tpv, rv = pt
    return e.subs({t: tv, tp: tpv, r: rv})


def num(e):
    return mp.mpmathify(sp.N(e, 40))


Lval = {}
for i, pt in enumerate(pts):
    tv, tpv, _ = pt
    Lv = sp.log(-1 / (H * tv)) + sp.log(-1 / (H * tpv))
    print(f"  P{i+1}: t={tv}, t'={tpv}, |dx|^2={sp.nsimplify(pt[2]**2)}, ln(aa')={mp.nstr(num(Lv), 8)}")
    dK, dX = ev(direct_kin, pt), ev(direct_cross, pt)
    row = lambda name, e: print(f"     {name:58s} {mp.nstr(num(e / unit), 12)}")
    row("direct, kinetic (2H(a-a') d0 Lap G)", dK)
    row("direct, cross (2/3 H^2(a^2+a'^2) Lap G, kappa^2 units)", dX)
    ex = lambda name, e: print(f"     {name:58s} {sp.simplify(sp.expand_log(e, force=True))}  (exact)")
    ex("ledger T15 (2) kinetic - direct", ev(ledger_kin_T15, pt) - dK)
    ex("ledger Table I' - direct kinetic", ev(ledgerTabI, pt) - dK)
    ex("ledger Table II' (x1/12) - direct cross", ev(ledgerTabII, pt) - dX)
    p72v = ev(pr72, pt)
    ptI = ev(prTabI, pt)
    p112 = ev(pr112, pt)
    ptII = ev(prTabII, pt)
    for name, e, d in (("printed (72) nonlocal", p72v, dK), ("printed Table I", ptI, dK),
                       ("printed (112) (kappa~^2 = kappa^2/144)", p112, dX),
                       ("printed Table II (kappa~^2 = kappa^2/144)", ptII, dX),
                       ("printed Table I + Table II/144", ptI + ptII, dK + dX)):
        e0 = e.subs(Lsym, 0)
        eL = sp.diff(e, Lsym)
        full = e.subs(Lsym, Lv)
        print(f"     {name:42s} value {mp.nstr(num(full / unit), 10):>18s}; ratio to direct "
              f"{mp.nstr(num(full / d), 6):>10s}; ln(aa') coefficient kernel {mp.nstr(num(eL / unit), 8)}")
    # same with the kappa kappa~ weight for the cross objects (T18-1 corrected weight 1/12)
    print(f"     {'printed (112) with kappa kappa~ (x12)':42s} ratio to direct {mp.nstr(num(12 * p112 / dX), 6)};"
          f" {'Table II x12':12s} ratio {mp.nstr(num(12 * ptII / dX), 6)}")
print("\n  ln(aa') coefficient kernel of the direct ln sector at D = 4: 0 (exact; check_G08_pointwise.py).")
print("  The printed Table I ln(aa') entries are copied verbatim into B Table VI rows 4, 9, 12, 14 (p. 23)")
print("  and from there into C Table II (T28: faithful copy), so the nonzero kernel above also sits in")
print("  B (152)/(174) and C (11)/(43) through '+ Table VI' / '+ Table II'.")
