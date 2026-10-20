"""printed_inputs.py -- every PRINTED INPUT used by task T12, as SymPy objects, with its source.

Paper A = S. Boran, E. O. Kahya, S. Park, arXiv:1409.7753v2 (PDF compiled 8 Nov 2018).
Page numbers refer to that PDF.  Every value was read from 400-dpi renderings of the pages,
not from pdftotext.

T12 targets (NOT inputs, therefore NOT in this file): Table IV, Eqs. (120)-(122), (129) and the
Discussion claims about them.  The printed targets are in printed_targets.py and are used only for
the comparison after the derivation.

Contents
  TOTALS        Totals of Tables IX-XIX: coefficients of (1/y)^D [p0], (1/y)^(D-1) [p1],
                (1/y)^(D-2) [p2] (exact in D) and the D=4 coefficient of 1/y [inv].
  NL112, NL113, NL114_PRINTED
                nonlocal parts of (112)-(114) as printed, in the representation
                {n: h_n(y)}  <=>  sum_n (Box/H^2)^n h_n(y),  with 4^D kept symbolic.
  LOC112, LOC113, LOC114_PRINTED
                local parts (for the record only; the local parts are T11's business).
  C106          the coefficient of (106):  (4/y)^D = C106 * (Box/H^2) (4/y)^(D-1).
  OPERATORS     the eleven external operators (80)-(90): a-structure, number of Box, number of Lap,
                power of H.
  KT_OVER_K     kappa-tilde / kappa from the definition after (19).
  EQ59          the 4-point result (59): final value and the bracket/prefactor printed in it.
  EQ123         the structure of the regulated result (123).
  D_COEFFS      d1..d4 of (124)-(127) (units H^(D-4)/(4 pi)^(D/2)).
  EQ128         the BPHZ choice c_i = -d_i + Delta c_i.
  EQ91_SIGN     the prefactor -kappa_tilde^2 (aa')^(D/2-1) of (91).

Run `python3 printed_inputs.py` to print a summary.
"""
import sympy as sp

D = sp.Symbol('D')
H = sp.Symbol('H', positive=True)
y = sp.Symbol('y', positive=True)
R = sp.Rational
pi = sp.pi

# common D-dependent factors of the Totals
K1 = H**(2*D - 4)*pi**(-D)*sp.gamma(D/2 - 1)**2     # "H^{2D-4} pi^{-D} Gamma(D/2-1)^2"
K0 = H**(2*D - 4)*pi**(-D)*sp.gamma(D/2)**2         # "H^{2D-4} pi^{-D} Gamma(D/2)^2" (Tables XII, XVIII)
U4 = H**4/pi**4                                      # the D=4 "H^4/pi^4" of the 1/y parts

# ---------------------------------------------------------------------------------------------
# Totals of Tables IX-XIX (Appendix B of Paper A).  f_X(y) = p0 (1/y)^D + p1 (1/y)^(D-1)
#                                                        + p2 (1/y)^(D-2) + inv * (1/y)   [inv at D=4]
# ---------------------------------------------------------------------------------------------
TOTALS = {
    'alpha': dict(p0=0, p1=0,
                  p2=-(D + 2)*(D + 4)*K1/(128*(D - 2)*(D + 1)),
                  inv=-R(3, 32)*U4,
                  src='Table IX Total, p. 22'),
    'beta1': dict(p0=0, p1=0,
                  p2=(D - 1)*(D + 2)*(D + 4)*K1/(128*(D + 1)),
                  inv=R(9, 16)*U4,
                  src='Table X Total, p. 22'),
    'beta2': dict(p0=0, p1=0,
                  p2=-(D - 2)*(D + 2)*(D + 4)*K1/(256*(D + 1)),
                  inv=-R(3, 16)*U4,
                  src='Table XI Total, p. 22'),
    'gamma1': dict(p0=(D - 20)*(D - 2)*(D - 1)*D*(D + 2)*K1/(32*(D + 1)),
                   p1=(D - 2)*(D**5 - 35*D**4 + 72*D**3 - 100*D**2 - 320*D + 256)*K1/(256*(D + 1)),
                   p2=(D**7 - 51*D**6 + 240*D**5 + 532*D**4 - 5008*D**3 + 7072*D**2 + 1472*D - 5632)*K0
                      /(1024*(D - 2)**2*(D + 1)),
                   inv=-R(27, 16)*U4,
                   src='Table XII Total, p. 23 (note Gamma(D/2)^2 in the (1/y)^(D-2) term)'),
    'gamma2': dict(p0=3*(D - 2)*D*(D**2 + D - 2)*K1/(8*(D + 1)),
                   p1=(D - 2)*(D**4 + 18*D**3 - 17*D**2 + 8*D + 8)*K1/(64*(D + 1)),
                   p2=-(D**7 - 55*D**6 + 536*D**5 - 2424*D**4 + 4916*D**3 - 1840*D**2 - 5552*D + 4544)*K1
                      /(1024*(D - 2)*(D + 1)),
                   inv=R(3, 16)*U4,
                   src='Table XIII Total, p. 24'),
    'gamma3': dict(p0=0, p1=0, p2=0, inv=R(3, 16)*U4,
                   src='Table XIV Total, p. 24'),
    'delta': dict(p0=0, p1=0, p2=0, inv=R(1, 32)*U4,
                  src='Table XV Total, p. 25'),
    'eps1': dict(p0=0, p1=0,
                 p2=(D**4 + 12*D**3 - 24*D**2 - 20*D + 16)*K1/(64*(D**2 - 1)),
                 inv=R(27, 32)*U4,
                 src='Table XVI Total, p. 25'),
    'eps2': dict(p0=0, p1=0,
                 p2=-(D - 2)*(13*D**2 + 6*D - 16)*K1/(128*(D**2 - 1)),
                 inv=0,
                 src='Table XVII Total, p. 26'),
    'eps3': dict(p0=0, p1=0,
                 p2=(D + 2)*(D + 4)*K0/(32*(D**2 - 1)),
                 inv=-R(1, 16)*U4,
                 src='Table XVIII Total, p. 26 (note Gamma(D/2)^2)'),
    'zeta': dict(p0=0, p1=0, p2=0, inv=0,
                 src='Table XIX Total ("0."), p. 27'),
}

# ---------------------------------------------------------------------------------------------
# Localization identities (112)-(114), p. 13.  Representation: {n: h_n(y)} = sum_n (Box/H^2)^n h_n.
# g = (4/y) ln(y/4),  o = 4/y.
# ---------------------------------------------------------------------------------------------
g_y = (4/y)*sp.log(y/4)
o_y = 4/y
FD = 4**D   # the printed "4^D"

NL112 = {1: -16/FD*g_y,
         0: 32/FD*g_y - 16/FD*o_y}                      # (112), nonlocal part
NL113 = {2: -2/FD*g_y,
         1: 8/FD*g_y - 2/FD*o_y,
         0: -8/FD*g_y + 4/FD*o_y}                       # (113), nonlocal part
NL114_PRINTED = {3: -(1/FD)*R(1, 12)*g_y,
                 2: -(1/FD)*(R(1, 3)*g_y - R(1, 12)*o_y),
                 0: -(1/FD)*(-R(1, 3)*g_y + R(1, 6)*o_y)}  # (114), nonlocal part, exactly as printed

# Local parts (record only).  Common prefactor P = i H^-D pi^(D/2) / ((D-4)(D-3) Gamma(D/2) 4^(D/2)),
# structure: sum_n coeff_n (Box/H^2)^n  delta^D(x-x')/a^D.
P_LOC = sp.I*H**(-D)*pi**(D/2)/((D - 4)*(D - 3)*sp.gamma(D/2)*4**(D/2))
LOC112 = {0: 16*(D - 2)}
LOC113 = {1: 8/(D - 2), 0: -8}
# (114) prints the first term as 4/((D-2)(D-1)D) * Box^2/H^2 (sic: H^2, not H^4); recorded literally:
LOC114_PRINTED = {'Box^2/H^2 (sic)': 4/((D - 2)*(D - 1)*D), 1: -4/((D - 1)*D)}

# (106), p. 13:  (4/y)^D = C106 (Box/H^2) (4/y)^(D-1)
C106 = 2/((D - 1)*D)

# ---------------------------------------------------------------------------------------------
# External operators (80)-(90), p. 10.  Symbols a, ap (= a') commute with Box (Box acts on x only,
# a' sits to the left; Box acts on the function to its right).
#   'astruct': polynomial in a, ap;  'nbox': number of Box;  'nlap': number of Lap = nabla^2;
#   'hpow': explicit power of H.
# ---------------------------------------------------------------------------------------------
a, ap = sp.symbols('a ap', positive=True)
OPERATORS = {
    'alpha':  dict(astruct=(a*ap)**2,          nbox=2, nlap=0, hpow=0, src='(80)'),
    'beta1':  dict(astruct=(a*ap)**2,          nbox=1, nlap=0, hpow=2, src='(81)'),
    'beta2':  dict(astruct=a*ap*(a**2 + ap**2), nbox=1, nlap=0, hpow=2, src='(82)'),
    'gamma1': dict(astruct=(a*ap)**2,          nbox=0, nlap=0, hpow=4, src='(83)'),
    'gamma2': dict(astruct=a*ap*(a**2 + ap**2), nbox=0, nlap=0, hpow=4, src='(84)'),
    'gamma3': dict(astruct=a*ap*(a + ap)**2,   nbox=0, nlap=0, hpow=4, src='(85) = 2 gamma1 + gamma2'),
    'delta':  dict(astruct=a**2 + ap**2,       nbox=1, nlap=1, hpow=0, src='(86) (Table XV title adds a spurious H^2)'),
    'eps1':   dict(astruct=a*ap,               nbox=0, nlap=1, hpow=2, src='(87)'),
    'eps2':   dict(astruct=a**2 + ap**2,       nbox=0, nlap=1, hpow=2, src='(88)'),
    'eps3':   dict(astruct=(a + ap)**2,        nbox=0, nlap=1, hpow=2, src='(89) = 2 eps1 + eps2'),
    'zeta':   dict(astruct=sp.Integer(1),      nbox=0, nlap=2, hpow=0, src='(90)'),
}
# (91), p. 10:  -i M^2_3pt = -kappa_tilde^2 (aa')^(D/2-1) sum_X X f_X(y)
EQ91_SIGN = -1
# kappa_tilde = (D-2) kappa / (8 (D-1)), text after (19), p. 4
KT_OVER_K = (D - 2)/(8*(D - 1))

# ---------------------------------------------------------------------------------------------
# (59), p. 8: -i M^2_4pt = (i kt^2/3) delta^4 (H^4 a^2/16 pi^2) x {bracket} = 2 i kappa^2 (H^4 a^2/16 pi^2) delta^4
# ---------------------------------------------------------------------------------------------
EQ59 = dict(
    final_coeff_kappa2=2,          # "2 i kappa^2 x H^4 a^2/(16 pi^2) delta^4(x-x')"
    prefactor_kt2=R(1, 3),         # "(i kappa_tilde^2/3)"
    bracket_terms=[(1, 8), (-R(1, 2), 20), (-R(1, 2), -16), (-R(3, 8), -32), (-R(1, 2), 16),
                   (R(1, 2), -8), (R(1, 4), -8), (R(1, 8), 64), (R(1, 4), -40), (-R(1, 4), -16)],
    src='(59), p. 8')

# ---------------------------------------------------------------------------------------------
# (123), p. 17: -i M^2_reg = -i kappa^2 a^2 (d1 Box^2 + d2 H^2 Box + d3 H^4 + d4 H^2 Lap/a^2) delta^D
#                             + Table IV + 2 i kappa^2 (H^4 a^2/16 pi^2) delta^4
#                             + (9 i kappa^2/40) (H^3 a/16 pi^2) d_0 delta^4 + O(D-4)
# ---------------------------------------------------------------------------------------------
EQ123 = dict(dterm_prefactor='-i kappa^2 a^2', tableIV_sign=+1, fourpt_coeff_kappa2=2,
             d0_term_coeff_kappa2=R(9, 40), src='(123), p. 17')
gE = sp.EulerGamma
D_COEFFS = dict(
    d1=sp.Integer(0),
    d2_D4=R(7, 80),
    d3=(D**7 - 29*D**6 + 282*D**5 - 540*D**4 - 856*D**3 + 224*D**2 + 1664*D + 3328)*sp.gamma(D/2)
       /(2**11*(D - 4)*(D - 3)*(D - 1)**2*(D + 1)),
    d3_laurent=dict(pole=R(3, 40), finite=R(1021, 3600) - R(3, 80)*gE),
    d4=(3*D**5 - 3*D**4 - 34*D**3 + 96*D**2 + 112*D - 192)*sp.gamma(D/2)
       /(2**6*(D - 4)*(D - 3)*(D - 1)**2*(D**2 - 1)),
    d4_laurent=dict(pole=R(2, 9), finite=-R(59, 540) - gE/9),
    units='H^(D-4)/(4 pi)^(D/2)', src='(124)-(127), p. 17')
# (128), p. 17
EQ128 = dict(rule='c_i = -d_i + Delta c_i', sign_of_d=-1, src='(128), p. 17')

PRINTED_INPUTS = dict(TOTALS=TOTALS, NL112=NL112, NL113=NL113, NL114_PRINTED=NL114_PRINTED,
                      C106=C106, OPERATORS=OPERATORS, EQ91_SIGN=EQ91_SIGN, KT_OVER_K=KT_OVER_K,
                      EQ59=EQ59, EQ123=EQ123, D_COEFFS=D_COEFFS, EQ128=EQ128,
                      LOC112=LOC112, LOC113=LOC113, LOC114_PRINTED=LOC114_PRINTED, P_LOC=P_LOC)

if __name__ == '__main__':
    print('T12 printed inputs (Paper A, arXiv:1409.7753v2)')
    for X, t in TOTALS.items():
        vals = {k: sp.nsimplify(sp.simplify((t[k]/U4).subs(D, 4))) if t[k] != 0 else 0
                for k in ('p0', 'p1', 'p2', 'inv')}
        print(f"  {X:7s} [{t['src']}]  D=4 coefficients (units H^4/pi^4): {vals}")
    print('  (112) NL:', NL112)
    print('  (113) NL:', NL113)
    print('  (114) NL as printed:', NL114_PRINTED)
    print('  (106) C106 =', C106)
    br = sum(c*v for c, v in EQ59['bracket_terms'])
    print('  (59) bracket sum =', br, '; prefactor (i kt^2/3) x bracket =', EQ59['prefactor_kt2']*br,
          'i kt^2; printed final = 2 i kappa^2')
