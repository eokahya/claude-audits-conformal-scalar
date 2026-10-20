"""printed_inputs.py -- T24: every printed input used by the T24 assembly of Paper B's Table VI,
stored as SymPy objects together with its source.

Paper B = S. Boran, E. O. Kahya, S. Park, arXiv:1704.05880v3 (margin stamp v3, 6 Aug 2017; title page
"Dated: September 24, 2018").  All values below were read from page renders (200-400 dpi) of
PAPERS/P2_1704.05880v3.pdf, not from pdftotext.

Contents
  TOTALS      Totals of Tables XI-XX (pp. 32-36): f_X = Nfac(D)*[c1 (1/y)^(D-1) + c2 (1/y)^(D-2)]
              + e*H^4/pi^4 * (1/y), with Nfac(D) = H^(2D-4) pi^(-D) Gamma(D/2-1)^2.
  LOC_139_141 the coefficients of the d'Alembertian-extraction identities (139)-(141) (p. 20).
  NL_145, NL_146, NL_147
              the printed nonlocal (finite) parts of (145), (146), (147) (p. 20), as dictionaries
              {power k of Box/H^2 : coefficient function}; 4^D is kept symbolic in D (all three are
              stated up to O(D-4), so only their D=4 values matter).
  OPERATORS   the external operators (90)-(100) (p. 12), decomposed at D=4 into the prefactor classes of
              Table VI; gamma3 = 2 gamma1 + gamma2 and eps3 = 2 eps1 + eps2 as printed in (95), (99).
  TABLE_I     Table I (p. 11), coefficients of kappa^2 H^4/(4 pi)^4.
  SIGN_103    the overall sign printed in (103): -iM^2_3ptK = -kappa^2 * sum_X X f_X.

Function symbols: x = y/4 (positive), lnaa = ln(a a').  The variable y itself appears only through
(1/y)^n in TOTALS.  Row keys are (prefactor class, power of Box, power of Lap); the H power of a row is
fixed by mass dimension 4:  H^(4 - 2*nBox - 2*nLap).

Running this file prints all inputs (expected_output/printed_inputs.txt).  Runtime < 1 s.
"""
import sympy as sp

R = sp.Rational
D = sp.Symbol('D')
x = sp.Symbol('x', positive=True)
lnaa = sp.Symbol('lnaa')          # ln(a a')
lx = sp.log(x)

# ---------------------------------------------------------------- Totals of Tables XI-XX
# f_X = Nfac*[c1*(1/y)^(D-1) + c2*(1/y)^(D-2)] + e*(H^4/pi^4)*(1/y)
TOTALS = {
    'alpha':  dict(c1=sp.Integer(0),
                   c2=-D/(64*(D - 1)),
                   e=sp.Integer(0),
                   src="Table XI total, p. 32"),
    'beta2':  dict(c1=(D - 2)**2*D/(64*(D - 1)),
                   c2=-(D - 2)*(D*(D - 4) - 4)/512,
                   e=sp.Integer(0),
                   src="Table XII total, p. 32"),
    'gamma1': dict(c1=(D - 4)/(8*(D - 1)),
                   c2=(D - 2)*(D**5 - 9*D**4 + 16*D**3 + 84*D**2 - 136*D + 32)/(1024*(D - 1)),
                   e=R(-3, 128),
                   src="Table XIII total, p. 33 (second line printed without a leading sign: read as +)"),
    'gamma2': dict(c1=-(D - 2)**2*D/32,
                   c2=-(D/2 - 1)**2*(D**2 - 17*D + 12)/64,
                   e=R(3, 256),
                   src="Table XIV total, p. 33"),
    'gamma3': dict(c1=(D - 2)**2*(D + 2)/64,
                   c2=-(D/2 - 1)**2*(2*D**3 - 8*D**2 + 9*D + 14)/64,
                   e=R(3, 256),
                   src="Table XV total, p. 34"),
    'delta':  dict(c1=sp.Integer(0),
                   c2=D/(128*(D - 1)),
                   e=R(1, 96),
                   src="Table XVI total, p. 34"),
    'eps1':   dict(c1=-(D - 2)**2*D/(32*(D - 1)),
                   c2=-(D - 2)*(D**3 - 16*D + 16)/(256*(D - 1)),
                   e=R(-1, 192),
                   src="Table XVII total, p. 35"),
    'eps2':   dict(c1=sp.Integer(0),
                   c2=-(D - 2)*(D*(2*D - 7) + 4)/(128*(D - 1)),
                   e=R(-1, 96),
                   src="Table XVIII total, p. 35"),
    'eps3':   dict(c1=-(D - 2)**2/64,
                   c2=sp.Integer(0),
                   e=R(-5, 384),
                   src="Table XIX total, p. 36"),
    'zeta':   dict(c1=sp.Integer(0),
                   c2=sp.Integer(0),
                   e=R(-1, 48),
                   src="Table XX total, p. 36 (no divergent powers)"),
}

# ---------------------------------------------------------------- (139)-(141), p. 20
# (4/y)^(p+1) = A_p (Box/H^2)(4/y)^p + B_p (4/y)^p
LOC_139_141 = {
    '(139)': dict(lhs_power=D, A=2/((D - 1)*D), B=sp.Integer(0)),
    '(140)': dict(lhs_power=D - 1, A=2/(D - 2)**2, B=-2/(D - 2)),
    '(141)': dict(lhs_power=D - 2, A=2/((D - 4)*(D - 3)), B=-4/(D - 4)),
}

# ---------------------------------------------------------------- printed nonlocal parts, p. 20
# L = (4/y) ln(y/4) = ln(x)/x,  4/y = 1/x ;  keys = power of Box/H^2
Lfun = lx/x
Xfun = 1/x
four_D = sp.Integer(4)**D
NL_145 = {1: -16/four_D*Lfun, 0: 32/four_D*Lfun - 16/four_D*Xfun}            # (1/y)^(D-2)
NL_146 = {2: -2/four_D*Lfun, 1: 8/four_D*Lfun - 2/four_D*Xfun,
          0: -8/four_D*Lfun + 4/four_D*Xfun}                                   # (1/y)^(D-1)
NL_147 = {3: -1/four_D*R(1, 12)*Lfun, 2: -1/four_D*(R(1, 3)*Lfun - R(1, 12)*Xfun),
          0: -1/four_D*(-R(1, 3)*Lfun + R(1, 6)*Xfun)}                          # (1/y)^D, as printed

# ---------------------------------------------------------------- operators (90)-(100), p. 12
# prefactor classes at D=4
PREF = {'aa3': "(aa')^3", 'aa2s': "(aa')^2(a^2+a'^2)", 'aa2': "(aa')^2",
        'aa1s': "(aa')(a^2+a'^2)", 'aa1': "(aa')"}
# each operator: list of (weight, prefactor class, nBox, nLap); H power = 4 - 2 nBox - 2 nLap
OPERATORS = {
    'alpha':  [(1, 'aa3', 2, 0)],                       # (90)  (aa')^{D/2+1} Box^2
    'beta1':  [(1, 'aa3', 1, 0)],                       # (91)  (aa')^{D/2+1} H^2 Box (absent from (103))
    'beta2':  [(1, 'aa2s', 1, 0)],                      # (92)  (aa')^{D/2}(a^2+a'^2) H^2 Box
    'gamma1': [(1, 'aa3', 0, 0)],                       # (93)  (aa')^{D/2+1} H^4
    'gamma2': [(1, 'aa2s', 0, 0)],                      # (94)  (aa')^{D/2}(a^2+a'^2) H^4
    'gamma3': [(2, 'aa3', 0, 0), (1, 'aa2s', 0, 0)],    # (95)  = 2 gamma1 + gamma2
    'delta':  [(1, 'aa1s', 1, 1)],                      # (96)  (aa')^{D/2-1}(a^2+a'^2) Lap Box
    'eps1':   [(1, 'aa2', 0, 1)],                       # (97)  (aa')^{D/2} H^2 Lap
    'eps2':   [(1, 'aa1s', 0, 1)],                      # (98)  (aa')^{D/2-1}(a^2+a'^2) H^2 Lap
    'eps3':   [(2, 'aa2', 0, 1), (1, 'aa1s', 0, 1)],    # (99)  = 2 eps1 + eps2
    'zeta':   [(1, 'aa1', 0, 2)],                       # (100) (aa')^{D/2-1} Lap^2
}

# ---------------------------------------------------------------- Table I, p. 11
TABLE_I = {
    ('aa3', 0, 0): -48/x - 30*lnaa/x,
    ('aa2', 0, 1): 12*lx - 10/x + lnaa*(9*lx + 20/x),
    ('aa1s', 0, 1): -6/x + 12*lnaa/x,
    ('aa1', 0, 2): -lx + lnaa*(2*lx - 2/x),
}

# ---------------------------------------------------------------- (103), p. 13
SIGN_103 = -1      # printed: -iM^2_3ptK = -kappa^2 { alpha f_alpha + ... + zeta f_zeta }


def row_name(key):
    """Human-readable D=4 operator of a row key (prefactor class, nBox, nLap)."""
    p, nb, nl = key
    hp = 4 - 2*nb - 2*nl
    parts = [PREF[p]]
    if hp == 2:
        parts.append('H^2')
    elif hp == 4:
        parts.append('H^4')
    if nl == 1:
        parts.append('Lap')
    elif nl == 2:
        parts.append('Lap^2')
    if nb == 1:
        parts.append('Box')
    elif nb > 1:
        parts.append(f'Box^{nb}')
    s = ' '.join(parts)
    if hp < 0:
        s += f'/H^{-hp}'
    return s


if __name__ == '__main__':
    print("Printed inputs used by T24 (Paper B, arXiv:1704.05880v3)")
    print("\nTotals of Tables XI-XX: f_X = Nfac*[c1 y^(1-D) + c2 y^(2-D)] + e H^4/pi^4 /y")
    for k, v in TOTALS.items():
        print(f"  {k:7s} c1 = {sp.factor(v['c1'])};  c2 = {sp.factor(v['c2'])};  e = {v['e']}   [{v['src']}]")
        print(f"          at D=4: c1 = {sp.nsimplify(v['c1'].subs(D, 4))}, c2 = {sp.nsimplify(v['c2'].subs(D, 4))}")
    print("\n(139)-(141): (4/y)^(p+1) = A (Box/H^2)(4/y)^p + B (4/y)^p")
    for k, v in LOC_139_141.items():
        print(f"  {k}: power {v['lhs_power']}: A = {v['A']}, B = {v['B']}")
    for nm, d in (('(145)', NL_145), ('(146)', NL_146), ('(147)', NL_147)):
        print(f"\nprinted nonlocal part of {nm} (key = power of Box/H^2):")
        for k in sorted(d, reverse=True):
            print(f"  [{k}] {d[k]}   at D=4: {sp.simplify(d[k].subs(D, 4))}")
    print("\nOperators (90)-(100) at D=4 (weight, prefactor, nBox, nLap):")
    for k, v in OPERATORS.items():
        print(f"  {k:7s}: {v}")
    print("\nTable I (coefficient of kappa^2 H^4/(4 pi)^4):")
    for k, v in TABLE_I.items():
        print(f"  {row_name(k):32s}: {v}")
    print(f"\nSign printed in (103): {SIGN_103}")
