"""check_totals_leading.py -- verifier cross-check: leading orders of the printed Totals of Tables IX, X, XI, XV, XIX.

Purpose
    Decide, from printed numbers, two T05 questions that the identity tables
    alone cannot settle:
      (a) Table V labels the I^4[FA^(4)] row of (78) as delta; (78) and (90) say
          zeta = nabla^4.  Under which operator was it assembled?
      (b) The Table XV header prints C1a in front of f_delta(1c); (66) requires
          C1c.  Which coefficient did the printed Total use?
    Side result (T04 scope, cross-reference only): the coefficients C1c, C3c
    that the printed Totals were computed with, compared with (67) and with a
    re-expansion of the printed (60); and the flat-space relation
    C1a+C1c = C2a+C2c = -[2(C3a+C3c)-Cb]/2.

Equations / items used (inputs)
    printed (60), (61), (63), (48)-(50), (66), (67); the printed entries of
    Tables IX, X, XI, XV, XIX and their printed Totals (comparison targets).

Method
    The entries of these five tables are combinations of I^4[F X^(4)] and
    I^5[F X^(4)], X = A, B, C.  With F = K G(D/2-1)(4/y)^(D/2-1),
    K = H^(D-2)/(4 pi)^(D/2) (A (63)) and X = F + X_sub + ... (A (48)-(50)),
      X_sub: A: K G(D/2+1)/(D/2-2) (4/y)^(D/2-2);  B: K G(D/2) (4/y)^(D/2-2);
             C: -K (3-D/2) G(D/2-1) (4/y)^(D/2-2),
    the y^(2-D) term of a Total comes only from F x X_lead (same for A, B, C)
    and the 1/y term at D = 4 from F x A_sub (its 1/(D/2-2) pole cancels in the
    fourth derivative) and from I^5 of F x X_lead; B_sub and C_sub carry a
    factor (2-D/2) in their fourth derivative.  Integer powers of y and the
    constants cannot reach these two orders.  I acts as I[y^s] = y^(s+1)/(s+1).
    The y^(2-D) coefficient is compared for symbolic D, the 1/y coefficient at
    D = 4.  A y^(4-D) piece (regular at D = 4) is ignored.  This is a check of
    two orders of the Totals only, not of the full Totals.

Expected result
    (i)  C1c, C3c from (60), C1c in Table XV's (1c) slot, (2a),(2c) under zeta:
         all five printed Totals reproduced at both orders;
    (ii) printed (67) C1c, C3c: y^(2-D) orders fail;
    (iii) C1a in the (1c) slot of Table XV: the delta Total fails;
    (iv) (2a),(2c) under delta (Table V label read literally): delta and zeta fail.

Runtime
    about 10 s.
"""
import sympy as sp

D, y, H = sp.symbols('D y H', positive=True)
K = H**(D - 2) / (4 * sp.pi)**(D / 2)
s0 = 1 - D / 2          # exponent of the leading term
s1 = 2 - D / 2          # exponent of the first subleading term
# functions as {exponent: coefficient} dictionaries (exponents symbolic in D)
Flead = {s0: K * sp.gamma(D / 2 - 1) * 4**(D / 2 - 1)}
X = {'A': {s0: Flead[s0], s1: K * sp.gamma(D / 2 + 1) / (D / 2 - 2) * 4**(D / 2 - 2)},
     'B': {s0: Flead[s0], s1: K * sp.gamma(D / 2) * 4**(D / 2 - 2)},
     'C': {s0: Flead[s0], s1: -K * (3 - D / 2) * sp.gamma(D / 2 - 1) * 4**(D / 2 - 2)}}


def d4(f):
    return {s - 4: c * s * (s - 1) * (s - 2) * (s - 3) for s, c in f.items()}


def mul(f, g):
    out = {}
    for s, c in f.items():
        for u, e in g.items():
            key = sp.simplify(s + u)
            out[key] = out.get(key, 0) + c * e
    return out


def Ipow(f, n):
    out = {}
    for s, c in f.items():
        cf = c
        for k in range(1, n + 1):
            cf = cf / (s + k)
        out[sp.simplify(s + n)] = cf
    return out


def add(*fs):
    out = {}
    for f in fs:
        for s, c in f.items():
            key = sp.simplify(s)
            out[key] = out.get(key, 0) + c
    return out


def scale(a, f):
    return {s: a * c for s, c in f.items()}


def I4(Xn):
    return Ipow(mul(Flead, d4(X[Xn])), 4)


def I5(Xn):
    return Ipow(mul(Flead, d4(X[Xn])), 5)


def orders(total):
    """(coefficient of y^(2-D) [symbolic D], coefficient of 1/y at D=4).

    A y^(4-D) term (from I^5 of F x X_sub) is regular at D = 4 (a constant plus
    ln y) and is not part of the displayed singular totals; it is ignored here.
    """
    c2 = 0; c3 = 0
    for s, c in total.items():
        if sp.simplify(s - (2 - D)) == 0:
            c2 += c
        elif sp.simplify(s - (3 - D)) == 0:
            c3 += c
        elif sp.simplify(s - (4 - D)) == 0:
            pass
        else:
            raise ValueError('unexpected power %s' % s)
    c3_4 = sp.limit(sp.simplify(c3), D, 4)
    return sp.simplify(c2), sp.simplify(c3_4)


# ---- coefficient sets ----------------------------------------------------
C67 = dict(C1a=-4 * (D - 1) / (D - 3), C2a=-2 * (D - 2) / (D - 3), C3a=4 * (D - 2) / (D - 3), Cb=sp.Integer(4),
           C1c=2 * (D - 2)**2 / ((D - 3) * (D - 2)), C2c=2 / ((D - 3) * (D - 2)), C3c=(D - 1) / ((D - 3) * (D - 2)))

# re-expand the printed (60): commuting symbols t = d0^2, tp = d0'^2, L = nabla^2, b = d0 d0'
t, tp, L, b = sp.symbols('t tp L b')
d2, d2p = -t + L, -tp + L          # (61): d^2 = -d0^2 + nabla^2, d'^2 = -d0'^2 + nabla^2
partA = (-4 * (D - 1) / (D - 3) * d2 * d2p - 4 / (D - 3) * (-L * d2p - L * d2) + 2 * (D - 4) / (D - 3) * L**2)
partC = (8 / ((D - 3) * (D - 2)) * d2 * d2p
         - 4 / (D - 3) * (1 / (D - 2) * ((D - 3) * t + L) * d2p + 1 / (D - 2) * ((D - 3) * tp + L) * d2)
         + 2 / ((D - 3) * (D - 2)) * ((D - 3)**2 * t * tp + (D - 3) * L * (tp + t) + L**2))


def coeffs(part):
    P = sp.Poly(sp.expand(part), t, tp, L)
    c1 = sp.factor(P.coeff_monomial(t * tp)); c2 = sp.factor(P.coeff_monomial(L**2))
    c3a = sp.factor(P.coeff_monomial(L * t)); c3b = sp.factor(P.coeff_monomial(L * tp))
    assert sp.simplify(c3a - c3b) == 0
    rest = sp.expand(part - c1 * t * tp - c2 * L**2 - c3a * L * (t + tp))
    assert rest == 0
    return c1, c2, c3a

c1A, c2A, c3A = coeffs(partA); c1C, c2C, c3C = coeffs(partC)
print('from (60):  C1a=%s  C2a=%s  C3a=%s' % (c1A, c2A, c3A))
print('            C1c=%s  C2c=%s  C3c=%s' % (c1C, c2C, c3C))
for k, v in (('C1a', c1A), ('C2a', c2A), ('C3a', c3A), ('C1c', c1C), ('C2c', c2C), ('C3c', c3C)):
    print('   %s: (60) vs printed (67): %s' % (k, 'same' if sp.simplify(v - C67[k]) == 0 else 'DIFFERENT (printed %s)' % sp.factor(C67[k])))
C60 = dict(C67); C60['C1c'] = c1C; C60['C3c'] = c3C

# flat-space Lorentz relation of the leading singularity (reader flag 8)
for name, C in (('(60) values', C60), ('printed (67)', C67)):
    l1 = sp.factor(C['C1a'] + C['C1c']); l2 = sp.factor(C['C2a'] + C['C2c'])
    l3 = sp.factor(-(2 * (C['C3a'] + C['C3c']) - C['Cb']) / 2)
    print('flat relation C1a+C1c = C2a+C2c = -[2(C3a+C3c)-Cb]/2 with %s: %s | %s | %s -> %s'
          % (name, l1, l2, l3, 'holds' if sp.simplify(l1 - l2) == 0 and sp.simplify(l2 - l3) == 0 else 'fails'))

# ---- the totals, from the printed entries (Tables IX, X, XI, XV, XIX) -------
def totals(C, c1c_slot_in_XV='C1c', zeta_has_2a2c=True):
    T = {}
    base = add(scale(C['C1a'], I4('A')), scale(C['C1c'], I4('C')))
    T['alpha (IX)'] = base
    T['beta1 (X)'] = scale(-(D - 2) * (D - 1), base)
    T['beta2 (XI)'] = scale(sp.Rational(1, 2) * (D - 2)**2, base)
    fd = add(scale(-C['C1a'], I4('A')), scale(-C['C3a'], I4('A')), scale(C['Cb'] / 2, I4('B')),
             scale(-C[c1c_slot_in_XV], I4('C')), scale(-C['C3c'], I4('C')))
    fz = add(scale(C['C1a'], add(I4('A'), scale((D - 2) / 2, I5('A')))),
             scale(C['C3a'], add(scale(2, I4('A')), scale((D - 2) / 2, I5('A')))),
             scale(C['Cb'], add(scale(-1, I4('B')), scale(-(D - 2) / 4, I5('B')))),
             scale(C['C1c'], add(I4('C'), scale((D - 2) / 2, I5('C')))),
             scale(C['C3c'], add(scale(2, I4('C')), scale((D - 2) / 2, I5('C')))))
    s2 = add(scale(C['C2a'], I4('A')), scale(C['C2c'], I4('C')))   # the (2a),(2c) terms = Table V / (78)
    if zeta_has_2a2c:
        fz = add(fz, s2)
    else:
        fd = add(fd, s2)
    T['delta (XV)'] = fd; T['zeta (XIX)'] = fz
    return T

G2 = sp.gamma(D / 2 - 1)**2 * H**(2 * D - 4) * sp.pi**(-D)
printed = {'alpha (IX)': (-(D + 2) * (D + 4) * G2 / (128 * (D - 2) * (D + 1)), -sp.Rational(3, 32) * H**4 / sp.pi**4),
           'beta1 (X)': ((D - 1) * (D + 2) * (D + 4) * G2 / (128 * (D + 1)), sp.Rational(9, 16) * H**4 / sp.pi**4),
           'beta2 (XI)': (-(D - 2) * (D + 2) * (D + 4) * G2 / (256 * (D + 1)), -sp.Rational(3, 16) * H**4 / sp.pi**4),
           'delta (XV)': (sp.Integer(0), sp.Rational(1, 32) * H**4 / sp.pi**4),
           'zeta (XIX)': (sp.Integer(0), sp.Integer(0))}


def report(label, C, **kw):
    print('\n' + label)
    T = totals(C, **kw)
    allok = True
    for k, expr in T.items():
        c2, c3 = orders(expr)
        p2, p3 = printed[k]
        ok2 = sp.simplify(c2 - p2) == 0; ok3 = sp.simplify(c3 - p3) == 0
        allok &= ok2 and ok3
        print('  %-11s y^(2-D): %-5s  1/y at D=4: %-5s  [derived y^(2-D) coeff / (H^(2D-4) pi^-D G(D/2-1)^2) = %s]'
              % (k, 'agree' if ok2 else 'DIFF', 'agree' if ok3 else 'DIFF', sp.factor(sp.simplify(c2 / G2))))
    return allok

ok_60 = report('(i) C1c, C3c from (60); (1c) slot of Table XV = C1c; (2a),(2c) under zeta', C60)
ok_67 = report('(ii) printed (67) coefficients; (1c) slot = C1c; (2a),(2c) under zeta', C67)
ok_hdr = report('(iii) C from (60) but Table XV header as printed: C1a in the (1c) slot', C60, c1c_slot_in_XV='C1a')
ok_lab = report('(iv) C from (60) but Table V row label taken literally: (2a),(2c) under delta', C60, zeta_has_2a2c=False)
ok_v = report('(v) printed (67) coefficients and C1a in the (1c) slot of Table XV', C67, c1c_slot_in_XV='C1a')
print('\nSUMMARY: all five printed Totals reproduced at both orders? (i) %s; (ii) %s; (iii) %s; (iv) %s; (v) %s'
      % (ok_60, ok_67, ok_hdr, ok_lab, ok_v))
assert ok_60 and not ok_67 and not ok_hdr and not ok_lab and not ok_v
print('PASS')
