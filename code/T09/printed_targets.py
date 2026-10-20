"""printed_targets.py -- the printed TARGETS of task T09, transcribed from page renders (220 dpi),
used ONLY for comparison after the derivation (never as inputs).

Paper A = arXiv:1409.7753v2, p. 13-14, Eqs. (105)-(116).  Paper B = arXiv:1704.05880v3, p. 19-21, Eqs. (138)-(150).
Paper B (138)-(146), (148), (149) are character-for-character the same as Paper A (105)-(113), (115), (116).
Paper B (147) equals Paper A (114) except that its first local term reads Box^2/H^4 where A prints Box^2/H^2.

Representation
  B  = Box/H^2 (formal symbol), Lg = (4/y) ln(y/4), Z = 4/y.
  K  = i H^-D pi^(D/2) / ((D-4)(D-3) Gamma(D/2) 4^(D/2))   (common prefactor of (112)-(114)).
  Local parts are   K * P(B) * delta^D/a^D ; we store P(B).
  Nonlocal parts of (112)-(114) are 4^-D * Q(B; Lg, Z); we store Q.
  For A (114) the printed first local term is 4/((D-2)(D-1)D) Box^2/H^2 = 4/((D-2)(D-1)D) H^2 B^2 (stored with
  an explicit H^2 so that the dimensional mismatch is visible); B (147) has 4/((D-2)(D-1)D) B^2.
"""
import sympy as sp
from printed_inputs import D, H, B, Lg, Z

P = {}
# (106)/(139): (4/y)^D = c B (4/y)^(D-1)
P['106'] = {'c': 2/((D - 1)*D)}
# (107)/(140): (4/y)^(D-1) = c1 B (4/y)^(D-2) + c2 (4/y)^(D-2)
P['107'] = {'c1': 2/(D - 2)**2, 'c2': -2/(D - 2)}
# (108)/(141)
P['108'] = {'c1': 2/((D - 4)*(D - 3)), 'c2': -4/(D - 4)}
# (109)/(142): 0 = B z^(D/2-1) - beta z^(D/2-1) - cdelta i delta/a^D
P['109'] = {'beta': D/2*(D/2 - 1), 'cdelta': (4*sp.pi)**(D/2)*H**(-D)/sp.gamma(D/2 - 1)}
# (105)/(138): delta coefficient multiplying Res[y^(D/2-2) f] i delta/sqrt(-g)
P['105'] = {'L_f2': None, 'Cres': 4*sp.pi**(D/2)*H**(2 - D)/sp.gamma(D/2 - 1)}   # L_f2 = (4y - y^2), (D(2-y)) stated in text
# (110)/(143) is the structure  c1 {cdelta i delta/a^D + B[z^(D-3) - z^(D/2-1)]} - 4/(D-4){z^(D-3) - D(D-2)/(8(D-3)) z^(D/2-1)}
P['110'] = {'c1': 2/((D - 4)*(D - 3)), 'cdelta': (4*sp.pi)**(D/2)*H**(-D)/sp.gamma(D/2 - 1),
            'c2': -4/(D - 4), 'mix': D*(D - 2)/(8*(D - 3))}
# (111)/(144): local i H^-D (4pi)^(D/2) (D-2)/((D-4)(D-3)Gamma(D/2)) delta/a^D ; nonlocal (4/y units)
P['111'] = {'loc': H**(-D)*(4*sp.pi)**(D/2)*(D - 2)/((D - 4)*(D - 3)*sp.gamma(D/2)),
            'nonloc': -B*Lg + 2*Lg - Z}
# (112)/(145)
P['112'] = {'locP': 16*(D - 2), 'nonlocQ': -16*B*Lg + 32*Lg - 16*Z}
# (113)/(146)
P['113'] = {'locP': 8/(D - 2)*B - 8,
            'nonlocQ': -2*B**2*Lg + B*(8*Lg - 2*Z) - 8*Lg + 4*Z}
# (114) Paper A and (147) Paper B
P['114A'] = {'locP': 4/((D - 2)*(D - 1)*D)*H**2*B**2 - 4/((D - 1)*D)*B,
             'nonlocQ': -(sp.Rational(1, 12)*B**3*Lg + B**2*(Lg/3 - Z/12) - Lg/3 + Z/6)}
P['147B'] = {'locP': 4/((D - 2)*(D - 1)*D)*B**2 - 4/((D - 1)*D)*B,
             'nonlocQ': -(sp.Rational(1, 12)*B**3*Lg + B**2*(Lg/3 - Z/12) - Lg/3 + Z/6)}
# (115)/(148): Box a^n delta = (a^n Box + cA H^2 a^n + cB H a^(n-1) d0) delta
n = sp.Symbol('n')
P['115'] = {'a^n Box': 1, 'H^2 a^n': -(n**2 + n*(D - 1)), 'H a^(n-1) d0': -2*n}
# (116)/(149)
P['116'] = {'a^n Box^2': 1, 'H^2 a^n Box': -2*n*(3*n + (D - 1)), 'H a^(n-1) d0 Box': -4*n,
            'H^3 a^(n-1) d0': 4*n**3, 'H^2 a^(n-2) Lap': 4*n*(n - 1), 'H^4 a^n': n**2*(n + (D - 1))**2}
# (150) Paper B: Box a^n d0 delta = a^n (Box - n[n+(D-1)] H^2 - 2 n H a^-1 d0) d0 delta
P['150'] = {'a^n Box d0': 1, 'H^2 a^n d0': -n*(n + (D - 1)), 'H a^(n-1) d0^2': -2*n}
