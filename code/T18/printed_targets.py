"""printed_targets.py -- printed TARGETS of task T18 (used ONLY for the comparison step, never as inputs).

Paper B = arXiv:1704.05880v3 (margin stamp 6 Aug 2017, title page 24 Sep 2018); Paper A = arXiv:1409.7753v2.
All entries were read from page renders (200/300 dpi).

Formal-vector language (shared with derived.py and the check scripts)
    ordering '3K' (conformal vertex at x, kinetic vertex at x'):
        Pp = outer derivative at x' (acts on everything),  Qp = derivative at x' on i Delta_cf only,
        R  = derivatives at x on the graviton propagator.
        monomial Pp_a Qp_b R_c R_d [I]  <->  d'_a [ d'_b i Delta_cf  d_c d_d i Delta_I ]
    ordering 'K3' (kinetic vertex at x, conformal vertex at x'): P, Q, Rp, the mirror.
    invariants (3K; K3 identical with P, Q, Rp):  S(.,.) = spatial dot product
        I1 = S(Pp,Qp) S(R,R)  <-> d'_i[d'_i iDcf  nabla^2 iD]      I2 = S(Pp,Qp) R0^2 <-> d'_i[d'_i iDcf d_0^2 iD]
        I3 = Pp0 Qp0 S(R,R)   <-> d'_0[d'_0 iDcf  nabla^2 iD]      I4 = Pp0 Qp0 R0^2  <-> d'_0[d'_0 iDcf d_0^2 iD]
        I5 = S(Pp,R) Qp0 R0   <-> d'_i[d'_0 iDcf  d_0 d_i iD]      I6 = Pp0 S(Qp,R) R0 <-> d'_0[d'_i iDcf d_0 d_i iD]
        I7 = S(Pp,R) S(Qp,R)  <-> d'_i[d'_j iDcf  d_i d_j iD]
    Tables below are 'per prefactor': dict (invariant, propagator) -> coefficient, the printed prefactor
    (kappa~^2 throughout B (28), (104), (113)-(120)) being stored separately.

Run `python3 printed_targets.py` to print the tables.   Runtime: < 1 s.
"""
import sympy as sp

D, kappa = sp.symbols('D kappa', positive=True)
kappa_t = (D - 2) / (8 * (D - 1)) * kappa

# ---------------------------------------------------------------- B (23) and A (29): list of vertex products
# each product: (vertex at x, vertex at x')  -- labels exactly as printed
B23_line1 = [('3a', 'K3c'), ('3a', 'K3d'), ('3b', 'K3c'), ('3b', 'K3d')]          # dS(x) dS(x')
B23_line2_printed = [('K3a', '3c'), ('K3a', '3d'), ('K3b', '3c'), ('K3b', '3d')]  # printed as dS_{3c}(x') dS_{K3a}(x)
A29 = [('3a', 'K3c'), ('3a', 'K3d'), ('3b', 'K3c'), ('3b', 'K3d')]                 # Paper A (29), p. 5
DEFINED_LABELS = {'3a', '3b', 'K3c', 'K3d'}                                        # B (19), (21)

# ---------------------------------------------------------------- B (24)-(27): coefficient of the structure
# (24): coefficient of phi d_mu d^mu h          printed  -kappa~ * (-2)
# (25): coefficient of phi d_mu d_nu h^{mu nu}  printed  -kappa~ * 2
# (26): coefficient of d'_mu[d'_nu phi h^{mu nu}]  printed -kappa~   (also the middle member: kappa~ * int[1/2 dphi dphi h])
# (27): coefficient of d'_mu[d'^mu phi h]          printed +kappa~/2 (middle member: kappa~ * int[-1/4 dphi dphi eta h])
VARIATIONS = {'24': 2 * kappa_t, '25': -2 * kappa_t, '26': -kappa_t, '27': kappa_t / 2}
VARIATIONS_MIDDLE_PREFACTOR = {'26': kappa_t, '27': kappa_t}     # prefactor of delta/dphi int[...]

# ---------------------------------------------------------------- B (28)
PREFACTOR_28 = kappa_t**2
BRACKET_28 = (2, -1, -2, 1)        # weights of the four 3K terms (and of the four K3 mirror terms)
INDEX_SLOTS_28_3K = 'i[^{mu nu} Delta^g_g], i[^{mu nu} Delta^{rho sigma}], i[^a_a Delta^{rho sigma}]: x\'-pair printed FIRST'

# ---------------------------------------------------------------- B (104)-(105)
C1, C2, C3, C4 = sp.Integer(4), 4 * (D - 2) / (D - 3), 4 / (D - 3), 4 * (D - 1) / (D - 3)   # B (105)
PREFACTOR_104 = kappa_t**2
# 3K part of (104) (terms 1 (nabla^2 piece), 2 (d0^2 piece), 4, 6, 8, 10, 12), after d_i -> -d'_i where needed
T104_3K = {('I1', 'A'): C1, ('I2', 'A'): -C1, ('I3', 'A'): -C2, ('I3', 'C'): C3,
           ('I4', 'A'): C4, ('I4', 'C'): -C4, ('I6', 'B'): C1, ('I5', 'B'): C1, ('I7', 'A'): -C1}
# K3 part (terms 1 (nabla'^2 piece), 2 (d0'^2 piece), 3, 5, 7, 9, 11): the same table in (P, Q, Rp)
T104_K3 = dict(T104_3K)
T104_TERM_OF = {('3K', 'I1'): 1, ('3K', 'I2'): 2, ('3K', 'I3'): 4, ('3K', 'I4'): 6, ('3K', 'I6'): 8,
                ('3K', 'I5'): 10, ('3K', 'I7'): 12,
                ('K3', 'I1'): 1, ('K3', 'I2'): 2, ('K3', 'I3'): 3, ('K3', 'I4'): 5, ('K3', 'I6'): 7,
                ('K3', 'I5'): 9, ('K3', 'I7'): 11}

# ---------------------------------------------------------------- B (113)-(120), per kappa~^2 (second '=' form)
d3, d2 = (D - 3), (D - 2)
T113 = {('I2', 'A'): 8 / d3, ('I1', 'A'): -8 / d3,
        ('I4', 'C'): -8 / d2, ('I3', 'C'): 8 / d2, ('I2', 'C'): -8 / (d3 * d2), ('I1', 'C'): 8 / (d3 * d2)}
T114 = {('I2', 'A'): -4 * (D - 1) / d3, ('I1', 'A'): 4 * (D - 1) / d3,
        ('I4', 'A'): 4 * (D - 1) / d3, ('I3', 'A'): -4 * (D - 1) / d3,
        ('I2', 'C'): 8 / (d3 * d2), ('I1', 'C'): -8 / (d3 * d2),
        ('I4', 'C'): -8 / (d3 * d2), ('I3', 'C'): 8 / (d3 * d2)}
T115 = {('I7', 'A'): sp.Integer(-4), ('I1', 'A'): 4 / d3,
        ('I5', 'B'): sp.Integer(4), ('I6', 'B'): sp.Integer(4),
        ('I2', 'C'): -4 / d2, ('I1', 'C'): -4 / (d3 * d2), ('I4', 'C'): -4 * d3 / d2, ('I3', 'C'): -4 / d2}
T116 = {('I1', 'A'): -4 / d3, ('I3', 'A'): 4 / d3,
        ('I1', 'C'): 4 / (d3 * d2), ('I2', 'C'): 4 / d2, ('I3', 'C'): -4 / (d3 * d2), ('I4', 'C'): -4 / d2}
# (117)-(120): printed separately (K3 ordering, primes moved); transcribed independently from p. 16-17
T117 = {('I2', 'A'): 8 / d3, ('I1', 'A'): -8 / d3,
        ('I4', 'C'): -8 / d2, ('I3', 'C'): 8 / d2, ('I2', 'C'): -8 / (d3 * d2), ('I1', 'C'): 8 / (d3 * d2)}
T118 = {('I2', 'A'): -4 * (D - 1) / d3, ('I1', 'A'): 4 * (D - 1) / d3,
        ('I4', 'A'): 4 * (D - 1) / d3, ('I3', 'A'): -4 * (D - 1) / d3,
        ('I2', 'C'): 8 / (d3 * d2), ('I1', 'C'): -8 / (d3 * d2),
        ('I4', 'C'): -8 / (d3 * d2), ('I3', 'C'): 8 / (d3 * d2)}
T119 = {('I7', 'A'): sp.Integer(-4), ('I1', 'A'): 4 / d3,
        ('I5', 'B'): sp.Integer(4), ('I6', 'B'): sp.Integer(4),
        ('I2', 'C'): -4 / d2, ('I1', 'C'): -4 / (d3 * d2), ('I4', 'C'): -4 * d3 / d2, ('I3', 'C'): -4 / d2}
T120 = {('I1', 'A'): -4 / d3, ('I3', 'A'): 4 / d3,
        ('I1', 'C'): 4 / (d3 * d2), ('I2', 'C'): 4 / d2, ('I3', 'C'): -4 / (d3 * d2), ('I4', 'C'): -4 / d2}
# printed left-hand sides: (term of (28), ordering, weight per kappa~^2)
LHS = {'113': (1, '3K', 2), '114': (2, '3K', -1), '115': (3, '3K', -2), '116': (4, '3K', 1),
       '117': (1, 'K3', 2), '118': (2, 'K3', -1), '119': (3, 'K3', -2), '120': (4, 'K3', 1)}
TERMS = {'113': T113, '114': T114, '115': T115, '116': T116,
         '117': T117, '118': T118, '119': T119, '120': T120}
TYPOS_113_120 = {'114': "last term: stray ')' after i Delta_cf(x;x')",
                 '118': "first term: stray ')' after i Delta_cf(x;x')"}

# ---------------------------------------------------------------- B (106)-(108)
LOCAL = {'106': 0, '107': 0, '108': 0}
LOCAL_TEXT = ("'The fifth and sixth terms of (104) produce the local contributions. We will again apply (60).' "
              "(106): ... d'_0^2(0) = 0; (107) = 0; (108): -iM^2_3ptcross,loc = 0")

if __name__ == '__main__':
    print('T18 printed targets (Paper B = arXiv:1704.05880v3; Paper A = arXiv:1409.7753v2)')
    print('B (23) line 1        :', B23_line1)
    print('B (23) line 2 printed:', B23_line2_printed, ' undefined labels:',
          sorted({l for p in B23_line2_printed for l in p} - DEFINED_LABELS))
    print('A (29)               :', A29)
    print('B (24)-(27) coefficients:', {k: sp.sstr(sp.factor(v)) for k, v in VARIATIONS.items()})
    print('B (28) prefactor:', sp.sstr(PREFACTOR_28), ' bracket weights:', BRACKET_28)
    print('B (105): C1..C4 =', [sp.sstr(c) for c in (C1, C2, C3, C4)])
    print('B (104) 3K table:', {k: sp.sstr(v) for k, v in T104_3K.items()})
    for e in sorted(TERMS):
        print('B (%s) LHS %s:' % (e, LHS[e]), {k: sp.sstr(sp.factor(v)) for k, v in TERMS[e].items()})
    print('B (106)-(108):', LOCAL)
