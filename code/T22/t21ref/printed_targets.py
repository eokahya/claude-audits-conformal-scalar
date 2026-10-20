"""printed_targets.py -- PRINTED TARGETS of task T21 (for comparison only; never used as inputs).

Source: Paper B = Boran, Kahya, Park, arXiv:1704.05880v3, Appendix B, Tables XXI-XXXI
(pp. 37-44), read from 220 dpi and 330 dpi page renders.  Transcribed verbatim, including
the apparent typos (variants are given separately in VARIANTS).

Row strings are Python expressions in a tiny DSL evaluated by rows.evaluate():
    F, F1, F2           F(y), F'(y), F''(y)
    A, A1, A2, A3       A(y), A', A'', A'''     (C, C1, C2, C3 likewise)
    I(e, n=1)           n-fold indefinite integral I^n[e] of (B 84)
    d(e, n=1)           n-th y-derivative of e  (e.g. [FA]' -> d(F*A))
    R(p, q)             rational p/q
    D                   space-time dimension
Reading conventions: "[FA]" = F*A, "y[F'A']" = y*F1*A1, "yI[...]" = y*I(...), "I[yF'A'']" =
I(y*F1*A2), "y[FA]'" = y*d(F*A), "y^2[FA]''" = y^2*d(F*A,2), "I[(yF')'A']" = I(d(y*F1)*A1).

HEADERS[table][label] is the printed coefficient of f_(label) in the header line
f_op = ... of that table; None = row listed but its coefficient is absent from the header.
"""
import sympy as sp

D = sp.Symbol('D', positive=True)
C1s, C2s, C3s, C4s = sp.symbols('C1 C2 C3 C4')

TABLE_OF = {'alpha': 'XXI', 'beta1': 'XXII', 'beta2': 'XXIII', 'gamma1': 'XXIV',
            'gamma2': 'XXV', 'gamma3': 'XXVI', 'delta': 'XXVII', 'eps1': 'XXVIII',
            'eps2': 'XXIX', 'eps3': 'XXX', 'zeta': 'XXXI'}

# printed header coefficients of the rows (3A), (4A), (3C), (4C)   [pp. 37-44]
HEADERS = {
    'alpha':  {'4A': C4s, '4C': -C4s},
    'beta1':  {'4A': C4s, '4C': -C4s},
    'beta2':  {'3A': -C2s, '4A': C4s, '3C': C3s, '4C': -C4s},
    'gamma1': {'3A': -C2s, '4A': C4s, '3C': C3s, '4C': -C4s},
    'gamma2': {'3A': -C2s, '4A': C4s, '3C': C3s, '4C': -C4s},
    'gamma3': {'3A': -C2s, '4A': C4s, '3C': C3s, '4C': -C4s},
    'delta':  {'3A': -C2s, '4A': C4s, '3C': C3s, '4C': -C4s},
    'eps1':   {'3A': +C2s, '4A': C4s, '3C': C3s, '4C': -C4s},   # "+C2 f(3A)" as printed (p. 42)
    'eps2':   {'3A': -C2s, '4A': C4s, '3C': C3s, '4C': -C4s},
    'eps3':   {'3A': -C2s, '4A': None, '3C': C3s, '4C': -C4s},  # "+C4 f(4A)" missing (p. 43)
    'zeta':   {'3A': -C2s, '4A': C4s, '3C': C3s, '4C': -C4s},   # printed "+C4 f_delta(4A)" (p. 44)
}
# other header anomalies seen on the same lines (outside the T21 rows, recorded only)
HEADER_NOTES = {
    'eps1': "header also prints -C2 f(2A) (other tables: -C1 f(2A)) and +C1 f(1A), -C1 f(7A)",
    'delta': "table title prints delta = (aa')^(D/2-1)(a^2+a'^2) H^2 Lap Box; (B 96) has no H^2",
    'zeta': "header label f_delta(4A) instead of f_zeta(4A)",
}

ROWS_A = {
    'alpha': {
        '4A': "2*I(F*A3,3) - 2*I(F*A2,2)"},
    'beta1': {
        '4A': "2*(D-2)*(D-1)*(I(F*A3,3)-I(F*A2,2)) + 8*I(F1*A1)"},
    'beta2': {
        '3A': "-2*(D-1)*I(F1*A1)",
        '4A': "-(D-2)**2*(I(F*A3,3)-I(F*A2,2)) - 2*I(F1*A1) - R(1,2)*(D-2)**2*(F*A)"},
    'gamma1': {
        '3A': ("-(D-4)*(D-1)**2*I(F1*A1) + 2*(D-1)*(2*D-17)*I(F1*A2,2) + (D-2)*(D-1)**2*I(F2*A1,2)"
               " - 2*(D-1)*(D+5)*(y*I(F1*A2)) + 8*D*(D-1)*I(F1*A2)"),
        '4A': ("-D/2*(D-2)*((4*y-y**2)*F*A2 + D*(2-y)*F*A1) + D/4*(D-2)**2*(D-1)*(F*A)"
               " - D/4*(D-2)**2*(D-1)*I(F1*A)"
               " + R(1,2)*(D-2)*(D-1)*((4*y-y**2)*F*A2 + D*(2-y)*F*A1)"
               " - R(1,2)*(D-2)**2*(y*(F*A1) + y*I(F*A2-F2*A))"
               " - R(1,4)*(D-2)**3*(D-1)*((F*A) + I(F*A2-F2*A,2)) + (D-2)*(D-1)**2*I(F1*A1)"
               " + R(1,2)*(D-2)*(D-1)*I((4*y-y**2)*F1*A2 + D*(2-y)*F1*A1)"
               " - R(1,2)*(D-2)**2*(y*d(F*A) - y*I(F*A2-F2*A))"
               " - R(1,4)*(D-2)**3*(D-1)*((F*A) - I(F*A2-F2*A,2)) + (D-2)**2*(2-y)*I(F1*A1)"
               " - (D-2)**2*(D-1)*I(F1*A1,2)"
               " + 6*(D-2)*(D-1)*I(F1*A2,2) + (D-2)*(D-1)**2*I(F2*A1,2)"
               " - (D-2)**3*(D-1)*(I(F*A3,3)-I(F*A2,2)) + 2*(D-2)**2*(y*I(F*A3,2) - y*I(F*A2))"
               " - 2*(D-1)*(I(F1*A2,3)-I(F1*A1,2))"
               " + 8*(y*I(F1*A2) - y*(F1*A1)) - 2*(D-1)*(1-y)*(I(F1*A2,2) - I(F1*A1))"
               " + (4*y**3-16*y**2)*d(F1*A1) + D*(4*y-8)*(y*(F1*A1))"
               " + 2*(D-2)*(D-1)*(y*I(F1*A1)) - 2*(D-2)*(D-1)*I(F1*A1,2) - 6*(D-2)*(D-1)*I(F1*A1)"
               " + 2*(D-1)*(D+3)*I(F1*A2,3)"
               " - 24*(y**2+1)*I(F1*A2) - 8*(D-1)*I(y*I(F1*A2)) + 8*(y**2*(F1*A2))"
               " - 2*(D-1)**2*(y*I(F1*A2,2)) - (14*D-86)*(y*I(F1*A2))"
               " + (D-1)*(12*D-80)*I(F1*A2,2) + 24*(D-1)*(y*I(F1*A2)) - 24*(D-1)*I(F1*A2)"
               " - 24*(D-1)*I(F1*A2,2)")},
    'gamma2': {
        '3A': "-6*(D-1)*y*I(F1*A2) + 8*(D-1)*I(F1*A2,2) + R(1,2)*(D**2-2)*(D-1)*I(F1*A1)",
        '4A': ("D/2*(D-2)*(D-1)*I(F1*A1) - (D-2)**2*y*d(F*A) + 4*(y*I(F1*A2) - y*(F1*A1))"
               " - 14*(y*I(F1*A2)) + 16*(D-1)*I(F1*A2,2) + 4*(y**2*(F1*A2)) + 4*(D-1)*(y*I(F1*A2))")},
    'gamma3': {
        '3A': ("-(D-4)*(D-1)*(y*I(F1*A1)) + (D-2)*(D-1)*(I(F1*A1) + I(y*F2*A1))"
               " - 2*(D-1)*(y*I(F1*A2) + y**2*I(F1*A2)) + 4*(D-1)*I(y*F1*A2)"),
        '4A': ("-R(1,4)*(D-2)**2*(y**2*d(F*A,2) + y**2*(F*A2-F2*A))"
               " - R(1,4)*(D-3)**2*(y*d(F*A) + y*I(F*A2-F2*A)) + (D-2)*(D-1)*(y*(F1*A1))"
               " + R(1,4)*(D-2)**2*(D-1)*(y*I(F*A2-F2*A) - y*d(F*A)) + (D-2)*(D-1)*I(d(y*F1)*A1)"
               " - D*(D-2)**2*(y*I(F*A3,2) - y*I(F*A2)) - (D-2)**2*(y**2*I(F*A3) - y**2*(F*A2))"
               " - 2*(y*I(F1*A2) - y*(F1*A1)) - 2*(D-1)*(y*(F1*A1)) + 4*(D-1)*I(y*F1*A2)"
               " - 12*(y*(F1*A2)) + 2*(y**2*(F1*A2))")},
    'delta': {
        '3A': "I(F*A3,3) - I(F*A2,2)",
        '4A': "2*(I(F*A3,3) - I(F*A2,2))"},
    'eps1': {
        '3A': ("(D/2-1)*(D-1)*I(F*A2,2) + R(1,2)*(D-4)*(D-1)*I(F1*A1,2) + R(1,2)*(D*(D-7)+26)*I(F1*A2,3)"
               " - R(1,2)*(D-2)*(D-1)*I(F2*A1,3)"
               " + 4*(D-1)*I(F1*A1) + (D-1)*I(y*F1*A2,2) - 4*(D-1)*I(F1*A2,2)"
               " + (D-2)*(D-1)*(I(F*A3,3)-I(F*A2,2))"),
        '4A': ("-D/8*(D-2)**2*I(F*A1,2) - R(1,4)*(D-2)*I((4*y-y**2)*(F*A2) + D*(2-y)*(F*A1))"
               " + R(1,4)*(D-2)**3*I(F*A) + (D-2)**2*(F*A)"
               " + R(1,2)*(D-2)*(D-1)*(I(F*A2,2) - I(F1*A1,2))"
               " - R(1,4)*(D-2)*I((4*y-y**2)*F1*A2 + D*(2-y)*F1*A1, 2)"
               " - R(1,2)*(D-1)**2*I(F1*A1,3) + R(1,2)*(D-2)*(D-5)*I(F1*A2,3)"
               " - R(1,2)*(D-2)*(D-1)*I(F2*A1,3)"
               " + 4*(D-1)*I(y*F*A2 - y*I(F*A2)) - (D-2)*I(y**2*F*A2 - y**2*I(F*A2))"
               " - 2*D*(D-2)*(I(F*A3,3)-I(F*A2,2))"
               " + D*(D-2)*I(y*I(F*A3,2) - y*I(F*A2)) + 2*(D-2)*(2*D-3)*(I(F*A3,3)-I(F*A2,2))"
               " + R(1,2)*(D-3)**3*(I(F*A3,4)-I(F*A2,3)) - I(y*I(F1*A2) - y*(F1*A1))"
               " + (I(F1*A2,3) - I(F1*A1,2)) - (D-2)*I(y*F1*A1,2)"
               " + 3*(D-2)*I(F1*A1,2) + 4*I(F1*A1) - 2*I(F1*A2,4) + 7*I(F1*A2,3)"
               " + 2*I(y**2*F1*A2,2) + (D-1)*I(y*I(F1*A2),2)"
               " - 12*(D-3)*I(F1*A2,3) + I(y*F1*A2,2) - 12*I(y*F1*A2,2) + 12*I(F1*A2,2)")},
    'eps2': {
        '3A': "D/2*(D/2-1)*I(F*A2,2) - 6*I(F1*A2,3)",
        '4A': ("D/4*(D-2)*I(F*A2,2) - 2*(I(F1*A2,3) - I(F1*A1,2)) + 2*I(y*F1*A2 + y*F2*A1,2)"
               " - 4*I(F1*A1) - 10*I(F1*A2,2) - 2*I(y*F1*A2,2)")},
    'eps3': {
        '3A': "(D/2-1)*(y*I(F*A2)) + ((D/2-1)-2)*I(y*F1*A2,2) + (D-2)*(y*I(F*A3,2) - y*I(F*A2))",
        '4A': ("R(1,2)*(D-2)*(y*I(F*A2)) + R(1,2)*(D-2)*I(y*F1*A2,2)"
               " + 2*(D-2)*(y*I(F*A3,2) - y*I(F*A2)) - 2*I(y*F1*A2,2)")},
    'zeta': {
        '3A': ("-R(1,4)*(D-2)*(I(F1*A2,4) + I(F*A2,3)) + I(F1*A2,4)"
               " - R(1,2)*(D-2)*(I(F*A3,4) - I(F*A2,3)) - 2*(I(F*A3,3) - I(F*A2,2))"),
        '4A': ("-(D-2)*(I(F*A3,4) - I(F*A2,3)) - 2*(I(F*A2,3) - I(F*A2,2)) + 3*I(F1*A2,4)"
               " - R(1,4)*(D-2)*(I(F1*A2,4) + I(F*A2,3))")},
}

# The C rows as printed.  They were read separately from the page renders: every printed C row
# is the A row with A -> C (so ROWS_C reuses the A strings, evaluated with A -> C), EXCEPT the
# (4C) row of Table XXVIII, whose 6th line prints "- I[yI[F'A''] - y[F'C']]" (an A'' inside a
# C row).  That literal A'' is written AA2 below; rows.evaluate() maps AA2 to the A function.
ROWS_C = {t: {lab.replace('A', 'C'): s for lab, s in rows.items()} for t, rows in ROWS_A.items()}
ROWS_C['eps1']['4C'] = ROWS_A['eps1']['4A'].replace("I(y*I(F1*A2) - y*(F1*A1))",
                                                    "I(y*I(F1*AA2) - y*(F1*A1))")
assert 'AA2' in ROWS_C['eps1']['4C']

# Variants (suspected typos) to be tested alongside the printed rows
VARIANTS = {
    ('zeta', '4A', 'I3[FA(3)]'): ROWS_A['zeta']['4A'].replace(
        "- 2*(I(F*A2,3) - I(F*A2,2))", "- 2*(I(F*A3,3) - I(F*A2,2))"),
}

if __name__ == '__main__':
    for t in ROWS_A:
        print('Table', TABLE_OF[t], t, 'header', HEADERS[t])
        for lab, s in ROWS_A[t].items():
            print('  f(%s) =' % lab, s)
    print('C-row anomaly (XXVIII, 4C) contains literal AA2:', 'AA2' in ROWS_C['eps1']['4C'])
