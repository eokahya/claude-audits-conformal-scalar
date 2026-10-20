"""check_G11_ledger.py -- G11 part (c): the sign and normalization ledger, exact in D, and the chains that connect
the printed objects of Papers A, B, C to the definition-sign self-mass.

Papers: A = arXiv:1409.7753v2; B = arXiv:1704.05880v3; C = arXiv:1708.01831v3 with Erratum PRD 98, 029903(E).

Reference.  The definition sign is that of A (13)-(14) = B (13) for the rescaled field phi~ = a^{D/2-1} phi:
    -iM~^2(x;x') = delta^2(i Gamma)/delta phi~(x) delta phi~(x'),   Gamma = S - (1/2) int int phi~ M~^2 phi~',
so that M~^2 = i(-iM~^2) enters the effective equation d^2 phi~ - int M~^2 phi~' = 0 (C (9)) like +m^2 (T01 (4)).
For every printed object the script records the multiplier printed in front of a common quantity (formal bracket,
table entries, d_i, ...) and the multiplier the definition requires (from the ledger), and prints the ratio
printed/definition exactly in D and at D = 4.  The ratios are inputs from the tasks (sources listed per row);
parts (a) and (b) of G11 and G02-G07 confirm them independently (column 'confirmed by').

Chains checked here (exact arithmetic):
  (c1) couplings: kappa~ = xi kappa/2, -4 kappa~^2 = -xi^2 kappa^2, kappa kappa~ = xi kappa^2/2, kappa/kappa~ = 8(D-1)/(D-2);
  (c2) Weyl-mode prefactor relation p_CC : p_X : p_KK = -4 kappa~^2 : kappa kappa~ : kappa^2 (T18 (6), G07) against the
       printed prefactors of A (26), B (28), B (22);
  (c3) the d_i combination of C (34): printed weights (-1, 1, kappa/kappa~) versus the weights the definition
       requires for the printed d^A, d^K, d^X;
  (c4) B (165)/(174): the factor (8(D-1)/(D-2))^2 in front of Table X in both readings;
  (c5) C Tables VIII-X: implicit weights nu read off row 5 of each table with T31's rule
       nu 2^N a[-alpha ln a + (3 + N/2) alpha - beta];
  (c6) C (56): sign chain from the printed Totals of VIII-X (weights 1, 1, 1/12) and the printed rules (28), (31);
  (c7) C (44): sign chain from the local terms of C (43) through (27) with M~^2 = i(-iM~^2);
  (c8) relative sign of the 4-point and 3-point parts: the local ln(aa') sector (T03, T13 (4), T15 (1), T19-3) must be
       O(D-4) (constant-metric Ward identity, G05; direct computation, G08); reversing the 4-point sign spoils it.
Output: the table (text) and expected_output/g11_factor_table.json.
Expected: every chain reproduces the ledger factors; (c6) and (c7) give the factor -1 for (56) and (44).
Runtime: a few seconds.
"""
import json
import os
import sympy as sp

D = sp.Symbol('D', positive=True)
k = sp.Symbol('kappa', positive=True)
kt = (D - 2) * k / (8 * (D - 1))
kkt = k * kt
xi = (D - 2) / (4 * (D - 1))
I = sp.I
HERE = os.path.dirname(os.path.abspath(__file__))


def at4(e):
    return sp.nsimplify(sp.simplify(e.subs(D, 4)))


def show(e):
    return sp.factor(sp.simplify(e))


print('G11 part (c): sign and normalization ledger (exact in D; D = 4 values in brackets)')
print()
# ------------------------------------------------------------------------------------------- (c1) couplings
print('(c1) couplings')
c1 = [('kappa~ - xi kappa/2', kt - xi * k / 2), ('-4 kappa~^2 + xi^2 kappa^2', -4 * kt ** 2 + xi ** 2 * k ** 2),
      ('kappa kappa~ - xi kappa^2/2', kkt - xi * k ** 2 / 2), ('kappa/kappa~ - 8(D-1)/(D-2)', k / kt - 8 * (D - 1) / (D - 2))]
for lab, e in c1:
    print('   %-32s = %s' % (lab, sp.simplify(e)))
print('   kappa~/kappa = %s [%s];  kappa kappa~/kappa^2 = %s [%s];  4 kappa~^2/kappa^2 = %s [%s]'
      % (show(kt / k), at4(kt / k), show(kkt / k ** 2), at4(kkt / k ** 2), show(4 * kt ** 2 / k ** 2), at4(4 * kt ** 2 / k ** 2)))
print()

# ------------------------------------------------------------------------------------------- the ledger table
# Each row: (id, object, carries, printed multiplier, definition multiplier, content note, sources, confirmed by)
ROWS = [
    # ---------------- Paper A
    ('A1', 'A (13), (14)', 'definition of -iM~^2 (3-pt, 4-pt)', 1, 1, 'definition sign',
     'T01 (4)', 'G07 (absolute sign)'),
    ('A2', 'A (59) final value', 'conformal 4-pt, local', 1, 1,
     'value 2i kappa^2 H^4 a^2 delta^4/16pi^2 correct; displayed prefactor i kappa~^2/3 is a typo for i kappa^2/3 (T03-5); '
     'A (21) placement typo (T03-2)', 'T03', 'G07 E4 (Weyl couplings), G08 (ln share)'),
    ('A3', 'A (26) = B (20)', 'CC-CC 3-pt formal', -kt ** 2, -4 * kt ** 2, 'slot convention T04-3',
     'T04-1', 'G02 (x4 off shell), G07 (lambda_CC = 4), G11 E1'),
    ('A4', 'A (60)', 'CC-CC 3-pt, propagator inserted', -kt ** 2, -4 * kt ** 2, 'bracket correct',
     'T04-1', 'G01, G11 E1'),
    ('A5', 'A (66)', 'CC-CC 3-pt, seven structures', -kt ** 2, -4 * kt ** 2, 'C1c, C3c typos (T04-2)',
     'T04-1', 'G01'),
    ('A6', 'A (91)', 'CC-CC 3-pt, eleven operators', -kt ** 2, -4 * kt ** 2, 'rows/Totals: T06-T08',
     'T04-1, T05', 'G01'),
    ('A7', 'A Tables I-III (caption)', 'CC-CC local, unit U', I * kt ** 2, -4 * I * kt ** 2,
     'entries are +bracket coefficients; Table I gamma1, gamma2, alpha, Table III gamma2 entries wrong (T11-2..4)',
     'T04-1, T11-5', 'G05'),
    ('A8', 'A Tables I-III (as used in (123))', 'CC-CC local via d_i', -I * kt ** 2, -4 * I * kt ** 2,
     'd_i = +(kappa~/kappa)^2 x Totals x U/i', 'T04-1, T11-5', 'G05'),
    ('A9', 'A Table IV (+Table IV in (123), (129))', 'CC-CC nonlocal', kt ** 2, -4 * kt ** 2,
     'content: zero pointwise at D = 4 (T08-1, T12); factor moot', 'T04-1, T11-5, T08-1, T12', 'G02, G11 (b)'),
    ('A10', 'A (123): d_i terms', 'CC-CC local', -I * kt ** 2, -4 * I * kt ** 2,
     'printed d_i are 1/4 of the true ones (and d3, d4 entries wrong, T11-3, T07-1); absorbed', 'T04-1, T11-5', 'G05'),
    ('A11', 'A (123): 4-pt term', 'conformal 4-pt', 1, 1, 'correct (T03)', 'T03, T11-5', 'G07, G08'),
    ('A12', 'A (123): +Table IV', 'CC-CC nonlocal', kt ** 2, -4 * kt ** 2, 'moot (Table IV\' = 0)',
     'T11-5, T12', 'G02, G11 (b)'),
    ('A13', 'A (123): +9i kappa^2/40 H^3 a d0 term', 'CC-CC local finite', 1, -4,
     'caption sign and factor 1/4; the term does not exist (T11-4)', 'T11-4, T11-5', 'G05'),
    ('A14', 'A (129): Delta c family', 'counterterms', -1, 1,
     'subtracted vertices (A) vs added (B, C): Delta c -> -Delta c (convention); c1 vertex T10-3',
     'T10-6, T10-3', '-'),
    # ---------------- Paper B
    ('B1', 'B (13)', 'definition', 1, 1, 'definition sign', 'T01 (4)', 'G07'),
    ('B2', 'B (17)', 'kinetic 4-pt formal', 1, 1, 'third coefficient -i/4 typo for -i/2 (T13-1); arguments (x;x) (T13-2)',
     'T13', 'G07 E4 (Weyl mode)'),
    ('B3', 'B (22)', 'KK 3-pt formal', k ** 2, k ** 2, 'correct', 'T14', 'G03, G07 (lambda_KK = 1), G11 E1'),
    ('B4', 'B (28)', 'cross 3-pt formal (both orderings)', kt ** 2, kkt, 'slots T18-4 (convention)',
     'T18-1', 'G04, G06, G07 (lambda_X = 8(D-1)/(D-2)), G11 E1'),
    ('B5', 'B (57)', 'kinetic 4-pt local result', I * k ** 2, I * k ** 2,
     'prefactor i kappa^2 k/H^2 and sign right; coefficients wrong (T13-7a,b,c)', 'T13', 'G05, G08'),
    ('B6', 'B (62)', 'KK 3-pt, nine terms', k ** 2, k ** 2, 'correct', 'T14', 'G03, G11 E2'),
    ('B7', 'B (67)', 'KK 3-pt inner-delta local part', -I * k ** 2, -I * k ** 2,
     'sign right; spurious H^4 a^2 terms (T14-1, absorbable)', 'T14', 'G05'),
    ('B8', 'B (72)', 'KK 3-pt log part', k ** 2, k ** 2, 'prefactor right; content wrong (T15-1..3)', 'T15', 'G03, G08'),
    ('B9', 'B (103)', 'KK normal part, eleven operators', -k ** 2, k ** 2, 'tables use +kappa^2', 'T16-6',
     'G03 (ratio +1 with +kappa^2)'),
    ('B10', 'B (104)', 'cross, twelve terms', kt ** 2, kkt, 'coefficients right per prefactor', 'T18-1',
     'G04 (definition = kappa kappa~ x (104))'),
    ('B11', 'B (130)', 'cross normal part, eleven operators', -kt ** 2, kkt, 'sign (T20-1) and magnitude (T18-1)',
     'T20-1, T18-1', 'G04 (def/[-kappa~^2 Sum] = -8(D-1)/(D-2))'),
    ('B12', 'B Table I', 'KK log part, nonlocal', k ** 2, k ** 2, 'content wrong (T15-4)', 'T15-4', 'G03, G08'),
    ('B13', 'B Table II', 'cross log part, nonlocal', kt ** 2, kkt, 'content wrong (T19-2, T19-4)', 'T19, T18-1', 'G04, G08'),
    ('B14', 'B Tables III-V', 'KK local, unit U', I * k ** 2, I * k ** 2, 'entries partly wrong (T23-1..3), absorbable',
     'T23', 'G05'),
    ('B15', 'B Table VI', 'KK nonlocal', k ** 2, k ** 2, 'content wrong (T24-1..6)', 'T24', 'G03, G11 (b)'),
    ('B16', 'B Tables VII-IX', 'cross local, unit U', I * kt ** 2, I * kkt, 'entries partly wrong (T25), absorbable',
     'T25, T18-1', 'G05'),
    ('B17', 'B Table X', 'cross nonlocal', kt ** 2, kkt, 'content wrong (T26-1, T26-2); row 1 (T26-3)', 'T26, T18-1',
     'G04, G06, G11 (b)'),
    ('B18', 'B (152): d_i, Table VI', 'KK regulated', k ** 2, k ** 2, 'd_i values wrong (T23-4..6), absorbable', 'T23',
     'G05'),
    ('B19', 'B (152): ln(aa\') line', 'KK local finite', 1, 2,
     'printed line is half of its own inputs (57)+(72); corrected line is 0', 'T23-4', 'G08'),
    ('B20', 'B (159): cross d_i', 'cross local', kt ** 2, kkt, 'd_i computed with (kappa~/kappa)^2 kappa^2', 'T25, T18-1',
     'G05, G06 (d1)'),
    ('B21', 'B (159): Table X', 'cross nonlocal', kt ** 2, kkt, 'as B17', 'T26, T18-1', 'G04, G11 (b)'),
    ('B22', 'B (165), (174): cross d_i', 'cross local', kt ** 2, kkt, 'as B20', 'T27, T18-1', 'G05'),
    ('B23', 'B (165), (174): (8(D-1)/(D-2))^2 Table X, literal', 'cross nonlocal', (k / kt) ** 2 * kt ** 2, kkt,
     'Table X entries x kappa~^2 x (kappa/kappa~)^2', 'T27-1', 'G06, G11 (b)'),
    ('B24', 'B (165), (174): same, common-unit reading', 'cross nonlocal', (k / kt) ** 2 * k ** 2, kkt,
     'entries referred to kappa^2 H^4/(4pi)^4', 'T27-1', 'G06, G11 (b)'),
    ('B25', 'B (165), (174): Table VI', 'KK nonlocal', k ** 2, k ** 2, 'as B15', 'T27, T24', 'G11 (b)'),
    ('B26', 'B (165), (174): ln(aa\') line', 'KK local finite', 1, 2, 'as B19 (copied)', 'T23-4, T27', 'G08'),
    ('B27', 'B (174): Delta c family', 'counterterms', 1, 1,
     'added vertices; S2 coefficient Delta c2 + 2 Delta c1 relabelled (T27-4); 2 Delta c2 H^3 a d0 missing (T10-4)',
     'T27-4, T10-4', '-'),
    # ---------------- Paper C
    ('C1', 'C (9)', 'effective equation', 1, 1, 'M~^2 = i(-iM~^2), enters like +m^2', 'T01, T29', '-'),
    ('C2', 'C (34): A share of d_i', 'CC-CC local', -1, -4,
     'C uses d^C = -d^A + d^K + (kappa/kappa~) d^X; the A weight lacks T04-1; absorbed', 'T28 (1), T04-1', 'G05'),
    ('C3', 'C (34): kinetic share of d_i', 'KK local', 1, 1, 'C-step slips in d2-d4 (T28-2..4), absorbed', 'T28', 'G05'),
    ('C4', 'C (34): cross share of d_i', 'cross local', k / kt, k / kt,
     'printed d^X carry (kappa~/kappa)^2; d1, d5 fixed by Erratum (T28-1)', 'T28-1, T18-1', 'G05, G06'),
    ('C5', 'C (11) = (43), (34): Table I', 'CC-CC nonlocal', kt ** 2, -4 * kt ** 2, 'moot (Table I\' = 0)',
     'T04-1, T11-5, T28-5', 'G02, G11 (b)'),
    ('C6', 'C (11) = (43), (34): Table II', 'KK nonlocal', k ** 2, k ** 2, 'content wrong (inherited B VI)', 'T28', 'G03, G11 (b)'),
    ('C7', 'C (11) = (43), (34): Table III, v3/Erratum', 'cross nonlocal', kkt, kkt, 'content wrong (inherited B X)',
     'T28-5', 'G04, G06, G11 (b)'),
    ('C8', 'C Table III, 2017 header (quoted by Erratum)', 'cross nonlocal', kt ** 2, kkt, 'fixed by Erratum item 3',
     'T28-5', 'G04, G11 (b)'),
    ('C9', 'C (11) = (43), (34): local 2 H^4', 'conformal 4-pt', 1, 1, 'correct (A (59))', 'T28, T03', 'G07'),
    ('C10', 'C (11) = (43), (34): local 9/40', 'CC-CC local finite', 1, -4, 'copied from A; spurious (T11-4)', 'T11-4, T28',
     'G05'),
    ('C11', 'C (11) = (43), (34): ln(aa\') line', 'KK local finite', 1, 2, 'copied from B (152); corrected line 0',
     'T23-4, T28', 'G08'),
    ('C12', 'C Table VIII (implicit weight)', 'CC-CC late time', kt ** 2 / k ** 2, -4 * kt ** 2 / k ** 2,
     'content zero after correction; moot', 'T30-5, T31-8', '(c5)'),
    ('C13', 'C Table IX (implicit weight)', 'KK late time', 1, 1, 'content inherited', 'T31-8', '(c5)'),
    ('C14', 'C Table X (entries, raw)', 'cross late time', 1, kkt / k ** 2, '(56) multiplies X by 1/12 (correct)',
     'T31-8', '(c5), (c6)'),
    ('C15', 'C (55)', 'generic source term', 1, 1,
     'correct once nu x (table coefficient) is supplied; SK sign reversal implicit and correct', 'T30-5, T29-4, T32 (1)', '-'),
    ('C16', 'C (44)', 'late-time local response', -1, 1,
     'whole first-order local response reversed relative to (43) via (27); Delta c4 for Delta c3 (T29-3)',
     'T29-3 (refined here)', '(c7)'),
    ('C17', 'C (56)', 'late-time nonlocal response', -1, 1, 'outer sign; bracket = 0 after correction', 'T32-1', '(c6)'),
    ('C18', 'C (58)', 'physical mode, (44)/a + (56)/a', -1, 1,
     'inherits (44) and (56); local term lacks 1/pi (T32-2)', 'T32-1, T32-2, T29-3', '(c6), (c7)'),
]

table = []
print('%-5s %-48s %-34s %-24s %-24s %s' % ('id', 'object', 'carries', 'printed/definition', '[D=4]', 'sources | confirmed by'))
for (rid, obj, carries, pr, de, note, src, conf) in ROWS:
    pr = sp.sympify(pr)
    de = sp.sympify(de)
    r = sp.simplify(pr / de)
    r4 = at4(r)
    table.append({'id': rid, 'object': obj, 'carries': carries, 'printed_multiplier': str(pr),
                  'definition_multiplier': str(de), 'ratio_printed_over_definition': str(sp.factor(r)),
                  'ratio_D4': str(r4), 'note': note, 'sources': src, 'confirmed_by': conf})
    print('%-5s %-48s %-34s %-24s %-24s %s | %s' % (rid, obj[:48], carries[:34], str(sp.factor(r))[:24], r4, src, conf))
print()

# ------------------------------------------------------------------------------------------- (c2) Weyl-mode relation
print('(c2) Weyl-mode prefactor relation  p_CC : p_X : p_KK = -4 kappa~^2 : kappa kappa~ : kappa^2  (T18 (6), G07)')
req = {'CC': -4 * kt ** 2, 'X': kkt, 'KK': k ** 2}
prt = {'CC': -kt ** 2, 'X': kt ** 2, 'KK': k ** 2}
for p in ('CC', 'X', 'KK'):
    print('   %-3s printed %-28s required %-28s printed/required = %s [%s]'
          % (p, prt[p], show(req[p]), show(prt[p] / req[p]), at4(prt[p] / req[p])))
print('   all printed signs equal the required ones (ratios positive for D > 2):',
      all(sp.simplify(prt[p] / req[p]).subs(D, d) > 0 for p in prt for d in (3, 4, 5, 7)))
print()

# ------------------------------------------------------------------------------------------- (c3) C (34) d_i combination
print('(c3) C (34): d^C = s_A d^A + s_K d^K + s_X d^X with the PRINTED d^A (A (124)-(127)), d^K, d^X (B (166)-(170) parts)')
# A writes -i kappa^2 a^2 d^A, C writes +i kappa^2 a^2 d: sign -1; the printed d^A are 1/4 of the true ones (T04-1).
# B's cross d^X were computed with (kappa~/kappa)^2 kappa^2; the definition needs kappa kappa~ = (kappa/kappa~)(kappa~/kappa)^2 kappa^2.
sA_req = -1 * 4
sK_req = 1
sX_req = sp.simplify(kkt / kt ** 2)
sA_pr, sK_pr, sX_pr = -1, 1, 8 * (D - 1) / (D - 2)
print('   printed  (s_A, s_K, s_X) = (%s, %s, %s)' % (sA_pr, sK_pr, show(sX_pr)))
print('   required (s_A, s_K, s_X) = (%s, %s, %s)' % (sA_req, sK_req, show(sX_req)))
print('   ratios printed/required  = (%s, %s, %s)' % (sp.Rational(sA_pr, sA_req), 1, sp.simplify(sX_pr / sX_req)))
print('   -> relative signs A : K : X correct; magnitude of the A share 1/4 (T04-1; absorbed by c_i = -d_i + Delta c_i)')
print()

# ------------------------------------------------------------------------------------------- (c4) B (165)/(174)
print('(c4) B (165), (174): F = (8(D-1)/(D-2))^2 in front of Table X (entries per kappa~^2 H^4/(4pi)^4 by its header)')
F = (8 * (D - 1) / (D - 2)) ** 2
for lab, pr in (('B (159) own reading (factor 1)', kt ** 2), ('literal: F x kappa~^2', F * kt ** 2), ('common unit: F x kappa^2', F * k ** 2)):
    r = sp.simplify(pr / kkt)
    print('   %-34s weight/kappa^2 = %-24s [%s]   printed/definition = %s [%s]'
          % (lab, show(pr / k ** 2), at4(pr / k ** 2), show(r), at4(r)))
print()

# ------------------------------------------------------------------------------------------- (c5) late-time weights
print('(c5) implicit weights of C Tables VIII-X from row 5 ((aa\')^2(a^2+a\'^2) Box^3/H^2, N = 3) with T31\'s rule')
print('     entry = nu 2^N a[-alpha ln a + (3 + N/2) alpha - beta]  (alpha: ln x/x coefficient, beta: 1/x coefficient)')
La = sp.Symbol('lna')
N = 3
for tab, alpha, beta, printed in (('VIII (C Table I row 5)', sp.Rational(-9, 10), 0, (sp.Rational(1, 20), sp.Rational(-9, 40))),
                                  ('IX (C Table II row 5)', sp.Rational(-1, 6), 0, (sp.Rational(4, 3), -6)),
                                  ('X (C Table III row 5)', sp.Integer(1), 0, (-8, 36))):
    raw = 2 ** N * (-alpha * La + (3 + sp.Rational(N, 2)) * alpha - beta)
    nu_l = sp.Rational(printed[0]) / raw.coeff(La)
    nu_c = sp.Rational(printed[1]) / raw.subs(La, 0)
    print('   %-24s raw = a[%s]  printed = a[%s ln a + %s]  -> nu = %s (ln a), %s (constant)'
          % (tab, sp.expand(raw), printed[0], printed[1], nu_l, nu_c))
print('   definition weights in kappa^2 units: VIII %s (moot, Table I\' = 0), IX 1, X %s; (56) applies X/12'
      % (at4(-4 * kt ** 2 / k ** 2), at4(kkt / k ** 2)))
print()

# ------------------------------------------------------------------------------------------- (c6) C (56)
print('(c6) C (56): sign chain from the printed Totals')
A_tot = sp.Rational(-1, 40) + sp.Rational(-2, 3) + sp.Rational(-352, 12)
B_tot = sp.Rational(9, 80) + sp.Rational(51, 2) + sp.Rational(1834, 12)
print('   RHS(27) = +(u~0 H^4/(4pi)^2)[A a ln a + B a],  A = %s, B = %s  (VIII + IX + X/12; entries = +RHS(27), T32-1)'
      % (A_tot, B_tot))
a_, H_ = sp.symbols('a H', positive=True)
# printed rules (28), (31): a -> a/(4H^2); a ln a -> a ln a/(4H^2) - a/(4H^2)
u1_over_u0 = (H_ ** 4 / (16 * sp.pi ** 2)) * (A_tot * (a_ * sp.log(a_) - a_) + B_tot * a_) / (4 * H_ ** 2)
coef = sp.expand(u1_over_u0 * sp.pi ** 2 / H_ ** 2)        # kappa^2 u1/u0 = (kappa^2 H^2/pi^2) x coef
c_aln = sp.simplify(coef.coeff(a_ * sp.log(a_)))
c_a = sp.simplify(sp.expand(coef - c_aln * a_ * sp.log(a_)).coeff(a_))
print('   with (28), (31): u~ = u~0 {1 + (kappa^2 H^2/pi^2)[%s a ln a + %s a]}' % (c_aln, c_a))
print('   printed (56):    u~ = u~0 {1 - (kappa^2 H^2/pi^2)[%s a ln a + %s a]}' % (sp.Rational(-3603, 2 ** 9 * 15), sp.Rational(50033, 2 ** 10 * 15)))
same = (c_aln == sp.Rational(-3603, 2 ** 9 * 15) and c_a == sp.Rational(50033, 2 ** 10 * 15))
print('   bracket reproduced exactly: %s;  outer sign printed/derived = -1' % same)
# with the corrected operator (T29-1): a -> a/(2H^2); a ln a -> a ln a/(2H^2) - 3a/(4H^2)
u1c = (H_ ** 4 / (16 * sp.pi ** 2)) * (A_tot * (a_ * sp.log(a_) / (2 * H_ ** 2) - 3 * a_ / (4 * H_ ** 2)) + B_tot * a_ / (2 * H_ ** 2))
coefc = sp.expand(u1c * sp.pi ** 2 / H_ ** 2)
cc_aln = sp.simplify(coefc.coeff(a_ * sp.log(a_)))
cc_a = sp.simplify(sp.expand(coefc - cc_aln * a_ * sp.log(a_)).coeff(a_))
print('   (reference) printed inputs with the corrected operator (T29-1): [%s a ln a + %s a]; corrected inputs: A = B = 0 (T31)'
      % (cc_aln, cc_a))
print()

# ------------------------------------------------------------------------------------------- (c7) C (44)
print('(c7) C (44): sign chain from the local terms of C (43)')
t, Hs, S = sp.symbols('t H S', positive=True)
u = sp.Function('u')
sol = sp.dsolve(sp.Eq(u(t).diff(t, 2) + Hs * u(t).diff(t), S), u(t))
print('   (d_t^2 + H d_t) u~1 = S (constant source, late times):', sol)
print('   particular solution S t/H = S ln a/H^2 (a = e^{Ht}); with the printed operator (d_t^2 + 3H d_t): S ln a/(3H^2)')
dc3 = sp.Symbol('Dc3')
# -iM~^2 > i kappa^2 a^2 Dc3 H^4 delta^4  ->  M~^2 = i(-iM~^2) = -kappa^2 Dc3 H^4 a^2 delta^4
# RHS(27) = -(1/a^2) u~0 (-Dc3 H^4 a^2) = +Dc3 H^4 u~0   (per kappa^2)
src_ct = dc3                                   # in units u~0 H^4
# printed (43) finite local terms through T29 (5) responses (c = 1): 2 H^4 -> 2, (11/4) ln(aa') H^2 Box -> (11/4)(-3),
# (11/2) ln(aa') (H^3/a) d0 -> 11/2, all in units u~0 H^4/(4pi)^2
src_fin = sp.Rational(2) + sp.Rational(11, 4) * (-3) + sp.Rational(11, 2)
print('   source per u~0 H^4: Dc3 + (%s)/(4pi)^2  (printed (43): 2 - 33/4 + 11/2 = %s; corrected inputs: 2)' % (src_fin, src_fin))
print('   => u~ = u~0 {1 + (kappa^2 H^2/(2^4 pi^2)) (16 pi^2 Dc3 %s) ln a}   [operator of (44): coefficient 1]' % src_fin)
print('   printed (44): u~ = u~0 {1 - (kappa^2 H^2/(2^4 pi^2)) (Dc4 - 3/4) ln a}')
print('   -> overall factor printed/derived = -1 for the whole response (counterterm and constant alike);')
print('      Dc4 in place of 16 pi^2 Dc3 (T29-3).  Same factor -1 as (56) in (c6): C\'s late-time step reverses the')
print('      sign of the entire first-order solution relative to (27) with M~^2 = i(-iM~^2).')
print()

# ------------------------------------------------------------------------------------------- (c8) 4-pt vs 3-pt
print('(c8) relative sign of 4-point and 3-point parts: local ln(aa\') sector, exact in D (units i kappa^2 k delta^D)')
Ls, d2, lap, h2a2 = sp.symbols('L d2 Lap H2a2')       # L d2 = ln(aa') d^2, L Lap, H^2 a^2 (non-log)
kin4 = -D * (D - 1) / 4 * Ls * d2 + D * Ls * lap - D * (D - 1) / 4 * h2a2          # T13 (4), ln(aa') sector
kin3 = (D - 1) / (D - 3) * Ls * d2 - 4 / (D - 3) * Ls * lap + (D - 1) / (D - 3) * h2a2   # T15 (1), local
conf4 = D * (D - 2) / 4 * h2a2                                                       # T03 ln share (G08)
cross3 = -(D - 2) / (D - 3) * h2a2                                                   # T19-3
cc3 = 0                                                                              # T02-4
tot = sp.simplify(kin4 + kin3 + conf4 + cross3 + cc3)
target = -(D - 4) * (D + 1) / (4 * (D - 3)) * ((D - 1) * Ls * d2 + h2a2 - 4 * Ls * lap)
print('   kinetic 4-pt + 3-pt                = %s' % sp.factor(sp.expand(kin4 + kin3)))
print('   conformal 4-pt + cross 3-pt        = %s' % sp.factor(conf4 + cross3))
print('   total - G08 result                 = %s' % sp.simplify(tot - target))
print('   total at D = 4                     = %s' % sp.simplify(tot.subs(D, 4)))
flip = sp.expand((-kin4 + kin3 - conf4 + cross3).subs(D, 4))
print('   with the 4-point parts reversed, D = 4 remainder = %s' % flip)
print('   -> only the relative sign +1 (both parts in the definition sign) removes the non-de-Sitter-invariant')
print('      ln(aa\') terms, as the constant-metric Ward identity (G05) and the ln-sector computation (G08) require.')
print()

out = os.path.join(HERE, 'expected_output', 'g11_factor_table.json')
with open(out, 'w') as fh:
    json.dump({'reference': 'definition sign -iM~^2 = delta^2(i Gamma)/delta phi~ delta phi~ (A (13)-(14) = B (13)), '
                            'rescaled frame; kappa~ = (D-2) kappa/(8(D-1))',
               'rows': table}, fh, indent=1)
print('wrote', os.path.relpath(out, HERE))
print('SUMMARY: %d objects tabulated; chains (c1)-(c8) as printed above.' % len(table))
