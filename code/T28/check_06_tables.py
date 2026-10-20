"""
check_06_tables.py  --  T28: C Tables I-III and the Appendix-A normalizations (Erratum item 3)

Purpose
    (1) Entry-by-entry comparison of C Table I with A Table IV, C Table II with B Table VI, C Table III with
        B Table X (transcriptions from 400 dpi renders; the scratch-level pixel comparison of the renders is
        described in the chapter).
    (2) Normalizations relative to kappa^2 H^4/(4pi)^4:  Table I  kt^2/kappa^2 = ((D-2)/(8(D-1)))^2;
        Table II 1;  Table III ktt^2/kappa^2 = (D-2)/(8(D-1)) (v3 = Erratum) versus the 2017 header kt^2.
    (3) Consistency with B (165): '(8(D-1)/(D-2))^2 Table X' with Table X in kt^2 units.
    (4) Which normalization the vertex structure requires: one conformal vertex (kt) and one kinetic vertex
        (kappa) -> kappa*kt = ktt^2 (check_07 verifies the vertex couplings).

Expected result
    Tables I, II identical to A IV, B VI (13 and 14 rows); Table III identical to B X except row 1 (0 vs 2 ln x/x).
    Table III's ktt^2 = kappa*kt is the normalization required by the vertices; B (165) gives kappa^2 (12 times larger
    at D = 4); the 2017 header kt^2 (Erratum quote) gives kt^2 (12 times smaller).  Row 1 = 0 cannot be obtained from
    T28's inputs (B Table X prints 2 ln x/x).
Runtime  < 5 s.
"""
import sympy as sp
import printed_inputs as P

D = P.D
pairs = [('C Table I', P.TARGETS_C_TableI, 'A Table IV', P.A_TableIV),
         ('C Table II', P.TARGETS_C_TableII, 'B Table VI', P.B_TableVI),
         ('C Table III', P.TARGETS_C_TableIII, 'B Table X', P.B_TableX)]
for n1, t1, n2, t2 in pairs:
    assert t1['ops'] == t2['ops']
    diff = [(k + 1, t1['ops'][k], t1['rows'][k], t2['rows'][k]) for k in range(len(t1['rows']))
            if sp.simplify(t1['rows'][k] - t2['rows'][k]) != 0]
    print('%-12s (%d rows) vs %-10s: rows that differ: %s' % (n1, len(t1['rows']), n2, diff if diff else 'none'))
    print('     headers: %r  vs  %r' % (t1['header'], t2['header']))

kt2 = P.KT_OVER_KAPPA**2
ktt2 = P.KT_OVER_KAPPA            # kappa*kt / kappa^2
print()
print('Normalizations (coefficient multiplying entry * H^4/(4pi)^4, in units of kappa^2):')
print('  Table I   kt^2/kappa^2  =', sp.factor(kt2), '-> D=4:', kt2.subs(D, 4))
print('  Table II  1')
print('  Table III ktt^2/kappa^2 =', sp.factor(ktt2), '-> D=4:', ktt2.subs(D, 4), '  [v3 = Erratum item 3]')
print('  Table III, 2017 header kt^2 (quoted by the Erratum): ', sp.factor(kt2), '-> D=4:', kt2.subs(D, 4))
b165 = sp.factor(P.B_165_TableX_factor * kt2)
print('  B (165): (8(D-1)/(D-2))^2 x [kt^2 Table X] ->', b165)
print('  ratios: B(165)/C(34) =', sp.factor(b165 / ktt2), '-> D=4:', (b165 / ktt2).subs(D, 4),
      ';  C(34)/old-2017 =', sp.factor(ktt2 / kt2), '-> D=4:', (ktt2 / kt2).subs(D, 4))
print('  vertex structure (check_07): conformal vertex ~ kt, kinetic vertex ~ kappa -> cross ~ kappa*kt; ratio to C =',
      sp.simplify(P.KT_OVER_KAPPA / ktt2))
print('  B computed the cross diagram with kt at both vertices (B (26)-(28)); correction factor kappa/kt =',
      sp.factor(1 / P.KT_OVER_KAPPA))

print()
print('Side remark (A (120)-(122), p.16; NOT an allowed T28 input, used only to locate the sign issue of A (123)):')
# (122): (3/1280)(H^2/pi^4)(aa')^3 Box^3 (ln x/x) - (3/640)(H^4/pi^4)(aa')^3 Box^2 (ln x/x + 9/(2x)),
# obtained from (aa')^{D/2-1} alpha f_alpha WITHOUT the -kt^2 of A (91).  In Table IV units H^4/(4pi)^4 = H^4/(256 pi^4):
u = 256
print('  alpha contribution in Table IV units: (aa\')^3 Box^3/H^2 row:', sp.Rational(3, 1280) * u,
      '; (aa\')^3 Box^2 row:', -sp.Rational(3, 640) * u, 'lnx/x', -sp.Rational(3, 640) * u * sp.Rational(9, 2), '/x')
print('  => Table IV collects (aa\')^{D/2-1} X f_X without the -kt^2 of (91); (123) adds it with "+".')
print('     The local d_i of (123) carry "-i kappa^2 a^2"; C (34) copies both choices (s_A = -1 and "+Table I").')
