"""check_terms_21_vs_15.py -- T03: do the ten terms of (21) follow from the bracket of (15)?

Purpose
    Symbolic test of the formal 4-point expression of Paper A (arXiv:1409.7753v2):
    (i)  the overall prefactor 32(D-1)/(D-2) kappa~^2 and the ten relative coefficients
         of (21) follow from the quartic bracket of (15) and the definition (14);
    (ii) the index structure and derivative placement of each printed term of (21),
         read literally (unprimed derivatives on the x leg, primed ones on the x' leg),
         is compared with the corresponding term of (15);
    (iii) (59) is recomputed with each reading of the primes, using derived.assemble.

Method
    (i) SymPy: the second phi-variation of  int LCC kappa^2 phi^2 Q[h]  is
        2 LCC kappa^2 delta^D Q (checked on a lattice: Hessian of sum_j c_j phi_j^2 is
        diag(2 c_j)); then 2 LCC c_i kappa^2 is compared with 32(D-1)/(D-2) kappa~^2 r_i.
    (ii) Each bilinear is reduced to a complete invariant: the derivative count on each
        leg and the multiset of contracted slot pairs (leg, h-slot or d-slot), minimised
        over the exchange of the two legs.  (h_{mu nu} is symmetric and partial
        derivatives commute, so two bilinears with the same invariant are equal up to
        relabelling.)
    (iii) derived.assemble with the placement of (15), with the printed (21) terms taken
        literally, and with all derivatives forced onto one leg.

Expected result
    (i) all True.  (ii) terms 4, 5, 7, 8 match; terms 1, 2, 3, 9, 10 have both derivatives
    on one h in (15) but one derivative per leg in (21); term 6 is printed with the index
    structure of term 7 (numerically harmless, because the one-per-leg coincidence limit
    is proportional to eta_ab).  (19) has the correct structure for term 1.
    (iii) placement of (15): bracket 6, -iM^2 = 2 i kappa^2 H^4a^2/16pi^2 delta^4 (= printed);
    literal primes: bracket 18 (6 i kappa^2 ...); all on one leg: 3/2 (1/2 i kappa^2 ...).
    See expected_output/check_terms_21_vs_15.txt.

Runtime
    about 20 s.
"""
import sympy as sp
import printed_inputs as PI
import printed_targets as PT
import derived

D = PI.D


def invariant(term):
    _, (h1, d1), (h2, d2) = term[:3]
    def pattern(legs):
        slots = []
        for L, (h, d) in enumerate(legs):
            slots += [(nm, (L, 'h')) for nm in h] + [(nm, (L, 'd')) for nm in d]
        names = {}
        for nm, st in slots:
            names.setdefault(nm, []).append(st)
        assert all(len(v) == 2 for v in names.values()), names
        pairs = tuple(sorted(tuple(sorted(v)) for v in names.values()))
        return (tuple(len(d) for _, d in legs), pairs)
    return min(pattern([(h1, d1), (h2, d2)]), pattern([(h2, d2), (h1, d1)]))


if __name__ == '__main__':
    print("== (i) second variation and coefficients ==")
    c = sp.symbols('c0:5')
    ph = sp.symbols('p0:5')
    Slat = sum(ci * pi**2 for ci, pi in zip(c, ph))
    Hess = sp.hessian(Slat, ph)
    print("  lattice Hessian of sum_j c_j phi_j^2 == diag(2 c_j):", Hess == sp.diag(*[2 * ci for ci in c]))
    kt = PI.KAPPA_TILDE_OVER_KAPPA
    for i, (t15, t21) in enumerate(zip(PI.BRACKET_15, PT.P21_TERMS), 1):
        lhs = 2 * PI.LCC_PREFACTOR * t15[0]                       # coefficient of kappa^2 i delta^D <term>
        rhs = PT.P21_PREF * kt**2 * t21[0]                        # printed (21): 32(D-1)/(D-2) kappa~^2 r_i
        print(f"  term {i:2d}: 2*LCC*c_i = {sp.factor(lhs)!s:>22}  vs  (21): {sp.factor(rhs)!s:>22}   equal: {sp.simplify(lhs - rhs) == 0}")
    print("== (ii) index structure and derivative placement, (15) vs printed (21) read literally ==")
    for i, (t15, t21) in enumerate(zip(PI.BRACKET_15, PT.P21_TERMS), 1):
        i15, i21 = invariant(t15), invariant(t21)
        same = i15 == i21
        kind15 = derived.leg_kind(t15)
        kind21 = derived.leg_kind(t21)
        extra = ''
        if not same and kind15 == kind21:
            matches = [j + 1 for j, t in enumerate(PI.BRACKET_15) if invariant(t) == i21]
            extra = f"   (printed structure is that of (15) term {matches})"
        print(f"  term {i:2d}: (15) {kind15:5s} | (21) {kind21:5s} | same structure: {same}{extra}")
        print(f"            (15): {t15[3]}")
        print(f"            (21): {t21[3]}")
    t19 = (1, (('m', 'n'), ('l', 'm')), (('l', 'n'), ()), "d^lambda d_mu i[^{mu nu} Delta_{lambda nu}]  (19)")
    print("  (19) d^lambda d_mu i[^{mu nu} Delta_{lambda nu}] has the structure of (15) term 1:",
          invariant(t19) == invariant(PI.BRACKET_15[0]))
    print("== (iii) (59) with each reading of the primes ==")
    for name, rr in (('placement of (15)', derived.assemble()),
                     ('literal primes of (21)', derived.assemble(terms=PT.P21_TERMS, normalization='eq21', pref21=PT.P21_PREF)),
                     ('all derivatives on one leg', derived.assemble(force='same')),
                     ('one derivative per leg everywhere', derived.assemble(force='cross'))):
        print(f"  {name:34s}: values {[int(v) for v in rr['values_D4']]}  bracket {rr['bracket_D4']}"
              f"  ->  -iM^2_4pt = {rr['total_D4']} i kappa^2 (H^4 a^2/16 pi^2) delta^4")
    print("  printed (59) values:", PT.P59_VALUES, " printed final: 2 i kappa^2 (H^4 a^2/16 pi^2) delta^4")
