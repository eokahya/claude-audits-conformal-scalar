"""check_kinetic_log_total.py -- sequential-pass check: total ln(aa') content of the kinetic sector (T15).

Purpose
    Combine the corrected LOCAL logarithm terms of this task (B.72') with the corrected finite
    ln(aa') and H^2 a^2 terms of the kinetic 4-point part (T13, (B.57')), in general D, and
    rule on three reader flags that concern (B.72):
      (i)   'ln(aa') terms do not cancel'           (KW07 pattern: they cancel there);
      (ii)  'factor 2 in the ln(aa') coefficients of (152)/(174)';
      (iii) T13 observation (8): printed (72) + corrected (57') leaves a remainder.

Inputs (each with its source)
    ours   : local part of (B.72'), general D, units i kappa^2 k, kernel convention
             ("L O delta" acts on g as l O g + O(l g)):
                 C_A L d^2 - 4/(D-3) L Lap + C_A H^2 a^2,     C_A = (D-1)/(D-3),
             d^2 = a^2 Box + (D-2) H a d_0  (derived in notes T15, eq. T15.genD).
    T13    : corrected kinetic 4-point kernel (sequential-pass corrected output T13 (4)), same
             convention, the parts that are not pi cot poles:
                 -D(D-1)/4 L d^2 + D L Lap - D(D-1)/4 H^2 a^2
             (+ i kappa^2 k (D-4)/(2(D-2)(D-3)){D d0^2 + (D-2) Lap}, no ln, O(D-4)).
    printed: (B.57) ln bracket (units i kappa^2 k at D = 4): (a^2Box, Ha d0, H^2a^2, Lap) =
             (-1/4, -1/2, 0, -1/2); (B.72) local: (3, 6, -6, -1); (B.152) ln coefficients
             (units i kappa^2/(4pi)^2): (11/4, 11/2, -6, -3/2)  [B p. 10 and p. 23, 150 dpi].

Method   sympy, exact rational arithmetic in D.
Expected (i) corrected total = -(D-4)(D+1)/(4(D-3)) {(D-1)[L d^2 + H^2 a^2] - 4 L Lap} -> 0 at D = 4;
         (ii) printed (152) = printed (57) + printed (72) with prefactor i kappa^2/(4pi)^2,
              although k = H^2/(8 pi^2) = 2 H^2/(4 pi)^2: factor 2 missing (as printed);
         (iii) printed (72) + T13 corrected: 3 L Lap - 6 L H^2a^2 - 3 H^2 a^2 (units i kappa^2 k).
Runtime  < 1 s.
"""
import sympy as sp

D = sp.symbols('D')
CA = (D - 1) / (D - 3)
# structures: Ld2 = L d^2 delta, LLap = L Lap delta, H2a2 = H^2 a^2 delta, LH2a2 = L H^2 a^2 delta
Ld2, LLap, H2a2, LH2a2 = sp.symbols('Ld2 LLap H2a2 LH2a2')

ours = CA * Ld2 - 4 / (D - 3) * LLap + CA * H2a2
t13 = -D * (D - 1) / 4 * Ld2 + D * LLap - D * (D - 1) / 4 * H2a2
tot = sp.expand(ours + t13)
target = -(D - 4) * (D + 1) / (4 * (D - 3)) * ((D - 1) * (Ld2 + H2a2) - 4 * LLap)
print('(i) corrected local ln content, kinetic 3-pt log (B.72\') + 4-pt (B.57\'), units i kappa^2 k:')
for s in (Ld2, LLap, H2a2):
    print(f'     {str(s):5s}: ours {sp.factor(ours.coeff(s))!s:22s} T13 {sp.factor(t13.coeff(s))!s:16s}'
          f' total {sp.factor(tot.coeff(s))}')
print('     total == -(D-4)(D+1)/(4(D-3)){(D-1)[L d^2 + H^2 a^2] - 4 L Lap}:', sp.simplify(tot - sp.expand(target)) == 0)
print('     total at D = 4:', sp.simplify(tot.subs(D, 4)))

# D = 4 basis (a^2 Box, H a d0, H^2 a^2 [with L], Lap [with L]) in units i kappa^2 k; L d^2 = L(a^2Box + 2 H a d0)
p57 = sp.Matrix([sp.Rational(-1, 4), sp.Rational(-1, 2), 0, sp.Rational(-1, 2)])
p72 = sp.Matrix([3, 6, -6, -1])
p152 = sp.Matrix([sp.Rational(11, 4), sp.Rational(11, 2), -6, sp.Rational(-3, 2)])
ours4 = sp.Matrix([3, 6, 0, -4])
t13_4 = sp.Matrix([-3, -6, 0, 4])
print('(ii) printed (57) + printed (72) =', list(p57 + p72), ' printed (152) =', list(p152),
      ' equal:', p57 + p72 == p152)
print('     k = H^2/(8 pi^2) = 2 H^2/(4 pi)^2, so in the units of (152) the printed sum is', list(2 * (p57 + p72)))
print('     corrected sum in units i kappa^2/(4pi)^2:', list(2 * (ours4 + t13_4)), ' (ln(aa\') terms of (152) from the kinetic sector vanish)')
r = p72 + t13_4
print('(iii) printed (72) local + T13 corrected (D = 4, units i kappa^2 k):',
      dict(zip(['L a^2Box', 'L Ha d0', 'L H^2a^2', 'L Lap'], list(r))), '+ non-log H^2a^2:', -3,
      ' -> 3 L Lap - 6 L H^2 a^2 - 3 H^2 a^2 (T13 observation (8) reproduced)')
