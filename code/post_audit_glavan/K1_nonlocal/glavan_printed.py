"""Transcription of the printed equations of Glavan, Miao, Prokopec and Woodard used in K1.

Source: D. Glavan, S. P. Miao, T. Prokopec and R. P. Woodard, "Single graviton loop contribution to the
self-mass of a massless, conformally coupled scalar on de Sitter background", Phys. Rev. D 101, 106016
(2020), arXiv:2003.02549v2. Read from 130 dpi and 250 dpi renders of the arXiv v2 PDF. Printed page
numbers: (6), (7) p. 4; (15), (16), (20) p. 5; (21) p. 6; (60) p. 11; (61) p. 12; (78) p. 14;
(81), (98) p. 15 and p. 17; (99), (100) p. 17; (101), (105) p. 18; (106)-(114) p. 19; (115) pp. 19-20.

Provenance: post-audit material. This paper was not available during the audit (no agent had it or web
access). It was supplied by the author after the audit was finished, and nothing in the audit was
changed because of it.

Conventions of the paper (identical to those of Papers A-C and of the audit):
  - rescaled field phi~ = a^(D/2-1) phi on g~ = eta + kappa h, kappa^2 = 16 pi G, conformal coordinates,
    a = -1/(H eta), eta < 0;
  - Woodard gauge, Eq. (21) (the gauge of Papers A-C);
  - definition (6): -iM~^2(x;x') = < T* { [i dS/dphi~(x)] [i dS/dphi~(x')] + [i d^2S/dphi~(x)dphi~(x')] } >,
    i.e. the audit's definition sign; the physical kernel is (7): -iM^2 = (aa')^(D/2-1) (-iM~^2);
  - Dx^2 = |x - x'|^2 - (|eta - eta'| - i eps)^2, Eq. (20); spacelike metric (-,+,+,+);
  - d^2 = eta^{mu nu} d_mu d_nu acts on x, d'^2 on x', nabla^2 = spatial Laplacian on x.

Nonlocal terms are coded as Term(label, coef, outer, weight, inner, func), meaning

        coef * OUTER[ weight * INNER[ func ] ]

  inner, outer : tuples of operator names, applied in the order listed (first entry first);
                 'box' = d^2 on x, 'boxp' = d'^2 on x', 'lap' = nabla^2 on x;
  weight       : None or 'inv_aap' = 1/(a a') = H^2 eta eta' (a function of BOTH points, so the outer
                 d^2 acts on its a and the outer d'^2 on its a');
  func         : 'LMU' = ln(mu^2 Dx^2)/Dx^2,   'LH1' = [ (1/2) ln(H^2 Dx^2/4) + 1 ]/Dx^2.

Operator order is immaterial for constant-coefficient operators (box, boxp, lap commute); it matters only
relative to the weight, and there the printed parentheses of (78), (81), (99), (115) put 1/(aa') INSIDE
the outer d^2 d'^2 and OUTSIDE the inner d^2.
"""
from collections import namedtuple

import sympy as sp

kappa, H = sp.symbols('kappa H', positive=True)
pi = sp.pi

Term = namedtuple('Term', 'label coef outer weight inner func')

# ---------------------------------------------------------------------------------------------------------
# Full printed equations, for reference (LaTeX; read from the renders). Only the nonlocal lines enter K1.
# ---------------------------------------------------------------------------------------------------------
EQ61_LATEX = r"""
A_0 \equiv \frac{H^{D-2}}{(4\pi)^{D/2}}\frac{\Gamma(D-1)}{\Gamma(D/2)}\times\pi\cot\Big(\frac{\pi D}{2}\Big),\qquad
A_1 \equiv \frac{\mu^{D-4}H^2}{4\pi^{D/2}}\frac{\Gamma(D/2)}{D-4}
"""

EQ99_LATEX = r"""
-i\widetilde M^2_{\rm prim}(x;x') = \frac{-\kappa^2A_1\,\partial^2\partial'^2}{4(D-1)(D-3)H^2}\Big[\frac{i\delta^D(x-x')}{(aa')^{\frac D2-1}}\Big]
 - \frac{19\kappa^2A_1}{12}\,\partial\cdot\partial'\Big[\frac{i\delta^D(x-x')}{(aa')^{\frac D2-2}}\Big]
 + \kappa^2\Big(A_0+\frac32A_1\Big)\vec\nabla\cdot\vec\nabla'\Big[\frac{i\delta^D(x-x')}{(aa')^{\frac D2-2}}\Big]
 + \frac{\kappa^2H^2}{12\pi^2}\Big[\frac{139}{24}\partial^2-\frac{17}{4}\nabla^2+\frac12H^2a^2\Big]i\delta^4(x-x')
 + \frac{\kappa^2\partial^2\partial'^2}{384\pi^4}\Big(\frac{1}{aa'}\partial^2\Big[\frac{\ln(\mu^2\Delta x^2)}{\Delta x^2}\Big]\Big)
 - \frac{\kappa^2H^2(19\partial^4-18\nabla^2\partial^2)}{384\pi^4}\Big[\frac{\ln(\mu^2\Delta x^2)}{\Delta x^2}\Big]
 + \frac{\kappa^2H^2\partial^2\nabla^2}{16\pi^4}\Big[\frac{\frac12\ln(\frac14H^2\Delta x^2)+1}{\Delta x^2}\Big]
"""

EQ115_LATEX = r"""
-i\widetilde M^2_{\rm ren}(x;x') = \kappa^2\partial^2\partial'^2\Big\{\Big[\frac{\ln(aa')}{96\pi^2}-\alpha_{\rm fin}\Big]\frac{i\delta^4(x-x')}{aa'}\Big\}
 + \kappa^2H^2\partial\cdot\partial'\Big\{\Big[\frac{19\ln(aa')}{96\pi^2}+\beta_{\rm fin}\Big]i\delta^4(x-x')\Big\}
 - \kappa^2H^2\vec\nabla\cdot\vec\nabla'\Big\{\Big[\frac{5\ln(aa')}{16\pi^2}+\gamma_{\rm fin}\Big]i\delta^4(x-x')\Big\}
 - \delta_{\rm fin}\kappa^2H^4a^2\,i\delta^4(x-x')
 + \frac{\kappa^2\partial^2\partial'^2}{384\pi^4}\Big(\frac{1}{aa'}\partial^2\Big[\frac{\ln(\mu^2\Delta x^2)}{\Delta x^2}\Big]\Big)
 - \frac{\kappa^2H^2(19\partial^4-18\nabla^2\partial^2)}{384\pi^4}\Big[\frac{\ln(\mu^2\Delta x^2)}{\Delta x^2}\Big]
 + \frac{\kappa^2H^2\partial^2\nabla^2}{16\pi^4}\Big[\frac{\frac12\ln(\frac14H^2\Delta x^2)+1}{\Delta x^2}\Big]
"""

# ---------------------------------------------------------------------------------------------------------
# Nonlocal terms
# ---------------------------------------------------------------------------------------------------------
# (115), last three printed terms (p. 20). The second printed term is split into its two operators.
EQ115_NONLOCAL = (
    Term('115.1', kappa**2 / (384 * pi**4), ('boxp', 'box'), 'inv_aap', ('box',), 'LMU'),
    Term('115.2a', -19 * kappa**2 * H**2 / (384 * pi**4), (), None, ('box', 'box'), 'LMU'),
    Term('115.2b', +18 * kappa**2 * H**2 / (384 * pi**4), (), None, ('box', 'lap'), 'LMU'),
    Term('115.3', kappa**2 * H**2 / (16 * pi**4), (), None, ('lap', 'box'), 'LH1'),
)

# (99), last three printed terms (p. 17): printed identically to (115) (compared on the renders).
EQ99_NONLOCAL = (
    Term('99.1', kappa**2 / (384 * pi**4), ('boxp', 'box'), 'inv_aap', ('box',), 'LMU'),
    Term('99.2a', -19 * kappa**2 * H**2 / (384 * pi**4), (), None, ('box', 'box'), 'LMU'),
    Term('99.2b', +18 * kappa**2 * H**2 / (384 * pi**4), (), None, ('box', 'lap'), 'LMU'),
    Term('99.3', kappa**2 * H**2 / (16 * pi**4), (), None, ('lap', 'box'), 'LH1'),
)

# (60), the aa diagram = product of two kinetic vertices (15) (p. 11):
#   + kappa^2 H^2 d^2 nabla^2/(16 pi^4) {[(1/2)ln(H^2Dx^2/4)+1]/Dx^2}
#   - 3 kappa^2 H^2 d^2 (3 d^2 - 2 nabla^2)/(128 pi^4) {ln(mu^2 Dx^2)/Dx^2}
EQ60_NONLOCAL = (
    Term('60.1', kappa**2 * H**2 / (16 * pi**4), (), None, ('lap', 'box'), 'LH1'),
    Term('60.2a', -9 * kappa**2 * H**2 / (128 * pi**4), (), None, ('box', 'box'), 'LMU'),
    Term('60.2b', +6 * kappa**2 * H**2 / (128 * pi**4), (), None, ('lap', 'box'), 'LMU'),
)

# (78), the ab diagram alone = kinetic vertex (15) at x, conformal vertex (16) at x' (p. 14):
#   + kappa^2 H^2/(96 pi^4) { d^2 d'^2/(8H^2) ( (1/aa') d^2 [L] ) + d^2 d'^2 [L] },  L = ln(mu^2 Dx^2)/Dx^2
EQ78_NONLOCAL = (
    Term('78.1', kappa**2 / (768 * pi**4), ('boxp', 'box'), 'inv_aap', ('box',), 'LMU'),
    Term('78.2', kappa**2 * H**2 / (96 * pi**4), (), None, ('boxp', 'box'), 'LMU'),
)

# (81), ab + ba (p. 15):
#   + kappa^2 H^2/(96 pi^4) { d^2 d'^2/(4H^2) ( (1/aa') d^2 [L] ) + 2 d^2 d'^2 [L] }
EQ81_NONLOCAL = (
    Term('81.1', kappa**2 / (384 * pi**4), ('boxp', 'box'), 'inv_aap', ('box',), 'LMU'),
    Term('81.2', kappa**2 * H**2 / (48 * pi**4), (), None, ('boxp', 'box'), 'LMU'),
)

# (98), the bb diagram = product of two conformal vertices (16) (p. 17): "both finite and local",
#   kappa^2 H^2/(32 pi^2) { (1/3) d^2 - (4/9) nabla^2 + (2/3) H^2 a^2 } i delta^4(x-x').  No nonlocal term.
EQ98_NONLOCAL = ()

# (101), flat-space limit H -> 0 of (99) (p. 18), nonlocal term: + kappa^2 d^6/(384 pi^4) [L].
EQ101_NONLOCAL = (
    Term('101', kappa**2 / (384 * pi**4), (), None, ('box', 'box', 'box'), 'LMU'),
)

# Which diagram of Glavan et al. corresponds to which sector of the audit (vertex content):
#   (15) = kinetic vertex (coupling kappa), (16) = conformal vertex (coupling 2 kappa~, kappa~ = (D-2)kappa/(8(D-1))).
DIAGRAMS = (
    ('aa (60): kinetic x kinetic', 'kinetic', EQ60_NONLOCAL),
    ('ab+ba (81): kinetic x conformal, both orderings', 'cross', EQ81_NONLOCAL),
    ('bb (98): conformal x conformal', 'cccc', EQ98_NONLOCAL),
)


def describe(term):
    """Human-readable form of a coded term."""
    inner = ''.join({'box': 'd^2 ', 'boxp': "d'^2 ", 'lap': 'nabla^2 '}[o] for o in reversed(term.inner))
    outer = ''.join({'box': 'd^2 ', 'boxp': "d'^2 ", 'lap': 'nabla^2 '}[o] for o in reversed(term.outer))
    fun = {'LMU': '[ln(mu^2 Dx^2)/Dx^2]', 'LH1': '[(ln(H^2 Dx^2/4)/2 + 1)/Dx^2]'}[term.func]
    body = inner + fun
    if term.weight == 'inv_aap':
        body = outer + '( 1/(aa\') ' + body + ' )'
    else:
        body = outer + body
    return '(%s) * %s' % (sp.sstr(term.coef), body)
